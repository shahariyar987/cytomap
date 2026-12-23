"""Core scoring and evaluation functions (pure numpy/pandas, no file I/O).

Conventions
-----------
Z       : np.ndarray, shape (P, G)  knockdown effect matrix (DESeq2 z-scores), one row per knockdown
kd      : pd.Series / list, length P  perturbed gene symbol for each row of Z
genes   : list, length G  gene symbols for the columns of Z
sigs    : dict cytokine -> {"up": [genes], "down": [genes], "lfc": pd.Series}
scores  : pd.DataFrame (P x C) index = knockdown gene, columns = cytokine
          NEGATIVE score  = knockdown suppresses the cytokine response program ("blocker")
          POSITIVE score  = knockdown mimics / enhances it ("mimic")
"""
from __future__ import annotations

import re
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score


def norm_name(x: str) -> str:
    """'IL-2' / 'IL2' / 'il_2' -> 'IL2'; 'IFN-gamma' -> 'IFNGAMMA'."""
    return re.sub(r"[^A-Z0-9]", "", str(x).upper())


ALIASES = {"IFNG": "IFNGAMMA", "IFNY": "IFNGAMMA", "IFNGAMMA": "IFNGAMMA",
           "TNF": "TNFALPHA", "TNFA": "TNFALPHA", "TGFB": "TGFBETA1", "TGFB1": "TGFBETA1",
           "TGFBETA": "TGFBETA1", "IFNB": "IFNBETA", "IFNB1": "IFNBETA", "IFNBETA1": "IFNBETA"}


def cyt_key(x: str) -> str:
    """Canonical cytokine key used to match signatures to the gold standard."""
    k = norm_name(x)
    return ALIASES.get(k, k)


def detect_col(df: pd.DataFrame, candidates: list[str]) -> str:
    """Return the first column of df whose normalised name matches a candidate."""
    lookup = {norm_name(c): c for c in df.columns}
    for cand in candidates:
        if norm_name(cand) in lookup:
            return lookup[norm_name(cand)]
    raise KeyError(f"None of {candidates} found in columns {list(df.columns)}")


# ----------------------------------------------------------------------------
# 1. Cytokine signatures
# ----------------------------------------------------------------------------
def build_signatures(deg: pd.DataFrame, cols: dict, cell_type: str, universe: set,
                     padj_max=0.05, lfc_min=0.25, top_k=150, min_genes=15) -> dict:
    """Signed gene sets per cytokine for one cell type, restricted to the shared gene universe.

    cols maps logical names -> actual column names: cytokine, cell_type, gene, lfc, padj
    """
    d = deg[deg[cols["cell_type"]] == cell_type]
    d = d[d[cols["gene"]].isin(universe)]
    sigs = {}
    for cyt, g in d.groupby(cols["cytokine"]):
        if norm_name(cyt) in {"PBS", "CONTROL", "CTRL"}:
            continue
        g = g.drop_duplicates(cols["gene"]).set_index(cols["gene"])
        sig = g[(g[cols["padj"]] < padj_max) & (g[cols["lfc"]].abs() > lfc_min)]
        up = sig[sig[cols["lfc"]] > 0][cols["lfc"]].sort_values(ascending=False).index[:top_k].tolist()
        down = sig[sig[cols["lfc"]] < 0][cols["lfc"]].sort_values().index[:top_k].tolist()
        if len(up) + len(down) >= min_genes:
            sigs[cyt] = {"up": up, "down": down, "lfc": g[cols["lfc"]]}
    return sigs


# ----------------------------------------------------------------------------
# 2. Scoring methods
# ----------------------------------------------------------------------------
def _set_mean(Z: np.ndarray, idx: np.ndarray) -> np.ndarray:
    return Z[:, idx].mean(axis=1) if len(idx) else np.zeros(Z.shape[0])


def page_scores(Z, genes, kd, sigs, mu=None, sd=None) -> pd.DataFrame:
    """M1 connectivity: signed PAGE-style z-score.

    For each knockdown row: (mean z over UP set - row mean) / (row sd / sqrt(n_up)),
    minus the same for the DOWN set, divided by sqrt(2) when both sets exist.
    """
    gidx = {g: i for i, g in enumerate(genes)}
    # mu/sd may be supplied by the reduced .npz, where they were computed on the FULL
    # gene axis; recomputing them from a gene subset would shift every score.
    mu = Z.mean(axis=1) if mu is None else np.asarray(mu, dtype=np.float32)
    sd = (Z.std(axis=1) if sd is None else np.asarray(sd, dtype=np.float32)) + 1e-9
    out = {}
    for cyt, s in sigs.items():
        u = np.array([gidx[g] for g in s["up"] if g in gidx], dtype=int)
        d = np.array([gidx[g] for g in s["down"] if g in gidx], dtype=int)
        su = (_set_mean(Z, u) - mu) / (sd / np.sqrt(max(len(u), 1))) if len(u) else 0.0
        sdn = (_set_mean(Z, d) - mu) / (sd / np.sqrt(max(len(d), 1))) if len(d) else 0.0
        k = np.sqrt(2.0) if (len(u) and len(d)) else 1.0
        out[cyt] = (su - sdn) / k
    return pd.DataFrame(out, index=pd.Index(kd, name="knockdown"))


def corr_scores(Z, genes, kd, sigs, **_) -> pd.DataFrame:
    """M2 baseline: Spearman correlation between knockdown profile and cytokine log2FC
    over that cytokine's signature genes."""
    gidx = {g: i for i, g in enumerate(genes)}
    out = {}
    for cyt, s in sigs.items():
        sel = [g for g in s["up"] + s["down"] if g in gidx]
        idx = np.array([gidx[g] for g in sel], dtype=int)
        rz = rankdata(Z[:, idx], axis=1)
        rs = rankdata(s["lfc"].reindex(sel).values)
        rz = rz - rz.mean(axis=1, keepdims=True)
        rs = rs - rs.mean()
        out[cyt] = (rz @ rs) / (np.linalg.norm(rz, axis=1) * np.linalg.norm(rs) + 1e-9)
    return pd.DataFrame(out, index=pd.Index(kd, name="knockdown"))


def ridge_scores(Z, genes, kd, sigs, lam=1.0, **_) -> pd.DataFrame:
    """M3 joint model: regress each knockdown profile on ALL cytokine signatures at once
    (ridge, closed form). Separates overlapping programs (e.g. IL-2 / IL-15 / IL-21 / IL-7).
    Returns standardised coefficients."""
    gidx = {g: i for i, g in enumerate(genes)}
    union = sorted({g for s in sigs.values() for g in s["up"] + s["down"] if g in gidx})
    idx = np.array([gidx[g] for g in union], dtype=int)
    cyts = list(sigs)
    S = np.column_stack([sigs[c]["lfc"].reindex(union).fillna(0.0).values for c in cyts])
    S = (S - S.mean(0)) / (S.std(0) + 1e-9)
    Y = Z[:, idx]
    Y = (Y - Y.mean(1, keepdims=True)) / (Y.std(1, keepdims=True) + 1e-9)
    A = S.T @ S + lam * np.eye(S.shape[1])
    B = np.linalg.solve(A, S.T @ Y.T)  # C x P
    return pd.DataFrame(B.T, index=pd.Index(kd, name="knockdown"), columns=cyts)


METHODS = {"connectivity": page_scores, "correlation": corr_scores, "ridge": ridge_scores}


# ----------------------------------------------------------------------------
# 3. Null model / FDR for the connectivity score
# ----------------------------------------------------------------------------
def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


def page_null_fdr(Z, genes, kd, sigs, scores: pd.DataFrame, n_perm=100, seed=0,
                  mu=None, sd=None, pool=None) -> pd.DataFrame:
    """Empirical two-sided p-values from random signed gene sets of matching size, then BH q."""
    rng = np.random.default_rng(seed)
    # Draw null sets from `pool` when given (the random extra genes kept by 02b_reduce.py),
    # so a null set is a random set of measured genes, never a signature's own genes.
    src = [g for g in (pool or genes) if g in set(genes)] or list(genes)
    qs = {}
    for cyt, s in sigs.items():
        nu, nd = len(s["up"]), len(s["down"])
        if nu + nd > len(src):
            nu, nd = max(1, nu * len(src) // (nu + nd + 1)), max(1, nd * len(src) // (nu + nd + 1))
        null = []
        for _ in range(n_perm):
            pick = rng.choice(len(src), nu + nd, replace=False)
            fake = {"x": {"up": [src[i] for i in pick[:nu]], "down": [src[i] for i in pick[nu:]]}}
            null.append(page_scores(Z, genes, kd, fake, mu=mu, sd=sd)["x"].values)
        null = np.sort(np.abs(np.concatenate(null)))
        obs = np.abs(scores[cyt].values)
        p = 1.0 - np.searchsorted(null, obs, side="left") / null.size
        p = np.maximum(p, 1.0 / (null.size + 1))
        qs[cyt] = bh(p)
    return pd.DataFrame(qs, index=scores.index)


# ----------------------------------------------------------------------------
# 4. Evaluation
# ----------------------------------------------------------------------------
def collapse(scores: pd.DataFrame) -> pd.DataFrame:
    """One row per knockdown gene (mean if a gene appears twice)."""
    return scores.groupby(level=0).mean()


def recovery(scores: pd.DataFrame, gold: dict, direction="block", k=20,
             min_gold: int = 3) -> pd.DataFrame:
    """AUPRC / precision@k / median percentile rank of gold-standard genes per cytokine.
    direction='block' ranks most negative first; 'mimic' ranks most positive first.

    `n_gold_in_screen` counts gold genes that survived the pipeline's QC filter, i.e.
    present in the screen with a significant on-target knockdown. Cytokines with fewer
    than `min_gold` are FLAGGED `underpowered`, never dropped: they are reported, but
    excluded from headline claims. The threshold is pre-specified in config.MIN_GOLD."""
    sc = collapse(scores)
    rows = []
    for cyt in sc.columns:
        g = gold.get(cyt_key(cyt))
        if not g:
            continue
        s = -sc[cyt] if direction == "block" else sc[cyt]
        y = sc.index.isin(g).astype(int)
        if y.sum() == 0:
            continue
        order = s.sort_values(ascending=False)
        pct = order.rank(ascending=False, pct=True)
        rows.append({
            "cytokine": cyt, "n_gold_in_screen": int(y.sum()), "n_knockdowns": len(y),
            "AUPRC": average_precision_score(y, s.values), "baseline_AUPRC": y.mean(),
            f"precision@{k}": order.index[:k].isin(g).mean(),
            "median_pct_rank_gold": float(pct[order.index.isin(g)].median()),
            "n_gold_listed": len(set(g)),
            "underpowered": bool(y.sum() < min_gold),
        })
    return pd.DataFrame(rows)


def specificity(scores: pd.DataFrame, gold: dict, direction="block") -> pd.DataFrame:
    """Rows = cytokine score column, cols = gold set. Cell = median percentile rank of that
    gold set's genes (genes unique to one gold set only). Low on the diagonal = specific."""
    sc = collapse(scores)
    counts = pd.Series([g for v in gold.values() for g in set(v)]).value_counts()
    uniq = {c: [g for g in v if counts[g] == 1 and g in sc.index] for c, v in gold.items()}
    cols = [c for c in sc.columns if uniq.get(cyt_key(c))]
    out = pd.DataFrame(index=cols, columns=cols, dtype=float)
    for c in cols:
        s = -sc[c] if direction == "block" else sc[c]
        pct = s.rank(ascending=False, pct=True)
        for g in cols:
            out.loc[c, g] = pct[uniq[cyt_key(g)]].median()
    return out


def replication(a: pd.DataFrame, b: pd.DataFrame, top=50) -> pd.DataFrame:
    """Agreement between two independent estimates (donor halves or guides)."""
    a, b = collapse(a), collapse(b)
    common = a.index.intersection(b.index)
    rows = []
    for cyt in a.columns.intersection(b.columns):
        x, y = a.loc[common, cyt], b.loc[common, cyt]
        ta = set(x.nsmallest(top).index)
        tb = set(y.nsmallest(top).index)
        rows.append({"cytokine": cyt, "spearman": x.corr(y, method="spearman"),
                     f"top{top}_blocker_jaccard": len(ta & tb) / len(ta | tb)})
    return pd.DataFrame(rows)


def call_regulators(score_full, q_full, score_a, score_b, gold: dict, q_max=0.1,
                    enhancers: dict | None = None) -> pd.DataFrame:
    """Robust regulators: significant in the full data and the same sign in both
    independent halves. `in_gold_set` is DIRECTION-AWARE: a knockdown counts as known
    only if it acts the way the gold standard says it should, a suppressor that
    suppresses or a known brake (SOCS1, CISH, SMAD7, ...) that enhances. Without this,
    every known brake lands in the novel column, because the suppressor list alone does
    not contain it.

    A gold gene acting in the UNEXPECTED direction keeps in_gold_set False and is named
    in `gold_role`: that is a finding to look at, not a new gene.
    """
    s, q = collapse(score_full), collapse(q_full)
    a, b = collapse(score_a).reindex(s.index), collapse(score_b).reindex(s.index)
    spec = s.sub(s.mean(1), axis=0).div(s.std(1) + 1e-9, axis=0)
    rows = []
    for cyt in s.columns:
        blk = set(gold.get(cyt_key(cyt), []))
        enh = set((enhancers or {}).get(cyt_key(cyt), []))
        ok = (q[cyt] < q_max) & (np.sign(a[cyt]) == np.sign(s[cyt])) & (np.sign(b[cyt]) == np.sign(s[cyt]))
        for kd in s.index[ok.fillna(False).values]:
            v = s.at[kd, cyt]
            rows.append({"cytokine": cyt, "knockdown": kd, "score": v, "q": q.at[kd, cyt],
                         "effect": "blocks" if v < 0 else "enhances",
                         "in_gold_set": bool((kd in blk and v < 0) or (kd in enh and v > 0)),
                         "gold_role": "suppressor" if kd in blk else ("enhancer" if kd in enh else ""),
                         "specificity_z": spec.at[kd, cyt]})
    df = pd.DataFrame(rows)
    return df.sort_values(["cytokine", "q"]) if len(df) else df