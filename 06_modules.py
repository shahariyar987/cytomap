"""Module selectivity: is the heparan-sulfate module cytokine-selective, or is it
generic surface biology? Same protocol for the TCR module.

Protocol is fixed in notes/hs_prespec.md, frozen BEFORE any score here was read.
Nothing in this file may relax it. Output: results/tables/module_*.csv
"""
import numpy as np
import pandas as pd
import h5py
from scipy.stats import mannwhitneyu, spearmanr

import config as C
from cytomap.core import collapse

S = C.RES / "scores"
T = C.RES / "tables"
T.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(C.SEED)

# --- the frozen inputs -------------------------------------------------------
HS = ["NDST2", "PAPSS1", "UXS1", "UGDH", "EXT1", "EXT2", "B4GALT7"]
TCR = ["CD3E", "CD3G", "ZAP70", "VAV1", "PTPRC"]
# notes/hs_prespec.md, Group B. Frozen; do not edit after reading a score.
BINDERS = ["IFN-gamma", "IL-2", "IL-12", "IL-7", "FGF-beta", "Noggin", "APRIL",
           "VEGF", "IL-8", "HGF", "IL-34"]
N_PERM = 1000


def within_axis_z(df: pd.DataFrame) -> pd.DataFrame:
    """z across KNOCKDOWNS within each axis. Mandatory first step: without it the
    statistic tracks per-axis signal strength, and IFN-beta/IFN-gamma dominate the
    benchmark by three orders of magnitude."""
    return (df - df.mean(axis=0)) / (df.std(axis=0) + 1e-12)


def load_scores() -> dict:
    out = {}
    for cond in C.CONDITIONS:
        s = collapse(pd.read_csv(S / f"full_{cond}_connectivity.csv.gz", index_col=0))
        out[cond] = within_axis_z(s)
    return out


def load_obs() -> pd.DataFrame:
    """Per-knockdown covariates for the confounding checks and for matching."""
    from anndata.io import read_elem
    with h5py.File(str(C.DATA / "GWCD4i.DE_stats.h5ad"), "r") as f:
        obs = read_elem(f["obs"])
    keep = ["target_contrast_gene_name", "culture_condition", "n_cells_target",
            "ontarget_effect_size", "guide_n_signif_ontarget", "n_guides",
            "donor_correlation_all_mean", "target_baseMean"]
    obs = obs[[c for c in keep if c in obs.columns]].copy()
    return obs.rename(columns={"target_contrast_gene_name": "knockdown",
                               "culture_condition": "condition"})


def module_stat(z: pd.DataFrame, genes: list) -> pd.Series:
    """Per axis: mean |within-axis z| over the module's genes present."""
    g = [x for x in genes if x in z.index]
    return z.loc[g].abs().mean(axis=0)


def strata(obs: pd.DataFrame, z: dict) -> pd.DataFrame:
    """Matching table: cell-count decile x mean-|score| decile, per knockdown."""
    cells = obs.groupby("knockdown")["n_cells_target"].mean()
    absz = pd.concat([z[c].abs().mean(axis=1) for c in C.CONDITIONS], axis=1).mean(axis=1)
    d = pd.DataFrame({"cells": cells, "absz": absz}).dropna()
    d["s_cells"] = pd.qcut(d.cells, 10, labels=False, duplicates="drop")
    d["s_absz"] = pd.qcut(d.absz, 10, labels=False, duplicates="drop")
    d["stratum"] = d.s_cells.astype(str) + "_" + d.s_absz.astype(str)
    return d


def effect(stat: pd.Series, binders: list) -> float:
    """Median module statistic on binder axes minus on the rest."""
    b = stat.reindex([x for x in binders if x in stat.index]).dropna()
    n = stat.drop(index=[x for x in binders if x in stat.index], errors="ignore").dropna()
    if not len(b) or not len(n):
        return np.nan
    return float(b.median() - n.median())


def matched_null(z: dict, d: pd.DataFrame, genes: list, binders: list) -> dict:
    """1000 random gene sets matched on the module's (cell count, |score|) strata.
    Separates 'the HS module' from 'any strong knockdown'."""
    present = [g for g in genes if g in d.index]
    want = d.loc[present, "stratum"].value_counts().to_dict()
    pool = {s: grp.index.to_numpy() for s, grp in d.groupby("stratum")}
    out = {}
    for cond in C.CONDITIONS:
        obs_eff = effect(module_stat(z[cond], genes), binders)
        null = np.empty(N_PERM)
        for i in range(N_PERM):
            pick = []
            for s, k in want.items():
                cand = pool.get(s, np.array([]))
                if len(cand):
                    pick += list(rng.choice(cand, size=min(k, len(cand)), replace=False))
            null[i] = effect(module_stat(z[cond], pick), binders)
        null = null[~np.isnan(null)]
        out[cond] = {"observed": obs_eff,
                     "null_mean": float(null.mean()), "null_sd": float(null.std()),
                     "null_p95": float(np.percentile(null, 95)),
                     "exceeds_p95": bool(obs_eff > np.percentile(null, 95)),
                     "perm_p": float((null >= obs_eff).mean())}
    return out


def coherence(z: dict, genes: list) -> pd.DataFrame:
    rows = []
    for cond in C.CONDITIONS:
        g = [x for x in genes if x in z[cond].index]
        m = z[cond].loc[g]
        r = m.T.corr(method="spearman")
        iu = np.triu_indices(len(g), 1)
        vals = r.to_numpy()[iu]
        rows.append({"condition": cond, "n_genes": len(g),
                     "median_pairwise_rho": float(np.median(vals)),
                     "min_rho": float(vals.min()), "max_rho": float(vals.max()),
                     "verdict": ("coherent" if np.median(vals) > 0.5
                                 else "incoherent" if np.median(vals) < 0.2 else "partial")})
    return pd.DataFrame(rows)


def main() -> None:
    z = load_scores()
    obs = load_obs()
    d = strata(obs, z)
    axes = list(z[C.CONDITIONS[0]].columns)
    binders = [b for b in BINDERS if b in axes]
    print(f"{len(axes)} axes, {len(binders)} documented binders present: {binders}")
    missing = sorted(set(BINDERS) - set(binders))
    if missing:
        print(f"  binder axes NOT in the dictionary: {missing}")

    rows, nulls = [], []
    for name, genes, test_binders in [("HS", HS, True), ("TCR", TCR, False)]:
        present = [g for g in genes if g in z[C.CONDITIONS[0]].index]
        print(f"\n=== {name} module: {len(present)}/{len(genes)} genes testable "
              f"-- {present}")
        for cond in C.CONDITIONS:
            stat = module_stat(z[cond], genes)
            b = stat.reindex(binders).dropna()
            n = stat.drop(index=binders, errors="ignore").dropna()
            u, p = mannwhitneyu(b, n, alternative="greater") if test_binders else (np.nan, np.nan)
            rows.append({"module": name, "condition": cond, "n_genes": len(present),
                         "median_binder": float(b.median()), "median_other": float(n.median()),
                         "effect": float(b.median() - n.median()),
                         "mannwhitney_U": float(u) if u == u else np.nan,
                         "p_binder_greater": float(p) if p == p else np.nan,
                         "mean_stat_all_axes": float(stat.mean())})
        for cond, v in matched_null(z, d, genes, binders).items():
            nulls.append({"module": name, "condition": cond, **v})

    r = pd.DataFrame(rows); r.to_csv(T / "module_selectivity.csv", index=False)
    nl = pd.DataFrame(nulls); nl.to_csv(T / "module_matched_null.csv", index=False)
    print("\n--- selectivity (binder vs rest, within-axis z) ---")
    print(r.to_string(index=False))
    print("\n--- matched random background (1000 sets) ---")
    print(nl.to_string(index=False))

    coh = pd.concat([coherence(z, g).assign(module=m) for m, g in
                     [("HS", HS), ("TCR", TCR)]], ignore_index=True)
    coh.to_csv(T / "module_coherence.csv", index=False)
    print("\n--- internal coherence ---")
    print(coh.to_string(index=False))

    # Directional prediction, pre-specified for TCR only: stronger when stimulated.
    tcr = r[r.module == "TCR"].set_index("condition")["mean_stat_all_axes"]
    print(f"\nTCR mean |z| by condition: " +
          ", ".join(f"{c} {tcr[c]:.3f}" for c in C.CONDITIONS))

    # Breadth: selective or global? A cytokine-selective regulator moves a few axes;
    # a gene that changes the cell's state moves most of them. The screen-wide median
    # knockdown exceeds |z| > 2 on ~2.3% of axes, which is the 4.6% two-tailed
    # expectation halved by the fact that most knockdowns do nothing.
    brd = []
    for cond in C.CONDITIONS:
        zz = z[cond]
        allfrac = (zz.abs() > 2).mean(axis=1)
        for name, genes in [("HS", HS), ("TCR", TCR)]:
            for g in [x for x in genes if x in zz.index]:
                brd.append({"module": name, "condition": cond, "knockdown": g,
                            "frac_axes_abs_z_gt2": float((zz.loc[g].abs() > 2).mean()),
                            "screen_median": float(allfrac.median()),
                            "screen_p95": float(allfrac.quantile(0.95))})
    bd = pd.DataFrame(brd); bd.to_csv(T / "module_breadth.csv", index=False)
    print("\n--- breadth: fraction of the 85 axes at |within-axis z| > 2 ---")
    print(bd.pivot_table(index=["module", "knockdown"], columns="condition",
                         values="frac_axes_abs_z_gt2").round(3).to_string())
    print(f"screen-wide median breadth {bd.screen_median.iloc[0]:.3f}, "
          f"95th pct {bd.screen_p95.iloc[0]:.3f}")

    # --- confounding checks ---
    cov = []
    for name, genes in [("HS", HS), ("TCR", TCR)]:
        for cond in C.CONDITIONS:
            o = obs[obs.condition == cond]
            mod = o[o.knockdown.isin(genes)]
            for col in ["n_cells_target", "ontarget_effect_size",
                        "guide_n_signif_ontarget", "donor_correlation_all_mean"]:
                if col not in o.columns:
                    continue
                bg = o[col].dropna()
                mv = mod[col].dropna()
                if not len(mv) or not len(bg):
                    continue
                cov.append({"module": name, "condition": cond, "covariate": col,
                            "module_median": float(mv.median()),
                            "screen_median": float(bg.median()),
                            "module_pct_of_screen": float((bg < mv.median()).mean())})
    cv = pd.DataFrame(cov); cv.to_csv(T / "module_confounders.csv", index=False)
    print("\n--- confounders (module median vs screen) ---")
    print(cv.to_string(index=False))
    print(f"\ntables in {T}")


if __name__ == "__main__":
    main()
