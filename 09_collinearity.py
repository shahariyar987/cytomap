"""How many INDEPENDENT axes do the 8 live ones span?

IL-10 turned out to be substantially an inverse-ISG axis (08_followups.py section B):
rho -0.471 with IFN-beta, 111 of its 150 down genes are IFN-beta up genes, and IFNAR1
and STAT2 score as high on it as TYK2 does. If one pair does that, more may. The
headline is "recovery across 8 axes"; if several are the same axis, the effective
number is smaller and we should be the ones to say so.

Two things are measured, and they are not the same thing:

  1. Signature-signature correlation. The signatures come from the Human Cytokine
     Dictionary, which is one 24 h PBMC experiment, so they do NOT vary by the screen's
     activation state. There is exactly ONE such matrix, not three. Computing it per
     condition would produce three identical copies and imply a dependence that is not
     there.
  2. Score-score correlation: how similar two axes' knockdown score profiles are.
     This DOES vary by condition, and is the condition-dependent analogue.

Output: results/tables/collinearity_*.csv, results/figures/fig7_collinearity.png
"""
import pickle

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

import config as C
from cytomap.core import collapse, cyt_key, page_scores, recovery
from cytomap import load_gold
from cytomap.io import load_reduced

S = C.RES / "scores"
T = C.RES / "tables"
F = C.RES / "figures"
sigs = pickle.load(open(C.RES / "signatures.pkl", "rb"))
block, mimic = load_gold(C.GOLD)

# Groups are formed at within-group rho >= 0.5, i.e. correlation distance <= 0.5.
# Fixed here rather than tuned to produce a pleasing number of clusters.
RHO_CUT = 0.5
ISG_REF = "IFN-beta"          # the reference axis whose genes are removed
STAT1_SET = ["IFN-beta", "IFN-gamma", "IL-27", "IL-12"]


def signature_corr() -> pd.DataFrame:
    """Signed Spearman between signature log_fc vectors, on the shared gene universe."""
    common = sorted(set.intersection(*[set(v["lfc"].index) for v in sigs.values()]))
    M = pd.DataFrame({k: v["lfc"].reindex(common) for k, v in sigs.items()})
    print(f"shared gene universe: {len(common)} genes across {M.shape[1]} axes")
    return M.corr(method="spearman")


def cluster(R: pd.DataFrame, cut: float = RHO_CUT) -> pd.Series:
    d = (1.0 - R).clip(lower=0.0).to_numpy(copy=True)
    np.fill_diagonal(d, 0.0)
    d = (d + d.T) / 2.0        # squareform demands exact symmetry
    Z = linkage(squareform(d, checks=False), method="average")
    lab = fcluster(Z, t=cut, criterion="distance")
    return pd.Series(lab, index=R.index, name="group")


def main() -> None:
    gate = pd.read_csv(T / "gate_live_axes.csv")
    live = sorted(gate[gate.live & ~gate.underpowered].cytokine.unique())
    print(f"live powered axes ({len(live)}): {live}\n")

    # --- 1. signature-signature structure ---------------------------------
    R = signature_corr()
    R.to_csv(T / "collinearity_signature_corr.csv")
    grp = cluster(R)
    grp.to_csv(T / "collinearity_groups.csv")

    lg = grp.reindex(live)
    print("=== clustering at within-group rho >= %.1f ===" % RHO_CUT)
    print(f"{grp.nunique()} groups over all {len(grp)} axes")
    print("\nlive axes and their group:")
    for g, members in lg.groupby(lg):
        mates = sorted(grp[grp == g].index)
        print(f"  group {g}: live = {sorted(members.index)}")
        print(f"            all members ({len(mates)}): {mates}")
    print(f"\n-> the {len(live)} live axes span {lg.nunique()} independent group(s)")

    # Effective number of independent axes among the live set. Cluster counts depend
    # on where the tree is cut; the eigenvalue spectrum does not.
    Rl = R.loc[live, live]
    ev = np.linalg.eigvalsh(Rl.to_numpy())[::-1]
    pr = float(ev.sum() ** 2 / (ev ** 2).sum())          # participation ratio
    cum = np.cumsum(ev) / ev.sum()
    n90 = int(np.searchsorted(cum, 0.90) + 1)
    print(f"\n=== effective dimensionality of the {len(live)} live axes ===")
    print("  eigenvalues: " + ", ".join(f"{e:.2f}" for e in ev))
    print(f"  participation ratio       : {pr:.2f}")
    print(f"  components for 90% variance: {n90}")
    print(f"  first eigenvalue carries   : {100 * ev[0] / ev.sum():.0f}% of the variance")
    pd.DataFrame({"eigenvalue": ev, "cum_frac": cum}).to_csv(
        T / "collinearity_eigen.csv", index=False)

    # --- the specific STAT1/ISG question ----------------------------------
    print(f"\n=== is {STAT1_SET} one STAT1/ISG group? ===")
    inset = [c for c in STAT1_SET if c in R.index]
    sub = R.loc[inset, inset]
    print(sub.round(3).to_string())
    iu = np.triu_indices(len(inset), 1)
    within = sub.to_numpy()[iu]
    rest = [c for c in R.index if c not in inset]
    between = R.loc[inset, rest].to_numpy().ravel()
    print(f"\n  within-set pairwise rho: median {np.median(within):.3f}, "
          f"range {within.min():.3f} to {within.max():.3f}")
    print(f"  to all other axes       : median {np.median(between):.3f}")
    print(f"  group labels: " + ", ".join(f"{c}={grp[c]}" for c in inset))
    same = len(set(grp[inset])) == 1
    print(f"  -> they fall in {'ONE group' if same else str(len(set(grp[inset]))) + ' groups'}")

    # --- score-score, the condition-dependent analogue --------------------
    rows = []
    for cond in C.CONDITIONS:
        s = collapse(pd.read_csv(S / f"full_{cond}_connectivity.csv.gz", index_col=0))
        sc = s.corr(method="spearman")
        sc.to_csv(T / f"collinearity_score_corr_{cond}.csv")
        for i, a in enumerate(live):
            for b in live[i + 1:]:
                if a in sc.index and b in sc.columns:
                    rows.append({"condition": cond, "a": a, "b": b,
                                 "score_rho": float(sc.at[a, b]),
                                 "signature_rho": float(R.at[a, b])})
    sp = pd.DataFrame(rows)
    sp.to_csv(T / "collinearity_live_pairs.csv", index=False)
    print("\n=== live-axis pairs, |score rho| >= 0.5 in any condition ===")
    top = (sp.assign(a_=sp.score_rho.abs()).sort_values("a_", ascending=False)
           .query("a_ >= 0.5"))
    print(top[["condition", "a", "b", "score_rho", "signature_rho"]]
          .to_string(index=False) if len(top) else "  none")

    # --- 2. recovery after removing ISG-shared genes ----------------------
    print(f"\n=== gold recovery after removing genes shared with the "
          f"{ISG_REF} signature ===")
    ref = set(sigs[ISG_REF]["up"]) | set(sigs[ISG_REF]["down"])
    out = []
    for cond in C.CONDITIONS:
        got = load_reduced(C, "full", cond)
        if got is None:
            continue
        Z, kd, genes, mu, sd = got
        full_s = {c: {"up": sigs[c]["up"], "down": sigs[c]["down"]} for c in live}
        pure_s = {c: {"up": [g for g in sigs[c]["up"] if g not in ref],
                      "down": [g for g in sigs[c]["down"] if g not in ref]}
                  for c in live if c != ISG_REF}
        sf = page_scores(Z, genes, kd, full_s, mu=mu, sd=sd)
        sp_ = page_scores(Z, genes, kd, pure_s, mu=mu, sd=sd) if pure_s else None
        del Z
        rf = recovery(sf, block, "block", min_gold=C.MIN_GOLD).set_index("cytokine")
        rp = (recovery(sp_, block, "block", min_gold=C.MIN_GOLD).set_index("cytokine")
              if sp_ is not None else pd.DataFrame())
        for c in live:
            if c not in rf.index:
                continue
            row = {"condition": cond, "cytokine": c,
                   "AUPRC_full": float(rf.at[c, "AUPRC"]),
                   "baseline": float(rf.at[c, "baseline_AUPRC"]),
                   "lift_full": float(rf.at[c, "AUPRC"] / rf.at[c, "baseline_AUPRC"])}
            if c == ISG_REF:
                row.update({"AUPRC_isg_removed": np.nan, "lift_isg_removed": np.nan,
                            "n_up_kept": np.nan, "n_down_kept": np.nan,
                            "pct_lift_lost": np.nan, "survives": np.nan})
            elif c in rp.index:
                a2 = float(rp.at[c, "AUPRC"]); b2 = float(rp.at[c, "baseline_AUPRC"])
                row.update({"AUPRC_isg_removed": a2, "lift_isg_removed": a2 / b2,
                            "n_up_kept": len(pure_s[c]["up"]),
                            "n_down_kept": len(pure_s[c]["down"]),
                            "pct_lift_lost": 100 * (1 - (a2 / b2) / row["lift_full"]),
                            "survives": bool(a2 / b2 >= C.LIVE_LIFT)})
            out.append(row)
    d = pd.DataFrame(out)
    d.to_csv(T / "collinearity_isg_removed_recovery.csv", index=False)
    cols = ["condition", "cytokine", "AUPRC_full", "AUPRC_isg_removed", "lift_full",
            "lift_isg_removed", "pct_lift_lost", "n_up_kept", "n_down_kept", "survives"]
    print(d[cols].round(4).to_string(index=False))

    surv = d.dropna(subset=["survives"])
    keep = surv.groupby("cytokine")["survives"].any()
    print(f"\naxes still clearing the {C.LIVE_LIFT:g}x gate in >=1 condition after "
          f"ISG removal: {sorted(keep[keep].index)}")
    print(f"axes that collapse: {sorted(keep[~keep].index)}")
    print(f"\n({ISG_REF} itself is the reference and cannot be tested this way.)")
    print(f"\ntables in {T}")


if __name__ == "__main__":
    main()
