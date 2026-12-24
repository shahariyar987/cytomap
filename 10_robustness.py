"""Two robustness checks on the ISG-removal result, then analysis stops.

09_collinearity.py showed that removing genes shared with the IFN-beta signature
splits the live axes three ways: IL-12 and IL-27 collapse, the gamma-chain axes
improve sharply, IFN-gamma is robust. That result rests on one particular definition
of "the shared component" -- IFN-beta's own gene list -- so it could be an artefact
of IFN-beta specifically rather than of the shared structure.

POST-HOC. Neither this script nor the ISG removal in 09 was pre-specified. The
removal was written after seeing the collinearity matrix, and it improved several
axes, which is exactly the circumstance in which a post-hoc analysis is least
trustworthy. Every number here carries that label in the report.

Check 1: project out the shared component of the 87-axis signature matrix and
rescore. Defined by all 87 axes jointly, it cannot favour IFN-beta. Gene-set SIZES
are held fixed -- the same n_up and n_down, re-selected on the residual -- so this
branch is free of the size confound that check 2 measures in the removal branch.

TWO CORRECTIONS the first run forced, both recorded because they change the answer.

  (a) The 63% figure is NOT this matrix's PC1. 63% is the first eigenvalue share of
      the 8x8 LIVE-AXIS CORRELATION matrix (09_collinearity.py). The 87-axis
      gene-space spectrum is 25 / 16 / 12 / 6 / 3%. Two different matrices; the
      brief conflated them.

  (b) PC1 of the 87-axis matrix is NOT the ISG direction. Its top loadings are
      G-CSF, IGF-1, IL-31, RANKL, IL-17A, CD30L, IL-22, IL-17C -- not one interferon,
      and no live axis among them. Mean |loading| on the STAT1/ISG four is 0.020
      against an all-axis mean of 0.092: the live axes barely load on it. It is a
      generic inflammatory direction carried by the dictionary's many weak axes,
      which outnumber the live ones 79 to 8.

      PC2 (16%) IS the ISG direction: top loadings IFN-omega -0.24, IFN-gamma -0.24,
      IFN-beta -0.24, IL-1-alpha -0.23, IL-15 -0.23, and mean |loading| on the
      STAT1/ISG four 0.226 against 0.080 all-axis.

So PC1 is reported as a NEGATIVE CONTROL -- projecting out a component the live axes
do not load on should change little, and does -- and PC2 is the actual confirmation
test against the IFN-beta gene removal.

Check 2: retained signature sizes. A 39x lift improvement on a signature cut from 150
genes to 20 is a different claim from the same improvement on one cut to 120. Sizes
go in the same table as the lift change; any axis under SIG_MIN_AFTER genes after
removal is flagged underpowered-after-removal.

Output: results/tables/robust_*.csv
"""
import pickle

import numpy as np
import pandas as pd

import config as C
from cytomap import load_gold
from cytomap.core import page_scores, recovery
from cytomap.io import load_reduced

T = C.RES / "tables"
sigs = pickle.load(open(C.RES / "signatures.pkl", "rb"))
block, _mimic = load_gold(C.GOLD)

ISG_REF = "IFN-beta"
# A signature below this many genes is too small to carry a connectivity score: the
# PAGE statistic divides by sqrt(|set|), so the standard error grows and the axis is
# reported as underpowered-after-removal rather than as a result. 25 is the figure
# the user fixed; note SIG_MIN in 02_build_signatures.py is 15 for the primary build.
SIG_MIN_AFTER = 25


def pc_residual_signatures(live, comp: int):
    """Re-derive each live axis's up/down sets after projecting out one component.

    The component is taken over ALL 87 axes on the shared gene universe, z-scored per
    axis so no axis dominates by amplitude alone. Each axis's residual vector is the
    original minus its projection on that component, and up/down are the top and
    bottom genes of the residual -- the SAME COUNTS as the original sets, so any
    change in recovery is a change in gene identity, not in set size.

    `comp` is 1-based: comp=1 is the negative control, comp=2 the ISG direction.
    """
    common = sorted(set.intersection(*[set(v["lfc"].index) for v in sigs.values()]))
    M = pd.DataFrame({k: v["lfc"].reindex(common) for k, v in sigs.items()})
    Z = (M - M.mean()) / (M.std() + 1e-12)          # per axis, over genes
    U, s, Vt = np.linalg.svd(Z.to_numpy(), full_matrices=False)
    k = comp - 1
    uk = U[:, [k]]                                   # the shared gene-space direction
    var1 = s[k] ** 2 / (s ** 2).sum()
    R = Z.to_numpy() - uk @ (uk.T @ Z.to_numpy())    # project that component out
    R = pd.DataFrame(R, index=Z.index, columns=Z.columns)
    L = pd.Series(Vt[k], index=Z.columns)
    isg = [c for c in ("IFN-beta", "IFN-gamma", "IL-27", "IL-12") if c in L.index]
    print(f"PC{comp} of the {M.shape[1]}-axis signature matrix carries "
          f"{100 * var1:.0f}% of the variance ({len(common)} shared genes)")
    print(f"  mean |loading| on the STAT1/ISG four: {L[isg].abs().mean():.3f} "
          f"(all axes {L.abs().mean():.3f})")
    print("  top |loading| axes: " + ", ".join(
        f"{c} {L[c]:+.2f}" for c in L.abs().nlargest(8).index))
    out = {}
    for c in live:
        r = R[c].dropna().sort_values()
        n_up, n_dn = len(sigs[c]["up"]), len(sigs[c]["down"])
        out[c] = {"up": list(r.index[-n_up:][::-1]) if n_up else [],
                  "down": list(r.index[:n_dn]) if n_dn else []}
        kept_up = len(set(out[c]["up"]) & set(sigs[c]["up"]))
        kept_dn = len(set(out[c]["down"]) & set(sigs[c]["down"]))
        out[c]["_overlap"] = (kept_up, n_up, kept_dn, n_dn)
    return out, var1


def main() -> None:
    gate = pd.read_csv(T / "gate_live_axes.csv")
    live = sorted(gate[gate.live & ~gate.underpowered].cytokine.unique())
    print(f"live powered axes ({len(live)}): {live}\n")

    # The 87-axis gene-space spectrum, so the 63% figure is not mistaken for it again.
    common = sorted(set.intersection(*[set(v["lfc"].index) for v in sigs.values()]))
    M = pd.DataFrame({k: v["lfc"].reindex(common) for k, v in sigs.items()})
    Zs = (M - M.mean()) / (M.std() + 1e-12)
    sv = np.linalg.svd(Zs.to_numpy(), compute_uv=False)
    frac = sv ** 2 / (sv ** 2).sum()
    print("87-axis gene-space spectrum: " + ", ".join(
        f"PC{i+1} {100*f:.0f}%" for i, f in enumerate(frac[:6])))
    Rl = Zs[live].corr(method="spearman")
    el = np.linalg.eigvalsh(Rl.to_numpy())[::-1]
    print(f"live-axis 8x8 CORRELATION spectrum: first eigenvalue "
          f"{100*el[0]/el.sum():.0f}% <- the 63% figure belongs to THIS matrix\n")
    pd.DataFrame({"pc": np.arange(1, len(frac) + 1), "var_frac": frac}).to_csv(
        T / "robust_genespace_spectrum.csv", index=False)

    print("=== check 1a: project out PC1 -- NEGATIVE CONTROL (post-hoc) ===")
    pc1_sets, _ = pc_residual_signatures(live, 1)
    print("\n=== check 1b: project out PC2 -- the ISG direction (post-hoc) ===")
    pc2_sets, _ = pc_residual_signatures(live, 2)
    print("\n  gene-set overlap with the original signature (sizes held fixed):")
    print(f"    {'axis':<12} {'PC1-resid up/down':>20} {'PC2-resid up/down':>20}")
    for c in live:
        a = pc1_sets[c].pop("_overlap"); b = pc2_sets[c].pop("_overlap")
        print(f"    {c:<12} {a[0]:>9}/{a[1]:<3}{a[2]:>5}/{a[3]:<3}"
              f"   {b[0]:>9}/{b[1]:<3}{b[2]:>5}/{b[3]:<3}")

    ref = set(sigs[ISG_REF]["up"]) | set(sigs[ISG_REF]["down"])
    rows = []
    for cond in C.CONDITIONS:
        got = load_reduced(C, "full", cond)
        if got is None:
            continue
        Zm, kd, genes, mu, sd = got
        full_s = {c: {"up": sigs[c]["up"], "down": sigs[c]["down"]} for c in live}
        rm_s = {c: {"up": [g for g in sigs[c]["up"] if g not in ref],
                    "down": [g for g in sigs[c]["down"] if g not in ref]}
                for c in live if c != ISG_REF}
        sf = page_scores(Zm, genes, kd, full_s, mu=mu, sd=sd)
        sr = page_scores(Zm, genes, kd, rm_s, mu=mu, sd=sd)
        sp = page_scores(Zm, genes, kd, {c: pc1_sets[c] for c in live}, mu=mu, sd=sd)
        s2 = page_scores(Zm, genes, kd, {c: pc2_sets[c] for c in live}, mu=mu, sd=sd)
        del Zm
        rf, rr, rp, r2 = (recovery(x, block, "block", min_gold=C.MIN_GOLD)
                          .set_index("cytokine") for x in (sf, sr, sp, s2))
        for c in live:
            if c not in rf.index:
                continue
            lf = float(rf.at[c, "AUPRC"] / rf.at[c, "baseline_AUPRC"])
            row = {"condition": cond, "cytokine": c,
                   "n_up_full": len(sigs[c]["up"]), "n_down_full": len(sigs[c]["down"]),
                   "n_total_full": len(sigs[c]["up"]) + len(sigs[c]["down"]),
                   "AUPRC_full": float(rf.at[c, "AUPRC"]), "lift_full": lf}
            if c == ISG_REF:
                row.update({"n_up_rm": np.nan, "n_down_rm": np.nan,
                            "n_total_rm": np.nan, "frac_kept": np.nan,
                            "AUPRC_rm": np.nan, "lift_rm": np.nan,
                            "pct_lift_lost_rm": np.nan,
                            "underpowered_after_removal": np.nan})
            else:
                nu, nd = len(rm_s[c]["up"]), len(rm_s[c]["down"])
                a2 = float(rr.at[c, "AUPRC"]); b2 = float(rr.at[c, "baseline_AUPRC"])
                row.update({"n_up_rm": nu, "n_down_rm": nd, "n_total_rm": nu + nd,
                            "frac_kept": (nu + nd) / row["n_total_full"],
                            "AUPRC_rm": a2, "lift_rm": a2 / b2,
                            "pct_lift_lost_rm": 100 * (1 - (a2 / b2) / lf),
                            "underpowered_after_removal": bool(nu + nd < SIG_MIN_AFTER)})
            a3 = float(rp.at[c, "AUPRC"]); b3 = float(rp.at[c, "baseline_AUPRC"])
            a4 = float(r2.at[c, "AUPRC"]); b4 = float(r2.at[c, "baseline_AUPRC"])
            row.update({"AUPRC_pc1": a3, "lift_pc1": a3 / b3,
                        "pct_lift_lost_pc1": 100 * (1 - (a3 / b3) / lf),
                        "AUPRC_pc2": a4, "lift_pc2": a4 / b4,
                        "pct_lift_lost_pc2": 100 * (1 - (a4 / b4) / lf),
                        "survives_rm": (bool(row["lift_rm"] >= C.LIVE_LIFT)
                                        if c != ISG_REF else np.nan),
                        "survives_pc1": bool(a3 / b3 >= C.LIVE_LIFT),
                        "survives_pc2": bool(a4 / b4 >= C.LIVE_LIFT)})
            rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(T / "robust_pc1_and_sizes.csv", index=False)

    print("\n=== check 2: retained signature sizes, beside the lift change ===")
    print(d[["condition", "cytokine", "n_total_full", "n_total_rm", "frac_kept",
             "lift_full", "lift_rm", "pct_lift_lost_rm",
             "underpowered_after_removal"]].round(3).to_string(index=False))
    flag = d[d.underpowered_after_removal == True]
    print(f"\naxes under {SIG_MIN_AFTER} genes after removal: "
          + (", ".join(sorted(flag.cytokine.unique())) if len(flag) else "none"))

    print("\n=== do the two definitions agree? AUPRC beside every lift ===")
    print(d[["condition", "cytokine", "AUPRC_full", "AUPRC_rm", "AUPRC_pc2",
             "lift_full", "lift_rm", "lift_pc2",
             "pct_lift_lost_rm", "pct_lift_lost_pc2"]].round(4).to_string(index=False))
    print("\n  negative control (PC1, the non-ISG direction):")
    print(d[["condition", "cytokine", "AUPRC_pc1", "lift_pc1",
             "pct_lift_lost_pc1"]].round(4).to_string(index=False))

    print("\n=== three-way split, reproduced or not ===")
    agree = []
    for c in sorted(set(d.cytokine) - {ISG_REF}):
        g = d[d.cytokine == c]
        mr = g.pct_lift_lost_rm.median()
        m2 = g.pct_lift_lost_pc2.median()
        m1 = g.pct_lift_lost_pc1.median()
        cls = lambda v: ("collapses" if v >= 50 else
                         "improves" if v <= -50 else "little change")
        agree.append({"cytokine": c, "median_pct_lost_rm": round(mr, 1),
                      "median_pct_lost_pc2": round(m2, 1),
                      "median_pct_lost_pc1_control": round(m1, 1),
                      "class_rm": cls(mr), "class_pc2": cls(m2),
                      "class_pc1_control": cls(m1),
                      "agree": cls(mr) == cls(m2)})
    a = pd.DataFrame(agree)
    a.to_csv(T / "robust_split_agreement.csv", index=False)
    print(a.to_string(index=False))
    print(f"\nIFN-beta-removal vs PC2-projection agree on {int(a.agree.sum())} of {len(a)} axes")
    print(f"\ntables in {T}")


if __name__ == "__main__":
    main()
