"""Three targeted questions the benchmark raised.

  A  Why is TNF-alpha null? It carries more gold genes than any other axis (7) and
     lift 0.9 / 1.0 / 1.1 -- indistinguishable from random in every condition.
  B  Is "TYK2 knockdown enhances the IL-10 response" really ISG depletion? TYK2 is
     shared with type I IFN, so losing it should cut tonic interferon signalling.
  C  Quantify the context-dependence: gamma-chain cytokines rise with stimulation
     while the interferons fall. Test it rather than eyeballing the gate table.

Output: results/tables/followup_*.csv
"""
import math
import pickle

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

import config as C
from cytomap.core import collapse, cyt_key, page_scores
from cytomap.io import load_reduced, read_meta

S = C.RES / "scores"
T = C.RES / "tables"
sigs = pickle.load(open(C.RES / "signatures.pkl", "rb"))

GAMMA_CHAIN = ["IL-2", "IL-7", "IL-15"]        # IL-21 and IL-4 are underpowered
INTERFERON = ["IFN-beta", "IFN-gamma"]


def z_within_axis(cond: str) -> pd.DataFrame:
    s = collapse(pd.read_csv(S / f"full_{cond}_connectivity.csv.gz", index_col=0))
    return (s - s.mean(axis=0)) / (s.std(axis=0) + 1e-12)


# --------------------------------------------------------------------------- A
def tnf_null() -> None:
    print("=" * 72, "\nA. The TNF-alpha null\n")
    rows = []
    for cyt, v in sigs.items():
        rows.append({"cytokine": cyt, "n_up": len(v["up"]), "n_down": len(v["down"]),
                     "n_total": len(v["up"]) + len(v["down"]),
                     "median_abs_lfc": float(np.abs(v["lfc"]).median())})
    sz = pd.DataFrame(rows).sort_values("n_total")
    sz["pct_rank_size"] = sz.n_total.rank(pct=True)
    sz.to_csv(T / "followup_signature_sizes.csv", index=False)
    t = sz[sz.cytokine == "TNF-alpha"].iloc[0]
    print(f"TNF-alpha signature: {t.n_up:.0f} up + {t.n_down:.0f} down = {t.n_total:.0f} genes, "
          f"size percentile {t.pct_rank_size:.2f} of 87 axes")
    print(f"  (the cap is {C.SIG_TOPK} per direction; axes at the cap: "
          f"{(sz.n_up == C.SIG_TOPK).sum()} up, {(sz.n_down == C.SIG_TOPK).sum()} down)")
    print(f"  median |log_fc| over its genes {t.median_abs_lfc:.3f} vs "
          f"axis median {sz.median_abs_lfc.median():.3f}")

    # Is the TNF signature distinct, or shared with every other inflammatory axis?
    tn = set(sigs["TNF-alpha"]["up"]) | set(sigs["TNF-alpha"]["down"])
    jac = []
    for cyt, v in sigs.items():
        if cyt == "TNF-alpha":
            continue
        o = set(v["up"]) | set(v["down"])
        jac.append({"other": cyt, "jaccard": len(tn & o) / max(len(tn | o), 1),
                    "shared": len(tn & o), "frac_of_TNF": len(tn & o) / max(len(tn), 1)})
    j = pd.DataFrame(jac).sort_values("frac_of_TNF", ascending=False)
    j.to_csv(T / "followup_tnf_overlap.csv", index=False)
    print(f"\n  TNF signature shared with other axes -- top 8 by fraction of TNF's genes:")
    print("   " + j.head(8).to_string(index=False).replace("\n", "\n   "))
    print(f"  median fraction of TNF's genes also in another axis: "
          f"{j.frac_of_TNF.median():.3f}")

    # Do its gold genes move anything at all, and are they specific?
    print("\n  TNF gold genes: within-axis z on the TNF axis, and breadth across 85 axes")
    gold = pd.read_csv(C.GOLD)
    tg = gold[gold.cytokine.map(cyt_key) == cyt_key("TNF-alpha")].gene.tolist()
    out = []
    for cond in C.CONDITIONS:
        z = z_within_axis(cond)
        if "TNF-alpha" not in z.columns:
            continue
        for g in tg:
            if g not in z.index:
                continue
            out.append({"condition": cond, "gene": g,
                        "z_on_TNF_axis": float(z.at[g, "TNF-alpha"]),
                        "rank_on_TNF_axis": int(z["TNF-alpha"].rank().loc[g]),
                        "breadth_frac_axes_z2": float((z.loc[g].abs() > 2).mean())})
    o = pd.DataFrame(out)
    o.to_csv(T / "followup_tnf_goldgenes.csv", index=False)
    print("   " + o.to_string(index=False).replace("\n", "\n   "))


# --------------------------------------------------------------------------- B
def tyk2_il10() -> None:
    print("\n" + "=" * 72, "\nB. TYK2 knockdown 'enhances' IL-10 -- ISG depletion?\n")
    il10, ifnb = sigs["IL-10"], sigs["IFN-beta"]
    # Shared-direction and opposite-direction overlap between the two signatures.
    su, sd_ = set(il10["up"]), set(il10["down"])
    fu, fd = set(ifnb["up"]), set(ifnb["down"])
    print(f"  IL-10 up n={len(su)}, down n={len(sd_)}; IFN-beta up n={len(fu)}, down n={len(fd)}")
    print(f"  same direction : up&up {len(su & fu)}, down&down {len(sd_ & fd)}")
    print(f"  opposite       : IL-10 up & IFN-beta down {len(su & fd)}, "
          f"IL-10 down & IFN-beta up {len(sd_ & fu)}")
    both = il10["lfc"].index.intersection(ifnb["lfc"].index)
    r, p = spearmanr(il10["lfc"].loc[both], ifnb["lfc"].loc[both])
    print(f"  Spearman of log_fc over {len(both)} shared genes: rho = {r:.3f}, p = {p:.3g}")
    print("  (positive rho means the two programs move together, so losing type I IFN")
    print("   tone would push the IL-10 score DOWN, not up -- read the sign carefully)")

    # The decisive test: rescore IL-10 using only genes NOT in the IFN-beta signature.
    meta = read_meta(C)
    rows = []
    for cond in C.CONDITIONS:
        got = load_reduced(C, "full", cond)
        if got is None:
            continue
        Z, kd, genes, mu, sd = got
        pure = {"IL-10": {"up": [g for g in il10["up"] if g not in (fu | fd)],
                          "down": [g for g in il10["down"] if g not in (fu | fd)]}}
        full = {"IL-10": {"up": il10["up"], "down": il10["down"]}}
        sp = page_scores(Z, genes, kd, pure, mu=mu, sd=sd)["IL-10"]
        sf = page_scores(Z, genes, kd, full, mu=mu, sd=sd)["IL-10"]
        del Z
        for g in ["TYK2", "IFNAR1", "STAT2", "STAT3"]:
            if g not in sf.index:
                continue
            rows.append({"condition": cond, "gene": g,
                         "IL10_score_full": float(sf.loc[g]),
                         "IL10_score_ISG_removed": float(sp.loc[g]),
                         "n_up_kept": len(pure["IL-10"]["up"]),
                         "n_down_kept": len(pure["IL-10"]["down"]),
                         "pct_rank_full": float((sf < sf.loc[g]).mean()),
                         "pct_rank_pure": float((sp < sp.loc[g]).mean())})
    d = pd.DataFrame(rows)
    d.to_csv(T / "followup_tyk2_il10.csv", index=False)
    print(f"\n  IL-10 score with and without genes shared with the IFN-beta signature")
    print("   " + d.to_string(index=False).replace("\n", "\n   "))


# --------------------------------------------------------------------------- C
def context_dependence() -> None:
    print("\n" + "=" * 72, "\nC. Context-dependence: does the pattern hold?\n")
    gate = pd.read_csv(T / "gate_live_axes.csv")
    g = gate[~gate.underpowered].copy()
    order = {c: i for i, c in enumerate(C.CONDITIONS)}
    g["k"] = g.condition.map(order)
    rows = []
    for cyt, sub in g.groupby("cytokine"):
        sub = sub.sort_values("k")
        if len(sub) < 3:
            continue
        rho, p = spearmanr(sub.k, np.log10(sub.lift))
        rows.append({"cytokine": cyt, "family":
                     "gamma-chain" if cyt in GAMMA_CHAIN else
                     "interferon" if cyt in INTERFERON else "other",
                     "lift_Rest": float(sub[sub.condition == "Rest"].lift.iloc[0]),
                     "lift_Stim8hr": float(sub[sub.condition == "Stim8hr"].lift.iloc[0]),
                     "lift_Stim48hr": float(sub[sub.condition == "Stim48hr"].lift.iloc[0]),
                     "AUPRC_Rest": float(sub[sub.condition == "Rest"].AUPRC.iloc[0]),
                     "AUPRC_Stim8hr": float(sub[sub.condition == "Stim8hr"].AUPRC.iloc[0]),
                     "AUPRC_Stim48hr": float(sub[sub.condition == "Stim48hr"].AUPRC.iloc[0]),
                     "trend_rho": float(rho),
                     "log10_lift_change": float(np.log10(sub.lift.iloc[-1]) -
                                                np.log10(sub.lift.iloc[0]))})
    t = pd.DataFrame(rows).sort_values("log10_lift_change")
    t.to_csv(T / "followup_context.csv", index=False)
    print(t.to_string(index=False))
    gc = t[t.family == "gamma-chain"].log10_lift_change
    ifn = t[t.family == "interferon"].log10_lift_change
    print(f"\n  gamma-chain (n={len(gc)}) median log10 lift change Rest->Stim48hr: {gc.median():+.2f}")
    print(f"  interferon  (n={len(ifn)}) median log10 lift change Rest->Stim48hr: {ifn.median():+.2f}")
    if len(gc) and len(ifn):
        u, p = mannwhitneyu(gc, ifn, alternative="greater")
        print(f"  Mann-Whitney (gamma-chain > interferon): U = {u:.1f}, p = {p:.4f}")
        print(f"  NOTE n={len(gc)} vs n={len(ifn)}: the smallest possible p here is "
              f"{1/math.comb(len(gc)+len(ifn), len(ifn)):.3f}. The test cannot reach")
        print("  significance at this group size; the effect size is the evidence.")
    print(f"\n  every axis: all 3 trend_rho == -1 or +1 means each is monotone")


if __name__ == "__main__":
    tnf_null()
    tyk2_il10()
    context_dependence()
    print(f"\ntables in {T}")
