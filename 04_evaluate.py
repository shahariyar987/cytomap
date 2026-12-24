"""Benchmark, specificity, replication and robust regulator calls.
Output: results/tables/*.csv"""
import pandas as pd

import config as C
from cytomap import load_gold
from cytomap.core import call_regulators, recovery, replication, specificity

S = C.RES / "scores"
T = C.RES / "tables"
T.mkdir(exist_ok=True)
block, mimic = load_gold(C.GOLD)
rd = lambda name: pd.read_csv(S / f"{name}.csv.gz", index_col=0)  # noqa: E731


def split_pairs():
    """[(a, b), ...] of source tags to compare. Guide modality names come from the
    data, so they are discovered rather than hard-coded."""
    tags = sorted({f.name.split("_" + C.CONDITIONS[0])[0] for f in S.glob(f"*_{C.CONDITIONS[0]}_connectivity.csv.gz")})
    out = []
    if "donorsA" in tags and "donorsB" in tags:
        out.append(("donorsA", "donorsB"))
    guides = [t for t in tags if t not in ("full", "donorsA", "donorsB")]
    if len(guides) >= 2:
        out.append((guides[0], guides[1]))
    return out


PAIRS = split_pairs()
print("replication pairs:", PAIRS or "none")

rec, rep, regs = [], [], []
for cond in C.CONDITIONS:
    for m in C.METHODS:
        full = rd(f"full_{cond}_{m}")
        for direction, gold in [("block", block), ("mimic", mimic)]:
            r = recovery(full, gold, direction, min_gold=C.MIN_GOLD)
            r["condition"], r["method"], r["direction"] = cond, m, direction
            rec.append(r)
        if m == "connectivity":
            specificity(full, block).to_csv(T / f"specificity_{cond}.csv")
        for a, b in PAIRS:
            if (S / f"{a}_{cond}_{m}.csv.gz").exists():
                x = replication(rd(f"{a}_{cond}_{m}"), rd(f"{b}_{cond}_{m}"))
                x["condition"], x["method"], x["split"] = cond, m, f"{a} vs {b}"
                rep.append(x)
    if (S / f"donorsA_{cond}_connectivity.csv.gz").exists():
        r = call_regulators(rd(f"full_{cond}_connectivity"), rd(f"full_{cond}_q"),
                            rd(f"donorsA_{cond}_connectivity"), rd(f"donorsB_{cond}_connectivity"),
                            block, C.Q_MAX, enhancers=mimic)
        r["condition"] = cond
        regs.append(r)

REC_COLS = ["cytokine", "n_gold_in_screen", "n_gold_usable_any_condition", "n_gold_listed",
            "n_knockdowns", "AUPRC", "baseline_AUPRC", "precision@20",
            "median_pct_rank_gold", "underpowered", "condition", "method", "direction"]
rec = [x for x in rec if len(x)]
r = pd.concat(rec, ignore_index=True) if rec else pd.DataFrame(columns=REC_COLS)

# `underpowered` is a property of the CYTOKINE, not of one condition. The
# pre-specified rule (notes/prespecified_rules.md) defines a suppressor as usable if it
# is present in the screen with a significant on-target knockdown *in at least one
# condition*, so the count is the maximum across conditions, not the per-condition one.
# recovery() cannot see across conditions, so its per-row flag is replaced here.
# n_gold_in_screen stays per condition, which is the more informative number to read.
if not r.empty and "n_gold_in_screen" in r.columns:
    usable = r.groupby(["cytokine", "direction"])["n_gold_in_screen"].transform("max")
    r["n_gold_usable_any_condition"] = usable
    r["underpowered"] = usable < C.MIN_GOLD
r.to_csv(T / "recovery.csv", index=False)
if rep:
    pd.concat(rep).to_csv(T / "replication.csv", index=False)
if regs:
    allr = pd.concat(regs)
    # `gold_role` is per CYTOKINE, so STAT2 -- gold for IFN-beta -- carries an empty
    # role on the IL-12 axis and would be called "non-canonical" there. A gene that is
    # canonical anywhere is not a novel regulator; it is the known machinery acting on a
    # second axis, which is a cross-talk result, not a discovery. Exclude on the union
    # of every gold set, in both directions, so the column means what its name says.
    gold_anywhere = {g for d in (block, mimic) for v in d.values() for g in v}
    allr["gold_anywhere"] = allr.knockdown.isin(gold_anywhere)
    # Written AFTER gold_anywhere exists. It used to be written before, so every
    # downstream reader saw a table without the column and silently skipped the filter.
    allr.to_csv(T / "regulators_all.csv", index=False)
    novel = allr[~allr.in_gold_set & (allr.gold_role == "") & ~allr.gold_anywhere
                 & (allr.specificity_z.abs() > 2)]
    novel.to_csv(T / "regulators_noncanonical.csv", index=False)
    print(f"non-canonical, specific, replicated regulators: {len(novel)} calls, "
          f"{novel.knockdown.nunique()} distinct genes "
          f"(of {allr.knockdown.nunique()} knockdowns testable in both donor halves)")

# Go/no-go summary: which cytokine axes are 'live' (gold AUPRC > LIVE_LIFT x baseline,
# connectivity). The gate is counted over POWERED axes only (>= MIN_GOLD usable
# suppressors); underpowered axes stay in the table, flagged, out of the count.
if r.empty or "AUPRC" not in r.columns:
    # No scored axis overlaps a gold set. This is the EXPECTED state under Fallback A,
    # whose axes are Th1/Th2 polarization and aging rather than cytokines, so the
    # cytokine recovery benchmark simply does not apply. Write the empty table with its
    # columns so 05_figures.py and any reader see a well-formed file, and say why.
    pd.DataFrame(columns=REC_COLS + ["lift", "live"]).to_csv(
        T / "gate_live_axes.csv", index=False)
    print("\nno gold-standard overlap with the scored axes: recovery benchmark not "
          "applicable.\nUnder Fallback A this is expected - the axes are the screen's own "
          "signatures, not cytokines,\nand the context mismatch is itself the finding. "
          "Under the primary path it means the\ncytokine names in gold_standard.csv do not "
          "match the signature names; check cyt_key().")
    raise SystemExit(0)

live = r[(r.method == "connectivity") & (r.direction == "block")].copy()
live["lift"] = live.AUPRC / live.baseline_AUPRC
live["live"] = live.AUPRC > C.LIVE_LIFT * live.baseline_AUPRC
live.to_csv(T / "gate_live_axes.csv", index=False)
print(live[["condition", "cytokine", "n_gold_in_screen", "n_gold_usable_any_condition",
            "AUPRC", "baseline_AUPRC", "lift", "live", "underpowered"]].to_string(index=False))
powered = live[~live.underpowered]
n_live = powered.loc[powered.live, "cytokine"].nunique()
print(f"\ngate: {n_live} powered cytokine axes above {C.LIVE_LIFT:g}x baseline "
      f"(need >= 3 to carry on; otherwise Fallback A)")
print(f"      {live.loc[live.underpowered, 'cytokine'].nunique()} axes flagged underpowered "
      f"(< {C.MIN_GOLD} usable suppressors), excluded from this count")
