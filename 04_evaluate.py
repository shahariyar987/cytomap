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
            r = recovery(full, gold, direction)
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

pd.concat(rec).to_csv(T / "recovery.csv", index=False)
if rep:
    pd.concat(rep).to_csv(T / "replication.csv", index=False)
if regs:
    allr = pd.concat(regs)
    allr.to_csv(T / "regulators_all.csv", index=False)
    novel = allr[~allr.in_gold_set & (allr.gold_role == "") & (allr.specificity_z.abs() > 2)]
    novel.to_csv(T / "regulators_noncanonical.csv", index=False)
    print("non-canonical, specific, replicated regulators:", len(novel))

# Go/no-go summary: which cytokine axes are 'live' (gold AUPRC > 3x baseline, connectivity)
r = pd.concat(rec)
live = r[(r.method == "connectivity") & (r.direction == "block")].copy()
live["live"] = live.AUPRC > 3 * live.baseline_AUPRC
live.to_csv(T / "gate_live_axes.csv", index=False)
print(live[["condition", "cytokine", "AUPRC", "baseline_AUPRC", "live"]].to_string(index=False))
