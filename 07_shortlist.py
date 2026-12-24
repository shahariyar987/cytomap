"""Ranked non-canonical shortlist, per live cytokine axis.

Replaces the binary `|specificity_z| > 2` filter, which selects each gene's own most
extreme axes rather than selecting genes: specificity_z is a within-gene z across 85
axes, so ~3.9 axes per gene clear |z| > 2 by construction and 96% of testable
knockdowns survive. That arithmetic is reported in notes/results_final.md.

Here we RANK and never threshold. The per-condition recurrence count is descriptive and
is NOT an inclusion rule: requiring recurrence would filter out exactly the
context-specific regulators RQ3 is about.

Output: results/tables/shortlist_noncanonical.csv
"""
import pandas as pd

import config as C

T = C.RES / "tables"
TOP_N = 20


def main() -> None:
    regs = pd.read_csv(T / "regulators_all.csv")
    regs["gold_role"] = regs.gold_role.fillna("")
    gate = pd.read_csv(T / "gate_live_axes.csv")

    # Live AND powered: the three underpowered axes stay out of every headline number.
    live = gate[gate.live & ~gate.underpowered].cytokine.unique().tolist()
    print(f"live powered axes: {len(live)} -> {sorted(live)}")

    # Non-gold anywhere, in either direction: a gene canonical on another axis is
    # cross-talk, not a novel regulator. Fail loudly rather than fall back: the first
    # version of this script skipped the filter whenever the column was absent, and
    # 04_evaluate.py was writing the table before adding it, so the shortlist came out
    # headed by STAT5B, IRF1, STAT2 and IFNAR1 with no sign anything was wrong.
    if "gold_anywhere" not in regs.columns:
        raise SystemExit(
            "regulators_all.csv has no `gold_anywhere` column. Re-run 04_evaluate.py; "
            "without it this shortlist would silently include gold-standard genes.")
    nov = regs[~regs.gold_anywhere]
    nov = nov[nov.gold_role == ""]
    nov = nov[nov.cytokine.isin(live)].copy()

    # Recurrence: how many of the 3 conditions call this gene-cytokine pair at all.
    rec = (nov.groupby(["cytokine", "knockdown"]).condition.nunique()
           .rename("n_conditions_called"))
    nov = nov.join(rec, on=["cytokine", "knockdown"])

    # Rank by q, ties broken on |score|. The tie-break is not cosmetic: q is a BH-
    # adjusted permutation value and saturates at a floor set by the permutation count,
    # so 150-253 calls per axis sit at exactly the minimum. Ranking on q alone would
    # order the top 20 by whatever the index happens to be, which is alphabetical --
    # the first shortlist built this way was AAR2, AAGAB, ABCA5, ACSL6.
    nov["abs_score"] = nov.score.abs()
    out = []
    for (cyt, cond), g in nov.groupby(["cytokine", "condition"]):
        s = g.sort_values(["q", "abs_score"], ascending=[True, False]).head(TOP_N).copy()
        s["rank"] = range(1, len(s) + 1)
        out.append(s)
    sl = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    cols = ["cytokine", "condition", "rank", "knockdown", "score", "effect", "q",
            "specificity_z", "n_conditions_called", "abs_score"]
    sl = sl[[c for c in cols if c in sl.columns]].sort_values(
        ["cytokine", "condition", "rank"])
    sl.to_csv(T / "shortlist_noncanonical.csv", index=False)

    print(f"\n{len(sl)} rows: top {TOP_N} per live axis per condition, "
          f"{sl.knockdown.nunique()} distinct genes")
    print("\n--- rank-1 gene per live axis per condition ---")
    top1 = sl[sl["rank"] == 1].pivot(index="cytokine", columns="condition",
                                     values="knockdown")
    print(top1.reindex(columns=[c for c in C.CONDITIONS if c in top1.columns]).to_string())
    print(f"\nrecurrence among shortlisted pairs (descriptive, not a filter):")
    print(sl.groupby("n_conditions_called").size().to_string())
    print(f"\n-> {T / 'shortlist_noncanonical.csv'}")


if __name__ == "__main__":
    main()
