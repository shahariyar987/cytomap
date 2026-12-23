# Why five canonical gold genes are absent, and why IL6R never clears on-target

Written on day 2, from the authors' own supplementary tables, before any score existed.

Evidence: `data/suppl/sgrna_library_metadata.suppl_table.csv` (26,504 guides),
`data/suppl/guide_kd_efficiency.suppl_table.csv` (73,765 guide x condition rows),
and the tabular copy of the DE `.obs` (`DE_stats.suppl_table.csv`, 33,983 rows).
Reproduce with `notes/missing_gold_genes.py`.

## 1. JAK1, JAK3, IL2RG, TGFBR1 — targeted, not missing from the library

All four were designed into the library and are annotated as correctly placed. Each has
two guides, each flagged *"unique alignment, aligned to target gene"*, with the cut site
5–321 bp from the target TSS. None carries an off-target or bidirectional-promoter flag.
So this is **not a library gap and not a gene-naming mismatch**.

They are absent from the DE table because the cells carrying their guides were almost
entirely not recovered:

| target | cells per guide (Rest / Stim8hr / Stim48hr) | NTC expression | in DE table |
|---|---|---|---|
| JAK1   | 5 / 3 / 1  | 1.2–1.5 | no |
| JAK3   | – / – / 1  | 1.4     | no |
| IL2RG  | 2 / 5 / 7  | 2.3–2.4 | no |
| TGFBR1 | 1 / – / 2  | 1.0–1.1 | no |
| JAK2 *(retained, for contrast)* | 956 / 815 / 941 | 0.6–1.1 | yes |
| TYK2 *(retained)* | 800 / 735 / 941 | 0.4–0.6 | yes |
| SOCS1 *(retained)* | 173 / 178 / 197 | 0.9–1.8 | yes |

The median guide in this screen is carried by 234 cells; the 1st percentile is 1 cell and
the 5th is 7. **All four of these sit in the bottom 1–5% of guide representation**, two to
three orders of magnitude below their own gene-family neighbours. Their NTC expression is
*high* (1.0–2.4), so this is not a low-expression artefact — the genes are well expressed
and the knockdown was simply never measured in enough cells to run a contrast. The
near-zero t-statistics (−0.004 to −1.6) reflect n = 1–7, not an absence of knockdown.

**One sentence for the Discussion:** JAK1, JAK3, IL2RG and TGFBR1 were each targeted by two
correctly placed guides, but the cells carrying those guides were recovered at 1–7 cells
per guide against a screen-wide median of 234, so no differential-expression contrast
could be computed for them; this is the expected signature of dropout of cells that lose
common gamma-chain / JAK1 survival signalling in cytokine-dependent primary T-cell culture,
though the published tables cannot formally separate that from a failure of guide
representation at the cloning or transduction step.

Consequence for this project: the absence is **informative, not a defect**. It removes the
most canonical suppressor from the IL-2, IL-7, IL-15, IL-21 and IFN axes, and it means
the recovery benchmark is run against the *survivable* part of each pathway. The gold
standard is left unchanged (see `notes/prespecified_rules.md`); `recovery()` intersects
with what the screen contains and reports `n_gold_in_screen` per cytokine.

## 2. IL6R — knocked down at guide level, never significant at DE level

The opposite case. IL6R has two guides, each carried by ~950–1,020 cells, and
`signif_knockdown` is True in **all three** conditions (Welch t = −23.9 Rest, −16.9
Stim8hr, −6.0 Stim48hr). The DE table agrees that both guides were individually
significant on target (`guide_n_signif_ontarget = 2.0` in every condition). Yet
`ontarget_significant` is **False** in all three, and `low_target_gex` is False.

The reconciling number is baseline expression: mean IL6R expression in non-targeting
control cells is **0.022**, against 0.92 for JAK2 and 1.79 for SOCS1 — roughly 40x lower.
There is almost nothing to knock down. The guide-level Welch test clears because it
compares ~1,000 cells against ~314,000 NTCs on a near-zero mean; the pseudobulk DESeq2
on-target contrast, which is what `FILTER_ONTARGET` uses, does not.

This matches the biology: resting and activated CD4+ T cells express little membrane
IL6R, and IL-6 reaches them largely by trans-signalling through soluble IL6R and gp130.
Consistent with that, **IL6ST (gp130) is on-target significant in all three conditions**
(202 / 377 / 346 cells).

**One sentence for the Discussion:** IL6R was efficiently targeted — two guides, ~1,000
cells each, significant guide-level knockdown in all three conditions — but its baseline
expression in these cells is ~0.02, about 40-fold below that of JAK2, so the pseudobulk
on-target contrast never reaches significance and IL6R is excluded by the on-target QC
filter; the IL-6 axis in CD4+ T cells therefore rests on IL6ST/gp130, which is retained,
and the IL-6 axis is reported as underpowered.

## 3. IRF9 � knocked down hard, excluded because the guides also hit a neighbour

A third, distinct case, found when the expected gold coverage was computed per cytokine.
IRF9 is the strongest knockdown of any gene examined here: two guides, ~1,900-2,000 cells
each, Welch t = -101 (Rest), -92 (Stim8hr), -115 (Stim48hr), and `ontarget_significant`
is **True** in all three conditions. It is nonetheless dropped from the analysis, because
`neighboring_gene_KD` is **True** in all three conditions and that flag is in
`config.EXCLUDE_FLAGS`.

The library metadata records no non-target gene within 2 kb of either guide � both sit
7-31 bp from the IRF9 TSS, `putative_bidirectional_promoter` is False, and the nearest
non-target gene is **RNF31 at ~3.8 kb**. So the flag is empirical, not positional: the
authors observed knockdown of a neighbouring gene in the data itself rather than
predicting it from the guide's position.

**One sentence for the Discussion:** IRF9 was the most efficiently knocked-down gene in
this gold standard (t = -92 to -115, significant on target in all three conditions) but is
excluded by the authors' own `neighboring_gene_KD` flag, which is set in every condition
despite no non-target gene lying within 2 kb of either guide (nearest is RNF31 at ~3.8 kb);
the exclusion is deliberately conservative, since the differential expression cannot be
attributed to IRF9 rather than to its co-knocked-down neighbour.

This is the only gold gene lost to an off-target/neighbour flag rather than to dropout or
low expression. It costs the IFN-beta axis one suppressor, leaving it with five, so it does
not change which axes are powered.

## Summary: the three failure modes

| mode | genes | what the data shows |
|---|---|---|
| cell dropout | IL2RG, JAK1, JAK3, TGFBR1 | designed, correctly placed, 1-7 cells per guide |
| too lowly expressed to confirm | IL6R | ~1,000 cells, guide-level KD significant, baseline ~0.02 |
| neighbour co-knockdown | IRF9 | t = -101, on-target significant, `neighboring_gene_KD` set |

None is a defect in the gold standard, and none is a naming mismatch. All six genes stay
listed in `gold_standard.csv`.
