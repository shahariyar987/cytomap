# Pre-specified analysis rules

Fixed on day 2, **before any connectivity score existed**. Recorded here so the report can
state that these were not chosen after seeing results. Do not edit after the first
`03_score.py` run.

1. **`gold_standard.csv` is frozen as written.** No gene is added or removed. The four
   genes the screen does not contain (IL2RG, JAK1, JAK3, TGFBR1) stay listed;
   `recovery()` intersects with what the screen contains and reports
   `n_gold_in_screen` per cytokine. In particular **STAT5A and STAT5B are not added to
   IL-21** — they are IL-2's own signature genes and adding them would blur the
   specificity matrix, which is the figure that separates the gamma-chain family.
   See `notes/missing_gold_genes.md` for why the four are absent.

2. **Primary benchmark = cytokines with >= `MIN_GOLD` (3) usable suppressors**, where
   usable means present in the screen with a significant on-target knockdown in at least
   one condition. On day-2 metadata that is 10 of 13 axes. IL-21, IL-4 and IL-6 have 2
   and are **reported as underpowered and excluded from headline claims**. They are
   flagged in `recovery.csv` and `gate_live_axes.csv` (`underpowered` column), never
   dropped — a weak axis is a finding.

3. **Live-axis gate stays at 3x the random baseline** (`LIVE_LIFT = 3.0`), counted over
   powered axes only. It is **not** relaxed to compensate for the smaller post-QC
   knockdown count (~6,000–6,400 surviving knockdowns per condition against the ~11,000
   the proposal assumed, which roughly doubles every random AUPRC baseline). That
   baseline shift is reported in the results section; it does not move the gate.
   Three or more live powered axes means carry on; fewer means Fallback A.

4. **Guide-level replication is cut.** `GWCD4i.DE_stats.by_guide.h5mu` (27.4 GB) is not
   downloaded; main + donors is 31.3 GB and fits the available disk. Replication is
   therefore donor-disjoint only. Off-target control rests on `distal_offtarget_flag`
   and `neighboring_gene_KD`, both present in the DE table and both already applied by
   `EXCLUDE_FLAGS`. Recorded as a limitation in the README.
