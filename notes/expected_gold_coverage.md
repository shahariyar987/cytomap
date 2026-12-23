# Expected gold coverage, computed before the pipeline ran

From `DE_stats.suppl_table.csv` (the tabular copy of the DE `.obs`) plus
`gold_standard.csv`, applying the same QC the pipeline applies: `ontarget_significant`
True, and neither `distal_offtarget_flag` nor `neighboring_gene_KD` set. Reproduce with
`notes/gold_coverage.py`. These are the values `recovery()` should report as
`n_gold_in_screen`; if the real run disagrees, the loaders are wrong, not this table.

## Knockdowns surviving QC

| condition | knockdowns |
|---|---|
| Rest | 6,029 |
| Stim8hr | 6,264 |
| Stim48hr | 6,388 |
| union across conditions | 7,194 |

Against the ~11,000 the proposal assumed. Every random AUPRC baseline roughly doubles as
a result. The 3x gate is not relaxed for this (`notes/prespecified_rules.md`).

## Suppressors (direction = block)

| cytokine | listed | in screen | powered | missing |
|---|---|---|---|---|
| TNF-alpha | 7 | 7 | yes | — |
| IL-12 | 5 | 5 | yes | — |
| IFN-gamma | 6 | 5 | yes | JAK1 |
| IFN-beta | 7 | 5 | yes | IRF9, JAK1 |
| IL-10 | 5 | 4 | yes | JAK1 |
| TGF-beta1 | 5 | 4 | yes | TGFBR1 |
| IL-2 | 7 | 4 | yes | IL2RG, JAK1, JAK3 |
| IL-27 | 5 | 4 | yes | JAK1 |
| IL-15 | 6 | 3 | yes | IL2RG, JAK1, JAK3 |
| IL-7 | 6 | 3 | yes | IL2RG, JAK1, JAK3 |
| **IL-21** | 5 | **2** | **no** | IL2RG, JAK1, JAK3 |
| **IL-4** | 5 | **2** | **no** | IL2RG, JAK1, JAK3 |
| **IL-6** | 4 | **2** | **no** | IL6R, JAK1 |

**10 of 13 axes powered** at `MIN_GOLD = 3`, exactly as the pre-specified rule assumed.
Why each gene is missing: `notes/missing_gold_genes.md`.

## Enhancers (direction = mimic)

| cytokine | listed | in screen |
|---|---|---|
| IL-2 | 3 | 3 |
| IFN-beta | 2 | 2 |
| IFN-gamma | 2 | 2 |
| TNF-alpha | 2 | 2 |
| IL-15, IL-21, IL-27, IL-6, TGF-beta1 | 1 | 1 |

Nothing is missing — every listed enhancer is in the screen — but the sets are tiny by
construction. Only IL-2 reaches `MIN_GOLD`. **The enhancer direction therefore cannot
support an AUPRC claim at all**, and should be reported as a direction check on named
genes (does knocking down SOCS1 enhance the IL-2 program?) rather than as a ranking
benchmark. This is a property of how few brakes are canonically known, not of the screen.
