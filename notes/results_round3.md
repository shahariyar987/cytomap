# Round 3: axis collinearity, and the corrections to carry into the write-up

Analysis stops here. What follows is the last structural result plus the reporting
rules that apply throughout.

## 1. The HS module: how it gets reported

Decided: **report it, labelled as a failed pre-specified test.** Not dropped, not
promoted.

- **Results section** states the criterion (p < 0.05 in 2 of 3 conditions), states it
  was met in **1 of 3**, gives the full table from `notes/results_round2.md` section 4,
  and says the module is **not supported**.
- **One sentence** may note the Rest-only pattern -- coherence rho 0.71 -> 0.22 ->
  -0.13, enrichment on documented binders at Rest, beating a matched random background
  at perm p < 0.001 -- with the surface-capture reading **explicitly flagged as post-hoc
  and untested**.
- **Discussion** carries the point plainly: *this is the project's clearest
  demonstration that pre-specification works. Fig 5 looked like a discovery. It did not
  survive its own test.*
- `notes/hs_prespec.md` is kept and the report cites **commit 784add6**, including its
  disclosure that Fig 5 had already been viewed and exactly what was visible in it.

## 2. Signature collinearity: the headline claim shrinks from 8 axes to ~2-4

IL-10 turned out to be substantially an inverse-ISG axis. The obvious next question is
whether more axes do this. They do.

**Signatures do not vary by condition.** They come from the Human Cytokine Dictionary,
one 24 h PBMC experiment. There is exactly one signature-signature matrix, not three.
Computing it per condition would produce three identical copies and imply a dependence
that is not there. The condition-dependent analogue is the score-score matrix, which is
reported separately.

Signed Spearman between signature log_fc vectors, 6,069 genes shared across all 87 axes.

**Clustering at within-group rho >= 0.5** (cut fixed in advance, not tuned): 45 groups
over 87 axes. The 8 live axes fall into **2**:

| group | live members | full membership |
|---|---|---|
| 32 | IFN-beta, IFN-gamma, IL-12, IL-15, IL-2, IL-27, IL-7 | + GM-CSF, IFN-omega, IL-1-alpha (10 total) |
| 4 | IL-10 | + IL-32-beta (2 total) |

Seven of the eight live axes are one group. The eighth, IL-10, is **anti-correlated**
with it (rho -0.24 to -0.63). So the live set is close to *one axis and its inverse*.

**Eigenvalue spectrum of the 8x8 live-axis correlation matrix**, which does not depend
on where a tree is cut:

```
5.01, 1.11, 0.66, 0.45, 0.32, 0.23, 0.12, 0.11
```

| measure | value |
|---|---|
| first eigenvalue share | **63% of the variance** |
| participation ratio | **2.36** |
| components for 90% variance | **4** |

**The effective number of independent live axes is between 2 and 4 depending on the
criterion. It is not 8.** Every statement of the form "recovery works across 8 cytokine
axes" must be rewritten. The defensible claim is recovery across **two signature groups
-- a large ISG/STAT1-like group and an inverse-ISG axis -- with an effective
dimensionality of roughly 2 to 4.**

### The STAT1/ISG question, specifically

IFN-beta, IFN-gamma, IL-27 and IL-12 **are one group** (all label 32):

| | IFN-beta | IFN-gamma | IL-27 | IL-12 |
|---|---|---|---|---|
| IFN-beta | 1.000 | 0.769 | 0.586 | 0.665 |
| IFN-gamma | 0.769 | 1.000 | 0.610 | 0.641 |
| IL-27 | 0.586 | 0.610 | 1.000 | 0.593 |
| IL-12 | 0.665 | 0.641 | 0.593 | 1.000 |

Within-set pairwise rho: median 0.625 (range 0.586-0.769). To all other axes: median
0.111. A clean, well-separated block.

### Score-score correlation (condition-dependent)

The strongest live-axis pairs, by |score rho|:

| condition | pair | score rho | signature rho |
|---|---|---|---|
| Stim8hr | IL-15 / IL-2 | **0.962** | 0.866 |
| Rest | IL-15 / IL-2 | **0.957** | 0.866 |
| Stim48hr | IL-15 / IL-2 | **0.933** | 0.866 |
| Stim8hr | IFN-beta / IFN-gamma | **0.928** | 0.769 |

IL-15 and IL-2 are, for scoring purposes, the same axis (rho 0.93-0.96 in all three
conditions). They share IL2RB and the gamma chain, so this is expected, but it means
they must not be counted as two independent successes.

## 3. Recovery after removing ISG-shared genes: collinear, but not an artefact

Every live axis rescored with genes shared with the IFN-beta signature removed, then
gold recovery recomputed. (IFN-beta itself is the reference and cannot be tested this
way.) AUPRC beside every lift, as required.

| condition | cytokine | AUPRC full | AUPRC ISG-rm | lift full | lift ISG-rm | % lift lost | survives 3x |
|---|---|---|---|---|---|---|---|
| Rest | IFN-gamma | 0.5410 | 0.5958 | 815.5 | 897.9 | **-10** | yes |
| Rest | IL-10 | 0.0010 | 0.0007 | 1.54 | 1.08 | 30 | no |
| Rest | IL-12 | 0.1702 | 0.1025 | 205.3 | 123.5 | 40 | yes |
| Rest | IL-15 | 0.0003 | 0.0049 | 0.80 | 14.80 | **-1738** | yes |
| Rest | IL-2 | 0.0004 | 0.0018 | 0.77 | 3.52 | **-359** | yes |
| Rest | IL-27 | 0.0453 | 0.0070 | 68.4 | 10.49 | **85** | yes |
| Rest | IL-7 | 0.0010 | 0.0392 | 3.03 | 118.1 | **-3792** | yes |
| Stim8hr | IFN-gamma | 0.5352 | 0.8017 | 670.5 | 1004.3 | -50 | yes |
| Stim8hr | IL-10 | 0.0065 | 0.0034 | 10.21 | 5.37 | 47 | yes |
| Stim8hr | IL-12 | 0.0846 | 0.0197 | 106.0 | 24.72 | **77** | yes |
| Stim8hr | IL-15 | 0.0012 | 0.0039 | 2.47 | 8.15 | -229 | yes |
| Stim8hr | IL-2 | 0.0009 | 0.0017 | 1.47 | 2.69 | -83 | no |
| Stim8hr | IL-27 | 0.1114 | 0.0837 | 232.7 | 174.8 | 25 | yes |
| Stim8hr | IL-7 | 0.0122 | 0.0381 | 25.51 | 79.65 | -212 | yes |
| Stim48hr | IFN-gamma | 0.0599 | 0.2147 | 76.5 | 274.3 | -259 | yes |
| Stim48hr | IL-10 | 0.0363 | 0.0234 | 57.98 | 37.31 | 36 | yes |
| Stim48hr | IL-12 | 0.2020 | 0.0031 | 258.1 | 3.95 | **98** | yes (barely) |
| Stim48hr | IL-15 | 0.0078 | 0.1721 | 16.54 | 366.4 | **-2115** | yes |
| Stim48hr | IL-2 | 0.0074 | 0.0935 | 11.89 | 149.3 | **-1156** | yes |
| Stim48hr | IL-27 | 0.0137 | 0.0010 | 29.10 | 2.03 | **93** | **no** |
| Stim48hr | IL-7 | 0.2521 | 0.5175 | 805.2 | 1653.0 | -105 | yes |

Negative "% lift lost" means the axis got **better** once shared ISG genes were removed.

**No axis collapses outright.** All 7 testable axes still clear the 3x gate in at least
one condition.

Three distinct behaviours, and they should be reported as three:

1. **ISG-dependent.** IL-12 and IL-27 lose most of their lift when ISG-shared genes go:
   IL-12 loses 40 / 77 / 98%, IL-27 loses 85 / 25 / 93%. IL-27 at Stim48hr drops from
   29.1x to **2.03x, below the gate**. These two go in the results as **ISG-dependent,
   not as independent successes.**
2. **ISG-diluted -- the shared genes were hurting them.** The gamma-chain axes improve
   sharply: IL-7 3.03x -> 118.1x at Rest, IL-15 0.80x -> 14.80x at Rest and 16.5x ->
   366.4x at Stim48hr, IL-2 0.77x -> 3.52x at Rest and 11.9x -> 149.3x at Stim48hr.
   Their gold recovery is **not** built on ISG content; shared ISG genes were adding
   noise. Note IL-2 and IL-15 are near-duplicates of each other (score rho 0.93-0.96),
   so this is one finding, not three.
3. **Robust.** IFN-gamma improves in all three conditions (-10 / -50 / -259% lost) and
   IL-10 loses only 30-47% while staying above the gate at Stim8hr and Stim48hr.

**The synthesis to carry into the report.** The signatures are strongly collinear and
the "8 independent axes" claim is withdrawn. But collinearity is not the same as the
recovery being an artefact: when the shared ISG genes are removed, most axes survive
and the gamma-chain axes get markedly stronger. The benchmark is measuring something
beyond shared interferon content -- for IL-12 and IL-27, though, it largely is not.

## 4. Methods contribution: the breadth statistic

Give this its own subsection in the report. It is the most portable thing the project
produced.

**Definition.** Score each knockdown against every cytokine axis, z-score *within* axis
across knockdowns, and record the fraction of the 85 axes on which a knockdown exceeds
|z| > 2. That fraction separates a **selective** regulator from one that has changed the
cell's state.

**Reference distribution, measured on this screen:** the median knockdown exceeds
|z| > 2 on **2.3%** of axes; the 95th percentile is **16.1-17.2%**. (A purely random
knockdown would sit near 4.6%, the two-tailed normal expectation; the observed median is
lower because most knockdowns do nothing at all.)

**What it resolved here.**

| module | gene | Rest | Stim8hr | Stim48hr |
|---|---|---|---|---|
| TCR | CD3E | 0.01 | 0.56 | 0.53 |
| TCR | CD3G | - | - | 0.62 |
| TCR | ZAP70 | 0.20 | 0.61 | 0.51 |
| TCR | VAV1 | 0.08 | 0.53 | 0.70 |
| TCR | PTPRC | 0.28 | 0.61 | 0.43 |
| HS | NDST2 | 0.21 | 0.10 | 0.01 |
| HS | B4GALT7 | 0.20 | 0.11 | 0.01 |
| HS | EXT1 | 0.10 | 0.01 | 0.06 |

TCR knockdowns move **43-70% of all axes** once stimulated -- 19 to 30 times the screen
median. Without this statistic the TCR module reads as a spectacular multi-cytokine
regulator discovery. With it, the correct reading is immediate: knocking out the TCR
means the cell was not effectively stimulated, so its whole cytokine-response landscape
moves. The statistic converts an apparent discovery into a positive control.

It also sets the ceiling on the regulator work generally: `specificity_z` thresholds
cannot do this job, because they are within-gene z-scores and select each gene's own
most extreme axes rather than selecting genes.

## 5. Reporting rules, to apply everywhere

1. **Never write "the interferons fall."** IFN-gamma falls (-1.03 log10 lift,
   AUPRC 0.541 -> 0.060). **IFN-beta rises** (+0.15, AUPRC 0.606 -> 0.805) and is the
   strongest axis in every condition. The correct sentence is: *the gamma-chain axes
   rise (median +1.31 log10) while the interferon axes fall (median -0.44), with
   IFN-beta the within-group exception.*
2. **Never quote p = 0.1000 as a failed test.** With n=3 against n=2 the smallest
   attainable p is 1/C(5,2) = 0.100. Say the comparison is **underpowered by
   construction** and give the effect sizes: gamma-chain +1.31, interferon -0.44.
3. **AUPRC beside every lift, everywhere.** A lift of 3132 is one gold gene at rank 2.
4. **Regulators stay exploratory.** Donor halves cover ~1,055-1,116 knockdowns (~17% of
   the screen); median per-axis replication rho ~0.32; and **no module survived its own
   test**. Single calls are not claims.
5. **The three underpowered axes** (IL-4, IL-21, IL-6 -- 2 usable suppressors each) stay
   out of every headline number.
6. **"8 live axes" is now "2 signature groups, effective dimensionality 2-4."**
7. IL-2 and IL-15 are near-duplicates (score rho 0.93-0.96); do not count them as two.
8. TGF-beta1 has no signature -- the dictionary contains no TGF-beta axis.

## Figures as they now stand

| figure | content |
|---|---|
| Fig 1 | study schematic, drawn by hand |
| Fig 2 | AUPRC lift per method x cytokine x condition, underpowered axes marked |
| Fig 3 | specificity matrices |
| Fig 4 | donor-half replication |
| Fig 5 | non-canonical regulators (the module that failed its test) |
| Fig 6 | recovery vs activation state, lift **and** AUPRC panels |
| Fig 7 | signature collinearity + recovery after ISG removal |
