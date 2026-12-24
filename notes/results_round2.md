# Round 2: modules, the TNF null, the TYK2 reversal, context-dependence

All analyses run on the primary results. Tables only; interpretation is kept to what a
number means. AUPRC is reported beside every lift, per the reporting constraint.

## 1. The non-canonical threshold: replaced with a ranked shortlist

The pre-specified binary criterion is reported as a **methods result**, with the
arithmetic that predicts its failure a priori and needs no reference to any score:

> `specificity_z` is a z-score computed *within* each gene across the 85 axes. About
> 4.6% of a standard normal lies outside |z| > 2, so ~3.9 of 85 axes clear the bar for
> **every** gene regardless of signal. The observed median is 5 per gene. The threshold
> selects each gene's own most extreme axes; it does not select genes.

Consequence, as predicted: 11,274 calls over 1,769 of 1,835 testable knockdowns (96%).

`07_shortlist.py` replaces it with a **ranked** list: per live powered axis per
condition, the top 20 non-gold knockdowns by q, ties broken on |score|, carrying score,
specificity_z and a descriptive count of how many of the 3 conditions call the pair.
Recurrence is **not** an inclusion rule: requiring it would filter out exactly the
context-specific regulators RQ3 is about.

480 rows, 172 distinct genes. Recurrence among shortlisted pairs: 212 called in 1
condition, 136 in 2, 132 in 3.

**Two bugs found while building it.**

1. `04_evaluate.py` wrote `regulators_all.csv` *before* adding the `gold_anywhere`
   column, so every downstream reader saw a table without it. `07_shortlist.py` had a
   `if "gold_anywhere" in regs.columns else regs` fallback, so it silently skipped the
   gold filter entirely and produced a "non-canonical" shortlist headed by STAT5B,
   IRF1, STAT2, IFNAR1 and IFNGR1. The write now happens after the column exists, and
   the fallback is replaced by a hard `SystemExit`.
2. Ranking on q alone was meaningless. q is a BH-adjusted permutation value and
   saturates at a floor set by the permutation count: 150-253 calls per axis sit at
   exactly the minimum. `nsmallest` broke those ties by index, i.e. alphabetically, so
   the first shortlist read AAR2, AAGAB, ABCA5, ACSL6. Ties now break on |score|.

## 2. `well_biased` sensitivity -- the result does not move

Primary run keeps the flagged rows (no pre-specified rule drops them). Sensitivity run
in `results_wellqc/` via `02_build_signatures.py --drop-well-biased`, which removes
14,004 of 678,415 CD4_Memory_T_cell rows (2.1%).

| check | result |
|---|---|
| live powered axes | **identical set**: IFN-beta, IFN-gamma, IL-10, IL-12, IL-15, IL-2, IL-27, IL-7 |
| live/not-live disagreements over 27 powered axis x condition cells | **0** |
| per-axis Spearman between score matrices | median 0.945 / 0.944 / 0.951 (Rest / 8hr / 48hr); worst axis CD27L at 0.67-0.77 |
| top-20 shortlist overlap | mean 18.5 of 20 (93%) |
| rank-1 gene per axis x condition | **identical in 24 of 24** |

One line in the report: filtering `well_biased` changes nothing that matters.

## 3. Fallback A: retired

Gate passed 8 against a requirement of 3. README updated. Code and tests kept as a
record of the decision; not re-run, and no reported result comes from it.

## 4. The heparan-sulfate module: NOT supported as pre-specified

Protocol frozen in `notes/hs_prespec.md` before any HS score was read. Binder group B =
11 axes with a primary citation (IFN-gamma, IL-2, IL-12, IL-7, FGF-beta, Noggin, APRIL,
VEGF, IL-8, HGF, IL-34); group N = the other 74.

**Primary test** (Mann-Whitney, binder vs rest, mean |within-axis z| over the 7 genes,
axis as the unit):

| condition | median binder | median other | effect | p (binder greater) |
|---|---|---|---|---|
| Rest | 1.266 | 0.840 | **+0.426** | **0.0221** |
| Stim8hr | 0.797 | 0.851 | -0.054 | 0.907 |
| Stim48hr | 0.877 | 0.745 | +0.132 | 0.124 |

The pre-specified bar was **p < 0.05 in at least two of three conditions**. One of
three. **The HS hypothesis fails its own test.**

**Matched random background** (1,000 sets of 7, matched on cell-count decile and
mean-|score| decile):

| condition | observed | null mean | null sd | null p95 | exceeds p95 | perm p |
|---|---|---|---|---|---|---|
| Rest | 0.426 | 0.001 | 0.111 | 0.185 | **yes** | **0.000** |
| Stim8hr | -0.054 | -0.010 | 0.109 | 0.174 | no | 0.660 |
| Stim48hr | 0.132 | -0.012 | 0.108 | 0.167 | no | 0.091 |

**Internal coherence** (pairwise Spearman of the 7 genes' 85-axis profiles):

| condition | median rho | range | verdict |
|---|---|---|---|
| Rest | 0.711 | 0.40 to 0.90 | coherent |
| Stim8hr | 0.220 | -0.31 to 0.73 | partial |
| Stim48hr | -0.126 | -0.56 to 0.76 | incoherent |

**Breadth** (fraction of the 85 axes at |within-axis z| > 2; screen-wide median 0.023,
95th pct 0.161-0.172): HS genes 0.06-0.21 at Rest, falling to 0.00-0.06 at Stim48hr.

**Confounders**: HS genes sit at the 53rd-64th percentile for cell count and the 32nd-41st
for on-target effect size -- unremarkable. Donor correlation is somewhat high at
Stim8hr (80th pct).

**Verdict.** As pre-specified, not supported. What survives is narrower and must be
labelled post-hoc: at **Rest only**, the module is coherent (rho 0.71), is enriched on
documented binders, and beats a matched random background at p < 0.001; coherence and
breadth then decay monotonically with stimulation. That is internally consistent -- a
surface-capture effect would plausibly matter most in resting cells and be swamped once
the activation program dominates -- but it is one condition out of three and the story
was not pre-registered in that form. Report as a Rest-specific observation, flagged
post-hoc, not as a validated mechanism.

## 5. The TCR module: a real, global, activation-state effect -- not cytokine-selective

Directional prediction (pre-specified): the module should strengthen with stimulation.
**Confirmed.** Mean |within-axis z| across all axes: Rest 1.099 -> Stim8hr 2.314 ->
Stim48hr 2.223.

Coherence is high and rises: rho 0.640 (Rest), 0.962 (Stim8hr), 0.935 (Stim48hr).

**Breadth is the key number.** Fraction of the 85 axes at |z| > 2, against a
screen-wide median of 0.023:

| gene | Rest | Stim8hr | Stim48hr |
|---|---|---|---|
| CD3E | 0.01 | 0.56 | 0.53 |
| CD3G | - | - | 0.62 |
| ZAP70 | 0.20 | 0.61 | 0.51 |
| VAV1 | 0.08 | 0.53 | 0.70 |
| PTPRC | 0.28 | 0.61 | 0.43 |

Knocking down TCR machinery moves **43-70% of all cytokine axes** once cells are
stimulated, versus 2.3% for the median knockdown. This is not a cytokine-selective
regulator set; it is a change in the cell's activation state itself. The straightforward
reading is that a CD3E or ZAP70 knockdown in a "stimulated" well yields a cell that was
not effectively stimulated, so its whole cytokine-response landscape shifts.

**Confounder, and it is a real one**: TCR genes sit at the 5th-13th percentile for cell
count (126-234 cells vs a screen median of 526-548) -- knocking out the TCR costs the
cells. Against that, donor correlation is at the 99.7th and 98.9th percentile at
Stim8hr and Stim48hr, so the effect is highly reproducible across donors despite the
low counts. Large and real, but global.

Best read as a **positive control for the activation-state axis**, and as a caution:
any method scoring cytokine response in stimulated cells will rank TCR components at
the top of nearly every axis.

## 6. The TNF-alpha null: explained

TNF-alpha carries 7 gold genes, more than any other axis, and lift 0.95 / 1.03 / 1.09
with AUPRC 0.0009 / 0.0012 / 0.0009. Four candidate explanations tested:

**(a) Weak or small signature? No.** 37 up + 150 down = 187 genes, the 43rd percentile
for size across 87 axes; median |log_fc| 0.079 against an axis median of 0.068, i.e.
slightly *above* average.

**(b) Dead axis? No.** Raw connectivity SD across knockdowns is 1.54 / 1.67 / 1.99,
the 55th / 60th / 78th percentile. Knockdowns do move the TNF axis. But the live axes
have roughly double the dynamic range: IFN-beta 3.04 / 2.94 / 2.38, IL-2 3.62 / 2.86 /
2.19.

**(c) Signature not distinct? Partly.** A median of 23% of TNF's signature genes also
appear in another axis's signature, reaching 46% with IGF-1, 43% with OSM, 42% with
IL-17C. A shared inflammatory program is being measured as much as a TNF-specific one.

**(d) The gold set does not move this axis. This is the main answer.** Every TNF gold
gene sits at |within-axis z| < 2.3 with mid-table ranks:

| condition | gene | z on TNF axis | rank (of ~6,000) | breadth |
|---|---|---|---|---|
| Stim8hr | TRADD | +2.23 | 6190 | 0.046 |
| Stim8hr | RELA | +1.90 | 6091 | **0.299** |
| Stim8hr | NFKB1 | -1.49 | 423 | 0.034 |
| Rest | NFKBIA | -0.82 | 1278 | 0.126 |
| Stim48hr | IKBKB | -0.95 | 1103 | 0.069 |

RELA is not inert -- it moves 30% of all axes at Stim8hr -- it simply does not move the
TNF axis specifically, and its effect on TNF is *positive* (enhancing), not blocking.

The likely reason is in the signature's shape: **up/down = 0.25** (37 up, 150 down), the
25th percentile across axes. The dictionary's CD4 TNF response is predominantly gene
*repression*, while the gold set is built on the assumption that TNF response means
NF-kB-driven *induction* that a receptor or RELA knockdown would remove. The benchmark
is asking for the wrong direction on this axis.

This is the cleanest negative in the benchmark and it is a gold-standard problem, not a
method failure. It does not license editing `gold_standard.csv`, which is frozen.

## 7. TYK2 "enhances" IL-10: it is ISG depletion. Confirmed.

The IL-10 and IFN-beta signatures are strongly **anti-correlated**: Spearman of log_fc
over 6,104 shared genes = **-0.471** (p < 1e-300). Directional overlap:

| | count |
|---|---|
| IL-10 up & IFN-beta up | 0 |
| IL-10 down & IFN-beta down | 3 |
| **IL-10 up & IFN-beta down** | **31** |
| **IL-10 down & IFN-beta up** | **111** |

111 of IL-10's 150 down genes are IFN-beta up genes. The IL-10 "axis" as measured here
is substantially an **inverse-ISG axis**.

Decisive test -- rescore IL-10 using only signature genes absent from the IFN-beta
signature (150 up -> 119 kept, 150 down -> 36 kept):

| condition | gene | IL-10 score, full | ISG-shared removed | pct rank full | pct rank pure |
|---|---|---|---|---|---|
| Rest | TYK2 | +16.05 | **+4.56** | 0.9997 | 0.9939 |
| Rest | IFNAR1 | +13.43 | +3.96 | 0.9992 | 0.9871 |
| Rest | STAT2 | +15.70 | **+2.28** | 0.9995 | 0.9038 |
| Stim8hr | TYK2 | +13.22 | +3.73 | 0.9995 | 0.9914 |
| Stim8hr | STAT2 | +16.36 | **+1.49** | 0.9998 | 0.8290 |
| Stim48hr | TYK2 | +14.49 | +4.83 | 0.9995 | 0.9992 |
| Rest | STAT3 | -4.67 | -0.99 | 0.083 | 0.267 |
| Stim8hr | STAT3 | -8.43 | -3.33 | 0.0070 | 0.0140 |
| Stim48hr | STAT3 | -12.20 | -4.23 | 0.0009 | 0.0016 |

Removing the shared genes cuts TYK2's IL-10 score by 66-72%, and STAT2's by 85-91%.

**The giveaway is IFNAR1 and STAT2.** Neither has any role in IL-10 signalling, yet both
score as high on the IL-10 axis as TYK2 does. Knocking out any component of type I IFN
signalling raises the IL-10 score, because the IL-10 signature is largely the inverse
of the ISG program. TYK2 is not a brake on IL-10; it is a component of the pathway whose
loss moves an anti-correlated signature.

**This has a consequence for the benchmark.** IL-10 is one of the 8 live axes
(lift 1.5 / 10.2 / 58.0, AUPRC 0.0010 / 0.0065 / 0.0363). Its enhancer side is
substantially ISG contamination. The blocker side survives: STAT3 remains the top
suppressor after ISG removal, with percentile rank 0.0070 -> 0.0140 (Stim8hr) and
0.0009 -> 0.0016 (Stim48hr). The IL-10 *recovery* result stands; the IL-10 *reversal*
result does not.

## 8. Context-dependence: quantified, with one correction

Powered axes only. Figure 6 plots both lift and AUPRC, because a lift ratio alone hides
the absolute scale.

| cytokine | family | lift Rest | 8hr | 48hr | AUPRC Rest | 8hr | 48hr | log10 lift change |
|---|---|---|---|---|---|---|---|---|
| IFN-gamma | interferon | 815.5 | 670.5 | 76.5 | 0.541 | 0.535 | 0.060 | **-1.03** |
| IL-27 | other | 68.4 | 232.7 | 29.1 | 0.045 | 0.111 | 0.014 | -0.37 |
| TNF-alpha | other | 0.95 | 1.03 | 1.09 | 0.0009 | 0.0012 | 0.0009 | +0.06 |
| IL-12 | other | 205.3 | 106.0 | 258.1 | 0.170 | 0.085 | 0.202 | +0.10 |
| IFN-beta | interferon | 730.2 | 979.0 | 1028.6 | 0.606 | 0.781 | 0.805 | +0.15 |
| IL-2 | gamma-chain | 0.77 | 1.47 | 11.89 | 0.0004 | 0.0009 | 0.0074 | **+1.19** |
| IL-15 | gamma-chain | 0.80 | 2.47 | 16.54 | 0.0003 | 0.0012 | 0.0078 | **+1.31** |
| IL-10 | other | 1.54 | 10.21 | 57.98 | 0.0010 | 0.0065 | 0.0363 | +1.58 |
| IL-7 | gamma-chain | 3.03 | 25.51 | 805.2 | 0.0010 | 0.0122 | 0.2521 | **+2.42** |

- gamma-chain (n=3) median log10 lift change Rest -> Stim48hr: **+1.31** (a ~20x rise)
- interferon (n=2) median: **-0.44**
- Mann-Whitney, gamma-chain > interferon: U = 6.0, **p = 0.1000**

**The p-value is at its floor.** With n=3 against n=2 the smallest attainable p is
1/C(5,2) = 0.100. The test cannot reach significance at this group size no matter how
large the separation, so the effect size is the evidence and the p-value should not be
quoted as though it were a failed test.

**One correction to the framing.** "The interferons fall" is only half right. IFN-gamma
falls hard (-1.03 log10, AUPRC 0.541 -> 0.060). **IFN-beta rises slightly** (+0.15,
AUPRC 0.606 -> 0.805) and is the single strongest axis in every condition. The contrast
is gamma-chain-rises versus IFN-gamma-falls, not versus interferons in general.

All three gamma-chain axes are monotone increasing (trend_rho = +1). IL-2 and IL-15 are
below the 3x gate at Rest (0.77, 0.80) and clear it only at Stim48hr -- the activation
state decides whether the axis is live at all, which is the RQ3 result in one sentence.

IL-10's +1.58 should be discounted given section 7.

## Carried-forward caveats

- Replication and every regulator call rest on donor halves covering ~1,055-1,116
  knockdowns, ~17% of the screen; median per-axis rho ~0.32. Single calls are not claims.
- The three underpowered axes (IL-4, IL-21, IL-6, 2 usable suppressors each) are out of
  every number above.
- TGF-beta1 has no signature: the dictionary contains no TGF-beta axis.
