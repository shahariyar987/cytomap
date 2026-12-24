# CytoMap: scoring a genome-scale CRISPRi screen against a cytokine-response dictionary

**Course research project, Data Mining.** Single author, no wet lab. All data public.

Every number below is footnoted to the script and commit that produced it, in the form
`[script @commit]`. The repository is self-contained: `python tests/test_pipeline.py`
runs the whole pipeline on synthetic data, and the run order in `CLAUDE.md` reproduces
the real-data results from the two public downloads.

---

## Abstract

Two public datasets have not been joined before: a genome-scale CRISPRi Perturb-seq
screen in primary human CD4+ T cells (Zhu, Dann et al., *Cell* 2026; 22M cells, 12,748
knockdowns, 4 donors, 3 activation states) and the Human Cytokine Dictionary
(Oesinghaus et al., 2025, **preprint, not peer reviewed**; 9.7M PBMCs, 90 cytokines).
The screen's own paper mapped regulators of cytokine *production*. We score its
knockdowns against cytokine *response* programs instead, and benchmark the result
against direction-aware ground truth: each cytokine's receptor, JAKs and STATs must
suppress its response when knocked down, and known brakes must strengthen it.

Connectivity scoring recovers 45 direction-correct gene x axis x condition recoveries
-- 25 distinct gene x axis pairs over 17 distinct genes -- across 11 of 12 benchmarked
axes, and replicates across donor-disjoint halves better
than a correlation baseline or joint ridge regression in all three activation states.
The headline result is not the recovery itself but what happens when the signatures'
dominant shared component is removed: the eight surviving axes are not eight
independent tests — their effective dimensionality is 2.4 — and removing the shared
component splits them three ways: two axes collapse, two are robust, and three *improve*
by one to two orders of magnitude. We argue this generalises: a
multiplexed cytokine dictionary's dominant shared component degrades connectivity
scoring for non-interferon axes and should be removed before scoring, not after.

Four pre-specified secondary analyses failed, and are reported as failures.

---

## 1. Benchmark: connectivity recovers known regulators (RQ1, RQ2)

### 1.1 Design

Signatures: for each of 87 dictionary cytokines, the up- and down-regulated genes of the
CD4 memory T cell response at 24 h, capped at 150 per direction by |log fold change|
(`SIG_PADJ 0.05`, `SIG_LFC 0.25`, `SIG_TOPK 150`, `SIG_MIN 15`) [02_build_signatures.py
@656afdc].

Scoring: a signed PAGE-style set score per knockdown × cytokine,

  *S* = (1/√2) · [ (z̄_U − m)/(s/√|U|) − (z̄_D − m)/(s/√|D|) ]

so **negative means the knockdown suppresses the cytokine program** and positive means
it enhances or mimics it [`cytomap/core.py` @656afdc]. Two baselines: Spearman
correlation between the knockdown's differential-expression vector and the signature
log-fold-change vector, and a joint ridge regression over all axes.

Ground truth: `gold_standard.csv`, **frozen before any score existed** [@2c977f3].
`block` = each cytokine's own receptor chains, JAKs and STATs; `mimic` = SOCS1, CISH,
PTPN2, SMAD7, TNFAIP3, USP18. Membership is **direction-aware** — a knockdown counts as
recovered only if it acts the way the gold standard says, or every SOCS/CISH gene lands
in the "novel" column. This bug was found and fixed once and is now asserted against
[`tests/test_pipeline.py` @656afdc].

Significance: permutation null with null sets drawn from a random gene pool, never from
signature genes, then BH adjustment.

### 1.2 The pre-specified gates, and what they decided

Two gates were fixed in writing before the first real-data run [@2c977f3].

**Gate 1 — power.** An axis enters the primary benchmark only with **≥ 3 usable
suppressors**, "usable" meaning present in the screen with significant on-target
knockdown in at least one condition (`MIN_GOLD = 3`). IL-21, IL-4 and IL-6 have two
each. They are **flagged, not dropped**, and are excluded from every headline number in
this report. The reason is visible in the table: IL-4 at Stim8hr has AUPRC 1.000 and
lift 3132 — which is one gold gene at rank 2 [gate_live_axes.csv @6cb85b9].

**Gate 2 — signal.** Carry on if ≥ 3 axes exceed **3× the random baseline AUPRC**
(`LIVE_LIFT = 3.0`); otherwise fall back to scoring against the screen's own Th1/Th2
signatures. Eight powered axes cleared it, so the fallback was retired [@6cb85b9].

Four gold genes are absent from the screen, predicted in advance from the metadata and
confirmed exactly at the audit [01_audit.py @1d225c5]. Three distinct failure modes
[notes/missing_gold_genes.md @2c977f3, @abff9e9]:

| gene | why absent |
|---|---|
| IL2RG, JAK1, JAK3, TGFBR1 | cell dropout — 1–7 cells per guide against a screen median of 234 |
| IL6R | expressed too low to confirm knockdown — NTC expression 0.022 vs 0.92 for JAK2 |
| IRF9 | `neighboring_gene_KD` true everywhere, though the nearest non-target gene is RNF31 at ~3.8 kb; the flag is empirical, not positional |

TGF-β1 cannot be scored at all: the dictionary contains no TGF axis among its 87.

### 1.3 Recovery

Connectivity, `block` direction, the eight live powered axes. AUPRC beside every lift
throughout this report [recovery.csv, gate_live_axes.csv @6cb85b9].

| cytokine | n gold in screen | AUPRC Rest | lift | AUPRC 8hr | lift | AUPRC 48hr | lift |
|---|---|---|---|---|---|---|---|
| IFN-beta | 5 | 0.606 | 730 | 0.781 | 979 | 0.805 | 1029 |
| IFN-gamma | 4–5 | 0.541 | 815 | 0.535 | 670 | 0.060 | 77 |
| IL-12 | 5 | 0.170 | 205 | 0.085 | 106 | 0.202 | 258 |
| IL-27 | 3–4 | 0.045 | 68 | 0.111 | 233 | 0.014 | 29 |
| IL-10 | 4 | 0.001 | 1.5 | 0.007 | 10.2 | 0.036 | 58 |
| IL-7 | 2–3 | 0.001 | 3.0 | 0.012 | 25.5 | 0.252 | 805 |
| IL-15 | 2–3 | 0.000 | 0.8 | 0.001 | 2.5 | 0.008 | 16.5 |
| IL-2 | 3–4 | 0.000 | 0.8 | 0.001 | 1.5 | 0.007 | 11.9 |
| *TNF-alpha* | 5–7 | 0.001 | 0.9 | 0.001 | 1.0 | 0.001 | 1.1 |

Baseline AUPRC is 0.0003–0.001 throughout, set by the number of gold genes among
6,029–6,388 knockdowns.

**45 direction-correct recoveries** are made across 11 of the 12 benchmarked axes
[regulators_all.csv @421be49]. The three figures below are distinct, and the ambiguity
matters, because genes recur across both axes and conditions:

| unit | count |
|---|---|
| gene × axis × condition recoveries | **45** |
| distinct gene × axis pairs | **25** |
| distinct genes | **17** |

The 17 genes are IFNAR1, IFNGR1, IFNGR2, IL21R, IL2RB, IL4R, IRF1, JAK2, PTPN2, SOCS3,
STAT1, STAT2, STAT3, STAT5A, STAT5B, STAT6 and TYK2. Six act on more than one axis —
STAT1 on IFN-β, IFN-γ and IL-27; STAT3 on IL-10, IL-6 and IL-21; TYK2 on IFN-β and
IL-12; JAK2 on IFN-γ and IL-12; PTPN2 on IFN-γ and IL-2; IL2RB on IL-2 and IL-15 — so
the per-axis enumeration below is **not** a list of 45 different genes.

Recoveries **include**: IFNAR1, STAT2, STAT1 and TYK2 for IFN-β; IFNGR1, IFNGR2, JAK2,
STAT1 and IRF1 for IFN-γ; STAT3 for IL-10; IL2RB for IL-2 and IL-15; STAT5A and STAT5B
for IL-7; and the brakes PTPN2 and SOCS3 enhancing, as assigned. Three further axes
contribute recoveries but are **underpowered** and excluded from headline numbers: STAT6
and IL4R for IL-4, STAT3 and IL21R for IL-21, STAT3 for IL-6.

Stated precisely: **all 8 live powered axes yield at least one direction-correct
recovery**, as do the 3 underpowered axes; the only benchmarked axis with none is TNF-α
(§5). **Eleven calls run against the assigned direction**; the most consistent is
addressed in §7.2.

### 1.4 Method comparison — stated precisely

The honest version of "connectivity wins" is narrower than it first looks.

**On replication it wins cleanly.** Median per-axis Spearman between donor-disjoint
halves, over all 85 axes [replication.csv @421be49]:

| method | Rest | Stim8hr | Stim48hr |
|---|---|---|---|
| **connectivity** | **0.322** | **0.324** | **0.291** |
| correlation | 0.293 | 0.256 | 0.272 |
| ridge | 0.250 | 0.250 | 0.243 |

and on top-50 blocker Jaccard as well (0.099/0.136/0.099 against 0.075/0.099/0.075 and
0.075/0.064/0.064). Connectivity is the most reproducible method on both measures in
every condition.

**On recovery it wins on aggregate but not axis by axis.** Over the eight live axes,
median AUPRC [recovery.csv @6cb85b9]:

| method | Rest | Stim8hr | Stim48hr |
|---|---|---|---|
| **connectivity** | **0.0232** | **0.0484** | **0.0481** |
| correlation | 0.0117 | 0.0084 | 0.0414 |
| ridge | 0.0072 | 0.0081 | 0.0013 |

Connectivity has the highest median *and* mean in all three conditions. But head-to-head
over the 24 axis × condition cells it beats correlation in only **16 of 24** and ridge in
**14 of 24**, and at Rest ridge takes the most individual axes (5 of 8). The aggregate
advantage is driven by the strong axes, where connectivity dominates by a wide margin
(IFN-β 0.606 vs 0.268 vs 0.001 at Rest); on near-dead axes all three methods sit at the
baseline and which one is nominally highest is noise. **The defensible claim is that
connectivity is the most reproducible method and the best on aggregate recovery, not
that it is best on every axis.**

Ridge is unstable in a specific and diagnosable way: it attains AUPRC 1.000 on IL-4 at
Stim8hr and 0.833 on IL-7 at Stim48hr, both underpowered or near-dead axes, and 0.0007
on IFN-β at Stim48hr where connectivity reaches 0.805. Joint fitting across 85
correlated axes lets it borrow strength in both directions.

### 1.5 Replication scope — a real limitation

The donor split uses `pairs[0]` of the `by_donors` file: CE0006864 + CE0008162 against
CE0008678 + CE0010866. Two further disjoint pairings exist and are unused. More
importantly the halves carry only **1,060–1,125 knockdowns against 6,029–6,388 in the
full data — about 17% of the screen** [04_evaluate.py @421be49]. Per-gold-axis
replication rho is 0.23–0.43, with the exemplar in Fig 4 being IFN-γ at Stim8hr, rho
0.43. Replication is never random halves of cells: shared clones make those look
reproducible.

### 1.6 Sensitivity: the `well_biased` flag

The dictionary marks some differential-expression calls as well-position biased.
Dropping them is a sensitivity branch, with the primary run unchanged
[02_build_signatures.py `--drop-well-biased` @6cb85b9]. It removed 14,004 of 678,415
rows (2.1%) and changed essentially nothing: the live-axis set is identical, there are
**0 disagreements over the 27 powered axis × condition cells**, per-axis Spearman
between the two score matrices has median 0.945/0.944/0.951 (worst axis CD27L,
0.67–0.77), top-20 shortlist overlap averages 18.5 of 20, and the **rank-1 gene is
identical in 24 of 24 cells**.

---

## 2. The eight axes are not eight independent tests

IL-10 raised the question. Its score profile is substantially an *inverse* interferon
profile (§7.2), so "recovery across eight axes" might be counting the same axis more
than once. It is [09_collinearity.py @46f1967].

Signed Spearman between signature log-fold-change vectors, over the **6,069 genes shared
by all 87 axes**. Note that the dictionary is one 24 h PBMC experiment, so **signatures
do not vary by the screen's activation state**: there is exactly one such matrix, not
three. Computing it per condition would produce three identical copies and imply a
dependence that is not there. The condition-dependent analogue is the score–score
matrix, reported separately below.

**Clustering** at within-group rho ≥ 0.5 — a cut fixed in advance, not tuned to produce
a pleasing number of groups — gives 45 groups over 87 axes. The eight live axes fall
into **two**:

| group | live members | full membership |
|---|---|---|
| 32 | IFN-beta, IFN-gamma, IL-12, IL-15, IL-2, IL-27, IL-7 | + GM-CSF, IFN-omega, IL-1-alpha |
| 4 | IL-10 | + IL-32-beta |

Seven of eight in one group, and the eighth anti-correlated with it (rho −0.24 to
−0.63). The live set is close to **one axis and its inverse**.

Cluster counts depend on where a tree is cut; the eigenvalue spectrum of the 8 × 8
correlation matrix does not [collinearity_eigen.csv @46f1967]:

```
5.01  1.11  0.66  0.45  0.32  0.23  0.12  0.11
```

| measure | value |
|---|---|
| first eigenvalue share | **63%** |
| participation ratio | **2.36** |
| components for 90% of variance | **4** |

**The effective number of independent live axes is 2 to 4 depending on criterion. It is
not 8, and we withdraw that claim.** The defensible statement is recovery across **two
signature groups with an effective dimensionality of about 2.4**.

The specific STAT1/ISG hypothesis is confirmed. IFN-β, IFN-γ, IL-27 and IL-12 all carry
cluster label 32, with within-set pairwise rho median 0.625 (range 0.586–0.769) against
a median of 0.111 to all other axes:

| | IFN-beta | IFN-gamma | IL-27 | IL-12 |
|---|---|---|---|---|
| IFN-beta | 1.000 | 0.769 | 0.586 | 0.665 |
| IFN-gamma | 0.769 | 1.000 | 0.610 | 0.641 |
| IL-27 | 0.586 | 0.610 | 1.000 | 0.593 |
| IL-12 | 0.665 | 0.641 | 0.593 | 1.000 |

The **score–score** matrix, which does vary by condition, adds one more collapse:
IL-15 and IL-2 have score rho **0.957 / 0.962 / 0.933** across Rest / Stim8hr / Stim48hr
(signature rho 0.866) [collinearity_live_pairs.csv @46f1967]. They share IL2RB and the
common γ chain, so this is expected — but it means they must be counted once, not twice.
IFN-β and IFN-γ reach 0.928 at Stim8hr.

---

## 3. Headline: removing the shared component splits the axes three ways

**This section is post-hoc.** The removal was written after the collinearity matrix was
seen, it was not pre-specified, and it *improves* several axes — the circumstance in
which a post-hoc analysis is least trustworthy. It is labelled as such everywhere it
appears, including in the figures.

### 3.1 The operation

Rescore every live axis with the genes it shares with the IFN-β signature deleted, then
recompute gold recovery. IFN-β is the reference and cannot be tested against itself
[09_collinearity.py @46f1967].

### 3.2 The result

AUPRC beside every lift. "% lost" negative means the axis got *better*
[collinearity_isg_removed_recovery.csv @46f1967].

| condition | cytokine | AUPRC full | AUPRC after | lift full | lift after | % lift lost | clears 3× |
|---|---|---|---|---|---|---|---|
| Rest | IFN-gamma | 0.5410 | 0.5958 | 815.5 | 897.9 | −10 | yes |
| Rest | IL-12 | 0.1702 | 0.1025 | 205.3 | 123.5 | 40 | yes |
| Rest | IL-27 | 0.0453 | 0.0070 | 68.4 | 10.5 | **85** | yes |
| Rest | IL-10 | 0.0010 | 0.0007 | 1.54 | 1.08 | 30 | no |
| Rest | IL-2 | 0.0004 | 0.0018 | 0.77 | 3.52 | **−359** | yes |
| Rest | IL-15 | 0.0003 | 0.0049 | 0.80 | 14.80 | **−1738** | yes |
| Rest | IL-7 | 0.0010 | 0.0392 | 3.03 | 118.1 | **−3792** | yes |
| Stim8hr | IFN-gamma | 0.5352 | 0.8017 | 670.5 | 1004.3 | −50 | yes |
| Stim8hr | IL-12 | 0.0846 | 0.0197 | 106.0 | 24.7 | **77** | yes |
| Stim8hr | IL-27 | 0.1114 | 0.0837 | 232.7 | 174.8 | 25 | yes |
| Stim8hr | IL-10 | 0.0065 | 0.0034 | 10.21 | 5.37 | 47 | yes |
| Stim8hr | IL-2 | 0.0009 | 0.0017 | 1.47 | 2.69 | −83 | no |
| Stim8hr | IL-15 | 0.0012 | 0.0039 | 2.47 | 8.15 | −229 | yes |
| Stim8hr | IL-7 | 0.0122 | 0.0381 | 25.51 | 79.65 | −212 | yes |
| Stim48hr | IFN-gamma | 0.0599 | 0.2147 | 76.5 | 274.3 | −259 | yes |
| Stim48hr | IL-12 | 0.2020 | 0.0031 | 258.1 | 3.95 | **98** | barely |
| Stim48hr | IL-27 | 0.0137 | 0.0010 | 29.10 | 2.03 | **93** | **no** |
| Stim48hr | IL-10 | 0.0363 | 0.0234 | 58.0 | 37.3 | 36 | yes |
| Stim48hr | IL-2 | 0.0074 | 0.0935 | 11.89 | 149.3 | **−1156** | yes |
| Stim48hr | IL-15 | 0.0078 | 0.1721 | 16.54 | 366.4 | **−2115** | yes |
| Stim48hr | IL-7 | 0.2521 | 0.5175 | 805.2 | 1653.0 | −105 | yes |

No axis collapses outright — all seven testable axes still clear the 3× gate in at least
one condition — but three behaviours separate cleanly, and they should be reported as
three, not averaged.

**(i) ISG-dependent.** IL-12 loses 40 / 77 / **98%** of its lift, IL-27 loses 85 / 25 /
**93%**, and IL-27 at Stim48hr falls from 29.1× to **2.03×, below the gate**. These two
axes go into the results as **ISG-dependent, not as independent successes**. Their
apparent recovery is substantially the interferon program they share with IFN-β.

**(ii) ISG-diluted — the shared genes were *hurting* them.** This is the unexpected
result. The γ-chain axes improve by one to two orders of magnitude: IL-7 3.03× → **118×**
at Rest, IL-15 16.5× → **366×** at Stim48hr, IL-2 11.9× → **149×** at Stim48hr. Their
gold recovery is not built on interferon content at all; the shared genes were adding
noise that masked IL2RB, STAT5A and STAT5B. Because IL-2 and IL-15 are near-duplicates
(§2), this is **one finding across two axis families, not three independent ones**.

**(iii) Robust.** IFN-γ improves in all three conditions (−10 / −50 / −259% lost) and
IL-10 loses only 30–47% while staying above the gate at Stim8hr and Stim48hr.

### 3.3 Is this an artefact of IFN-β's gene list?

Post-hoc, as above. Two confirmations were run [10_robustness.py @4f8f95a].

**Confirmation A: project out the shared component instead of deleting one axis's
genes.** Two corrections emerged and both change the answer, so both are recorded.

The decomposition is an SVD of the **column-standardised** signature matrix — each
axis's log-fold-change vector z-scored over the 6,069 shared genes before decomposition —
so it is the SVD of the **Pearson correlation matrix across axes, not the covariance
matrix**. No axis dominates by amplitude.

*The 63% figure belongs to a different matrix.* 63% is the first eigenvalue share of the
8 × 8 **live-axis correlation** matrix. The **87-axis gene-space** spectrum is 25 / 16 /
12 / 6 / 3% [robust_genespace_spectrum.csv @4f8f95a]. These are two different objects and
should not be conflated.

*PC1 of the 87-axis matrix is not the ISG direction.* Its top loadings are G-CSF −0.18,
IGF-1 −0.18, IL-31 −0.17, RANKL −0.17, IL-17A −0.17, CD30L −0.17, IL-22 −0.17, IL-17C
−0.17 — not one interferon, and no live axis among them. Mean |loading| on the four
STAT1/ISG axes is **0.020** against an all-axis mean of 0.092. PC1 is a generic
inflammatory direction carried by the dictionary's many weak axes, which outnumber the
live ones 79 to 8. **PC2 (16%) is the ISG direction**: IFN-ω −0.24, IFN-γ −0.24, IFN-β
−0.24, IL-1α −0.23, IL-15 −0.23, IL-12 −0.23, IL-2 −0.22, GM-CSF −0.22 — which is
cluster group 32 of §2, recovered independently by a different method. Mean |loading| on
the STAT1/ISG four is **0.226** against 0.080.

PC1 therefore became a **negative control**, and it behaves: projecting out a direction
the live axes do not load on changes almost nothing (median lift lost 3.5% IFN-γ, −0.2%
IL-12, 0.3% IL-15, 0.0% IL-27), with gene-set identity 87–97% retained.

Against PC2, with set sizes held fixed by construction
[robust_split_agreement.csv @4f8f95a]:

| cytokine | median % lift lost, gene removal | median % lift lost, PC2 projection | agree |
|---|---|---|---|
| IL-12 | 76.7 collapses | 99.2 collapses | yes |
| IL-27 | 84.7 collapses | 72.0 collapses | yes |
| IL-15 | −1738 improves | −9366 improves | yes |
| IL-2 | −359 improves | −3000 improves | yes |
| IL-7 | −212 improves | −115 improves | yes |
| IFN-gamma | −49.8 little change | 93.7 collapses | **no** |
| IL-10 | 35.7 little change | −247 improves | **no** |

**The two definitions agree on five of seven axes. The two disagreements — IFN-γ and
IL-10 — are not explained.**

An earlier draft explained them away: both axes load on PC2, so projecting it out was said
to remove their own signal rather than shared contamination, which would have made the
exclusion principled and the agreement 5 of 5. **That argument is refuted by the table
above it.** IL-12 loads −0.228 and collapses 99.2%; IL-15 loads −0.229 and improves; IL-2
loads −0.215 and improves. Indistinguishable loadings, opposite outcomes. And IL-12, IL-15
and IL-2 are themselves three of PC2's eight top loaders, so "the axes that do not define
the shared component" does not pick out five axes — it picks out none cleanly.

The obvious repair also fails. A loading in an eigenvector is not the same quantity as the
share of an axis's **own** variance that the component accounts for, so we computed the
latter: the fraction of each axis's variance captured by its rank-1 reconstruction on PC2
[robust_pc_var_explained.csv @4f8f95a].

| cytokine | PC2 loading | PC2 variance explained | % lift lost | outcome |
|---|---|---|---|---|
| IFN-gamma | −0.235 | 0.774 | 93.7 | collapses |
| IFN-beta | −0.235 | 0.774 | 99.7 | collapses |
| IL-15 | −0.229 | **0.734** | −9366 | **improves** |
| IL-12 | −0.228 | **0.728** | 99.2 | **collapses** |
| IL-2 | −0.215 | 0.648 | −3000 | improves |
| IL-27 | −0.204 | 0.581 | 72.0 | collapses |
| IL-10 | +0.201 | 0.566 | −247 | improves |
| IL-7 | −0.194 | 0.524 | −115 | improves |

**It does not predict the outcome.** The collapsing axes span 0.581–0.774 and the
improving axes span 0.524–0.734 — overlapping ranges, with no separating threshold. IL-15
at 0.734 improves while IL-12 at 0.728 collapses. Spearman against % lift lost is 0.381
(p = 0.352, n = 8), i.e. nothing. Note also that for a correlation-matrix decomposition
variance-explained is a monotone function of |loading|, so it returns the identical rank
correlation (0.381) and is not an independent diagnostic at all.

We therefore report the IFN-γ and IL-10 disagreements as **unexplained**, and do not
substitute a third account. What can be said about IFN-β is only descriptive: removing PC2
takes its lift from 730 / 979 / 1029 (AUPRC 0.606 / 0.781 / 0.805) to 3.15 / 2.36 / 1.36
(AUPRC 0.003 / 0.002 / 0.001), 99.6 / 99.8 / 99.9% destroyed. That is consistent with PC2
being close to the interferon response itself, but it is not a validated exclusion rule,
and it is not used as one.

**What survives cleanly is the γ-chain half.** IL-7, IL-15 and IL-2 improve by one to two
orders of magnitude under **both** definitions — gene removal and PC2 projection — and that
result rests on no exclusion, no diagnostic and no judgement about which axes are eligible
for the test. It is the part of §3.2(ii) that is robust. The ISG-dependence of IL-12 and
IL-27 likewise agrees under both. The disagreement is confined to the two axes whose
behaviour this report cannot account for.

**Confirmation B: retained signature sizes.** A large gain on a signature cut to 20 genes
is a different claim from the same gain on one cut to 120 [robust_pc1_and_sizes.csv
@4f8f95a]:

| cytokine | genes, full | genes, after removal | fraction kept | median % lift lost |
|---|---|---|---|---|
| IFN-gamma | 300 | **107** | 0.357 | −49.8 |
| IL-12 | 300 | 144 | 0.480 | 76.7 |
| IL-10 | 300 | 155 | 0.517 | 35.7 |
| IL-15 | 300 | 160 | 0.533 | −1738 |
| IL-2 | 300 | 170 | 0.567 | −359 |
| IL-27 | 298 | 193 | 0.648 | 84.7 |
| IL-7 | 300 | 214 | 0.713 | −212 |

**No axis falls below 25 genes**; the smallest is IFN-γ at 107, well above the 15-gene
floor of the primary build. So no axis is underpowered after removal, and no lift change
is attributable to a signature becoming too small to score. The size ordering runs
*against* a shrinkage explanation: IFN-γ loses the most genes (64%) and is the most
robust, IL-7 loses the fewest (29%) and gains the most. The PC2 branch holds sizes fixed
and so has no size confound at all.

### 3.4 The generalizable claim

> **A multiplexed cytokine dictionary's dominant shared component degrades connectivity
> scoring for non-interferon axes, and should be removed before scoring rather than
> diagnosed afterwards.**

Multiplexed dictionaries are built to be used axis by axis, and connectivity scoring
treats each signature as an independent gene set. Both assumptions are wrong here. A
single shared component spans 63% of the live axes' covariance; for axes that load on it
weakly, the shared genes are not signal but a large, correlated noise block that the
PAGE statistic averages into the score. Removing it is not a cosmetic correction —
it moved IL-15 at Stim48hr from 16.5× to 366×, i.e. from a marginal result to the
strongest γ-chain recovery in the study. We would recommend any future use of this
dictionary decompose it first and report both the raw and the residual scoring.

The counterpart warning is equally practical, and we cannot soften it: for some axes this
operation destroys the signal instead of cleaning it, and **we have no validated way to
tell which in advance.** Neither the axis's loading on the component nor the share of its
own variance that the component explains predicts the outcome (§3.3). Both orderings put
IL-15 and IL-12 within 0.006 of each other, and they go opposite ways.

So the recommendation is deliberately conservative: **compute both scorings and report
both.** The decomposition costs one SVD and the rescoring one pass, so there is no reason
to choose blind — and on this evidence no principled basis on which to choose. A reader
who needs a single number should treat the residual scoring as the informative one for the
γ-chain axes, where both definitions agree, and should not rely on either scoring alone
for IFN-γ or IL-10, where they disagree for reasons we cannot give.

---

## 4. Context-dependence (RQ3)

Change in log₁₀ AUPRC lift from Rest to Stim48hr, AUPRC beside every lift
[followup_context.csv @6cb85b9]:

| cytokine | family | AUPRC Rest → 48hr | lift Rest → 48hr | Δ log₁₀ lift |
|---|---|---|---|---|
| IL-7 | γ-chain | 0.001 → 0.252 | 3.0 → 805 | **+2.42** |
| IL-10 | other | 0.001 → 0.036 | 1.5 → 58 | +1.58 |
| IL-15 | γ-chain | 0.000 → 0.008 | 0.8 → 16.5 | **+1.31** |
| IL-2 | γ-chain | 0.000 → 0.007 | 0.8 → 11.9 | **+1.19** |
| IFN-beta | interferon | 0.606 → 0.805 | 730 → 1029 | **+0.15** |
| IL-12 | other | 0.170 → 0.202 | 205 → 258 | +0.10 |
| TNF-alpha | other | 0.001 → 0.001 | 0.9 → 1.1 | +0.06 |
| IL-27 | other | 0.045 → 0.014 | 68 → 29 | −0.37 |
| IFN-gamma | interferon | 0.541 → 0.060 | 815 → 77 | **−1.03** |

**The γ-chain cytokines rise (median +1.31) while the interferons fall (median −0.44),
with IFN-β the within-group exception** — it rises (+0.15) and is the strongest axis in
every condition. It would be wrong to write that the interferons fall as a group: only
IFN-γ does.

The group comparison is **underpowered by construction**: with n = 3 γ-chain against
n = 2 interferon axes, the smallest attainable **one-sided** Mann–Whitney p is
1/C(5,2) = 0.100, which is what is observed; the two-sided floor is 0.200. The test cannot reach significance at that group size, so we report
the **effect sizes** (+1.31 against −0.44, a 1.75 log₁₀ separation with no overlap
between the groups) and the monotonicity (all three γ-chain axes rise in both steps)
rather than a p-value.

The mechanism is interpretable. IL-2, IL-7 and IL-15 signal through the common γ chain
and IL2RB into STAT5. At rest these axes are below the 3× gate — IL-2 at 0.77× and IL-15
at 0.80× are indistinguishable from random — and clear it only after stimulation, when
receptor expression and STAT5 competence rise. The CRISPRi screen can only detect a
regulator of a pathway the cell is actually running. **Activation state is not a nuisance
covariate here; it determines which axes exist at all.** This is the project's answer to
RQ3, and it is the reason three states were scored rather than one.

Fig 6 plots both panels, lift and AUPRC, on log axes with the 3× gate marked.

---

## 5. The TNF-alpha null, and what it says about direction-aware benchmarks

TNF-α has **more gold genes than any other axis** (5–7 in screen) and lift 0.9 / 1.0 /
1.1 with AUPRC 0.001 throughout. It is indistinguishable from random in every condition —
the cleanest negative in the benchmark, and it has a specific cause rather than a shrug
[08_followups.py @6cb85b9].

Four candidate explanations were checked and three are ruled out.

**Not a small or weak signature.** 37 up + 150 down = 187 genes, the 43rd percentile for
size among the 87 axes, with median |log fold change| 0.079 against an axis-wide median
of 0.068 — above average [followup_signature_sizes.csv @6cb85b9].

**Not a dead axis.** Raw score standard deviation across knockdowns is 1.54 / 1.67 / 1.99,
the 55th / 60th / 78th percentile. Knockdowns do move this axis; they are just not the
right knockdowns. (For contrast, IFN-β is at 3.04 / 2.94 / 2.38 and IL-2 at 3.62 / 2.86 /
2.19.)

**Not simple signature overlap.** A median of 23% of TNF's genes are shared with another
axis (worst: 46% with IGF-1, 43% with OSM, 42% with IL-17C) — unremarkable for this
dictionary [followup_tnf_overlap.csv @6cb85b9].

**It is a direction mismatch, and it is our gold standard's fault.** The dictionary's CD4
TNF response has **up/down = 37/150 = 0.25, the 25th percentile** of all axes: the
measured response at 24 h is mostly *repression*. The gold set was built on the canonical
assumption that TNF signalling means NF-κB-driven *induction*, so the knockdowns it names
are expected to reduce an up-regulated program that the signature largely does not
contain. Consistently, every TNF gold gene sits at |within-axis z| < 2.3 with a mid-table
rank, and RELA — which moves 30% of all axes at Stim8hr — does not move the TNF axis, and
moves it *positively* when it moves at all [followup_tnf_goldgenes.csv @6cb85b9].

We did not alter the gold standard, which was frozen before scoring [@2c977f3]. The
generalizable lesson:

> **A direction-aware benchmark must match its signature's own direction structure.**
> Ground truth asserting that a knockdown suppresses an *induced* program is simply the
> wrong assertion when the measured response is predominantly repressive. The up/down
> ratio of each signature should be inspected before assigning directional labels — it
> costs nothing and would have flagged TNF-α in advance.

**A second account, which may hold alongside the first.** TNF-α response in PBMC culture
is monocyte-dominated. The dictionary's CD4 TNF signature is therefore liable to be
substantially *secondary* — CD4 genes responding to monocyte-derived mediators released on
TNF stimulation, rather than to TNF through CD4's own TNFRSF1A/1B. The screen's sorted CD4
cells under CRISPRi have no monocytes, so a knockdown in the CD4 TNF receptor pathway would
not reproduce such a signature however well the method works (Limitation 4).

The two accounts are compatible and neither is dropped. They also converge from different
directions: a predominantly repressive signature (up/down 0.25) is among the things a
secondary, relay-driven response can look like, and both accounts explain why the axis with
the most gold genes recovers none of them. Distinguishing them would need a CD4-monoculture
cytokine dictionary, which does not exist.

This failure is diagnostic rather than fatal: the same benchmark recovers IFN-β at
AUPRC 0.805, so the machinery works. What it cannot do is score an axis whose assumed
direction is inverted relative to the data, or whose measured response was produced partly
by cells the screen does not contain.

---

## 6. The breadth statistic: a reusable diagnostic

This is the most portable thing the project produced, and it is a methods contribution
rather than a biological one.

**Definition.** Score every knockdown against all 85 axes; z-score **within axis** across
knockdowns; record the fraction of axes on which a knockdown exceeds |z| > 2. Within-axis
z-scoring is mandatory and not a detail — without it any module statistic tracks axis
signal strength rather than the knockdown [06_modules.py @6cb85b9].

**Reference distribution, measured on this screen:** the median knockdown exceeds
|z| > 2 on **2.3% of axes**; the 95th percentile is **16.1–17.2%** [module_breadth.csv
@6cb85b9]. A purely random knockdown would sit near 4.6%, the two-tailed normal
expectation; the observed median is lower because most knockdowns do nothing at all.

**What it resolved.** The TCR module looked like a spectacular multi-cytokine regulator
discovery:

| gene | Rest | Stim8hr | Stim48hr |
|---|---|---|---|
| CD3E | 0.01 | 0.56 | 0.53 |
| CD3G | — | — | 0.62 |
| ZAP70 | 0.20 | 0.61 | 0.51 |
| VAV1 | 0.08 | 0.53 | 0.70 |
| PTPRC | 0.28 | 0.61 | 0.43 |

These knockdowns move **43–70% of all 85 axes** once stimulated — 19 to 30 times the
screen median. The correct reading is immediate: knocking out the TCR means the cell was
never effectively stimulated, so its entire cytokine-response landscape moves. The
module is real, strongly coherent (pairwise rho 0.640 → 0.962 → 0.935) and **not
cytokine-selective**. The statistic converts an apparent discovery into a positive
control. For comparison, the heparan-sulfate genes sit at 0.01–0.21 throughout.

One confounder is noted and does not explain it: TCR genes sit at the 5th–13th percentile
for cell count (126–234 against a median of 526–548), but their donor-split correlation
is at the 99.7th and 98.9th percentile at Stim8hr and Stim48hr — they are among the most
reproducible knockdowns in the screen, not the noisiest [module_confounders.csv
@6cb85b9].

**Why it generalises.** Any perturbation screen read out against a signature panel has
this problem: a perturbation that changes cell state scores on everything, and looks like
a master regulator. A single number computed from the panel distinguishes the two, and it
needs no extra data. It also sets the ceiling on regulator discovery generally — see
§7.3.

---

## 7. Negative results

Each with its pre-specified criterion stated **first**, before the outcome.

### 7.1 The heparan-sulfate module — not supported

Seven HS biosynthesis genes (NDST2, PAPSS1, UXS1, UGDH, EXT1, EXT2, B4GALT7) appeared
together in the non-canonical regulator heatmap, spanning the whole pathway: precursors
(UGDH, UXS1), sulfate donor (PAPSS1), linker (B4GALT7), polymerisation (EXT1/EXT2),
sulfation (NDST2). Heparan sulfate is a documented cytokine co-receptor, so this might be
a real mechanism found unprompted — or generic surface biology, since HS genes are a
promiscuous CRISPR hit class.

**Pre-specified protocol, frozen in `notes/hs_prespec.md` at commit `784add6` before any
HS score was read.** That file splits the dictionary's cytokines into Group B (11
documented heparin/HS binders, each with a PMID and DOI) and Group N (74, recorded
explicitly as "no documented binding found" — *not* as demonstrated non-binders), fixes a
six-step test, and states the falsification criteria. **It also discloses that Fig 5 had
already been viewed, and exactly what was visible in it.** The criterion: Mann–Whitney on
mean |within-axis z|, binders against the rest, axis as the unit, **p < 0.05 in at least
2 of 3 conditions**.

**Result: the criterion was met in 1 of 3. The module is not supported.**

| condition | effect (binder − rest) | p | matched-null percentile | coherence |
|---|---|---|---|---|
| Rest | **+0.426** | **0.0221** | > p95, perm p < 0.001 | 0.711 coherent |
| Stim8hr | −0.054 | 0.907 | p = 0.660 | 0.220 partial |
| Stim48hr | +0.132 | 0.124 | p = 0.091 | −0.126 incoherent |

Confounders are unremarkable (53rd–64th percentile cell count, 32nd–41st on-target
effect), so the failure is not technical [module_selectivity.csv, module_matched_null.csv,
module_coherence.csv, module_confounders.csv @6cb85b9].

One post-hoc observation, flagged as post-hoc and untested: the Rest-only pattern —
significant enrichment on documented binders, beating 1,000 matched random 7-gene sets at
perm p < 0.001, with coherence decaying 0.711 → 0.220 → −0.126 — is what surface-capture
of cytokine by cell-surface HS would look like, since capture matters most when the cell
is not already transcriptionally committed. **This was not predicted, was not tested, and
is not claimed.**

### 7.2 The TYK2-enhances-IL-10 reversal — withdrawn

Of the 11 gold calls running against the assigned direction, the most consistent was TYK2
knockdown *enhancing* the IL-10 program (+16.0 Rest, +14.5 Stim48hr, q ≈ 1 × 10⁻⁵). TYK2
is shared with IFN-β, so the pre-specified test was whether this is really ISG depletion:
is the IL-10 signature anti-correlated with the IFN-β signature over the shared gene
universe? [08_followups.py @6cb85b9]

**It is, and the result is withdrawn.** Spearman = **−0.471** over 6,104 shared genes.
Directional overlap is stark: up&up 0, down&down 3, but **IL-10-up & IFN-β-down 31** and
**IL-10-down & IFN-β-up 111**. Removing the shared genes (150 up → 119 kept, 150 down →
36 kept) cuts TYK2 from +16.05 → +4.56 (Rest), +13.22 → +3.73 (8hr), +14.49 → +4.83
(48hr), and STAT2 from +15.70 → +2.28 and +16.36 → +1.49.

The decisive observation is not the attenuation but the company: **IFNAR1 and STAT2, which
have no role in IL-10 signalling, score as high on the IL-10 axis as TYK2 does.** The
"IL-10 enhancement" is loss of tonic type-I interferon signalling read through an axis
that is substantially inverse-ISG. The genuine part survives: STAT3, IL-10's own blocker,
holds its percentile rank through the removal (0.0070 → 0.0140 at Stim8hr, 0.0009 →
0.0016 at Stim48hr) [followup_tyk2_il10.csv @6cb85b9].

### 7.3 Within-gene specificity z cannot select genes

**Pre-specified criterion** [@2c977f3]: a non-canonical regulator call requires
|specificity z| > 2, not in any gold set in either direction, and no gold role on the axis.

**The criterion fails as a selection rule, and the argument is a priori — it needs no
reference to any score.** `specificity_z` is a within-gene z-score across 85 axes. By
construction roughly 3.9 of 85 axes per gene exceed |z| > 2 under any distribution with
normal-like tails. It therefore selects **each gene's own most extreme axes, not genes**:
every knockdown has a most-extreme axis, so every knockdown qualifies somewhere.

The data match the arithmetic: **11,274 calls over 1,769 of 1,835 testable knockdowns —
96% of the screen** — with an observed median of 5 axes per gene against the predicted 3.9
[regulators_noncanonical.csv @421be49]. A filter that retains 96% of candidates is not a
filter.

Two fixes were applied and one tightening was declined.

*Fixed:* the first version of this table was contaminated. `gold_role` is assigned **per
cytokine**, so STAT2 — gold for IFN-β — carried an empty role on the IL-12 axis and was
called non-canonical there. Fig 5 was titled "non-canonical regulators" while displaying
STAT2, IFNAR1, IFNGR1, IFNGR2, TYK2, IRF1 and STAT5B. The filter now excludes on the
**union of every gold set in both directions** (`gold_anywhere`), because a gene canonical
anywhere is not a discovery — it is known machinery acting on a second axis, which is a
cross-talk result [04_evaluate.py @6cb85b9]. A related bug compounded it:
`regulators_all.csv` was written *before* the `gold_anywhere` column was added, so every
downstream reader silently skipped the filter, and the first shortlist was headed by
STAT5B, IRF1, STAT2, IFNAR1 and IFNGR1. Both are fixed, and the shortlist now raises a
hard error rather than falling back if the column is missing.

*Declined:* requiring a call to recur in ≥ 2 of 3 conditions would have contradicted RQ3
directly — context-specificity is the finding, so filtering out non-recurrent calls would
remove the biology we claim.

*Replaced with:* a **ranked** shortlist — per live axis, the top 20 non-gold knockdowns by
q, ties broken on |score|, with a descriptive count of how many conditions each pair is
called in. Rank, never threshold; the condition count is descriptive and is not an
inclusion rule [07_shortlist.py @6cb85b9]. The tie-break is not cosmetic: q is a
BH-adjusted permutation value that saturates at a floor set by the permutation count, and
150–253 calls per axis sit at exactly that minimum, so ranking by q alone broke ties
alphabetically (AAR2, AAGAB, ABCA5, ACSL6).

**The shortlist is exploratory and no gene on it is claimed as a regulator.** Donor halves
cover ~17% of the screen, median per-axis replication rho is ~0.32, and no module survived
its own pre-specified test.

---

## 8. What is and is not claimed

**Claimed.**
- Connectivity scoring makes 45 direction-correct gene × axis × condition recoveries
  (25 distinct gene × axis pairs, 17 distinct genes) across 11 of 12 benchmarked axes,
  covering all 8 live powered axes, and is the most reproducible of three methods across donor-disjoint
  halves in all three activation states (median rho 0.322 / 0.324 / 0.291).
- The live axes have an effective dimensionality of ~2.4, not 8.
- Removing the dictionary's dominant shared component splits the axes three ways, and the
  split reproduces under two unrelated definitions of that component on **five of seven**
  axes. The γ-chain improvement (IL-7, IL-15, IL-2) and the IL-12/IL-27 collapse agree
  under both; the IFN-γ and IL-10 disagreements are **unexplained**, and neither PC2
  loading nor per-axis variance explained predicts which way an axis goes.
  **(Post-hoc.)**
- Activation state determines which axes are scoreable at all: the γ-chain axes are below
  the gate at rest and clear it only after stimulation (median Δ log₁₀ lift +1.31 against
  −0.44 for interferons, IFN-β excepted).
- The TNF-α null is a direction mismatch between the gold standard and the signature's own
  up/down structure (0.25, 25th percentile).
- Breadth is a usable selectivity diagnostic with a measured reference distribution (2.3%
  median, 95th percentile 16–17%).

**Not claimed anywhere in this report.**
- **No novel regulators.** The shortlist is exploratory.
- **Not eight independent axes.** Withdrawn in §2.
- **Not the heparan-sulfate module.** It failed its own pre-specified test.
- **Not the TYK2/IL-10 reversal.** Withdrawn in §7.2.

---

## 9. Limitations

1. **Donor-half coverage.** The replication split carries ~17% of the screen's knockdowns
   (1,060–1,125 of 6,029–6,388). Single-gene calls are not supported by it.
2. **Guide-level replication was cut.** `GWCD4i.DE_stats.by_guide.h5mu` (27.4 GB) was not
   downloaded. Off-target control rests on `distal_offtarget_flag` and
   `neighboring_gene_KD` only.
3. **One donor pairing of three** was used for the split.
4. **Paracrine context, not cell type.** The dictionary is a preprint and has not been
   peer reviewed. But the join itself is CD4 against CD4 — the signatures are the CD4
   memory T cell response (§1.1), not a bulk PBMC response — so cell-type mismatch is
   *not* the residual risk. The residual risk is **paracrine context**: the dictionary's
   CD4 cells sit in PBMC culture, where their response to a cytokine includes secondary
   signalling from monocytes, B and NK cells responding to the same cytokine, whereas the
   screen's sorted CD4 cells under CRISPRi have none. A signature may therefore contain
   genes driven by a relay the screen cannot reproduce, which would attenuate recovery on
   exactly those axes whose PBMC response is most indirect. §5 argues this is a live
   alternative account of the TNF-α null.
5. **TGF-β1 cannot be scored** — no TGF axis exists among the dictionary's 87.
6. **Three axes are underpowered** (IL-4, IL-21, IL-6; two usable suppressors each) and are
   excluded from every headline number.
7. **Section 3 is post-hoc throughout** and should be read as hypothesis-generating. It
   replicates under a second definition on five of seven axes, two disagreements remain
   unexplained, and there is no validated rule for predicting which axes benefit from the
   removal and which are destroyed by it.
8. **IL-2 and IL-15 are near-duplicates** (score rho 0.93–0.96) and are counted once.

---

## 10. Figures and tables

| figure | content | source |
|---|---|---|
| Fig 1 | study schematic: sources, scoring, the three evaluation arms, and the two pre-specified gates; the post-hoc arm drawn dashed | 05_figures.py --fig1 |
| Fig 2 | AUPRC lift per method × cytokine × condition, underpowered axes marked | 05_figures.py @ef45d6b |
| Fig 3 | specificity matrices | 05_figures.py @ef45d6b |
| Fig 4 | donor-half replication, exemplar IFN-γ at Stim8hr | 05_figures.py @421be49 |
| Fig 5 | non-canonical regulator heatmap — the module that failed its test | 05_figures.py @6cb85b9 |
| Fig 6 | recovery against activation state, lift and AUPRC panels | 05_figures.py @6cb85b9 |
| Fig 7 | signature collinearity and recovery after shared-component removal **(post-hoc)** | 05_figures.py @46f1967 |

| table | content |
|---|---|
| T1 | `gate_live_axes.csv` — the power and signal gates, with underpowered flags |
| T2 | `recovery.csv` — AUPRC, baseline, precision@20, median percentile rank, per method |
| T3 | `collinearity_isg_removed_recovery.csv` + `robust_pc1_and_sizes.csv` — the three-way split with retained sizes |

Full result narratives, in order of production: `notes/prespecified_rules.md`,
`notes/missing_gold_genes.md`, `notes/expected_gold_coverage.md`,
`notes/real_data_run_log.md`, `notes/results_checkpoint2.md`, `notes/hs_prespec.md`,
`notes/results_final.md`, `notes/results_round2.md`, `notes/results_round3.md`,
`notes/results_round4.md`.

---

## 11. On pre-specification

The project's clearest methodological result is not any of the numbers above.

Figure 5 showed seven heparan-sulfate biosynthesis genes lighting up together across the
cytokine panel — the whole pathway, precursors through sulfation. It looked like a
discovery, and it was the most interesting thing in the study.

Before extracting a single HS score, we split the dictionary's cytokines into documented
heparin/HS binders and the rest, from the literature with citations, fixed a six-step test
with its falsification criteria, and committed the lot — including a disclosure that
Fig 5 had already been seen and exactly what was visible in it [notes/hs_prespec.md
@784add6].

The module then failed that test: significant in 1 of 3 conditions against a bar of 2 of 3.

Had the criterion been written after the results, "significant at rest, with coherent
pathway structure and a 1-in-1000 matched-null result" would have been an easy and
entirely defensible paper. The pre-specification is the only reason it is reported as a
negative. **Fig 5 looked like a discovery and did not survive its own test** — and the
same discipline is what forced the withdrawal of the eight-axes claim (§2) and of the
TYK2/IL-10 reversal (§7.2), and what keeps §3, which happens to be the project's best
result, labelled post-hoc.
