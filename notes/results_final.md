# Full-pipeline results, both data sources present

Run 24 Dec, after `GWCD4i.DE_stats.by_donors.h5mu` finished downloading
(16,866,278,447 bytes, byte-exact against the S3 `Content-Length`).

Tables only. No interpretation here beyond what is needed to say what a number means.

## Scope of the donor split

`by_donors.h5mu` carries six modalities, named `<donorA>_<donorB>`: every pairing of
the four donors. `disjoint_donor_pairs` takes the first donor-disjoint pairing,
**CE0006864+CE0008162 vs CE0008678+CE0010866**. Two further disjoint pairings exist
(6864+8678 vs 8162+10866, and 6864+10866 vs 8162+8678) and are **not** used; the
pipeline pre-specifies one split.

The halves are much smaller than the full data, because the per-donor-pair DE stats
only cover knockdowns with enough cells in those two donors:

| source   | Rest | Stim8hr | Stim48hr |
|----------|------|---------|----------|
| full     | 6029 | 6264    | 6388     |
| donorsA  | 1060 | 1125    | 1115     |
| donorsB  | 1060 | 1125    | 1115     |

Both halves carry identical counts, so replication is measured on a matched set.
**Everything downstream of the donor split - replication and all regulator calls -
therefore covers ~1,055-1,116 knockdowns, about 17% of the screen.** The benchmark
(recovery, specificity, the gate) is unaffected; it runs on `full`.

9,138 of the 9,147 reduced genes are present in the donor modalities.

## Donor-half replication (connectivity, donorsA vs donorsB)

Spearman over all knockdowns in the half, per axis; Jaccard of the top-50 blockers.

| cytokine  | rho Rest | rho Stim8hr | rho Stim48hr | J Rest | J Stim8hr | J Stim48hr |
|-----------|----------|-------------|--------------|--------|-----------|------------|
| IFN-beta  | 0.320 | 0.408 | 0.307 | 0.111 | 0.163 | 0.064 |
| IFN-gamma | 0.351 | 0.430 | 0.278 | 0.149 | 0.149 | 0.064 |
| IL-10     | 0.316 | 0.382 | 0.293 | 0.149 | 0.190 | 0.176 |
| IL-12     | 0.307 | 0.391 | 0.274 | 0.099 | 0.124 | 0.064 |
| IL-15     | 0.340 | 0.394 | 0.291 | 0.163 | 0.149 | 0.064 |
| IL-2      | 0.374 | 0.392 | 0.277 | 0.149 | 0.163 | 0.087 |
| IL-21     | 0.350 | 0.382 | 0.414 | 0.163 | 0.149 | 0.136 |
| IL-27     | 0.320 | 0.404 | 0.230 | 0.124 | 0.124 | 0.087 |
| IL-4      | 0.355 | 0.287 | 0.285 | 0.099 | 0.149 | 0.111 |
| IL-6      | 0.328 | 0.258 | 0.351 | 0.124 | 0.149 | 0.111 |
| IL-7      | 0.420 | 0.367 | 0.405 | 0.149 | 0.136 | 0.163 |
| TNF-alpha | 0.273 | 0.360 | 0.361 | 0.111 | 0.190 | 0.136 |

TGF-beta1 has no row: the Human Cytokine Dictionary contains no TGF-beta axis.

Medians over all 85 scored axes, by method:

| method       | rho Rest | rho Stim8hr | rho Stim48hr | J Rest | J Stim8hr | J Stim48hr |
|--------------|----------|-------------|--------------|--------|-----------|------------|
| connectivity | 0.322 | 0.324 | 0.291 | 0.099 | 0.136 | 0.099 |
| correlation  | 0.293 | 0.256 | 0.272 | 0.075 | 0.099 | 0.075 |
| ridge        | 0.250 | 0.250 | 0.243 | 0.075 | 0.064 | 0.075 |

Connectivity replicates best on both measures in every condition. Across all 85 axes
and 3 conditions the connectivity rho ranges 0.077-0.530.

## Gold-standard recovery among the robust regulator calls

`call_regulators` keeps a knockdown that is significant in `full` (q < 0.1) and carries
the same sign in both donor halves. Of 54,410 such calls, **45 are gold genes acting in
the direction the gold standard predicts**, spread over 11 of the 12 scorable axes:

- IFN-beta: IFNAR1 (all 3 conditions), STAT2 (Rest, Stim8hr), TYK2 (Rest, Stim48hr), STAT1 (Stim8hr)
- IFN-gamma: IRF1 (all 3), IFNGR1, IFNGR2, JAK2, STAT1 (Stim8hr), PTPN2 enhances (Rest, Stim8hr)
- IL-4: STAT6 and IL4R (Stim8hr, Stim48hr)
- IL-10, IL-6, IL-21: STAT3 (all 3 conditions each)
- IL-21: IL21R (Stim8hr, Stim48hr)
- IL-7: STAT5B (all 3), STAT5A (Stim48hr)
- IL-2, IL-15: IL2RB (Stim48hr); IL-2 PTPN2 enhances (Rest, Stim8hr)
- IL-12: TYK2 (Rest, Stim48hr), JAK2 (Stim8hr)
- IL-27: STAT1 (Stim8hr), SOCS3 enhances (Stim8hr)

PTPN2 and SOCS3 are brakes and they enhance, which is the direction the gold standard
assigns them. This is a positive control passing, not a result.

**11 calls run against the assigned direction** and are reported, not suppressed:

| cytokine | knockdown | effect | score | q | condition |
|---|---|---|---|---|---|
| IL-10 | TYK2 | enhances | +16.05 | 1.0e-5 | Rest |
| IL-10 | TYK2 | enhances | +14.49 | 1.9e-5 | Stim48hr |
| IL-15 | STAT5B | enhances | +7.44 | 9.0e-6 | Rest |
| IL-2  | STAT5B | enhances | +6.70 | 9.0e-6 | Rest |
| IL-15 | STAT5A | enhances | +3.99 | 8.0e-4 | Stim48hr |
| IL-2  | STAT5A | enhances | +3.89 | 1.5e-3 | Stim48hr |
| IL-27 | STAT3 | enhances | +2.23 | 0.056 | Rest |
| IL-27 | STAT3 | enhances | +4.67 | 6.5e-5 | Stim8hr |
| IL-27 | STAT3 | enhances | +5.24 | 2.5e-4 | Stim48hr |
| TNF-alpha | TRADD | enhances | +3.80 | 0.010 | Stim8hr |
| TNF-alpha | RELA | enhances | +3.25 | 0.025 | Stim8hr |

## Non-canonical regulators - the count, and why it is not yet a result

The count as the pipeline defines it:

| stage | calls | distinct genes |
|---|---|---|
| possible (1835 kd x 85 axes x 3 conditions) | 467,925 | 1,835 |
| q < 0.1 and sign-concordant in both donor halves | 54,410 (11.6%) | 1,835 |
| and not gold for that axis, and \|specificity_z\| > 2 | 11,515 | 1,797 |
| and not gold for ANY axis (corrected, below) | **11,274** | **1,769** |

**One definition bug was found and fixed here.** `gold_role` is evaluated per cytokine,
so STAT2 - gold for IFN-beta - carried an empty role on the IL-12 axis and was called
"non-canonical" there. Fig 5 then drew that gene's whole row, including its IFN-beta
cell, so the figure titled *non-canonical regulators* had STAT2, IFNAR1, IFNGR1,
IFNGR2, TYK2, IRF1 and STAT5B as rows. `04_evaluate.py` now excludes any gene that is
gold anywhere, in either direction. That removed 241 calls and 28 genes, and Fig 5 is
now free of gold-standard machinery.

**The remaining count is still not selective, and should not be reported as a
discovery count.** 1,769 of the 1,835 testable knockdowns (96%) appear. The reason is
structural: `specificity_z` is a z-score across the 85 axes *within* each knockdown, so
about 4.6% of axes - 3.9 of 85 - exceed |z| > 2 for essentially every gene regardless of
signal. The observed median is 5 calls per gene. The threshold picks each gene's own
most extreme axes; it does not pick genes.

Requiring the same gene-cytokine pair in more than one condition is one way to make it
select, and is reported here as an option, **not applied**:

| requirement | gene-cytokine pairs | distinct genes |
|---|---|---|
| called in >= 1 condition (current) | 11,274 | 1,769 |
| called in >= 2 of 3 conditions | 991 | 498 |
| called in all 3 conditions | 131 | 77 |

This is a threshold that was never pre-specified, so the choice belongs to the user.
Changing it after seeing the scores is exactly what the frozen-gold-standard rule
exists to prevent, and the same caution applies here.

## Figures

Fig 4 and Fig 5 are now rendered. Two fixes were needed for Fig 4:
- the exemplar panel showed **Noggin**, the best-replicating of all 85 dictionary
  axes, which is not an axis any claim rests on. It now picks the best-replicating
  *gold* axis (IFN-gamma, Stim8hr, rho 0.43).
- 87 cytokine names on one y axis were an unreadable smear. Only the 12 gold axes are
  named now, with leader lines where rank-adjacent labels would collide, and those
  points carry an outlined marker so identity is not label-only.

## Still open for the user

1. `well_biased` is set on 10.4% of the dictionary rows feeding signatures. No filter
   applied; none is pre-specified. A sensitivity re-run costs ~2.5 min.
2. The non-canonical threshold above.
3. Two further donor-disjoint pairings are unused.
4. The enhancer (`mimic`) direction still cannot support an AUPRC claim: 1-3 genes per
   set, only IL-2 reaching MIN_GOLD.
5. Under a genuine Fallback A there is still no labelled benchmark of the same kind.
