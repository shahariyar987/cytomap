# Checkpoint 2 results — primary path, 24 Dec

Tables only. No interpretation, per the planning decisions.

Run: `01_audit.py` -> `02_build_signatures.py` -> `02b_reduce.py` -> `03_score.py` ->
`04_evaluate.py` -> `05_figures.py`, against the real
`GWCD4i.DE_stats.h5ad` (16,786,240,107 bytes, byte-exact) and `DEGs.csv` (3,348,116,106
bytes). Total compute: about 2.5 minutes, of which `03_score.py` is 1m56s.

## Inputs as they actually are

- 87 cytokine axes built from `CD4_Memory_T_cell`; signatures capped at 150 up / 150 down.
- 12 of the 13 gold axes map to dictionary names through the existing alias table, with
  **no new aliases needed**. **TGF-beta1 has no signature: the Human Cytokine Dictionary
  contains no TGF-beta at all.** That axis cannot be scored on the primary path.
- Knockdowns surviving QC: 6,029 (Rest) / 6,264 (Stim8hr) / 6,388 (Stim48hr).
- `well_biased` is set on 10.4% of the CD4_Memory_T_cell rows that pass SIG_PADJ and
  SIG_LFC. **No filter was applied**, because none is specified in config.py or in the
  pre-specified rules. A sensitivity re-run costs about 2.5 minutes.

## GATE — `results/tables/gate_live_axes.csv`, powered axes

AUPRC lift over the random baseline, connectivity method, suppressor direction.
`live_in` counts conditions above 3x.

| cytokine | Rest | Stim8hr | Stim48hr | live in | n gold |
|---|---|---|---|---|---|
| IFN-beta | 730.2 | 979.0 | 1028.6 | 3/3 | 5 |
| IL-7 | 3.0 | 25.5 | 805.2 | 3/3 | 3 |
| IL-12 | 205.3 | 106.0 | 258.1 | 3/3 | 5 |
| IFN-gamma | 815.5 | 670.5 | 76.5 | 3/3 | 5 |
| IL-27 | 68.4 | 232.7 | 29.1 | 3/3 | 4 |
| IL-10 | 1.5 | 10.2 | 58.0 | 2/3 | 4 |
| IL-15 | 0.8 | 2.5 | 16.5 | 1/3 | 3 |
| IL-2 | 0.8 | 1.5 | 11.9 | 1/3 | 4 |
| TNF-alpha | 0.9 | 1.0 | 1.1 | 0/3 | 7 |

**8 of 9 powered axes are live in at least one condition. The gate needed 3. GO.**

TGF-beta1 is absent (no signature) and so does not appear.

## Underpowered axes — reported, excluded from headline claims

| cytokine | Rest | Stim8hr | Stim48hr | n gold |
|---|---|---|---|---|
| IL-4 | 4.3 | **3132.0** | 818.8 | 2 |
| IL-21 | 383.9 | 425.2 | 40.8 | 2 |
| IL-6 | 12.8 | 224.4 | 399.8 | 2 |

The IL-4 value at Stim8hr is an AUPRC of exactly 1.000: **STAT6 is the single strongest
blocker of the IL-4 response program out of all 6,264 knockdowns, and IL4R is second**
(scores -14.1 and -11.1). It is a real result, but the lift of 3132x is arithmetic: with
2 gold genes in 6,264 the random baseline is 0.00032, so lift is not comparable across
axes with different gold-set sizes. This is why Fig 2 marks these axes.

## Specificity diagonal — median percentile rank of each axis's own gold set

Genes unique to one gold set only. Lower = more specific. NaN = that axis had no unique
gold gene surviving QC in that condition.

| cytokine | Rest | Stim8hr | Stim48hr |
|---|---|---|---|
| IFN-beta | 0.001 | 0.000 | 0.000 |
| IFN-gamma | 0.001 | 0.000 | 0.063 |
| IL-4 * | 0.170 | 0.000 | 0.012 |
| IL-21 * | 0.001 | 0.001 | 0.011 |
| IL-27 | 0.004 | — | — |
| IL-2 | 0.629 | 0.712 | 0.162 |
| IL-10 | 0.583 | 0.315 | 0.447 |
| IL-12 | 0.391 | 0.323 | 0.430 |
| TNF-alpha | 0.628 | 0.825 | 0.649 |
| IL-7 | — | 0.897 | — |

\* underpowered.

Note that the two metrics disagree for IL-12 and IL-7: both clear the lift gate
comfortably while sitting mid-table on specificity. They measure different things — lift
uses every gold gene present, specificity uses only genes unique to one gold set — and
the disagreement is a result to report, not a discrepancy to reconcile.

## Still outstanding

- **Donor-half replication** and **non-canonical regulator counts** both require
  `GWCD4i.DE_stats.by_donors.h5mu`, which was still downloading when this was written.
  Figs 4 and 5 self-skip until then. Re-run `02b_reduce.py`, `03_score.py`,
  `04_evaluate.py`, `05_figures.py` once it lands; nothing else changes.
