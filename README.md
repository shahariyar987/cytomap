# CytoMap â€” genetic requirements of cytokine responsiveness

Scores ~11,000 CRISPRi knockdowns in primary human CD4+ T cells (Zhu, Dann et al.,
*Cell* 2026) against CD4 cytokine response signatures from the Human Cytokine Dictionary
(Oesinghaus et al., 2025). Ground truth is each cytokine's own signalling machinery:
receptors, JAKs and STATs should **suppress** the response when knocked down, and known
brakes (SOCS1, CISH, PTPN2, SMAD7, TNFAIP3) should **enhance** it. See `gold_standard.csv`.

Negative score = the knockdown suppresses that cytokine's program. Positive = it enhances it.

## Where to run it

Colab with Google Drive as the archive. The raw files are downloaded **once**; after that
every session reads ~1â€“4 GB of reduced matrices instead of 20 GB of HDF5.

1. Upload `cytomap_starter.zip` to Drive at `MyDrive/cytomap/`.
2. Run `notebooks/01_setup_colab.ipynb` once (1â€“3 hours, mostly downloading).
3. Run `notebooks/02_session_colab.ipynb` every day after that (~3 minutes to start).

Locally it is the same scripts; just set the paths in `config.py` or export
`CYTOMAP_DATA` and `CYTOMAP_RES`.

## Run order

```
pip install -r requirements.txt
python tests/test_pipeline.py      # builds fake data, runs all 6 scripts over it
bash 00_download.sh                # or the setup notebook
python 01_audit.py                 # GO/NO-GO: field names, labels, gold genes present
#   -> fix config.py if the audit shows different names, then rerun
python 02_build_signatures.py      # CD4 cytokine signatures
python 02b_reduce.py               # compact .npz; run once, archive to Drive
python 03_score.py                 # 3 methods x 3 conditions + donor/guide splits
python 04_evaluate.py              # recovery, specificity, replication, regulators
python 05_figures.py
python 06_modules.py             # HS / TCR module selectivity (protocol: notes/hs_prespec.md)
python 07_shortlist.py           # ranked non-gold shortlist per live axis
python 08_followups.py           # TNF null, TYK2/IL-10, context-dependence
python 09_collinearity.py        # how independent are the live axes? (answer: 2-4, not 8)
```

`02b_reduce.py` keeps the signature genes plus a random pool of 6,000 more (the pool the
permutation null draws from) and stores each row's mean and sd computed on the **full**
gene axis, so connectivity scores are identical to the full-matrix result. Pass
`--all-genes` to keep every gene at roughly three times the size.

## Figures

`05_figures.py` writes `results/figures/fig{2..5}` as both `.png` (drafts) and
`.pdf` (camera-ready). Fig 1, the study schematic, is generated too: `python 05_figures.py --fig1`.

| Figure | Shows | Reads |
|---|---|---|
| 2 | AUPRC lift per method x cytokine, one panel per condition, log axis, with the 3x live-axis gate marked | `tables/recovery.csv` |
| 3 | Specificity: cytokine ranking x gold set; **dark diagonal = specific** | `tables/specificity_*.csv` |
| 4 | Donor-half scatter plus Spearman per cytokine for every split | `tables/replication.csv`, `scores/` |
| 5 | Top non-canonical regulators x cytokine x condition | `tables/regulators_noncanonical.csv` |

Style lives in `cytomap/viz.py`: three fixed categorical colours (one per
method, never cycled), a single-hue ramp for percentile ranks and a
blue-grey-red diverging ramp for signed scores, all from a palette validated for
colour-vision deficiency. Figures 3 and 5 skip themselves with a message if their
table is missing or empty, so the script never half-fails.

## Tests

- `tests/test_synthetic.py` â€” scoring and evaluation maths on planted effects. Seconds, no data.
- `tests/test_pipeline.py` â€” builds fake `.h5ad`/`.h5mu`/`DEGs.csv` with the published field
  names and runs all six scripts end to end. This is the one that exercises the file
  reading. Run it on Colab once before touching the real data.

## Notes

- The loaders follow the authors' published field description but have not been run on the
  real files. `01_audit.py` exists to expose any mismatch; fix it in `config.py`, not in `io.py`.
- Memory: one condition is about 11k x 10k float32 (~0.45 GB). 16 GB RAM is comfortable.
- Replication uses donor-**disjoint** halves, never random halves of cells: shared clones
  make random halves look reproducible.
- `in_gold_set` in the regulator tables is direction-aware. A known brake whose knockdown
  strengthens a response is *known*, not novel. Without that check every SOCS/CISH gene
  lands in the novel column.

## Fallback A is retired

The day-5 gate passed with **8 powered live axes against a requirement of 3**
(`results/tables/gate_live_axes.csv`). The dictionary join works, so the project stays
on the primary path and Fallback A is not maintained. The code and its tests are kept
(`02_build_signatures.py --fallback`, `cytomap/io.build_signatures_from_suppl`,
`tests/test_fallback_suppl.py`) because they are cheap to keep and they document the
decision, but no result in the report comes from that path and it is not re-run.

## Limitations

- **The 8 live axes are not 8 independent axes.** Their signatures cluster into two
  groups (seven of them in one ISG/STAT1-like group, IL-10 anti-correlated with it);
  the first eigenvalue carries 63% of the variance, the participation ratio is 2.36,
  and 4 components are needed for 90%. Report recovery across **2 signature groups,
  effective dimensionality 2-4**, never "8 independent axes". IL-2 and IL-15 are
  near-duplicates (score rho 0.93-0.96).
- **IL-12 and IL-27 are ISG-dependent.** Removing genes shared with the IFN-beta
  signature costs IL-12 40/77/98% of its lift and IL-27 85/25/93%; IL-27 at Stim48hr
  falls below the gate. They are not independent successes. See
  `notes/results_round3.md`.
- **No module survived its own pre-specified test.** The heparan-sulfate module was
  significant in 1 of 3 conditions against a bar of 2 of 3 (`notes/hs_prespec.md`,
  frozen in commit 784add6). The TCR module is real but global, not cytokine-selective.
- **The IL-10 reversal result is withdrawn.** "TYK2 knockdown enhances IL-10" is ISG
  depletion: IFNAR1 and STAT2, with no IL-10 role, score as high as TYK2 does. IL-10's
  blocker side (STAT3) survives.

- Replication and every regulator call rest on the donor-split halves, which carry
  ~1,055-1,116 knockdowns against 6,029-6,388 in the full data: the per-donor-pair DE
  stats only cover knockdowns with enough cells in two donors. That is ~17% of the
  screen. The benchmark itself (recovery, specificity, the gate) runs on the full data
  and is unaffected.
- One of three available donor-disjoint pairings is used; the pipeline pre-specifies it.
- The non-canonical regulator count is not selective as the threshold stands: 1,769 of
  1,835 testable knockdowns appear, because `specificity_z` is a within-gene z-score
  across 85 axes and ~3.9 axes per gene clear |z| > 2 by construction. See
  `notes/results_final.md` for the per-condition alternatives. Do not quote it as a
  discovery count.

- **No guide-level replication.** `GWCD4i.DE_stats.by_guide.h5mu` (27.4 GB) is not
  downloaded; main + donors already comes to 31.3 GB. Replication is therefore
  donor-disjoint only, which is the stronger of the two tests anyway (shared clones
  inflate within-donor agreement). Off-target control rests on the DE table's own
  `distal_offtarget_flag` and `neighboring_gene_KD`, both applied via
  `config.EXCLUDE_FLAGS`, rather than on comparing two guides against the same gene.
  State this in the report rather than implying two independent guide estimates.
- **Four canonical suppressors are absent from the screen** — IL2RG, JAK1, JAK3, TGFBR1.
  They were designed into the library with correctly placed guides but were recovered in
  only 1–7 cells per guide against a screen-wide median of 234, so no DE contrast exists
  for them. `notes/missing_gold_genes.md` has the evidence. They stay in
  `gold_standard.csv`; `recovery()` reports `n_gold_in_screen` per cytokine.
- **IL6R is knocked down but never on-target significant.** Baseline expression in these
  cells is ~0.02, about 40x below JAK2's. The IL-6 axis rests on IL6ST/gp130, which is
  retained. Same note.
- **Three axes are underpowered** — IL-21, IL-4, IL-6 have two usable suppressors each.
  They are reported, flagged `underpowered`, and excluded from headline claims
  (`config.MIN_GOLD = 3`). See `notes/prespecified_rules.md`.
- **The enhancer direction is not a ranking benchmark.** Every listed enhancer is present
  in the screen, but the sets hold 1–3 genes and only IL-2 reaches `MIN_GOLD`. Report the
  mimic direction as a direction check on named brakes, not as AUPRC.
  `notes/expected_gold_coverage.md` has the counts.
- **~6,000–6,400 knockdowns survive QC per condition**, not the ~11,000 the proposal
  assumed. This roughly doubles every random AUPRC baseline. The 3x live-axis gate is
  **not** relaxed to compensate; the baseline shift is reported instead.

- `slides/` — the 17-slide deck's source files, one HTML section per slide.
  Its figures live in `results/figures/`; see `slides/README.md`.

## What is in this repository, and what is not

Committed: all code, the frozen gold standard, the pre-specification notes, every
result table the report footnotes, every figure, the report and the slides.

Not committed: the ~35 GB of raw downloads (`data/`, fetched by `00_download.sh`)
and the heavy derived matrices (`results/reduced/`, `results/scores/`,
`results/signatures.pkl`), which the scripts regenerate. `.gitignore` names the
script that rebuilds each one. Everything the report cites is here; rerunning the
pipeline needs the downloads.

- `reports/report.md` — the write-up. Every number footnoted to the script and commit
  that produced it.
