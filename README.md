# CytoMap — genetic requirements of cytokine responsiveness

Scores ~11,000 CRISPRi knockdowns in primary human CD4+ T cells (Zhu, Dann et al.,
*Cell* 2026) against CD4 cytokine response signatures from the Human Cytokine Dictionary
(Oesinghaus et al., 2025). Ground truth is each cytokine's own signalling machinery:
receptors, JAKs and STATs should **suppress** the response when knocked down, and known
brakes (SOCS1, CISH, PTPN2, SMAD7, TNFAIP3) should **enhance** it. See `gold_standard.csv`.

Negative score = the knockdown suppresses that cytokine's program. Positive = it enhances it.

## Where to run it

Colab with Google Drive as the archive. The raw files are downloaded **once**; after that
every session reads ~1–4 GB of reduced matrices instead of 20 GB of HDF5.

1. Upload `cytomap_starter.zip` to Drive at `MyDrive/cytomap/`.
2. Run `notebooks/01_setup_colab.ipynb` once (1–3 hours, mostly downloading).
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
```

`02b_reduce.py` keeps the signature genes plus a random pool of 6,000 more (the pool the
permutation null draws from) and stores each row's mean and sd computed on the **full**
gene axis, so connectivity scores are identical to the full-matrix result. Pass
`--all-genes` to keep every gene at roughly three times the size.

## Figures

`05_figures.py` writes `results/figures/fig{2..5}` as both `.png` (drafts) and
`.pdf` (camera-ready). Fig 1, the study schematic, is drawn by hand in draw.io.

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

- `tests/test_synthetic.py` — scoring and evaluation maths on planted effects. Seconds, no data.
- `tests/test_pipeline.py` — builds fake `.h5ad`/`.h5mu`/`DEGs.csv` with the published field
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
