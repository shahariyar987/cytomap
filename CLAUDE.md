# CytoMap — working brief

Read this before changing anything. It is the context a fresh session needs.

## What this project is

A Data Mining course research project, ~15 working days, one person, no lab.

**Question:** which gene knockdowns block, mimic or tune each cytokine's *response*
program in primary human CD4+ T cells, and how does that change with activation state?

**Method:** join two public datasets that nobody has joined before.
- Zhu, Dann et al., *Cell* 2026 — genome-scale CRISPRi Perturb-seq, 22M primary CD4+
  T cells, 12,748 knockdowns, 4 donors, 3 states (Rest / Stim8hr / Stim48hr).
- Oesinghaus et al., 2025 — Human Cytokine Dictionary, 9.7M PBMCs, 90 cytokines,
  12 donors, 24 h. Still a preprint; say so in the report.

**The gap:** the screen's own paper mapped regulators of cytokine *production*. Nobody
has scored its knockdowns against cytokine *response* signatures.

**Why it is checkable:** each cytokine's own receptor, JAKs and STATs must suppress its
response when knocked down, and known brakes (SOCS1, CISH, PTPN2, SMAD7, TNFAIP3) must
strengthen it. That is `gold_standard.csv` — labelled ground truth, in both directions.

## Run order

```
pip install -r requirements.txt
python tests/test_pipeline.py      # fake data through all 6 scripts; run this FIRST
bash 00_download.sh                # ~12-20 GB; ONLY_MAIN=1 fetches just the main file
python 01_audit.py                 # <- the checkpoint, see below
python 02_build_signatures.py
python 02b_reduce.py               # compact .npz; run once, then archive it
python 03_score.py
python 04_evaluate.py
python 05_figures.py
```

Paths come from `config.py`, or from `CYTOMAP_DATA` / `CYTOMAP_RES` env vars.

## The two checkpoints

**After `01_audit.py` (day 2).** The loaders in `cytomap/io.py` were written from the
authors' published field description and have never touched the real files. Expect at
least one name to differ. Read the audit output, fix the name in `config.py`, rerun.
**Fix `config.py`, not `io.py`.** Also confirm the gold-standard genes are present with
significant on-target knockdown; drop any cytokine whose genes are missing.

**After the first `04_evaluate.py` (day 5).** Read `results/tables/gate_live_axes.csv`.
Three or more cytokine axes above 3x the random baseline means carry on. Fewer means
switch to Fallback A: drop the dictionary, score against the screen's own Th1/Th2 and
aging signatures, and report it as a method benchmark with the context mismatch as the
finding. Decide on day 5, not in week 3.

## Things that are easy to get wrong

- **`in_gold_set` is direction-aware.** A knockdown counts as known only if it acts the
  way the gold standard says: a suppressor that suppresses, or a brake that enhances.
  Without this every SOCS/CISH gene lands in the "novel regulator" column. This bug was
  already found and fixed once; `tests/test_pipeline.py` asserts against it.
- **Replicate across donor-disjoint halves, never random halves of cells.** Shared clones
  make random cell halves look reproducible.
- **Freeze `gold_standard.csv` before scoring** and do not touch it after seeing results.
- **`mu` and `sd` in the reduced .npz are computed on the full gene axis.** Do not
  recompute them from the gene subset; the scores would shift.
- **IL-4 is expected to be weak.** The screen's authors report weak IL4 effects, likely
  paracrine signalling in pooled culture. A dead axis is a finding, not a failure.
- **Weak axes get reported, not deleted.**

## Deliverables

8-10 page report, 5 figures, 3 tables, this repo, slides. The full plan — schedule,
gates, risk register, evaluation metrics, report outline — is in the project doc the
user has; ask them for it rather than inventing a different plan.

## Style

Summary matrices only, never single cells. Python with numpy/pandas/h5py/scikit-learn.
No deep learning: linear baselines match deep models on perturbation prediction
(Ahlmann-Eltze et al., Nat Methods 2025), and interpretability is the point here.
