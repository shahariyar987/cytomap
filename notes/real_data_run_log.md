# Real-data run log

## Checkpoint 1 — `01_audit.py`, 24 Dec

The main DE file downloaded byte-exact (16,786,240,107 bytes, matching the S3
`Content-Length`). Two earlier connection resets were recovered by byte-range resume;
the final attempt completed in one pass.

**Every field name in `config.py` was already correct.** Nothing needed fixing, which is
not what CLAUDE.md expected ("Expect at least one name to differ"). Verified against the
real file:

| config field | value | status |
|---|---|---|
| `KD_COL` | `target_contrast_gene_name` | present |
| `COND_COL` | `culture_condition` | present |
| `CONDITIONS` | Rest / Stim8hr / Stim48hr | present, 11,287 / 11,415 / 11,281 rows |
| `LAYER` | `zscore` | present among 6 layers |
| `EXCLUDE_FLAGS` | `distal_offtarget_flag`, `neighboring_gene_KD` | both present |
| gene names | `var/gene_name` | present, 10,282 genes |

Layers are each (33,983 x 10,282) **float64**, not float32 — 2.8 GB per layer on disk.
One condition converts to ~0.26 GB as float32 after QC filtering, so memory is a
non-issue.

`Gold genes NOT in screen: ['IL2RG', 'JAK1', 'JAK3', 'TGFBR1']` — exactly the prediction
in `notes/expected_gold_coverage.md`, computed beforehand from metadata. That agreement
is the real check that the loaders read the file the way the metadata describes it.

**Verdict: nothing contradicts `config.py`; proceed.**

## Fallback A rehearsal

With `DEGs.csv` still downloading, the whole pipeline was run on the fallback signature
source into a separate `results_rehearsal/` directory, purely to exercise every real-data
code path. Timings on this machine (a laptop, 15 GB RAM):

| step | time |
|---|---|
| `01_audit.py` | 5 s |
| `02_build_signatures.py --fallback` | 4 s |
| `02b_reduce.py` | 16 s |
| `03_score.py` (3 conditions x 3 methods + 100 permutations) | 12 s |
| `04_evaluate.py` | 2 s |

So a full primary run is a couple of minutes, not a working day. The 6,539-gene reduced
`.npz` set is 0.23 GB total.

**The rehearsal found three real bugs** that no fixture test could have caught, because
the fixtures are built with the same assumptions the code makes. See commit `ef45d6b`.
The worst was `02b_reduce.py` applying Rest's surviving-knockdown set to the other two
conditions and skipping their QC entirely — the three activation states were not the
same analysis, which is the one comparison this project exists to make.

## Open question for the report, not resolved here

Under a genuine Fallback A there is **no labelled benchmark of the same kind**. The gold
standard is cytokine-keyed and frozen; the fallback axes are Th1/Th2 polarization and
aging. `04_evaluate.py` therefore reports no recovery, correctly. CLAUDE.md says to
"report it as a method benchmark", but what plays the role of ground truth in that
branch is not specified — most likely the screen's own published Th1/Th2 regulators,
which would need a second, separately frozen label file. **This needs a decision before
Fallback A could be used as more than a plumbing test**, and it is not a decision to
make after seeing scores.
