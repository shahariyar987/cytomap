"""Week 1 go/no-go audit. Prints structure of every input and checks the gold-standard
genes are knocked down in the screen. Outputs: results/audit_*.csv"""
import pandas as pd

import config as C
from cytomap import load_gold
from cytomap.io import read_obs_var, list_modalities

pd.set_option("display.width", 200)
C.RES.mkdir(parents=True, exist_ok=True)

# 1. Screen
obs, var = read_obs_var(str(C.DE_MAIN))
print("DE obs columns:", list(obs.columns))
print("n genes measured:", var.shape[0])
print(obs[C.COND_COL].value_counts())
obs.to_csv(C.RES / "audit_de_obs.csv.gz")

# 2. Gold genes in the screen?
block, mimic = load_gold(C.GOLD)
gold_genes = sorted({g for d in (block, mimic) for v in d.values() for g in v})
sub = obs[obs[C.KD_COL].isin(gold_genes)]
cols = [c for c in [C.KD_COL, C.COND_COL, "ontarget_significant", "ontarget_effect_size",
                    "n_cells_target", "n_total_de_genes", "donor_correlation_all_mean"] if c in sub]
tab = sub[cols].sort_values([C.KD_COL, C.COND_COL])
print(tab.to_string())
tab.to_csv(C.RES / "audit_gold_in_screen.csv", index=False)
missing = sorted(set(gold_genes) - set(obs[C.KD_COL]))
print("Gold genes NOT in screen:", missing)

# 3. Split files
for p in (C.DE_DONORS, C.DE_GUIDES):
    if not p.exists():
        print(p.name, ": not present")
        continue
    try:
        print(p.name, "modalities:", list_modalities(str(p)))
    except OSError as e:
        # A download still in flight leaves a valid-looking but truncated HDF5 file.
        print(f"{p.name}: cannot be read yet ({type(e).__name__}); "
              f"{p.stat().st_size / 1e9:.2f} GB on disk. Re-run when the download finishes.")

# 4. Cytokine Dictionary DEGs.csv
if not C.DEG_CSV.exists():
    print(f"\n[4] SKIPPED: {C.DEG_CSV} not present yet.")
    print("    The screen audit above is complete and independent of it.")
    print("    Re-run this script once DEGs.csv has landed, or use --fallback in step 02.")
    raise SystemExit(0)
head = pd.read_csv(C.DEG_CSV, nrows=5)
print("DEGs.csv columns:", list(head.columns))
print(head.to_string())
ct_vals, cy_vals = set(), set()
from cytomap.core import detect_col
ct_col = detect_col(head, C.DEG_COLS["cell_type"])
cy_col = detect_col(head, C.DEG_COLS["cytokine"])
for ch in pd.read_csv(C.DEG_CSV, usecols=[ct_col, cy_col], chunksize=2_000_000):
    ct_vals |= set(ch[ct_col].unique()); cy_vals |= set(ch[cy_col].unique())
print("Cell types:", sorted(ct_vals))
print("Cytokines (n=%d):" % len(cy_vals), sorted(cy_vals))
pd.Series(sorted(cy_vals)).to_csv(C.RES / "audit_cytokines.csv", index=False)
