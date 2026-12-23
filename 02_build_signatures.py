"""Build CD4 cytokine response signatures restricted to genes measured in the screen.
Output: results/signatures.pkl and results/signature_sizes.csv"""
import pickle

import pandas as pd

import config as C
from cytomap.core import build_signatures
from cytomap.io import load_deg_table, read_obs_var

_, var = read_obs_var(str(C.DE_MAIN))
universe = set(var["gene_name"].astype(str)) if "gene_name" in var else set(var.index.astype(str))

deg, cols = load_deg_table(str(C.DEG_CSV), C, cell_types=[C.CELL_TYPE])
print("rows for", C.CELL_TYPE, ":", len(deg))
sigs = build_signatures(deg, cols, C.CELL_TYPE, universe, C.SIG_PADJ, C.SIG_LFC, C.SIG_TOPK, C.SIG_MIN)

sizes = pd.DataFrame([{"cytokine": k, "n_up": len(v["up"]), "n_down": len(v["down"])}
                      for k, v in sigs.items()]).sort_values("n_up", ascending=False)
print(sizes.to_string(index=False))
sizes.to_csv(C.RES / "signature_sizes.csv", index=False)
with open(C.RES / "signatures.pkl", "wb") as f:
    pickle.dump(sigs, f)
