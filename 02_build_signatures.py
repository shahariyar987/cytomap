"""Build CD4 cytokine response signatures restricted to genes measured in the screen.
Output: results/signatures.pkl and results/signature_sizes.csv

    python 02_build_signatures.py              # primary: Human Cytokine Dictionary
    python 02_build_signatures.py --fallback   # Fallback A: the screen's own signatures

Fallback A is the day-5 no-go branch (see CLAUDE.md). It drops the dictionary and scores
against the screen's own Th1/Th2 polarization and CD4 aging DE tables instead, reporting
the work as a method benchmark. Everything downstream of this script is unchanged: the
adapter returns the same structure, so 02b/03/04/05 run untouched."""
import pickle
import sys

import pandas as pd

import config as C
from cytomap.core import build_signatures
from cytomap.io import build_signatures_from_suppl, load_deg_table, read_obs_var

FALLBACK = "--fallback" in sys.argv

_, var = read_obs_var(str(C.DE_MAIN))
universe = set(var["gene_name"].astype(str)) if "gene_name" in var else set(var.index.astype(str))
print("screen gene universe:", len(universe))

if FALLBACK:
    tables = [p for p in C.SUPPL_TABLES if p.exists()]
    missing = [p.name for p in C.SUPPL_TABLES if not p.exists()]
    if missing:
        print("missing suppl tables:", missing)
    if not tables:
        sys.exit("Fallback A needs at least one table in data/suppl/")
    print("FALLBACK A - signatures from:", [p.name for p in tables])
    sigs = build_signatures_from_suppl(tables, universe, C.SIG_PADJ, C.SUPPL_LFC,
                                       C.SIG_TOPK, C.SIG_MIN)
else:
    deg, cols = load_deg_table(str(C.DEG_CSV), C, cell_types=[C.CELL_TYPE])
    print("rows for", C.CELL_TYPE, ":", len(deg))
    sigs = build_signatures(deg, cols, C.CELL_TYPE, universe, C.SIG_PADJ, C.SIG_LFC,
                            C.SIG_TOPK, C.SIG_MIN)

if not sigs:
    raise SystemExit(
        f"No signatures built. Nothing passed the thresholds for cell type "
        f"{C.CELL_TYPE!r}.\nCheck that this label exists in the source table -- "
        f"01_audit.py prints every cell type it contains.")
sizes = pd.DataFrame([{"cytokine": k, "n_up": len(v["up"]), "n_down": len(v["down"])}
                      for k, v in sigs.items()]).sort_values("n_up", ascending=False)
print(sizes.to_string(index=False))
sizes.to_csv(C.RES / "signature_sizes.csv", index=False)
with open(C.RES / "signatures.pkl", "wb") as f:
    pickle.dump(sigs, f)
