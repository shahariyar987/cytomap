"""Edit paths and names here after running 01_audit.py.

CYTOMAP_DATA and CYTOMAP_RES override the data and results folders, which is how the
Colab notebooks point at /content/data without editing this file.
"""
import os
from pathlib import Path

ROOT = Path(__file__).parent
DATA = Path(os.environ.get("CYTOMAP_DATA", ROOT / "data"))
RES = Path(os.environ.get("CYTOMAP_RES", ROOT / "results"))
RES.mkdir(parents=True, exist_ok=True)

# --- Perturb-seq screen (Zhu, Dann et al., Cell 2026) --------------------------
DE_MAIN = DATA / "GWCD4i.DE_stats.h5ad"
DE_DONORS = DATA / "GWCD4i.DE_stats.by_donors.h5mu"
DE_GUIDES = DATA / "GWCD4i.DE_stats.by_guide.h5mu"
CONDITIONS = ["Rest", "Stim8hr", "Stim48hr"]
COND_COL = "culture_condition"
KD_COL = "target_contrast_gene_name"
LAYER = "zscore"                      # alternative: "log_fc"
FILTER_ONTARGET = True                # keep knockdowns with significant on-target knockdown
EXCLUDE_FLAGS = ["distal_offtarget_flag", "neighboring_gene_KD"]

# --- Human Cytokine Dictionary (Oesinghaus et al., 2025; Parse Biosciences) ------
DEG_CSV = DATA / "DEGs.csv"
# Logical name -> candidate column names (first match wins; check 01_audit output)
DEG_COLS = {
    "cytokine": ["cytokine", "perturbation", "treatment", "condition"],
    "cell_type": ["cell_type", "celltype", "cell_type_annotation"],
    "gene": ["gene", "gene_name", "names", "gene_symbol"],
    "lfc": ["log2FoldChange", "log2fc", "logfoldchanges", "logFC", "lfc"],
    "padj": ["padj", "adj_p_value", "pvals_adj", "FDR", "p_adj"],
}
CELL_TYPE = "CD4 Memory"              # primary; check exact label in audit (also try "CD4 Naive")
SIG_PADJ, SIG_LFC, SIG_TOPK, SIG_MIN = 0.05, 0.25, 150, 15

# --- Gold standard ---------------------------------------------------------------
GOLD = ROOT / "gold_standard.csv"

# --- Analysis --------------------------------------------------------------------
METHODS = ["connectivity", "correlation", "ridge"]
N_PERM = 100
Q_MAX = 0.10
SEED = 0
