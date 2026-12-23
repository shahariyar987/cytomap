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
# Verified against the real DEGs.csv at checkpoint 1 (24 Dec). The published
# description said "CD4 Memory"; the actual label is underscore-separated and
# carries the "_T_cell" suffix. Other CD4 options in the file: CD4_Naive_T_cell,
# CD4_T_cell, Treg.
CELL_TYPE = "CD4_Memory_T_cell"
SIG_PADJ, SIG_LFC, SIG_TOPK, SIG_MIN = 0.05, 0.25, 150, 15

# --- Fallback A inputs (the screen's own signatures; see CLAUDE.md day-5 gate) ---
SUPPL = DATA / "suppl"
# The aging table reports log_fc PER AGE BIN, so its effect sizes are an order of
# magnitude smaller than the Th1/Th2 contrasts (median |log_fc| of its significant
# genes is 0.043). At SIG_LFC = 0.25 only 5 genes survive and the axis is dropped
# entirely. Fallback A therefore uses its own, looser effect-size floor; genes are
# still capped at SIG_TOPK by |lfc|, so the Th1/Th2 axes are unaffected. Fixed on
# day 2 from signature sizes alone, before any score existed.
SUPPL_LFC = 0.10
SUPPL_TABLES = [
    SUPPL / "Th2_Th1_polarization_signature_DE_results_full.suppl_table.csv",
    SUPPL / "CD4T_aging_signature_DE_results_full.suppl_table.csv",
]

# --- Gold standard ---------------------------------------------------------------
GOLD = ROOT / "gold_standard.csv"

# --- Analysis --------------------------------------------------------------------
METHODS = ["connectivity", "correlation", "ridge"]
N_PERM = 100
Q_MAX = 0.10
SEED = 0

# Pre-specified before any score existed (see notes/prespecified_rules.md).
# A cytokine enters the PRIMARY benchmark only if at least MIN_GOLD of its
# suppressors are usable: present in the screen with a significant on-target
# knockdown in at least one condition. Cytokines below this are still scored
# and still reported, flagged `underpowered`, but are excluded from headline
# claims. Do not raise or lower this after seeing results.
MIN_GOLD = 3
# Live-axis gate: AUPRC above LIVE_LIFT x the random baseline. Fixed at 3x and
# NOT adjusted for the smaller post-QC knockdown count; the baseline shift is a
# reporting matter, not a gate matter.
LIVE_LIFT = 3.0
