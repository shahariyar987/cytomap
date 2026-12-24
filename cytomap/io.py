"""File loaders. Reads only what is needed from the large .h5ad/.h5mu files via h5py,
so a 16 GB laptop can handle a 33,983 x 10,282 DE matrix one condition at a time.

NOTE: written against the published file description (data_sharing_readme.md). Run
01_audit.py first; if a field name differs, change it in config.py, not here.
"""
from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np
import pandas as pd

try:  # anndata >= 0.11
    from anndata.io import read_elem
except ImportError:  # older anndata
    from anndata.experimental import read_elem

from .core import detect_col


def _truthy(s: pd.Series) -> np.ndarray:
    return s.astype(str).str.lower().isin(["true", "1", "1.0", "yes"]).values


def _group(f: h5py.File, modality: str | None):
    return f if modality is None else f["mod"][modality]


def readable_hdf5(path) -> bool:
    """True if `path` exists and opens as HDF5. A download still in flight leaves a
    file that exists and looks valid but is truncated, which otherwise raises OSError
    deep inside a pipeline step."""
    import os
    if not os.path.exists(path):
        return False
    try:
        with h5py.File(str(path), "r"):
            return True
    except OSError:
        return False


def list_modalities(path: str) -> list[str]:
    with h5py.File(path, "r") as f:
        return list(f["mod"].keys()) if "mod" in f else []


def read_obs_var(path: str, modality: str | None = None):
    with h5py.File(path, "r") as f:
        g = _group(f, modality)
        return read_elem(g["obs"]), read_elem(g["var"])


def load_condition(path: str, condition: str, cfg, modality: str | None = None,
                   keep_genes: set | None = None, block=2000):
    """Return Z (P x G float32), knockdown names (P), gene names (G), obs subset."""
    with h5py.File(path, "r") as f:
        g = _group(f, modality)
        obs, var = read_elem(g["obs"]), read_elem(g["var"])
        mask = obs[cfg.COND_COL].astype(str).values == condition
        if keep_genes is None:  # main DE file: apply QC filters
            if cfg.FILTER_ONTARGET and "ontarget_significant" in obs:
                mask &= _truthy(obs["ontarget_significant"])
            for flag in cfg.EXCLUDE_FLAGS:
                if flag in obs:
                    mask &= ~_truthy(obs[flag])
        else:
            mask &= obs[cfg.KD_COL].astype(str).isin(keep_genes).values
        rows = np.where(mask)[0]
        L = g["layers"][cfg.LAYER]
        if isinstance(L, h5py.Dataset):  # dense: read in contiguous blocks
            parts = []
            for s in range(0, L.shape[0], block):
                r = rows[(rows >= s) & (rows < s + block)]
                if len(r):
                    parts.append(L[s:s + block][r - s])
            Z = np.vstack(parts)
        else:  # sparse group
            Z = read_elem(L)[rows].toarray()
    Z = np.nan_to_num(Z.astype(np.float32), nan=0.0, posinf=0.0, neginf=0.0)
    gene_col = "gene_name" if "gene_name" in var else None
    genes = (var[gene_col] if gene_col else var.index).astype(str).tolist()
    kd = obs[cfg.KD_COL].astype(str).values[rows]
    return Z, kd, genes, obs.iloc[rows]


def disjoint_donor_pairs(modalities: list[str]) -> list[tuple[str, str]]:
    """by_donors.h5mu modalities are named '<donorA>_<donorB>'. Return pairs of modalities
    whose donors do not overlap (independent halves)."""
    sets = {m: set(m.split("_")) for m in modalities}
    out = []
    for i, a in enumerate(modalities):
        for b in modalities[i + 1:]:
            if not sets[a] & sets[b]:
                out.append((a, b))
    return out


def load_deg_table(path: str, cfg, cell_types: list[str] | None = None, chunksize=2_000_000,
                   extra_cols: list[str] | None = None):
    """Stream the 3.2 GB Cytokine Dictionary DEGs.csv, keeping only CD4 cell types.

    `extra_cols` carries through columns that are not part of DEG_COLS -- the streaming
    reader passes `usecols`, so anything not named here never reaches the caller. Used
    for the `well_biased` sensitivity branch. Names absent from the file are ignored."""
    head = pd.read_csv(path, nrows=5)
    cols = {k: detect_col(head, v) for k, v in cfg.DEG_COLS.items()}
    use = list(cols.values()) + [c for c in (extra_cols or [])
                                 if c in head.columns and c not in cols.values()]
    keep = []
    for chunk in pd.read_csv(path, usecols=use, chunksize=chunksize):
        if cell_types:
            chunk = chunk[chunk[cols["cell_type"]].isin(cell_types)]
        keep.append(chunk)
    return pd.concat(keep, ignore_index=True), cols


# ---------------------------------------------------------------------------
# Fallback A: signatures from the screen's own supplementary DE tables
# ---------------------------------------------------------------------------
SUPPL_COLS = {
    "gene": ["gene_name", "variable", "gene", "names", "gene_symbol"],
    "lfc": ["log_fc", "log2FoldChange", "logfoldchanges", "logFC", "lfc"],
    "padj": ["adj_p_value", "padj", "pvals_adj", "FDR", "p_adj"],
    "axis": ["contrast", "comparison", "axis"],
}


def build_signatures_from_suppl(paths, universe: set, padj_max=0.05, lfc_min=0.25,
                                top_k=150, min_genes=15, cell_type="suppl") -> dict:
    """Fallback A. Signed gene sets from the screen's own Th1/Th2 and aging DE tables,
    in place of the Cytokine Dictionary.

    Returns exactly what `build_signatures` returns -- {axis: {"up": [...], "down": [...],
    "lfc": Series}} -- so 02b/03/04/05 need no change: swap the one call in
    02_build_signatures.py and the rest of the pipeline is unaffected.

    `paths` is one path or several; each table's `contrast` column supplies the axis
    names, so two tables with two contrasts give three axes. Gene symbols come from
    `gene_name` where the table has it (the aging table keys rows by Ensembl id) and from
    `variable` otherwise. Delegates to core.build_signatures rather than reimplementing
    the thresholds, so the two paths cannot drift apart.
    """
    from .core import build_signatures

    if isinstance(paths, (str, Path)):
        paths = [paths]
    frames = []
    for p in paths:
        d = pd.read_csv(p, low_memory=False)
        cols = {k: detect_col(d, v) for k, v in SUPPL_COLS.items()}
        f = d[[cols["gene"], cols["lfc"], cols["padj"], cols["axis"]]].copy()
        f.columns = ["gene", "lfc", "padj", "axis"]
        f["axis"] = f["axis"].astype(str) + "|" + Path(p).name.split(".")[0]
        frames.append(f)
    deg = pd.concat(frames, ignore_index=True)
    deg["gene"] = deg["gene"].astype(str)
    deg["cell_type"] = cell_type
    cols = {"cytokine": "axis", "cell_type": "cell_type", "gene": "gene",
            "lfc": "lfc", "padj": "padj"}
    return build_signatures(deg, cols, cell_type, universe,
                            padj_max, lfc_min, top_k, min_genes)


# ---------------------------------------------------------------------------
# Reduced .npz format written by 02b_reduce.py
# ---------------------------------------------------------------------------
def reduced_available(cfg) -> bool:
    return (cfg.RES / "reduced" / "meta.json").exists()


def read_meta(cfg) -> dict:
    import json
    return json.loads((cfg.RES / "reduced" / "meta.json").read_text())


def load_reduced(cfg, source: str, condition: str):
    """Return Z (float32 P x G), kd, genes, mu, sd from a reduced .npz.

    mu and sd were computed on the full gene axis, so connectivity scores match the
    full-matrix result. Returns None if that source/condition was not written.
    """
    f = cfg.RES / "reduced" / f"{source}_{condition}.npz"
    if not f.exists():
        return None
    with np.load(f, allow_pickle=False) as d:
        return (d["Z"].astype(np.float32), d["kd"].astype(str), d["genes"].astype(str).tolist(),
                d["mu"], d["sd"])
