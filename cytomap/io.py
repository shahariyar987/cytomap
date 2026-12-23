"""File loaders. Reads only what is needed from the large .h5ad/.h5mu files via h5py,
so a 16 GB laptop can handle a 33,983 x 10,282 DE matrix one condition at a time.

NOTE: written against the published file description (data_sharing_readme.md). Run
01_audit.py first; if a field name differs, change it in config.py, not here.
"""
from __future__ import annotations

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


def load_deg_table(path: str, cfg, cell_types: list[str] | None = None, chunksize=2_000_000):
    """Stream the 3.2 GB Cytokine Dictionary DEGs.csv, keeping only CD4 cell types."""
    head = pd.read_csv(path, nrows=5)
    cols = {k: detect_col(head, v) for k, v in cfg.DEG_COLS.items()}
    keep = []
    for chunk in pd.read_csv(path, usecols=list(cols.values()), chunksize=chunksize):
        if cell_types:
            chunk = chunk[chunk[cols["cell_type"]].isin(cell_types)]
        keep.append(chunk)
    return pd.concat(keep, ignore_index=True), cols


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
