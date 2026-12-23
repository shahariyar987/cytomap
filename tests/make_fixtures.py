"""Build small fake .h5ad / .h5mu / DEGs.csv files with the published field names and
planted signal, so the whole pipeline can be run end to end without the real 20 GB.

Usage:  python tests/make_fixtures.py <outdir>
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from mudata import MuData

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cytomap import load_gold  # noqa: E402
from cytomap.core import cyt_key  # noqa: E402

CONDS = ["Rest", "Stim8hr", "Stim48hr"]
CYTS = ["IL-2", "IFN-gamma", "TNF-alpha", "TGF-beta1", "IL-21", "IL-10"]
# The primary cell type is taken from config so that correcting CELL_TYPE against the
# real data (checkpoint 1) cannot silently break the fixtures. The other two are
# decoys that must NOT be picked up by the signature builder.
try:
    import config as _C
    PRIMARY_CELL_TYPE = _C.CELL_TYPE
except Exception:                                   # fixtures must build standalone
    PRIMARY_CELL_TYPE = "CD4_Memory_T_cell"
CELL_TYPES = [PRIMARY_CELL_TYPE, "CD4_Naive_T_cell", "Monocyte"]
NG, NBG = 900, 220           # genes, background knockdowns


def build(outdir: Path, gold_csv: Path, seed=0):
    rng = np.random.default_rng(seed)
    outdir.mkdir(parents=True, exist_ok=True)
    genes = [f"G{i:04d}" for i in range(NG)]
    block, mimic = load_gold(gold_csv)
    keys = [cyt_key(c) for c in CYTS]
    gold = sorted({g for k in keys for g in block.get(k, []) + mimic.get(k, [])})
    kds = [f"KD{i:04d}" for i in range(NBG)] + gold

    # a log2FC vector per cytokine; these also drive the fake DEGs.csv
    lfc = {}
    for k in keys:
        v = pd.Series(0.0, index=genes)
        up = rng.choice(NG, 110, replace=False)
        rest = np.setdiff1d(np.arange(NG), up)
        dn = rng.choice(rest, 55, replace=False)
        v.iloc[up] = rng.uniform(0.6, 3.0, 110)
        v.iloc[dn] = -rng.uniform(0.6, 2.0, 55)
        lfc[k] = v

    def matrix(noise, strength):
        """rows = kds x CONDS, planted suppressor/enhancer effects."""
        Z = rng.normal(0, noise, (len(kds) * len(CONDS), NG)).astype(np.float32)
        for ci, cond in enumerate(CONDS):
            scale = {"Rest": 0.45, "Stim8hr": 1.0, "Stim48hr": 1.0}[cond]
            for i, kd in enumerate(kds):
                r = ci * len(kds) + i
                for k in keys:
                    unit = lfc[k].values / np.abs(lfc[k].values).max()
                    if kd in block.get(k, []):
                        Z[r] -= strength * scale * unit * 3
                    if kd in mimic.get(k, []):
                        Z[r] += 0.7 * strength * scale * unit * 3
        return Z

    obs = pd.DataFrame({
        "target_contrast_gene_name": np.tile(kds, len(CONDS)),
        "culture_condition": np.repeat(CONDS, len(kds)),
        "ontarget_significant": True,
        "ontarget_effect_size": rng.uniform(-3, -0.5, len(kds) * len(CONDS)),
        "distal_offtarget_flag": False,
        "neighboring_gene_KD": False,
        "n_cells_target": rng.integers(80, 900, len(kds) * len(CONDS)),
    })
    obs.index = [f"r{i}" for i in range(len(obs))]
    # a few rows that QC must drop
    obs.loc[obs.index[3], "ontarget_significant"] = False
    obs.loc[obs.index[5], "distal_offtarget_flag"] = True
    obs.loc[obs.index[7], "neighboring_gene_KD"] = True
    var = pd.DataFrame({"gene_name": genes}, index=genes)

    def write_h5ad(path, Z):
        a = ad.AnnData(X=np.zeros((Z.shape[0], 1), dtype=np.float32), obs=obs, uns={})
        a = ad.AnnData(X=Z.copy(), obs=obs.copy(), var=var.copy())
        a.layers["zscore"] = Z
        a.layers["log_fc"] = Z * 0.4
        a.write_h5ad(path)

    write_h5ad(outdir / "GWCD4i.DE_stats.h5ad", matrix(1.0, 1.0))

    def mod(Z):
        a = ad.AnnData(X=Z.copy(), obs=obs.copy(), var=var.copy())
        a.layers["zscore"] = Z
        return a

    MuData({"d1_d2": mod(matrix(1.5, 0.9)), "d3_d4": mod(matrix(1.5, 0.9)),
            "d1_d3": mod(matrix(1.5, 0.9))}).write(outdir / "GWCD4i.DE_stats.by_donors.h5mu")
    MuData({"guide_1": mod(matrix(1.6, 0.85)),
            "guide_2": mod(matrix(1.6, 0.85))}).write(outdir / "GWCD4i.DE_stats.by_guide.h5mu")

    rows = []
    for c, k in zip(CYTS, keys):
        for ct in CELL_TYPES:
            s = 1.0 if ct == PRIMARY_CELL_TYPE else (0.8 if ct.startswith("CD4") else 0.2)
            v = lfc[k] * s
            p = np.where(np.abs(v) > 0.3, rng.uniform(1e-8, 0.01, NG), rng.uniform(0.2, 1, NG))
            rows.append(pd.DataFrame({"cytokine": c, "cell_type": ct, "gene": genes,
                                      "log2FoldChange": v.values, "padj": p}))
    for ct in CELL_TYPES:   # control arm the signature builder must ignore
        rows.append(pd.DataFrame({"cytokine": "PBS", "cell_type": ct, "gene": genes,
                                  "log2FoldChange": rng.normal(0, .05, NG), "padj": 1.0}))
    pd.concat(rows, ignore_index=True).to_csv(outdir / "DEGs.csv", index=False)
    print(f"fixtures in {outdir}: {len(kds)} knockdowns x {len(CONDS)} conditions x {NG} genes, "
          f"{len(CYTS)} cytokines x {len(CELL_TYPES)} cell types")


if __name__ == "__main__":
    build(Path(sys.argv[1]), Path(__file__).resolve().parents[1] / "gold_standard.csv")
