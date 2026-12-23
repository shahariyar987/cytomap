"""Reduce the big DE files to compact .npz arrays you can keep on Drive and reload in
seconds. Run it ONCE, after 02_build_signatures.py, in the session that has the raw files.

Why: 03_score.py reads the same matrices many times. Reading them out of 8 GB+ HDF5
files (or worse, off a mounted Drive) every session wastes most of a working day over
three weeks. This writes float16 matrices holding only the genes the analysis touches.

Output: results/reduced/<source>_<condition>.npz  +  results/reduced/meta.json
Each .npz holds
    Z      float16 (P x G)   effect z-scores, QC-filtered rows, kept-gene columns
    kd     str (P)           knockdown gene per row
    genes  str (G)           kept genes, same order as Z columns
    mu,sd  float32 (P)       row mean/sd over ALL measured genes, not just kept ones
mu and sd are computed before the gene subset, so the connectivity score stays identical
to what it would be on the full matrix.
"""
import json
import pickle
import sys

import numpy as np

import config as C
from cytomap.io import (disjoint_donor_pairs, list_modalities, load_condition,
                        read_obs_var, readable_hdf5)

NULL_POOL = 6000      # random extra genes kept to draw permutation nulls from
OUT = C.RES / "reduced"


def main(all_genes=False):
    OUT.mkdir(parents=True, exist_ok=True)
    sigs = pickle.load(open(C.RES / "signatures.pkl", "rb"))
    sig_genes = sorted({g for s in sigs.values() for g in s["up"] + s["down"]})

    _, var = read_obs_var(str(C.DE_MAIN))
    universe = (var["gene_name"] if "gene_name" in var else var.index).astype(str).tolist()
    print(f"{len(universe)} genes measured, {len(sig_genes)} in signatures")

    if all_genes:
        keep, pool = universe, []
    else:
        rng = np.random.default_rng(C.SEED)
        extras = [g for g in universe if g not in set(sig_genes)]
        pool = sorted(rng.choice(extras, min(NULL_POOL, len(extras)), replace=False).tolist())
        keep = sorted(set(sig_genes) | set(pool))
    print(f"keeping {len(keep)} genes ({'all' if all_genes else 'signature + null pool'})")

    sources = [("full", str(C.DE_MAIN), None)]
    if readable_hdf5(C.DE_DONORS):
        pairs = disjoint_donor_pairs(list_modalities(str(C.DE_DONORS)))
        if pairs:
            sources += [("donorsA", str(C.DE_DONORS), pairs[0][0]),
                        ("donorsB", str(C.DE_DONORS), pairs[0][1])]
        else:
            print("! no donor-disjoint pair of modalities; skipping donor split")
    elif C.DE_DONORS.exists():
        print(f"! {C.DE_DONORS.name} present but not readable yet "
              f"({C.DE_DONORS.stat().st_size / 1e9:.2f} GB on disk); skipping donor split. "
              f"Re-run 02b and 03 when the download finishes.")
    if readable_hdf5(C.DE_GUIDES):
        mods = list_modalities(str(C.DE_GUIDES))
        sources += [(m, str(C.DE_GUIDES), m) for m in mods[:2]]

    # Knockdowns that passed QC in the full data, PER CONDITION. The splits are
    # restricted to these, but the full source must never be: it is where the
    # per-condition QC filters are applied. Keying by condition matters -- a single
    # shared set would silently apply Rest's surviving knockdowns to Stim8hr and
    # Stim48hr and skip their QC entirely, which is not the same analysis.
    keep_kd: dict[str, set] = {}
    total = 0
    for tag, path, mod in sources:
        for cond in C.CONDITIONS:
            kg = None if tag == "full" else keep_kd.get(cond)
            Z, kd, genes, _ = load_condition(path, cond, C, modality=mod, keep_genes=kg)
            if tag == "full":
                keep_kd[cond] = set(kd)
            mu, sd = Z.mean(axis=1), Z.std(axis=1)
            idx = {g: i for i, g in enumerate(genes)}
            cols = np.array([idx[g] for g in keep if g in idx], dtype=int)
            kept = [g for g in keep if g in idx]
            f = OUT / f"{tag}_{cond}.npz"
            np.savez_compressed(f, Z=Z[:, cols].astype(np.float16),
                                kd=np.asarray(kd, dtype=object).astype("U"),
                                genes=np.asarray(kept, dtype=object).astype("U"),
                                mu=mu.astype(np.float32), sd=sd.astype(np.float32))
            mb = f.stat().st_size / 1e6
            total += mb
            print(f"  {f.name:28s} {Z.shape[0]:6d} x {len(kept):6d}  {mb:7.1f} MB")
            del Z

    meta = {"sources": [s[0] for s in sources], "conditions": C.CONDITIONS,
            "n_genes_kept": len(keep), "n_genes_measured": len(universe),
            "null_pool": pool, "layer": C.LAYER, "all_genes": all_genes,
            "cell_type": C.CELL_TYPE, "cytokines": sorted(sigs)}
    (OUT / "meta.json").write_text(json.dumps(meta, indent=1))
    print(f"\ntotal {total/1000:.2f} GB in {OUT}")
    print("Copy this folder plus results/signatures.pkl to Drive; later sessions need nothing else.")


if __name__ == "__main__":
    main(all_genes="--all-genes" in sys.argv)
