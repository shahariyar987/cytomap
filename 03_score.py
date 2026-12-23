"""Score every knockdown x cytokine pair, per condition, with three methods; add an
empirical FDR for the connectivity score; repeat on independent donor halves and on
each guide.

Reads the reduced .npz files when results/reduced/ exists (fast, and all a later
session needs), otherwise falls back to the raw .h5ad/.h5mu files.

Output: results/scores/<source>_<condition>_<method>.csv.gz
"""
import pickle

import config as C
from cytomap.core import METHODS, page_null_fdr
from cytomap.io import (disjoint_donor_pairs, list_modalities, load_condition,
                        load_reduced, read_meta, reduced_available)

OUT = C.RES / "scores"
OUT.mkdir(parents=True, exist_ok=True)
sigs = pickle.load(open(C.RES / "signatures.pkl", "rb"))


def score_all(tag, Z, kd, genes, cond, mu=None, sd=None, pool=None):
    print(f"  {tag:8s} {cond:9s} {Z.shape[0]:6d} knockdowns x {Z.shape[1]:6d} genes")
    for m in C.METHODS:
        s = METHODS[m](Z, genes, kd, sigs, mu=mu, sd=sd)
        s.to_csv(OUT / f"{tag}_{cond}_{m}.csv.gz")
        if m == "connectivity" and tag == "full":
            q = page_null_fdr(Z, genes, kd, sigs, s, C.N_PERM, C.SEED,
                              mu=mu, sd=sd, pool=pool)
            q.to_csv(OUT / f"full_{cond}_q.csv.gz")


if reduced_available(C):
    meta = read_meta(C)
    print(f"reduced data: {meta['n_genes_kept']} of {meta['n_genes_measured']} genes, "
          f"sources {', '.join(meta['sources'])}")
    for cond in C.CONDITIONS:
        for tag in meta["sources"]:
            got = load_reduced(C, tag, cond)
            if got is None:
                continue
            Z, kd, genes, mu, sd = got
            score_all(tag, Z, kd, genes, cond, mu, sd, meta.get("null_pool"))
            del Z
else:
    print("no results/reduced/ -- reading the raw HDF5 files (run 02b_reduce.py to speed this up)")
    for cond in C.CONDITIONS:
        Z, kd, genes, _ = load_condition(str(C.DE_MAIN), cond, C)
        keep = set(kd)
        score_all("full", Z, kd, genes, cond)
        del Z
        if C.DE_DONORS.exists():
            pairs = disjoint_donor_pairs(list_modalities(str(C.DE_DONORS)))
            if pairs:
                for tag, mod in zip(["donorsA", "donorsB"], pairs[0]):
                    Z, kd2, g2, _ = load_condition(str(C.DE_DONORS), cond, C,
                                                   modality=mod, keep_genes=keep)
                    score_all(tag, Z, kd2, g2, cond)
                    del Z
        if C.DE_GUIDES.exists():
            for tag in list_modalities(str(C.DE_GUIDES))[:2]:
                Z, kd2, g2, _ = load_condition(str(C.DE_GUIDES), cond, C,
                                               modality=tag, keep_genes=keep)
                score_all(tag, Z, kd2, g2, cond)
                del Z
print("done")
