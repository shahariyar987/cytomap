"""Synthetic sanity check: plant receptor-blocker and negative-regulator effects and confirm
each method recovers them. Run:  python tests/test_synthetic.py  [--write-scores]
With --write-scores it also writes fake results/scores/* so 04_evaluate.py and
05_figures.py can be dry-run before the real data arrive."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C  # noqa: E402
from cytomap import load_gold  # noqa: E402
from cytomap.core import (METHODS, call_regulators, page_null_fdr, recovery,  # noqa: E402
                          replication, specificity)

rng = np.random.default_rng(1)
block, mimic = load_gold(C.GOLD)
cyts = ["IL2", "IFNGAMMA", "TNFALPHA", "TGFBETA1", "IL21", "IL10"]
G, P_bg = 3000, 1500
genes = [f"G{i}" for i in range(G)]

# cytokine signatures: 120 up + 60 down genes each, partly overlapping
sigs, lfc = {}, {}
for c in cyts:
    up = list(rng.choice(G, 120, replace=False)); down = list(rng.choice(G, 60, replace=False))
    v = pd.Series(0.0, index=genes)
    v.iloc[up] = rng.uniform(0.5, 3, 120); v.iloc[down] = -rng.uniform(0.5, 2, 60)
    lfc[c] = v
    sigs[c] = {"up": [genes[i] for i in up], "down": [genes[i] for i in down if genes[i] not in
               {genes[j] for j in up}], "lfc": v}

gold_genes = sorted({g for c in cyts for g in block.get(c, []) + mimic.get(c, [])})
kd = [f"KD{i}" for i in range(P_bg)] + gold_genes


def make(noise=1.0):
    Z = rng.normal(0, noise, (len(kd), G)).astype(np.float32)
    for i, k in enumerate(kd):
        for c in cyts:
            if k in block.get(c, []):
                Z[i] -= 1.5 * lfc[c].values / lfc[c].abs().max() * 3
            if k in mimic.get(c, []):
                Z[i] += 1.0 * lfc[c].values / lfc[c].abs().max() * 3
    return Z


Z_full, Z_a, Z_b = make(1.0), make(1.4), make(1.4)
res = {}
for m, fn in METHODS.items():
    s = fn(Z_full, genes, kd, sigs)
    r = recovery(s, block, "block")
    res[m] = r
    print(f"\n[{m}] blocker recovery\n", r[["cytokine", "AUPRC", "baseline_AUPRC", "precision@20"]].round(3).to_string(index=False))
    assert (r.AUPRC > 5 * r.baseline_AUPRC).all(), f"{m} failed to recover planted blockers"
print("\n[connectivity] mimic recovery\n",
      recovery(METHODS["connectivity"](Z_full, genes, kd, sigs), mimic, "mimic")[["cytokine", "AUPRC", "baseline_AUPRC"]].round(3).to_string(index=False))

s = METHODS["connectivity"](Z_full, genes, kd, sigs)
q = page_null_fdr(Z_full, genes, kd, sigs, s, n_perm=20)
print("\nfraction of background knockdowns with q<0.1 (should be ~0):",
      float((q.iloc[:P_bg] < 0.1).values.mean()).__round__(4))
print("\nspecificity (median pct rank):\n", specificity(s, block).round(2).to_string())
sa = METHODS["connectivity"](Z_a, genes, kd, sigs); sb = METHODS["connectivity"](Z_b, genes, kd, sigs)
print("\nreplication:\n", replication(sa, sb).round(3).to_string(index=False))
regs = call_regulators(s, q, sa, sb, block)
print("\nregulator calls:", len(regs), "| background false calls:", int(regs.knockdown.str.startswith("KD").sum()))

if "--write-scores" in sys.argv:
    out = C.RES / "scores"; out.mkdir(parents=True, exist_ok=True)
    for cond in C.CONDITIONS:
        for m, fn in METHODS.items():
            fn(Z_full, genes, kd, sigs).to_csv(out / f"full_{cond}_{m}.csv.gz")
            fn(Z_a, genes, kd, sigs).to_csv(out / f"donorsA_{cond}_{m}.csv.gz")
            fn(Z_b, genes, kd, sigs).to_csv(out / f"donorsB_{cond}_{m}.csv.gz")
        q.to_csv(out / f"full_{cond}_q.csv.gz")
    print("wrote synthetic scores to", out)
print("\nALL CHECKS PASSED")
