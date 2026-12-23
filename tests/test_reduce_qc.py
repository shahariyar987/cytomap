"""Regression test for a bug the first real-data run exposed.

02b_reduce.py restricts the donor/guide splits to the knockdowns that passed QC in the
full data. That restriction must be PER CONDITION and must never be applied to the full
source itself. A single shared set, filled from whichever condition ran first, silently
applied Rest's surviving knockdowns to Stim8hr and Stim48hr and skipped their QC
filters altogether -- the three conditions were then not the same analysis, which
defeats the point of comparing activation states.

The fixture makes QC differ by condition on purpose: knockdown K0 fails on-target
significance only in Stim8hr, K1 carries a neighbouring-gene flag only in Stim48hr.
Correct behaviour gives a different row count in each condition.

Run: python tests/test_reduce_qc.py
"""
import os
import pickle
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CONDS = ["Rest", "Stim8hr", "Stim48hr"]
NKD, NGENE = 12, 40


def build(data: Path):
    import anndata as ad

    rows, flags = [], []
    for cond in CONDS:
        for i in range(NKD):
            rows.append((f"K{i}", cond))
            sig = not (i == 0 and cond == "Stim8hr")
            nbr = (i == 1 and cond == "Stim48hr")
            flags.append((sig, nbr))
    obs = pd.DataFrame({
        "target_contrast_gene_name": [r[0] for r in rows],
        "culture_condition": [r[1] for r in rows],
        "ontarget_significant": [f[0] for f in flags],
        "neighboring_gene_KD": [f[1] for f in flags],
        "distal_offtarget_flag": [False] * len(rows),
    }, index=[f"{r[0]}_{r[1]}" for r in rows])
    genes = [f"G{j}" for j in range(NGENE)]
    var = pd.DataFrame({"gene_name": genes}, index=genes)
    rng = np.random.default_rng(0)
    X = rng.normal(size=(len(obs), NGENE)).astype(np.float32)
    a = ad.AnnData(X=X, obs=obs, var=var, layers={"zscore": X.copy()})
    data.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(data / "GWCD4i.DE_stats.h5ad")
    return genes


def expected(data: Path):
    """What the per-condition counts must be, derived from the fixture's own obs."""
    import anndata as ad
    o = ad.read_h5ad(data / "GWCD4i.DE_stats.h5ad").obs
    m = o.ontarget_significant.astype(bool) & ~o.neighboring_gene_KD.astype(bool) \
        & ~o.distal_offtarget_flag.astype(bool)
    return o[m].groupby("culture_condition").size().to_dict()


with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
    td = Path(td)
    data, res = td / "data", td / "res"
    genes = build(data)
    res.mkdir(parents=True, exist_ok=True)
    with open(res / "signatures.pkl", "wb") as f:
        pickle.dump({"axis1": {"up": genes[:8], "down": genes[8:16],
                               "lfc": pd.Series(1.0, index=genes[:16])}}, f)

    env = {**os.environ, "CYTOMAP_DATA": str(data), "CYTOMAP_RES": str(res)}
    r = subprocess.run([sys.executable, "02b_reduce.py"], cwd=ROOT, env=env,
                       capture_output=True, text=True)
    if r.returncode:
        print(r.stdout, r.stderr)
        sys.exit("02b_reduce.py failed")

    exp = expected(data)
    ok = fail = 0
    print("expected per-condition QC rows:", exp)
    for cond in CONDS:
        with np.load(res / "reduced" / f"full_{cond}.npz", allow_pickle=False) as z:
            got = z["Z"].shape[0]
        good = got == exp[cond]
        ok, fail = ok + good, fail + (not good)
        print(f"  {'PASS' if good else 'FAIL'}  full_{cond}: {got} rows (expect {exp[cond]})")

    # The point of the test: the counts must not all be equal to the first condition's.
    counts = {}
    for c in CONDS:
        with np.load(res / "reduced" / f"full_{c}.npz", allow_pickle=False) as z:
            counts[c] = int(z["Z"].shape[0])
    good = len(set(counts.values())) > 1
    ok, fail = ok + good, fail + (not good)
    print(f"  {'PASS' if good else 'FAIL'}  per-condition QC is independent: {counts}")

    # K0 must be absent from Stim8hr only; K1 absent from Stim48hr only.
    for kdname, missing_in in [("K0", "Stim8hr"), ("K1", "Stim48hr")]:
        for cond in CONDS:
            with np.load(res / "reduced" / f"full_{cond}.npz", allow_pickle=False) as z:
                kd = set(z["kd"])
            want_absent = cond == missing_in
            good = (kdname not in kd) == want_absent
            ok, fail = ok + good, fail + (not good)
            print(f"  {'PASS' if good else 'FAIL'}  {kdname} "
                  f"{'absent' if want_absent else 'present'} in {cond}")

print(f"\n{ok} passed, {fail} failed")
sys.exit(1 if fail else 0)
