"""Fallback A adapter: build_signatures_from_suppl must return exactly the structure
build_signatures returns, built from the screen's own supplementary DE tables.

Runs against the real tables in data/suppl/ when they are present, and against a
synthetic table otherwise, so it is useful before any download has finished.
Run: python tests/test_fallback_suppl.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C                                   # noqa: E402
from cytomap.io import build_signatures_from_suppl   # noqa: E402

ok = fail = 0


def check(name, cond, extra=""):
    global ok, fail
    if cond:
        ok += 1
        print(f"  PASS  {name} {extra}")
    else:
        fail += 1
        print(f"  FAIL  {name} {extra}")


def structure_checks(sigs, label, universe):
    print(f"\n{label}: {len(sigs)} axes")
    check("at least one axis built", len(sigs) >= 1, f"({len(sigs)})")
    for axis, s in sigs.items():
        print(f"    {axis}: up={len(s['up'])} down={len(s['down'])}")
    check("keys are exactly up/down/lfc",
          all(set(s) == {"up", "down", "lfc"} for s in sigs.values()))
    check("up/down are lists of str",
          all(isinstance(s[k], list) and all(isinstance(g, str) for g in s[k])
              for s in sigs.values() for k in ("up", "down")))
    check("lfc is a pandas Series",
          all(isinstance(s["lfc"], pd.Series) for s in sigs.values()))
    check("up and down are disjoint",
          all(not (set(s["up"]) & set(s["down"])) for s in sigs.values()))
    check("no axis exceeds top_k per side",
          all(len(s["up"]) <= C.SIG_TOPK and len(s["down"]) <= C.SIG_TOPK
              for s in sigs.values()))
    check("every axis meets SIG_MIN",
          all(len(s["up"]) + len(s["down"]) >= C.SIG_MIN for s in sigs.values()))
    check("all genes inside the supplied universe",
          all(g in universe for s in sigs.values() for g in s["up"] + s["down"]))
    check("lfc index covers the gene sets",
          all(set(s["up"] + s["down"]) <= set(s["lfc"].index) for s in sigs.values()))
    check("no duplicate genes within a side",
          all(len(s[k]) == len(set(s[k])) for s in sigs.values() for k in ("up", "down")))


# --- 1. synthetic table: controls the answer exactly ---------------------------
tmp = Path(__file__).parent / "_tmp_suppl.csv"
rng = np.random.default_rng(0)
genes = [f"G{i}" for i in range(400)]
rows = []
for axis in ["axisA", "axisB"]:
    for i, g in enumerate(genes):
        lfc = 2.0 if i < 60 else (-2.0 if i < 120 else 0.01)
        rows.append({"variable": g, "log_fc": lfc,
                     "adj_p_value": 0.001 if i < 120 else 0.9, "contrast": axis})
pd.DataFrame(rows).to_csv(tmp, index=False)
uni = set(genes)
sigs = build_signatures_from_suppl(tmp, uni, C.SIG_PADJ, C.SIG_LFC, C.SIG_TOPK, C.SIG_MIN)
structure_checks(sigs, "synthetic", uni)
check("synthetic: 2 axes", len(sigs) == 2, f"({len(sigs)})")
check("synthetic: 60 up / 60 down per axis",
      all(len(s["up"]) == 60 and len(s["down"]) == 60 for s in sigs.values()))
check("synthetic: universe restriction drops excluded genes",
      len(build_signatures_from_suppl(tmp, set(genes[:30]), C.SIG_PADJ, C.SIG_LFC,
                                      C.SIG_TOPK, 1)) == 2)
tmp.unlink()

# --- 2. the real tables, when present -----------------------------------------
present = [p for p in C.SUPPL_TABLES if p.exists()]
if present:
    real_genes = set()
    for p in present:
        d = pd.read_csv(p, usecols=lambda c: c in ("gene_name", "variable"),
                        low_memory=False)
        col = "gene_name" if "gene_name" in d else "variable"
        real_genes |= set(d[col].astype(str))
    sigs = build_signatures_from_suppl(present, real_genes, C.SIG_PADJ, C.SUPPL_LFC,
                                       C.SIG_TOPK, C.SIG_MIN)
    structure_checks(sigs, f"real ({len(present)} table(s))", real_genes)
    check("real: at least 2 axes for a benchmark", len(sigs) >= 2, f"({len(sigs)})")
    check("real: axis names carry the source table", all("|" in a for a in sigs))
    # The aging axis only survives at SUPPL_LFC, not SIG_LFC - that is the whole
    # reason SUPPL_LFC exists, so assert it rather than leaving it to a comment.
    if len(present) == 2:
        check("real: aging axis present at SUPPL_LFC",
              any("age" in a.lower() for a in sigs), f"({sorted(sigs)})")
        tight = build_signatures_from_suppl(present, real_genes, C.SIG_PADJ, C.SIG_LFC,
                                            C.SIG_TOPK, C.SIG_MIN)
        check("real: aging axis absent at SIG_LFC (documents why SUPPL_LFC exists)",
              not any("age" in a.lower() for a in tight))
else:
    print("\nreal tables absent from data/suppl/ - synthetic checks only")

print(f"\n{ok} passed, {fail} failed")
sys.exit(1 if fail else 0)
