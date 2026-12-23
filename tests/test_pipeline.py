"""End-to-end test: build fake .h5ad/.h5mu/DEGs.csv, then run the real scripts over them.

This exercises the file-reading code (h5py layouts, QC flags, modality names, the
reduced .npz round trip) that the synthetic unit test never touches. Run it before you
trust a change, and run it on Colab once to prove the environment is sound.

    python tests/test_pipeline.py
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def run(script, env):
    r = subprocess.run([sys.executable, str(ROOT / script)], env=env,
                       capture_output=True, text=True, cwd=ROOT)
    if r.returncode:
        print(r.stdout[-2000:]); print(r.stderr[-2000:])
        raise SystemExit(f"{script} failed")
    return r.stdout


def main():
    tmp = Path(tempfile.mkdtemp(prefix="cytomap_test_"))
    data, res = tmp / "data", tmp / "results"
    try:
        from tests.make_fixtures import build
        build(data, ROOT / "gold_standard.csv")
        env = {**os.environ, "CYTOMAP_DATA": str(data), "CYTOMAP_RES": str(res),
               "MPLBACKEND": "Agg"}
        for s in ["01_audit.py", "02_build_signatures.py", "02b_reduce.py",
                  "03_score.py", "04_evaluate.py", "05_figures.py"]:
            run(s, env)
            print(f"  ok  {s}")

        import pandas as pd
        rec = pd.read_csv(res / "tables" / "recovery.csv")
        blk = rec[(rec.method == "connectivity") & (rec.direction == "block")]
        enh = rec[(rec.method == "connectivity") & (rec.direction == "mimic")]
        assert len(blk) and (blk.AUPRC > 5 * blk.baseline_AUPRC).all(), "suppressors not recovered"
        assert len(enh) and (enh.AUPRC > 5 * enh.baseline_AUPRC).all(), "enhancers not recovered"

        allr = pd.read_csv(res / "tables" / "regulators_all.csv")
        known = allr[allr.gold_role.fillna("") != ""]
        assert known.in_gold_set.all(), (
            "a gold-standard gene was not recognised as known -- the direction-aware "
            "check in call_regulators is broken, and known brakes will be reported as novel")
        assert not allr.knockdown.str.startswith("KD").all(), "no gold genes called at all"
        bg = allr.knockdown.str.startswith("KD").mean()
        assert bg < 0.25, f"too many background knockdowns called: {bg:.0%}"

        novel = pd.read_csv(res / "tables" / "regulators_noncanonical.csv")
        assert len(novel) == 0 or novel.knockdown.str.startswith("KD").all(), (
            "a planted gold gene leaked into the non-canonical list")

        figs = list((res / "figures").glob("*.png"))
        assert figs, "no figures written"
        print(f"\nrecovery: {len(blk)} suppressor axes, {len(enh)} enhancer axes, all above 5x baseline")
        print(f"gold genes called: {len(known)}, all recognised as known")
        print(f"background knockdowns among calls: {bg:.1%}")
        print(f"figures: {', '.join(sorted(f.name for f in figs))}")
        print("\nPIPELINE TEST PASSED")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
