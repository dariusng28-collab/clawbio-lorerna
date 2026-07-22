#!/usr/bin/env python3
"""
test_smoke.py — dependency-light regression tests for lorerna-interpret.

Dual-mode: collectable by pytest (each check is a `test_*` function) AND runnable
directly with no pytest installed:

    pytest tests/test_smoke.py        # or:  python tests/test_smoke.py

Covers:
  1. Full synthetic run (all QC present) → verdict FAIL, driven by the broken sample;
     reported sig counts exact-match the *_all_significant.csv row counts; checksums verify.
  2. Swish-complete but zero QC files → verdict WARN with qc_assessed=False
     (the v1.0.1 honesty fix: absence of QC is not a pass).
  3. Partial run (only DTE results) → degrades without erroring.
"""
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def run(cmd, cwd=ROOT, **kw):
    return subprocess.run(cmd, check=True, cwd=cwd,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, **kw)


def load(out):
    with open(os.path.join(out, "result.json")) as fh:
        return json.load(fh)


def count_sig_rows(run_dir, prefix):
    path = os.path.join(run_dir, "06_swish", "results", f"{prefix}_all_significant.csv")
    with open(path) as fh:
        return sum(1 for _ in csv.reader(fh)) - 1  # minus header


@contextlib.contextmanager
def workdir():
    tmp = tempfile.mkdtemp(prefix="lorerna_test_")
    try:
        yield tmp
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _make_full(tmp):
    full = os.path.join(tmp, "full")
    run([sys.executable, "demo/make_demo.py", "--out", full])
    return full


def test_full_run_fail_and_counts_match():
    with workdir() as tmp:
        full = _make_full(tmp)
        out = os.path.join(tmp, "out")
        run([sys.executable, "lorerna_interpret.py", "--results_dir", full,
             "--output", out, "--force"])
        d = load(out)
        assert d["verdict"] == "FAIL", d["verdict"]
        assert d["qc_assessed"] is True
        assert d["schema"] == "lorerna-interpret/1.0"
        for a in ("DTE", "DTU", "DGE"):
            assert d["analyses"][a]["n_sig"] == count_sig_rows(full, a), \
                (a, d["analyses"][a]["n_sig"], count_sig_rows(full, a))
        run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=out)


def test_zero_qc_is_warn_not_pass():
    with workdir() as tmp:
        full = _make_full(tmp)
        swishonly = os.path.join(tmp, "swishonly")
        os.makedirs(swishonly)
        shutil.copytree(os.path.join(full, "06_swish"), os.path.join(swishonly, "06_swish"))
        out = os.path.join(tmp, "out")
        run([sys.executable, "lorerna_interpret.py", "--results_dir", swishonly,
             "--output", out, "--force", "--no-figures"])
        d = load(out)
        assert d["verdict"] == "WARN", d["verdict"]
        assert d["qc_assessed"] is False, d["qc_assessed"]
        assert any(f["area"] == "qc" and f["level"] == "WARN" for f in d["flags"]), d["flags"]
        assert not any(f["level"] == "PASS" for f in d["flags"]), "must not PASS with no QC"


def test_pvalue_health_branches():
    """All three _pvalue_health regimes classify correctly, and the WARN note
    describes depletion near 0 (not 'flat/uniform') — locks the run-5 finding."""
    sys.path.insert(0, ROOT)
    import lorerna_interpret as li

    # Enriched near 0 → PASS
    status, *_ , note = li._pvalue_health([0.001] * 100 + [0.5] * 900)
    assert status == "PASS", (status, note)

    # Hump near p=1 → FAIL
    status, *_ , note = li._pvalue_health([0.99] * 300 + [0.5] * 700)
    assert status == "FAIL", (status, note)

    # Depleted near 0 (no small p-values) → WARN, note must say 'depleted'
    status, *_ , note = li._pvalue_health([0.5] * 1000)
    assert status == "WARN", (status, note)
    assert "depleted" in note.lower(), note
    assert "flat/uniform" not in note.lower(), note


def test_legacy_all_results_name():
    """Legacy `_all_results.csv` filenames are read as the all-features table
    (real June-run exports use this name instead of `_full_results.csv`)."""
    with workdir() as tmp:
        full = _make_full(tmp)
        rdir = os.path.join(full, "06_swish", "results")
        for a in ("DTE", "DTU", "DGE"):
            os.rename(os.path.join(rdir, f"{a}_full_results.csv"),
                      os.path.join(rdir, f"{a}_all_results.csv"))
        out = os.path.join(tmp, "out")
        run([sys.executable, "lorerna_interpret.py", "--results_dir", full,
             "--output", out, "--force", "--no-figures"])
        d = load(out)
        for a in ("DTE", "DTU", "DGE"):
            assert a in d["analyses"], (a, list(d["analyses"]))
            assert d["analyses"][a]["n_tested"] > 0


def test_partial_run_degrades():
    with workdir() as tmp:
        full = _make_full(tmp)
        partial = os.path.join(tmp, "partial")
        os.makedirs(os.path.join(partial, "06_swish", "results"))
        shutil.copy(os.path.join(full, "06_swish", "results", "DTE_full_results.csv"),
                    os.path.join(partial, "06_swish", "results"))
        out = os.path.join(tmp, "out")
        run([sys.executable, "lorerna_interpret.py", "--results_dir", partial,
             "--output", out, "--force", "--no-figures"])
        d = load(out)
        assert "DTE" in d["analyses"] and "DTU" not in d["analyses"]


# ── Direct-run fallback (no pytest needed) ─────────────────────────────────────
def _main():
    tests = [
        ("full run: verdict FAIL, counts match ground truth, checksums OK",
         test_full_run_fail_and_counts_match),
        ("zero-QC run: verdict WARN, qc_assessed=False (honesty fix holds)",
         test_zero_qc_is_warn_not_pass),
        ("p-value health: PASS/FAIL/WARN branches + 'depleted near 0' wording",
         test_pvalue_health_branches),
        ("legacy _all_results.csv filenames are read",
         test_legacy_all_results_name),
        ("partial run: degrades to DTE-only without erroring",
         test_partial_run_degrades),
    ]
    for i, (label, fn) in enumerate(tests, 1):
        fn()
        print(f"  [{i}] {label}")
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    _main()
