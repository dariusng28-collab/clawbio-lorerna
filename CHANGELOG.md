# Changelog

All notable changes to `lorerna-interpret` are documented here.

## [1.0.1] — 2026-07-22

### Fixed
- **QC-absence honesty.** A run with complete swish results but no QC files
  (samtools/IsoQuant/MisER) previously reported `PASS` / "No QC red flags detected".
  Absence of QC data is not the same as passing it — it now yields verdict **WARN**
  with an explicit flag. (Found by singularity-claude scoring; the one real weakness
  in the v1.0.0 review.)

- **p-value-health WARN wording.** The WARN note said "flat/uniform histogram", but its
  trigger is first-bin fraction < 0.04 — i.e. *depleted* near 0 (sub-uniform / conservative),
  not uniform. A genuinely uniform histogram is PASS. Reworded to "depleted near 0 … likely
  conservative or underpowered"; PASS note broadened to "anti-conservative or uniform".
  Thresholds and verdicts are unchanged — wording only. (Found by singularity-claude run 5.)

- **Legacy result filenames.** `parse_swish_analysis` now accepts `<A>_all_results.csv`
  (older run exports) as well as `<A>_full_results.csv`, preferring the latter. Surfaced by
  the first **real-data run** (a June export used the legacy name), where it otherwise found
  no results. The actual filename read is shown in the report provenance.

### Added
- `result.json` gains `qc_assessed` (bool), `qc_families_present`, `qc_families_missing`.
- Unit test covering all three `_pvalue_health` branches (PASS/FAIL/WARN) and the corrected
  WARN wording.
- Regression test for the legacy `_all_results.csv` filename.

### Validated
- **First real-data run** (a real knockdown long-read run, KD vs WT reference). Reported
  significance counts exactly matched three independent ground truths (the files' own `sig`
  column and `_all_significant.csv` row counts) for DTE/DTU/DGE. Positive control held: the
  knockdown target gene was significantly down in KD (log2FC < 0), with the expected
  loss-of-function splicing signature. NOTE: QC parsers (flagstat/IsoQuant/MisER) remain
  synthetic-only — no real QC files exercised yet.
- New flag level `INFO` for partial-but-present QC coverage (does not affect verdict).
- `tests/test_smoke.py` — dependency-light regression suite asserting the full-run
  verdict/counts/checksums, the zero-QC honesty fix, and graceful partial-run degradation.
  Dual-mode: collectable by `pytest` (each check is a `test_*` function) and runnable
  directly with no pytest installed, so it can't silently collect 0 tests under pytest.
- CI now runs the regression suite instead of an inline smoke check.

## [1.0.0] — initial

- Interpret a LoReRNA output directory: per-sample QC roll-up (mapping / IsoQuant
  assignment / MisER rescue), DTE·DTU·DGE result summaries with top hits, p-value
  histogram health, DTE InfRV, PASS/WARN/FAIL verdict, and a reproducibility bundle.
- Synthetic demo generator (`demo/make_demo.py`).
- Scored 92/100 (Draft) under singularity-claude on 1 run.
