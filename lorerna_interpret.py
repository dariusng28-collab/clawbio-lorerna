#!/usr/bin/env python3
"""
lorerna_interpret.py — decode and interpret a LoReRNA pipeline output directory.

This is the implementation behind the ClawBio `lorerna-interpret` skill. It does
NOT re-run any analysis. It reads the files LoReRNA already wrote, applies the
QC thresholds and result semantics documented in SKILL.md, and emits a single
audit-ready report bundle:

    <output>/
      report.md                      narrative interpretation for a human/agent
      result.json                    machine-readable summary (chainable)
      tables/
        qc_summary.csv               one row per sample: mapping / assignment / rescue
        DTE_top_hits.csv             top significant transcripts
        DTU_top_hits.csv             top isoform-switching transcripts
        DGE_top_hits.csv             top significant genes
        analysis_summary.csv         tested / sig / up / down per analysis
      figures/                       (optional; --no-figures to skip)
        de_summary.png               up/down bars across DTE·DTU·DGE
        pvalue_histograms.png        p-value distribution per analysis
      reproducibility/
        commands.sh                  exact command used
        environment.yml              python + package versions
        checksums.sha256             SHA-256 of every emitted file

All thresholds live in the THRESHOLDS dict below and are documented, with their
rationale, in SKILL.md. They are conservative screening cut-offs, not hard
biological truths — the report labels each check PASS / WARN / FAIL / N/A and
explains what a WARN means so a downstream agent can reason about it.

Usage:
    python lorerna_interpret.py --results_dir results/ --output lorerna_interpretation
    python lorerna_interpret.py --results_dir results/ \
        --condition_a Control --condition_b KD --alpha 0.05

Author: LoReRNA project. License: MIT.
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import platform
import shutil
import sys
import textwrap
from datetime import datetime, timezone

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------- #
# Interpretation thresholds — see SKILL.md § "QC thresholds & rationale"
# --------------------------------------------------------------------------- #
THRESHOLDS = {
    # samtools flagstat primary-mapping rate (mapped primary / total primary)
    "map_rate_warn": 0.80,   # below this: alignment/reference problem likely
    "map_rate_fail": 0.60,

    # IsoQuant unique + unique_minor_difference fraction of assigned reads
    "isoquant_unique_warn": 0.30,   # long-read dRNA typically 0.40–0.70
    "isoquant_unique_fail": 0.15,

    # IsoQuant not_assigned fraction
    "isoquant_unassigned_warn": 0.40,

    # MisER realn pass rate (passed_read_events / total_read_events)
    "miser_pass_rate_warn": 0.50,

    # DTE inferential uncertainty (fishpond meanInfRV): median across sig hits
    "infrv_median_warn": 1.0,    # high => quant uncertainty inflates hits
    # per-transcript InfRV above which a hit is flagged as low-confidence
    "infrv_hit_warn": 3.0,

    # p-value histogram health. Fraction of features in the first bin [0, 0.05].
    # Under the null this is ~alpha (=0.05). A healthy anti-conservative test
    # is enriched here. A "hump near 1" (conservative / mis-calibrated) or a
    # spike well above uniform everywhere is a red flag.
    "pval_null_frac": 0.05,
    "pval_first_bin_low": 0.04,   # < this => almost no signal / conservative
    "pval_last_bin_hi": 0.12,     # frac in [0.95,1.0] above this => U/right-skew

    # tx2gene mapping completeness (fraction of quantified tx with a gene)
    "tx2gene_unmatched_warn": 0.10,
}

ANALYSES = ("DTE", "DTU", "DGE")
ISOQUANT_TYPES = ["unique", "unique_minor_difference", "ambiguous",
                  "inconsistent", "not_assigned"]


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #
def _first(*paths):
    """Return the first path that exists, else None."""
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def _read_csv(path, **kw):
    try:
        return pd.read_csv(path, **kw)
    except Exception as e:  # noqa: BLE001
        sys.stderr.write(f"  WARN: could not read {path}: {e}\n")
        return None


def _status(value, warn, fail, higher_is_better=True):
    """Return PASS/WARN/FAIL for a numeric value against two thresholds."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "N/A"
    if higher_is_better:
        if value < fail:
            return "FAIL"
        if value < warn:
            return "WARN"
        return "PASS"
    else:
        if value > fail:
            return "FAIL"
        if value > warn:
            return "WARN"
        return "PASS"


def _pct(x):
    return "N/A" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x * 100:.1f}%"


# --------------------------------------------------------------------------- #
# Parsers — one per LoReRNA output family. All degrade gracefully.
# --------------------------------------------------------------------------- #
def parse_conditions(root):
    """06_swish/conditions.csv → DataFrame(sample_id, condition, pair, batch)."""
    path = _first(os.path.join(root, "06_swish", "conditions.csv"))
    if not path:
        return None, path
    df = _read_csv(path)
    return df, path


def infer_conditions(cond_df, a, b):
    """Pick condition_a / condition_b if the user did not supply them."""
    if a and b:
        return a, b
    if cond_df is None or "condition" not in cond_df.columns:
        return a, b
    levels = list(pd.unique(cond_df["condition"].dropna()))
    if len(levels) >= 2 and not a and not b:
        # Alphabetical for determinism; a = reference. User can override.
        levels_sorted = sorted(levels)
        return levels_sorted[0], levels_sorted[1]
    return a, b


def parse_samtools(root):
    """07_multiqc/samtools/*.flagstat → per-sample primary mapping rate."""
    out = {}
    for fp in sorted(glob.glob(os.path.join(root, "07_multiqc", "samtools", "*flagstat*"))):
        sample = os.path.basename(fp)
        for suf in (".flagstat", ".txt", ".flagstat.txt"):
            if sample.endswith(suf):
                sample = sample[: -len(suf)]
        total_primary = mapped_primary = None
        try:
            with open(fp) as fh:
                for line in fh:
                    low = line.lower()
                    n = int(line.split()[0]) if line.split() and line.split()[0].isdigit() else None
                    if n is None:
                        continue
                    if "primary" in low and "mapped" in low and "%" in line:
                        mapped_primary = n
                    elif low.strip().endswith("primary") or " primary" in low and "mapped" not in low:
                        total_primary = n
        except Exception as e:  # noqa: BLE001
            sys.stderr.write(f"  WARN: flagstat parse failed {fp}: {e}\n")
            continue
        rate = (mapped_primary / total_primary) if (total_primary and mapped_primary is not None) else None
        out[sample] = {"total_primary": total_primary,
                       "mapped_primary": mapped_primary,
                       "map_rate": rate}
    return out


def parse_isoquant_qc(root):
    """07_multiqc/isoquant_qc/*_isoquant_qc.tsv → assignment fractions."""
    out = {}
    for fp in sorted(glob.glob(os.path.join(root, "07_multiqc", "isoquant_qc", "*_isoquant_qc.tsv"))):
        df = _read_csv(fp, sep="\t")
        if df is None or "assignment_type" not in df.columns:
            continue
        sample = df["sample"].iloc[0] if "sample" in df.columns else \
            os.path.basename(fp).replace("_isoquant_qc.tsv", "")
        total_row = df[df["assignment_type"] == "total"]
        total = int(total_row["count"].iloc[0]) if len(total_row) else int(df["count"].sum())
        counts = {t: int(df.loc[df["assignment_type"] == t, "count"].sum()) for t in ISOQUANT_TYPES}
        uniq = (counts["unique"] + counts["unique_minor_difference"]) / total if total else None
        unassigned = counts["not_assigned"] / total if total else None
        out[sample] = {"total_reads": total, "counts": counts,
                       "unique_frac": uniq, "unassigned_frac": unassigned}
    return out


def parse_miser_qc(root):
    """01_miser_qc/<sample>/<sample>.rescue_metrics.tsv → rescue metrics."""
    out = {}
    for fp in sorted(glob.glob(os.path.join(root, "01_miser_qc", "**", "*.rescue_metrics.tsv"),
                               recursive=True)):
        df = _read_csv(fp, sep="\t")
        if df is None or len(df) == 0:
            continue
        row = df.iloc[0].to_dict()
        sample = row.get("sample", os.path.basename(fp).replace(".rescue_metrics.tsv", ""))
        pr = row.get("pass_rate_pct")
        out[sample] = {
            "pass_rate": (float(pr) / 100.0) if pr is not None and not pd.isna(pr) else None,
            "unique_microexons": int(row["unique_microexons"]) if "unique_microexons" in row and not pd.isna(row["unique_microexons"]) else None,
            "total_read_events": int(row["total_read_events"]) if "total_read_events" in row and not pd.isna(row["total_read_events"]) else None,
            "median_exon_size": row.get("median_exon_size"),
        }
    return out


def parse_tx2gene(root):
    path = _first(os.path.join(root, "04_oarfish_reference", "tx2gene.tsv"))
    if not path:
        return None, path
    try:
        with open(path) as fh:
            n = sum(1 for _ in fh)
        return n, path
    except Exception:  # noqa: BLE001
        return None, path


def _pvalue_health(pvals):
    """Diagnose a p-value histogram. Returns (status, first_bin_frac, last_bin_frac, note)."""
    pvals = pd.to_numeric(pd.Series(pvals), errors="coerce").dropna()
    if len(pvals) < 20:
        return "N/A", None, None, "too few tested features to assess distribution"
    first = float((pvals <= 0.05).mean())
    last = float((pvals >= 0.95).mean())
    if last > THRESHOLDS["pval_last_bin_hi"] and last > first:
        return ("FAIL", first, last,
                "hump near p=1 (conservative / mis-specified design or batch confound)")
    if first < THRESHOLDS["pval_first_bin_low"]:
        return ("WARN", first, last,
                "depleted near 0 — fewer small p-values than the uniform expectation (~0.05); "
                "the test is likely conservative, or the comparison is underpowered")
    return ("PASS", first, last,
            "anti-conservative or uniform — not depleted near 0, as expected for a healthy test")


def parse_swish_analysis(root, analysis, alpha):
    """06_swish/results/<A>_{full,all}_results.csv → result summary + top hits.

    Accepts both `_full_results.csv` (current swish_analysis.R output) and the
    legacy `_all_results.csv` name as the all-features table. `_full_results` is
    preferred; the actual filename read is surfaced in the report's provenance.
    """
    rdir = os.path.join(root, "06_swish", "results")
    full = _first(os.path.join(rdir, f"{analysis}_full_results.csv"),
                  os.path.join(rdir, f"{analysis}_all_results.csv"))
    if not full:
        return None
    df = _read_csv(full)
    if df is None or len(df) == 0:
        return None

    id_col = "gene_id" if analysis == "DGE" else "transcript_id"
    if id_col not in df.columns:
        id_col = df.columns[0]

    q = pd.to_numeric(df.get("qvalue"), errors="coerce")
    lfc = pd.to_numeric(df.get("log2FC"), errors="coerce")
    sig = q.notna() & (q < alpha)
    up = sig & (lfc > 0)
    dn = sig & (lfc < 0)

    ph_status, first_frac, last_frac, ph_note = _pvalue_health(df.get("pvalue"))

    infrv_median = None
    infrv_flagged = 0
    if "meanInfRV" in df.columns:
        irv = pd.to_numeric(df["meanInfRV"], errors="coerce")
        if sig.any():
            infrv_median = float(np.nanmedian(irv[sig])) if sig.any() else None
        infrv_flagged = int((sig & (irv > THRESHOLDS["infrv_hit_warn"])).sum())

    # Top hits: significant, ordered by qvalue then |log2FC| (as swish CSVs already are)
    top = df[sig].copy()
    sort_cols = [c for c in ("qvalue",) if c in top.columns]
    if sort_cols:
        top = top.assign(_abslfc=lfc[sig].abs().values).sort_values(
            ["qvalue", "_abslfc"], ascending=[True, False]).drop(columns="_abslfc")

    keep, seen = [], set()
    for c in (id_col, "gene_id", "log2FC", "qvalue", "pvalue", "meanInfRV", "log10mean"):
        if c in top.columns and c not in seen:
            keep.append(c); seen.add(c)
    top_hits = top[keep].head(25) if len(top) else top[keep]

    return {
        "analysis": analysis,
        "id_col": id_col,
        "n_tested": int(len(df)),
        "n_sig": int(sig.sum()),
        "n_up": int(up.sum()),
        "n_down": int(dn.sum()),
        "sig_frac": float(sig.mean()),
        "pval_health": {"status": ph_status, "first_bin_frac": first_frac,
                        "last_bin_frac": last_frac, "note": ph_note},
        "infrv_median_sig": infrv_median,
        "infrv_flagged_hits": infrv_flagged,
        "top_hits": top_hits,
        "full_path": full,
    }


def parse_swish_log_summary(root):
    """06_swish/logs/swish_summary_mqc.tsv → cross-check counts (if present)."""
    path = _first(*glob.glob(os.path.join(root, "06_swish", "logs", "*summary_mqc.tsv")))
    if not path:
        return None
    df = _read_csv(path, sep="\t")
    if df is None or len(df) == 0:
        return None
    return df.iloc[0].to_dict()


# --------------------------------------------------------------------------- #
# QC roll-up
# --------------------------------------------------------------------------- #
def build_qc_summary(samtools, isoquant, miser):
    samples = sorted(set(samtools) | set(isoquant) | set(miser))
    rows = []
    for s in samples:
        st = samtools.get(s, {})
        iq = isoquant.get(s, {})
        ms = miser.get(s, {})
        rows.append({
            "sample": s,
            "map_rate": st.get("map_rate"),
            "map_status": _status(st.get("map_rate"),
                                  THRESHOLDS["map_rate_warn"], THRESHOLDS["map_rate_fail"], True),
            "isoquant_unique_frac": iq.get("unique_frac"),
            "isoquant_status": _status(iq.get("unique_frac"),
                                       THRESHOLDS["isoquant_unique_warn"],
                                       THRESHOLDS["isoquant_unique_fail"], True),
            "isoquant_unassigned_frac": iq.get("unassigned_frac"),
            "miser_pass_rate": ms.get("pass_rate"),
            "miser_microexons": ms.get("unique_microexons"),
        })
    return pd.DataFrame(rows)


def collect_flags(qc_df, swish, qc_present):
    """Produce a flat list of interpretation flags (level, area, message).

    `qc_present` is a dict {family: bool} recording which QC input families were
    actually found on disk. Absence of QC data is NOT the same as passing QC, so
    a run with no QC files is flagged WARN, never silently PASS.
    """
    flags = []

    def add(level, area, msg):
        flags.append({"level": level, "area": area, "message": msg})

    present = [k for k, v in qc_present.items() if v]
    missing = [k for k, v in qc_present.items() if not v]
    if not present:
        add("WARN", "qc",
            "No QC files found (samtools flagstat, IsoQuant QC, MisER metrics) — sample "
            "quality could NOT be assessed. This verdict reflects the statistical checks "
            "only, not alignment/assignment QC.")
    elif missing:
        add("INFO", "qc",
            f"Partial QC coverage: {', '.join(missing)} file(s) absent — those per-sample "
            "checks were skipped for the affected samples.")

    if qc_df is not None and len(qc_df):
        bad_map = qc_df[qc_df["map_status"] == "FAIL"]["sample"].tolist()
        warn_map = qc_df[qc_df["map_status"] == "WARN"]["sample"].tolist()
        for s in bad_map:
            add("FAIL", "alignment", f"{s}: primary mapping rate below "
                f"{_pct(THRESHOLDS['map_rate_fail'])} — check reference / basecalling.")
        for s in warn_map:
            add("WARN", "alignment", f"{s}: primary mapping rate below "
                f"{_pct(THRESHOLDS['map_rate_warn'])}.")

        bad_iq = qc_df[qc_df["isoquant_status"].isin(["WARN", "FAIL"])]
        for _, r in bad_iq.iterrows():
            add(r["isoquant_status"], "isoquant",
                f"{r['sample']}: only {_pct(r['isoquant_unique_frac'])} of reads uniquely "
                "assigned to an isoform — quantification is noisier for this sample.")

        for _, r in qc_df.iterrows():
            mp = r.get("miser_pass_rate")
            if mp is not None and not pd.isna(mp) and mp < THRESHOLDS["miser_pass_rate_warn"]:
                add("WARN", "miser",
                    f"{r['sample']}: MisER realignment pass rate {_pct(mp)} — most micro-exon "
                    "rescue candidates were rejected (usually benign, but note if rescue was the goal).")

    for a in ANALYSES:
        s = swish.get(a)
        if not s:
            add("WARN", a, f"{a} results not found — analysis may not have run.")
            continue
        ph = s["pval_health"]
        if ph["status"] == "FAIL":
            add("FAIL", a, f"{a} p-value histogram: {ph['note']}. Treat significance calls with caution.")
        elif ph["status"] == "WARN":
            add("WARN", a, f"{a} p-value histogram: {ph['note']}.")
        if s["n_sig"] == 0:
            add("WARN", a, f"{a}: zero significant features at the chosen FDR — no detectable effect or underpowered.")
        if a == "DTE" and s["infrv_median_sig"] is not None and \
                s["infrv_median_sig"] > THRESHOLDS["infrv_median_warn"]:
            add("WARN", "DTE",
                f"DTE: median inferential uncertainty of significant hits is high "
                f"(InfRV={s['infrv_median_sig']:.2f}); {s['infrv_flagged_hits']} hits exceed "
                f"InfRV>{THRESHOLDS['infrv_hit_warn']} and rest on uncertain quantification.")

    if not any(f["level"] in ("FAIL", "WARN") for f in flags):
        scope = "QC data present and no" if present else "No"
        flags.append({"level": "PASS", "area": "overall",
                      "message": f"{scope} QC or statistical red flags detected by automated screening."})
    return flags


# --------------------------------------------------------------------------- #
# Figures (optional)
# --------------------------------------------------------------------------- #
def make_figures(swish, figdir, cond_a, cond_b):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # noqa: BLE001
        sys.stderr.write(f"  WARN: matplotlib unavailable, skipping figures ({e})\n")
        return []

    os.makedirs(figdir, exist_ok=True)
    written = []

    # Up/down summary bars
    present = [a for a in ANALYSES if swish.get(a)]
    if present:
        ups = [swish[a]["n_up"] for a in present]
        dns = [-swish[a]["n_down"] for a in present]
        fig, ax = plt.subplots(figsize=(6, 4))
        x = np.arange(len(present))
        ax.bar(x, ups, color="#E74C3C", label="Up")
        ax.bar(x, dns, color="#3498DB", label="Down")
        ax.axhline(0, color="grey", lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(present)
        ax.set_ylabel("Significant features")
        ax.set_title(f"LoReRNA significant features ({cond_b} vs {cond_a})")
        ax.yaxis.set_major_formatter(lambda v, _pos: f"{abs(int(v))}")
        ax.legend()
        fig.tight_layout()
        p = os.path.join(figdir, "de_summary.png")
        fig.savefig(p, dpi=140)
        plt.close(fig)
        written.append(p)

    # p-value histograms
    present_full = [a for a in present if os.path.exists(swish[a]["full_path"])]
    if present_full:
        fig, axes = plt.subplots(1, len(present_full), figsize=(4 * len(present_full), 3.2), squeeze=False)
        for ax, a in zip(axes[0], present_full):
            df = pd.read_csv(swish[a]["full_path"])
            pv = pd.to_numeric(df.get("pvalue"), errors="coerce").dropna()
            ax.hist(pv, bins=40, color="#7f8c8d", edgecolor="white", linewidth=0.3)
            ax.axhline(len(pv) / 40, color="#E74C3C", ls="--", lw=0.8)
            ax.set_title(f"{a}  ({swish[a]['pval_health']['status']})")
            ax.set_xlabel("p-value")
        axes[0][0].set_ylabel("frequency")
        fig.suptitle("P-value distributions (dashed = uniform null)")
        fig.tight_layout()
        p = os.path.join(figdir, "pvalue_histograms.png")
        fig.savefig(p, dpi=140)
        plt.close(fig)
        written.append(p)

    return written


# --------------------------------------------------------------------------- #
# Report writer
# --------------------------------------------------------------------------- #
def write_report(out, meta, qc_df, swish, flags, log_summary):
    lines = []
    w = lines.append

    w(f"# LoReRNA interpretation — {meta['cond_b']} vs {meta['cond_a']}\n")
    w(f"_Generated {meta['generated']} by lorerna-interpret. "
      f"FDR threshold (alpha) = {meta['alpha']}._\n")
    w("> This report interprets an existing LoReRNA run. It runs no new analysis. "
      "Automated QC screening is advisory — thresholds are documented in SKILL.md.\n")

    # --- Headline ---
    w("## Headline\n")
    fail = [f for f in flags if f["level"] == "FAIL"]
    warn = [f for f in flags if f["level"] == "WARN"]
    verdict = ("🔴 FAIL — results present but at least one blocking QC issue" if fail
               else "🟠 WARN — usable, with caveats to check" if warn
               else "🟢 PASS — no automated red flags")
    w(f"**Overall QC verdict: {verdict}.**\n")
    counts = ", ".join(
        f"{a}: {swish[a]['n_sig']} sig ({swish[a]['n_up']}↑ / {swish[a]['n_down']}↓)"
        for a in ANALYSES if swish.get(a)) or "no swish results found"
    w(f"Significant features at FDR<{meta['alpha']} — {counts}.\n")

    # --- Flags ---
    w("## QC & statistical flags\n")
    if flags:
        icon = {"FAIL": "🔴", "WARN": "🟠", "INFO": "🔵", "PASS": "🟢"}
        order = {"FAIL": 0, "WARN": 1, "INFO": 2, "PASS": 3}
        for f in sorted(flags, key=lambda x: order.get(x["level"], 4)):
            w(f"- {icon.get(f['level'], '•')} **{f['level']}** [{f['area']}] {f['message']}")
        w("")

    # --- Per-sample QC ---
    w("## Per-sample QC\n")
    if qc_df is not None and len(qc_df):
        w("| Sample | Map rate | IsoQuant unique | Unassigned | MisER pass | Micro-exons |")
        w("|---|---|---|---|---|---|")
        for _, r in qc_df.iterrows():
            w(f"| {r['sample']} | {_pct(r['map_rate'])} ({r['map_status']}) | "
              f"{_pct(r['isoquant_unique_frac'])} ({r['isoquant_status']}) | "
              f"{_pct(r['isoquant_unassigned_frac'])} | {_pct(r['miser_pass_rate'])} | "
              f"{r['miser_microexons'] if r['miser_microexons'] is not None else 'N/A'} |")
        w("")
        w(f"_Mapping WARN<{_pct(THRESHOLDS['map_rate_warn'])} / FAIL<{_pct(THRESHOLDS['map_rate_fail'])}; "
          f"IsoQuant unique WARN<{_pct(THRESHOLDS['isoquant_unique_warn'])} / "
          f"FAIL<{_pct(THRESHOLDS['isoquant_unique_fail'])}._\n")
    else:
        w("_No per-sample QC files found (07_multiqc/samtools, 07_multiqc/isoquant_qc, 01_miser_qc)._\n")

    # --- Results detail ---
    for a in ANALYSES:
        s = swish.get(a)
        title = {"DTE": "Differential Transcript Expression (DTE)",
                 "DTU": "Differential Transcript Usage (DTU)",
                 "DGE": "Differential Gene Expression (DGE)"}[a]
        w(f"## {title}\n")
        if not s:
            w("_Not found._\n")
            continue
        w(f"- Tested: **{s['n_tested']}**  ·  significant (FDR<{meta['alpha']}): "
          f"**{s['n_sig']}** ({s['sig_frac'] * 100:.1f}%)")
        direction = ("higher in " + meta['cond_b']) if a != "DTU" else ("shifted toward in " + meta['cond_b'])
        w(f"- Up: **{s['n_up']}** ({direction}) · Down: **{s['n_down']}**")
        ph = s["pval_health"]
        w(f"- P-value histogram: **{ph['status']}** — {ph['note']}")
        if a == "DTE" and s["infrv_median_sig"] is not None:
            w(f"- Median inferential uncertainty of hits (InfRV): {s['infrv_median_sig']:.2f} "
              f"({s['infrv_flagged_hits']} hits above InfRV>{THRESHOLDS['infrv_hit_warn']})")
        w("")
        if len(s["top_hits"]):
            w(f"Top hits (from `{os.path.relpath(s['full_path'], meta['results_dir'])}` "
              f"in the source run):\n")
            w(s["top_hits"].head(10).to_markdown(index=False))
            w("")

    # --- What each result means ---
    w("## How to read these results\n")
    w(textwrap.dedent(f"""\
        - **log2FC** is `log2({meta['cond_b']} / {meta['cond_a']})`: positive = higher in
          **{meta['cond_b']}**, negative = higher in **{meta['cond_a']}**.
        - **DTE** = which transcripts change in absolute abundance.
        - **DTU** = which transcripts change as a *proportion* of their gene (isoform switching);
          log2FC here is a shift in isoform proportion, not absolute expression. A gene can be
          DTU-significant with no DGE change.
        - **DGE** = gene-level abundance, aggregated from transcript counts.
        - **qvalue** is the swish permutation FDR. Significance = qvalue < {meta['alpha']}.
        - **InfRV** (DTE only) is inferential uncertainty from oarfish bootstraps: high InfRV
          means the count for that transcript is not well determined by the reads, so trust its
          fold-change less.
        - Prefer the transcript/gene *names* in `tables/*_top_hits.csv` for follow-up; the
          `_full_results.csv` files hold every tested feature for custom thresholds.
    """))

    if log_summary:
        w("## Pipeline-reported summary (cross-check)\n")
        w("```")
        for k, v in log_summary.items():
            w(f"{k}: {v}")
        w("```\n")

    w("## Provenance\n")
    w(f"- Source run: `{meta['results_dir']}`")
    w(f"- Files consumed: {meta['files_consumed']}")
    w("- Reproducibility: see `reproducibility/commands.sh`, `environment.yml`, `checksums.sha256`.\n")

    with open(os.path.join(out, "report.md"), "w") as fh:
        fh.write("\n".join(lines))


# --------------------------------------------------------------------------- #
# Reproducibility bundle
# --------------------------------------------------------------------------- #
def write_reproducibility(out, argv):
    rdir = os.path.join(out, "reproducibility")
    os.makedirs(rdir, exist_ok=True)

    with open(os.path.join(rdir, "commands.sh"), "w") as fh:
        fh.write("#!/usr/bin/env bash\n# Replay lorerna-interpret\nset -euo pipefail\n")
        fh.write("python " + " ".join(_shquote(a) for a in argv) + "\n")

    versions = {}
    for mod in ("pandas", "numpy"):
        try:
            versions[mod] = __import__(mod).__version__
        except Exception:  # noqa: BLE001
            versions[mod] = "not-installed"
    try:
        import matplotlib
        versions["matplotlib"] = matplotlib.__version__
    except Exception:  # noqa: BLE001
        versions["matplotlib"] = "not-installed"

    with open(os.path.join(rdir, "environment.yml"), "w") as fh:
        fh.write("name: lorerna-interpret\n")
        fh.write(f"# python: {platform.python_version()}  ({platform.platform()})\n")
        fh.write("dependencies:\n")
        fh.write(f"  - python={platform.python_version()}\n")
        fh.write("  - pip:\n")
        for k, v in versions.items():
            fh.write(f"    - {k}=={v}\n")


def _shquote(s):
    if s and all(c.isalnum() or c in "._-/=" for c in s):
        return s
    return "'" + s.replace("'", "'\\''") + "'"


def write_checksums(out):
    lines = []
    for dirpath, _dirs, files in os.walk(out):
        for f in sorted(files):
            if f == "checksums.sha256":
                continue
            fp = os.path.join(dirpath, f)
            h = hashlib.sha256()
            with open(fp, "rb") as fh:
                for chunk in iter(lambda: fh.read(65536), b""):
                    h.update(chunk)
            lines.append(f"{h.hexdigest()}  {os.path.relpath(fp, out)}")
    with open(os.path.join(out, "reproducibility", "checksums.sha256"), "w") as fh:
        fh.write("\n".join(sorted(lines)) + "\n")


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Interpret a LoReRNA output directory.")
    ap.add_argument("--results_dir", required=True, help="LoReRNA --outdir directory to interpret")
    ap.add_argument("--output", default="lorerna_interpretation", help="Output bundle directory")
    ap.add_argument("--condition_a", default=None, help="Reference condition (log2FC denominator)")
    ap.add_argument("--condition_b", default=None, help="Test condition (log2FC numerator)")
    ap.add_argument("--alpha", type=float, default=0.05, help="FDR threshold for significance")
    ap.add_argument("--no-figures", action="store_true", help="Skip PNG figures")
    ap.add_argument("--force", action="store_true", help="Overwrite existing output directory")
    args = ap.parse_args()

    root = args.results_dir
    if not os.path.isdir(root):
        sys.exit(f"ERROR: results_dir not found: {root}")

    out = args.output
    if os.path.exists(out) and os.listdir(out) and not args.force:
        sys.exit(f"ERROR: output '{out}' exists and is not empty. Use --force to overwrite.")
    os.makedirs(os.path.join(out, "tables"), exist_ok=True)

    print(f"[lorerna-interpret] reading {root}")

    cond_df, cond_path = parse_conditions(root)
    cond_a, cond_b = infer_conditions(cond_df, args.condition_a, args.condition_b)
    cond_a = cond_a or "condition_a"
    cond_b = cond_b or "condition_b"

    samtools = parse_samtools(root)
    isoquant = parse_isoquant_qc(root)
    miser = parse_miser_qc(root)
    tx2gene_n, tx2gene_path = parse_tx2gene(root)

    swish = {a: parse_swish_analysis(root, a, args.alpha) for a in ANALYSES}
    swish = {a: v for a, v in swish.items() if v is not None}
    log_summary = parse_swish_log_summary(root)

    qc_df = build_qc_summary(samtools, isoquant, miser)
    qc_present = {"samtools": bool(samtools), "isoquant": bool(isoquant), "miser": bool(miser)}
    flags = collect_flags(qc_df, swish, qc_present)

    # --- tables ---
    tdir = os.path.join(out, "tables")
    if len(qc_df):
        qc_df.to_csv(os.path.join(tdir, "qc_summary.csv"), index=False)
    summ_rows = [{"analysis": a, "tested": swish[a]["n_tested"], "significant": swish[a]["n_sig"],
                  "up": swish[a]["n_up"], "down": swish[a]["n_down"],
                  "pvalue_health": swish[a]["pval_health"]["status"]}
                 for a in ANALYSES if swish.get(a)]
    if summ_rows:
        pd.DataFrame(summ_rows).to_csv(os.path.join(tdir, "analysis_summary.csv"), index=False)
    for a in ANALYSES:
        if swish.get(a) and len(swish[a]["top_hits"]):
            swish[a]["top_hits"].to_csv(os.path.join(tdir, f"{a}_top_hits.csv"), index=False)

    # --- figures ---
    figs = [] if args.no_figures else make_figures(swish, os.path.join(out, "figures"), cond_a, cond_b)

    files_consumed = sum(x is not None for x in
                         [cond_path, tx2gene_path]) + len(samtools) + len(isoquant) + len(miser) + len(swish)

    meta = {
        "generated": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "results_dir": os.path.abspath(root),
        "cond_a": cond_a, "cond_b": cond_b, "alpha": args.alpha,
        "files_consumed": files_consumed,
    }

    # --- result.json ---
    result = {
        "schema": "lorerna-interpret/1.0",
        "generated": meta["generated"],
        "results_dir": meta["results_dir"],
        "condition_a": cond_a, "condition_b": cond_b, "alpha": args.alpha,
        "verdict": ("FAIL" if any(f["level"] == "FAIL" for f in flags)
                    else "WARN" if any(f["level"] == "WARN" for f in flags) else "PASS"),
        "qc_assessed": any(qc_present.values()),
        "qc_families_present": [k for k, v in qc_present.items() if v],
        "qc_families_missing": [k for k, v in qc_present.items() if not v],
        "flags": flags,
        "qc_per_sample": qc_df.to_dict(orient="records") if len(qc_df) else [],
        "analyses": {a: {k: v for k, v in swish[a].items() if k != "top_hits"}
                     for a in ANALYSES if swish.get(a)},
        "figures": [os.path.relpath(f, out) for f in figs],
        "pipeline_reported_summary": log_summary,
    }
    with open(os.path.join(out, "result.json"), "w") as fh:
        json.dump(result, fh, indent=2, default=str)

    write_report(out, meta, qc_df, swish, flags, log_summary)
    write_reproducibility(out, sys.argv)
    write_checksums(out)

    print(f"[lorerna-interpret] verdict: {result['verdict']}")
    print(f"[lorerna-interpret] wrote {out}/report.md, result.json, tables/, "
          f"{'figures/, ' if figs else ''}reproducibility/")


if __name__ == "__main__":
    main()
