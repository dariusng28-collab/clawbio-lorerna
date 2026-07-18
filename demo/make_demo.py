#!/usr/bin/env python3
"""
make_demo.py — synthesise a tiny, structurally-faithful LoReRNA output tree.

Produces just enough of the real directory layout (06_swish, 07_multiqc,
01_miser_qc, 04_oarfish_reference) for `lorerna_interpret.py` to run against
without needing a multi-hour pipeline run. Values are fabricated but plausible;
one sample is deliberately given a low mapping rate so the QC screening has
something to flag.

    python make_demo.py --out demo/lorerna_output
"""
import argparse
import os
import numpy as np
import pandas as pd

rng = np.random.default_rng(7)
SAMPLES = [("Control_1", "Control"), ("Control_2", "Control"), ("Control_3", "Control"),
           ("KD_1", "KD"), ("KD_2", "KD"), ("KD_3", "KD")]


def swish_table(n, kind):
    """Fabricate a *_full_results.csv with a realistic anti-conservative p-dist."""
    frac_de = 0.08
    is_de = rng.random(n) < frac_de
    pv = np.where(is_de, rng.beta(0.3, 6, n), rng.uniform(0, 1, n))
    # BH-ish qvalue approximation for demo realism
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    qv = np.empty(n); qv[order] = np.clip(q, 0, 1)
    lfc = np.where(is_de, rng.normal(0, 2.5, n), rng.normal(0, 0.4, n))
    df = pd.DataFrame({
        "log10mean": rng.uniform(0.5, 4, n),
        "log2FC": lfc.round(3),
        "stat": rng.normal(0, 1, n).round(3),
        "pvalue": pv.round(5),
        "qvalue": qv.round(5),
    })
    if kind == "DGE":
        df.insert(0, "gene_id", [f"GENE{i:04d}" for i in range(n)])
    else:
        df.insert(0, "transcript_id", [f"TX{i:05d}" for i in range(n)])
        df.insert(1, "gene_id", [f"GENE{i % (n // 3):04d}" for i in range(n)])
        if kind == "DTE":
            df["meanInfRV"] = np.abs(rng.normal(0.4, 0.5, n)).round(3)
    return df.sort_values("qvalue").reset_index(drop=True)


def write_sig_csvs(df, prefix, out, alpha=0.05):
    df = df.copy()
    sig = df["qvalue"] < alpha
    df.to_csv(os.path.join(out, f"{prefix}_full_results.csv"), index=False)
    df[sig].to_csv(os.path.join(out, f"{prefix}_all_significant.csv"), index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="demo/lorerna_output")
    args = ap.parse_args()
    root = args.out

    # 06_swish
    res = os.path.join(root, "06_swish", "results")
    logs = os.path.join(root, "06_swish", "logs")
    os.makedirs(res, exist_ok=True); os.makedirs(logs, exist_ok=True)
    dte = swish_table(1200, "DTE"); write_sig_csvs(dte, "DTE", res)
    dtu = swish_table(1200, "DTU"); write_sig_csvs(dtu, "DTU", res)
    dge = swish_table(600, "DGE");  write_sig_csvs(dge, "DGE", res)

    with open(os.path.join(root, "06_swish", "conditions.csv"), "w") as fh:
        fh.write("sample_id,condition,pair,batch\n")
        for s, c in SAMPLES:
            fh.write(f"{s},{c},,\n")

    n_dte = int((dte["qvalue"] < 0.05).sum())
    n_dge = int((dge["qvalue"] < 0.05).sum())
    with open(os.path.join(logs, "swish_summary_mqc.tsv"), "w") as fh:
        fh.write("Sample\tDTE_sig\tDTU_sig\tDGE_sig\n")
        fh.write(f"KD_vs_Control\t{n_dte}\t{int((dtu['qvalue']<0.05).sum())}\t{n_dge}\n")

    # 07_multiqc/samtools (flagstat) + isoquant_qc
    st = os.path.join(root, "07_multiqc", "samtools"); os.makedirs(st, exist_ok=True)
    iq = os.path.join(root, "07_multiqc", "isoquant_qc"); os.makedirs(iq, exist_ok=True)
    for i, (s, _c) in enumerate(SAMPLES):
        total = 2_000_000
        rate = 0.55 if s == "KD_2" else rng.uniform(0.90, 0.97)   # KD_2 = bad sample
        mapped = int(total * rate)
        with open(os.path.join(st, f"{s}.flagstat"), "w") as fh:
            fh.write(f"{total + 50000} + 0 in total (QC-passed reads + QC-failed reads)\n")
            fh.write(f"{total} + 0 primary\n")
            fh.write("0 + 0 secondary\n")
            fh.write("50000 + 0 supplementary\n")
            fh.write("0 + 0 duplicates\n")
            fh.write(f"{mapped} + 0 primary mapped ({rate*100:.2f}% : N/A)\n")

        uniq = 0.20 if s == "KD_2" else rng.uniform(0.45, 0.62)
        umd = 0.08
        amb = 0.15; inc = 0.05
        na = max(0.0, 1 - uniq - umd - amb - inc)
        counts = {"unique": uniq, "unique_minor_difference": umd, "ambiguous": amb,
                  "inconsistent": inc, "not_assigned": na}
        with open(os.path.join(iq, f"{s}_isoquant_qc.tsv"), "w") as fh:
            fh.write("sample\tassignment_type\tcount\tpercent\n")
            for t, frac in counts.items():
                fh.write(f"{s}\t{t}\t{int(frac*total)}\t{frac*100:.2f}\n")
            fh.write(f"{s}\ttotal\t{total}\t100.00\n")

    # 01_miser_qc
    for s, _c in SAMPLES:
        d = os.path.join(root, "01_miser_qc", s); os.makedirs(d, exist_ok=True)
        pr = rng.uniform(45, 80)
        with open(os.path.join(d, f"{s}.rescue_metrics.tsv"), "w") as fh:
            fh.write("sample\ttotal_read_events\tpassed_read_events\tpass_rate_pct\t"
                     "unique_microexons\tmedian_exon_size\n")
            fh.write(f"{s}\t12000\t{int(12000*pr/100)}\t{pr:.2f}\t{rng.integers(200,600)}\t18\n")

    # 04_oarfish_reference
    ref = os.path.join(root, "04_oarfish_reference"); os.makedirs(ref, exist_ok=True)
    with open(os.path.join(ref, "tx2gene.tsv"), "w") as fh:
        for i in range(1200):
            fh.write(f"TX{i:05d}\tGENE{i % 400:04d}\n")

    print(f"Demo LoReRNA output written to {root}")


if __name__ == "__main__":
    main()
