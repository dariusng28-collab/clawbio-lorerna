---
name: lorerna-interpret
description: Decode and QC-interpret the output directory of the LoReRNA long-read RNA-seq pipeline (MisER → IsoQuant → oarfish → swish). Reads the files LoReRNA already wrote and emits a QC verdict, DTE/DTU/DGE summary, top hits, and a reproducibility bundle. Does not re-run analysis.
license: MIT
metadata:
  version: 1.0.1
  tags:
  - long-read
  - direct-rna-seq
  - nanopore
  - pacbio
  - transcriptomics
  - differential-expression
  - DTE
  - DTU
  - DGE
  - isoform-switching
  - swish
  - fishpond
  - oarfish
  - isoquant
  - miser
  - QC-interpretation
  - nextflow
  openclaw:
    requires:
      bins:
      - python3
    always: false
    emoji: 🐛
    homepage: https://github.com/ClawBio/ClawBio
    os:
    - darwin
    - linux
    install:
    - kind: uv
      package: pandas
    - kind: uv
      package: numpy
    - kind: uv
      package: matplotlib
    - kind: uv
      package: tabulate
    trigger_keywords:
    - lorerna
    - lorerna output
    - lorerna results
    - interpret lorerna
    - long-read differential expression results
    - direct rna-seq results
    - swish results
    - DTE DTU DGE
    - isoform switching results
    - oarfish quant
    - isoquant read assignments
    - miser micro-exon
    - "06_swish"
    - "what do these long-read RNA results mean"
---

# 🐛 Interpret LoReRNA output

> **Compatibility:** targets the **LoReRNA v1.x** output layout
> (LoReRNA pipeline repo: `<add-your-lorerna-repo-url>`). If the pipeline changes
> its output directory structure or column names, update the paths in this file to match.

## Trigger

Use this skill whenever a user points at, pastes, or asks about the **output of the
LoReRNA pipeline** and wants to know what it means, whether it is trustworthy, or
what the top findings are. Fire on any of:

- "interpret my LoReRNA results", "read the LoReRNA output", "what do these results mean",
  "summarise the swish output", "is this long-read RNA-seq run any good?"
- A path that contains `06_swish/`, `05_oarfish/`, `03_isoquant/`, `01_miser/`,
  or files named `DTE_full_results.csv`, `DTU_all_significant.csv`, `DGE_*.csv`,
  `conditions.csv`, `*.rescue_metrics.tsv`, `*_isoquant_qc.tsv`, `tx2gene.tsv`.
- Any mention of **DTE / DTU / DGE**, **swish**, **fishpond**, **oarfish**, **IsoQuant**,
  **MisER**, **inferential replicates / InfRV**, or **isoform switching** in the context
  of a long-read (Nanopore direct-RNA / cDNA, PacBio) experiment.
- Questions about log2FC direction, qvalue/FDR meaning, or QC health of a long-read run.

Do **not** fire for short-read RNA-seq count-matrix DE (use `rnaseq-de`), for
nf-core/rnaseq (use `nfcore-rnaseq-wrapper`), or when the user wants to *run* an
alignment/quantification rather than *interpret an existing LoReRNA run*.

## Scope

One skill, one task: **interpret an existing LoReRNA output directory.** It reads
what the pipeline already produced, applies documented QC thresholds and result
semantics, and writes an audit-ready interpretation bundle. It does **not** run
MisER, IsoQuant, oarfish, or swish, and it never modifies the source run.

## Core Capabilities

1. Locate and parse every LoReRNA output family (results + QC), tolerant of partial runs.
2. Per-sample QC roll-up: primary mapping rate, IsoQuant unique-assignment rate,
   unassigned rate, MisER micro-exon rescue pass rate.
3. Statistical health checks: p-value histogram shape per analysis, DTE inferential
   uncertainty (InfRV), significant-feature counts and direction.
4. A single **PASS / WARN / FAIL** verdict with itemised, human-readable flags.
5. Result semantics: what DTE vs DTU vs DGE mean, log2FC direction, FDR cut-off.
6. Chainable outputs: `report.md`, `result.json`, top-hit tables, optional figures,
   and a reproducibility bundle (commands, environment, SHA-256 checksums).

## What LoReRNA produces (the input this skill reads)

LoReRNA is a Nextflow pipeline: genome-aligned BAMs → **MisER** (micro-exon rescue) →
**IsoQuant** (per-sample transcript assembly) → **oarfish** (transcript quantification
with bootstrap inferential replicates) → **swish/fishpond** (DTE·DTU·DGE) → MultiQC.
Its `--outdir` has this layout; this skill reads the **bold** files:

```
<outdir>/
├── 01_miser_qc/<sample>/<sample>.rescue_metrics.tsv   ← MisER rescue QC  (bold)
├── 03_isoquant/<sample>/*.transcript_counts.tsv       (per-sample counts; not required)
├── 04_oarfish_reference/tx2gene.tsv                    ← transcript→gene map (bold)
│                        gffcmp.stats
├── 05_oarfish/<sample>/<sample>.quant                  (counts+TPM; not required here)
│                       <sample>.infreps.pq             (bootstraps → InfRV, used by swish)
├── 06_swish/
│   ├── conditions.csv                                  ← sample_id,condition,pair,batch (bold)
│   ├── results/DTE_full_results.csv  DTE_all_significant.csv  DTE_upregulated.csv …   (bold)
│   │           DTU_full_results.csv  …   DGE_full_results.csv  …
│   ├── publication_plots/*.pdf                         (ready-made figures)
│   └── logs/swish_summary_mqc.tsv                      ← counts cross-check (bold)
└── 07_multiqc/
    ├── samtools/<sample>.flagstat                      ← mapping rate (bold)
    └── isoquant_qc/<sample>_isoquant_qc.tsv            ← assignment breakdown (bold)
```

## Result semantics — how to read swish output

The three analyses answer different questions. **log2FC is always `log2(condition_b / condition_a)`**
(positive = higher/shifted-toward **condition_b**). Significance is `qvalue < alpha` (default 0.05);
`qvalue` is the swish **permutation FDR**.

| File prefix | Question answered | log2FC means | Key columns |
|---|---|---|---|
| **DTE** | Which transcripts change in **absolute abundance**? | fold-change in transcript expression | `transcript_id, gene_id, log2FC, qvalue, pvalue, meanInfRV, log10mean` |
| **DTU** | Which transcripts change as a **proportion of their gene** (isoform switching)? | shift in isoform proportion, *not* absolute expression | `transcript_id, gene_id, log2FC, qvalue, pvalue, log10mean` |
| **DGE** | Which **genes** change in abundance (tx counts aggregated)? | fold-change in gene expression | `gene_id, log2FC, qvalue, pvalue, log10mean` |

Per analysis, LoReRNA writes four CSVs: `_full_results` (every tested feature — use for
custom thresholds), `_all_significant`, and up/down splits (`_upregulated`/`_downregulated`
for DTE·DGE; `_increased_usage`/`_decreased_usage` for DTU). Rows are pre-sorted:
significant first, then by ascending qvalue, then by descending |log2FC|.

Interpretation notes to convey to the user:
- A gene can be **DTU-significant with no DGE change** — the isoform mix shifts while total
  output is constant. This is the headline strength of long-read data; call it out.
- **DTE ≈ DGE for single-isoform genes**; they diverge for multi-isoform genes.
- **InfRV** (DTE `meanInfRV`) is *inferential relative variance* from oarfish bootstraps —
  how uncertain the count is given the reads. A significant DTE hit with high InfRV rests on
  shaky quantification; weight it less. This column does not exist for DTU/DGE.

## QC thresholds & rationale

These are **screening cut-offs**, not biological law. Each is a documented constant in
`lorerna_interpret.py` (`THRESHOLDS`), and every check is reported as PASS / WARN / FAIL / N/A
with a plain-language note so a downstream agent can override with judgement.

| Check | Source file | WARN | FAIL | Why |
|---|---|---|---|---|
| Primary mapping rate | `07_multiqc/samtools/*.flagstat` | < 80% | < 60% | Low mapping ⇒ wrong reference, contamination, or poor basecalling; quant unreliable. |
| IsoQuant unique-assignment fraction (`unique + unique_minor_difference`) | `07_multiqc/isoquant_qc/*_isoquant_qc.tsv` | < 30% | < 15% | Long-read dRNA usually lands 40–70% unique; low = ambiguous mapping, noisier counts. |
| IsoQuant unassigned fraction | same | > 40% | — | Many reads not attributable to any isoform. |
| MisER realn pass rate | `01_miser_qc/*/*.rescue_metrics.tsv` | < 50% | — | Most micro-exon rescue candidates rejected — usually benign; note only if rescue was a goal. |
| DTE p-value histogram | `DTE_full_results.csv` `pvalue` | depleted near 0 (first-bin frac < 0.04) | hump near p=1 | Healthy test is anti-conservative or ~uniform (first-bin frac ≥ ~0.05). Depletion near 0 = conservative/underpowered (WARN); a hump near p=1 signals a confounded or mis-specified design, e.g. batch not modelled (FAIL). |
| DTE median InfRV of hits | `DTE_full_results.csv` `meanInfRV` | > 1.0 | — | High uncertainty inflates apparent hits; per-hit InfRV > 3.0 flagged individually. |

**p-value histogram is the single most informative statistical QC.** Shape guide to relay:
anti-conservative (big spike at 0, ~flat elsewhere) = good, and a ~uniform histogram is also
PASS (no effect / underpowered, but not mis-calibrated); **depletion near 0** (fewer small
p-values than uniform) = conservative test = WARN; **hump near 1 or U-shaped = design problem
or mis-calibration — do not trust the significance list without investigating** (most often an
unmodelled batch/pair covariate; note LoReRNA auto-detects `pair`/`batch` columns in the
samplesheet).

## Input Contract

- `--results_dir` (required): a LoReRNA `--outdir`. Any subset of the layout above is
  accepted; missing families degrade to N/A rather than erroring.
- `--condition_a` / `--condition_b` (optional): reference and test condition. If omitted,
  read from `06_swish/conditions.csv` (alphabetical: first = reference). Setting these
  correctly matters only for the **direction wording** — it does not change the numbers,
  which were fixed when swish ran.
- `--alpha` (optional, default 0.05): FDR cut-off for counting significance. Because
  `_full_results.csv` holds every feature, significance can be recomputed at any alpha
  without re-running the pipeline.

## Output Structure

```
lorerna_interpretation/
├── report.md                       narrative interpretation + QC verdict
├── result.json                     machine-readable summary (schema lorerna-interpret/1.0)
├── tables/
│   ├── qc_summary.csv              per-sample mapping / assignment / rescue + status
│   ├── analysis_summary.csv        tested / sig / up / down / pvalue-health per analysis
│   ├── DTE_top_hits.csv            top significant transcripts (with gene, log2FC, q, InfRV)
│   ├── DTU_top_hits.csv            top isoform-switching transcripts
│   └── DGE_top_hits.csv            top significant genes
├── figures/                        (omit with --no-figures)
│   ├── de_summary.png              up/down bars across DTE·DTU·DGE
│   └── pvalue_histograms.png       p-value distribution per analysis
└── reproducibility/
    ├── commands.sh                 exact replay command
    ├── environment.yml             python + package versions
    └── checksums.sha256            SHA-256 of every emitted file
```

`result.json` top level: `verdict` (PASS/WARN/FAIL), `flags[]` (level·area·message,
where level ∈ FAIL/WARN/INFO/PASS), `qc_assessed` (bool) with `qc_families_present/missing`,
`qc_per_sample[]`, `analyses{DTE,DTU,DGE}` (counts + pvalue-health + InfRV),
`condition_a/b`, `alpha`, and `pipeline_reported_summary` (cross-check from swish log).

**QC-absence is not a pass.** If no QC files (samtools/IsoQuant/MisER) are found, the
verdict is **WARN** with `qc_assessed: false` and an explicit flag — never a silent PASS.
A PASS is only issued when QC data was actually present and clean.

## Usage

```bash
# Interpret a completed run (auto-detect conditions)
python lorerna_interpret.py --results_dir results/ --output lorerna_interpretation

# Set direction wording and FDR explicitly
python lorerna_interpret.py \
  --results_dir /path/to/results \
  --condition_a Control --condition_b KD \
  --alpha 0.05 \
  --output KD_vs_Control_interpretation

# Try it on the bundled synthetic run (one sample deliberately fails QC)
python demo/make_demo.py --out demo/lorerna_output
python lorerna_interpret.py --results_dir demo/lorerna_output --output /tmp/demo_interp --force
```

## Gotchas

- **Direction is a wording choice, not a recomputation.** `condition_a/b` only set which side
  "up" points to in prose; the log2FC signs are baked in by swish. If they are wrong, the whole
  narrative inverts — always confirm them against `conditions.csv` and `--swish_condition_a/b`
  from the original run.
- **DTU log2FC is a proportion shift, not expression.** Never describe a DTU hit as "more
  highly expressed" — it means the isoform's *share* of its gene changed.
- **DTE vs DGE disagreement is expected, not a bug**, for multi-isoform genes.
- **flagstat wording varies by samtools version.** The parser keys on the "primary" and
  "primary mapped" lines; if a sample's map rate reads N/A, check the flagstat format.
- **IsoQuant assignment-type names drift between versions** (e.g. `noninformative` →
  `not_assigned`); the upstream QC script normalises them, and this skill reads the normalised TSV.
- **Zero significant features** is a real result (no effect / underpowered), not an error —
  the report says so rather than failing.
- **A hump-near-1 p-value histogram usually means an unmodelled covariate.** Before trusting
  hits, check whether the samplesheet had a `batch`/`pair` column that should have been used.
- **Partial runs are fine.** Pointing at a run that only reached `06_swish` yields the DE
  interpretation with QC marked N/A; missing analyses are flagged, not fatal.

## Safety

- Read-only with respect to the source run; writes only under `--output`.
- Local-only processing; no network calls, no upload of results.
- Refuses to overwrite a non-empty `--output` unless `--force` is given.
- The report carries a disclaimer that QC screening is advisory and thresholds are the
  documented defaults above — clinical or publication decisions need human review.
