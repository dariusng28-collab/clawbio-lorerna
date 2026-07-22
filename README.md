# clawbio-lorerna

> A [ClawBio](https://github.com/ClawBio/ClawBio)-style AI agent skill that **decodes and
> QC-interprets the output of the LoReRNA long-read RNA-seq pipeline**
> (MisER → IsoQuant → oarfish → swish).

Point it at a finished LoReRNA `--outdir` and it reads the files the pipeline already
wrote, applies documented QC thresholds and result semantics, and emits a single
audit-ready interpretation bundle — a **PASS / WARN / FAIL verdict**, per-sample QC,
DTE/DTU/DGE summaries with top hits, and a reproducibility bundle. It runs **no** new
analysis and never modifies the source run.

The skill is `SKILL.md` (model-agnostic domain knowledge) plus `lorerna_interpret.py`
(a plain Python CLI). See **[`SKILL.md`](SKILL.md)** for the full spec: trigger phrasing,
result semantics (DTE vs DTU vs DGE, log2FC direction, InfRV), QC thresholds and their
rationale, output schema, and gotchas.

## Compatibility

Targets the **LoReRNA v1.x** output layout. If the pipeline changes its output directory
structure or column names, update the paths in `SKILL.md` and `lorerna_interpret.py`.
LoReRNA pipeline repo: `<add-your-lorerna-repo-url>`.

## Install

```bash
git clone https://github.com/dariusng28-collab/clawbio-lorerna.git
cd clawbio-lorerna
pip install -r requirements.txt          # or: uv pip install -r requirements.txt
```

**Use it as an agent skill** by dropping the folder where your agent discovers skills:

| Agent | Location |
|---|---|
| Claude Code | `~/.claude/skills/lorerna-interpret/` (personal) or `.claude/skills/lorerna-interpret/` (project) |
| ClawBio / OpenClaw | `skills/lorerna-interpret/` in your ClawBio checkout |
| ChatGPT / Custom GPT | paste `SKILL.md` into the GPT instructions; upload `lorerna_interpret.py`; run in Code Interpreter |
| Codex CLI / Agents SDK / API | point the agent at this folder, give it a shell tool, tell it to read `SKILL.md` then run the CLI |

Any agent that can read the markdown and run a shell command can use it. With no
integration at all you can still paste `SKILL.md` into a chat, run the command yourself,
and paste `report.md` back.

## Quick start

```bash
# Interpret a real run (conditions auto-detected from conditions.csv)
python lorerna_interpret.py --results_dir /path/to/results --output my_interpretation

# Set direction wording + FDR explicitly
python lorerna_interpret.py --results_dir /path/to/results \
  --condition_a Control --condition_b KD --alpha 0.05 --output KD_vs_Control

# Try the deterministic synthetic demo (one sample deliberately fails QC)
python demo/make_demo.py --out demo/lorerna_output
python lorerna_interpret.py --results_dir demo/lorerna_output --output /tmp/demo_interp --force
```

## Output

```
my_interpretation/
├── report.md                 narrative interpretation + QC verdict
├── result.json               machine-readable summary (schema lorerna-interpret/1.0)
├── tables/                   qc_summary, analysis_summary, {DTE,DTU,DGE}_top_hits
├── figures/                  de_summary.png, pvalue_histograms.png  (--no-figures to skip)
└── reproducibility/          commands.sh, environment.yml, checksums.sha256
```

## Caveats

- **QC thresholds are screening defaults, not biological law.** Mapping-rate, IsoQuant
  unique-assignment, InfRV and p-value-histogram cut-offs (documented in `SKILL.md`) are
  conservative starting points — tune them to your own cohort's typical numbers.
- **Validate against a real run before relying on it.** The demo is synthetic; run the
  interpreter on one completed LoReRNA run you already understand and sanity-check the
  report first. (CI only proves the tool executes end-to-end, not that thresholds fit
  your data.)
- **Direction wording depends on `--condition_a/--condition_b`.** These only set which side
  "up" points to in prose; the log2FC signs are fixed by swish. Confirm them against the
  original run's `--swish_condition_a/b`.

## Development

```bash
pip install -r requirements.txt
python demo/make_demo.py --out /tmp/lorerna_output
python lorerna_interpret.py --results_dir /tmp/lorerna_output --output /tmp/interp --force
```

CI (`.github/workflows/ci.yml`) runs exactly this smoke test on every push and PR.

## License

MIT — see [`LICENSE`](LICENSE).
