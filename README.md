# miRPV-NG v1.1

Machine-learning discovery and annotation of miRNA precursors from small-RNA-seq reads, with a sequence-only scoring mode.

## What is new in v1.1

| Area | Change |
|---|---|
| Speed | Stage 9 folds each unique window once, runs RNAfold in parallel and scores all hairpins in one batched RF call. The whole pipeline drops from 166 min to 6 min per 5 M reads (miRDeep2: 32–38 min). Default output is byte-identical to the previous code. |
| Classifier | RF **v1.1**: N3 negatives are now structured RNAs (tRNA/snoRNA/snRNA/rRNA, not miRBase hairpins), negatives are length-matched, and `sample_weight` is no longer used as a feature. 5×5 CV ROC-AUC 0.988, PR-AUC 0.928; family-aware 0.985 / 0.915. See `docs/model_v1.1.md`. |
| Read evidence | A novel call needs Dicer-like reads: ≥ 60% 20–24 nt, homogeneous 5′ ends, and reads on both arms (rules in `docs/READ_EVIDENCE_RULES.md`). Multi-mapping reads are placed by local unique-read density, ShortStack-style. |
| Bug fixes | (1) Known-Confirmed miRNAs were silently dropped before finalists. (2) The last scanned hairpin was kept instead of the best one. (3) Stage 12 failed every fold when threads > 1. (4) BAM conversion crashed on bowtie output. (5) Annotation-free runs crashed at stage 10. |
| GUI | Uses v1.1 defaults, read evidence, the fixes, an annotation-free mode and the stage-14 report. |
| Web | `web/`: sequence-only web app (Flask, Docker, Railway). |

### Benchmark (3 simulated 5 M-read libraries; `docs/BENCHMARK_RESULTS.md`, `benchmark/results/`)

| Mode | Tool | Sensitivity | Precision | F1 | Time/library |
|---|---|---|---|---|---|
| Known miRNAs supplied | **miRPV-NG v1.1** | 0.937 | **0.976** | **0.956** | 5.8 min |
| | miRDeep2 2.0.1.3 | 0.937 | 0.949 | 0.943 | 38 min |
| | ShortStack 4.1.2 | 0.578 | 1.000 | 0.732 | 5.7 min |
| No annotation (held-out RF) | miRPV-NG v1.1 | 0.495 | 0.973 | 0.656 | 6.6 min |
| | miRDeep2 | 0.939 | 0.949 | 0.944 | 32 min |
| | ShortStack | 0.482 | 1.000 | 0.651 | 1.9 min |

## Install

```bash
conda env create -f env.yml && conda activate mirpv-ng
bash scripts/download_refs.sh 8          # hg38 FASTA + bowtie1 index + RepeatMasker BED into refs/genome (~1 h)
python -m pytest -q tests                # 129 passed
```

## Run

```bash
# sRNA-seq pipeline (FASTQ -> finalists + report), known-annotation mode
bash scripts/run_pipeline.sh examples/sim_500k.fastq.gz results/demo known 8
# annotation-free (de novo) mode
bash scripts/run_pipeline.sh reads.fastq.gz results/sample1 blind 8
# reproduce the original release behaviour
LEGACY=1 bash scripts/run_pipeline.sh reads.fastq.gz results/legacy known 8

# sequence-only scoring
python -m mirpv_ng.cli score-fasta --fasta examples/candidates.fa \
  --model models/hsa_premirna_rf_v1.1_sigmoid.pkl --out out.scored.tsv

# GUI (PySide6)
python -m gui.mirpv

# figures -> figures/
python scripts/make_figures.py --threads 8
```

Outputs: `11/strict_finalists.tsv` (Known-Confirmed, Known-Atypical, Novel-High), `13/final_candidates.tsv` (with structures and mature predictions), `14/` (summary and merged audit trail), and `timing.tsv` (per-stage time and memory).

## Retrain the classifier

See `docs/model_v1.1.md` for exact commands and checksums. In short: `training/build_negatives_v2.py --length-match --n3-balance-sources`, then `training/train_premirna_model.py`, then `training/evaluate_cv.py`. The structured-RNA sources are listed in `refs/ncRNA/SOURCES.md`.

## Benchmark

```bash
bash benchmark/scripts/run_benchmark.sh 18     # needs conda envs mirpv-ng, mirdeep2, shortstack4
```
This simulates 3 libraries (`benchmark/scripts/simulate_srna.py`), runs all tools in both modes, then scores them (`evaluate.py`, `aggregate.py`) and plots them (`plot.py`). Design rationale: `docs/BENCHMARK_DESIGN_SURVEY.md`.

## Web app (sequence-only mode)

`web/` is a self-contained Flask app (`web/Dockerfile`, `web/railway.toml`) using the v1.1 models. Run it locally with `cd web && pip install -r requirements.txt && python app.py`. To deploy on Railway, set the service root directory to `web/`.

## Layout

```
mirpv_ng/     pipeline package (CLI: python -m mirpv_ng.cli --help)
gui/          PySide6 desktop GUI
web/          Flask web app for sequence-only mode
models/       v1.1 pre-miRNA RF, mature XGBRanker v4
training/     negative-set builder, trainer, CV evaluation
data/train/   positives (MirGeneDB v3.0) + v1.1 negatives
refs/         annotations, structured-RNA decoys, blocklist index (genome via scripts/download_refs.sh)
benchmark/    simulator, tool runners, evaluation, results, held-out models
examples/     small test inputs (500k simulated reads + truth, candidate FASTAs)
scripts/      run_pipeline.sh, download_refs.sh, make_figures.py
docs/         benchmark results, design survey, model card, read-evidence rules
tests/        pytest suite
```
