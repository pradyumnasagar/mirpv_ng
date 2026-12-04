# Mature miRNA identification

miRPV-NG v1.1 gives two kinds of mature call.

## 1. Read-based (sRNA-seq pipeline, Stage 13.6, `read-mature`)

For each strict finalist, the reads placed in the hairpin (`01/placed_reads.tsv.gz`) are split into the two arms at the hairpin midpoint:

- The arm with more reads is the mature arm.
- The mature 5′ end is the most common read 5′ end on that arm.
- The mature length is the most common length among reads starting at that 5′ end.
- The star is called the same way on the other arm.

Output: `13/mature_reads.tsv`. The confidence column is:

- `reads`: at least 5 reads on the dominant arm.
- `low_reads`: 1–4 reads.
- `no_reads`: no reads, so no call.

Accuracy was checked at `reads` loci that have exactly one annotated MirGeneDB dominant mature:

| Data | Loci | Correct arm | Exact 5′ end | ±1 nt | ±2 nt |
|---|---|---|---|---|---|
| Simulated (3 × 5M reads) | 3,324 | 0.942 | 0.924 | 0.927 | 0.927 |
| Cervical sRNA-seq (8 libraries, loci pooled) | 3,425 | 0.893 | 0.859 | 0.887 | 0.890 |

## 2. Sequence-only ranker (web and `predict-mature`, XGBRanker v4)

This ranker uses only the structure, with no reads.

| Input | Correct arm | Exact 5′ end | ±1 nt | ±2 nt |
|---|---|---|---|---|
| MirGeneDB precursors | 0.544 | 0.429 | 0.531 | 0.539 |
| miRBase stem-loops | 0.509 | 0.004 | – | – |

Treat its output as a rough guess. Use the read-based call whenever reads are available.

Evaluation scripts: `speed_and_benchmark/mature_eval/eval_read_mature.py` and `eval_mature.py`. Results: `read_mature_metrics.json` and `mature_metrics_v4.json`.
