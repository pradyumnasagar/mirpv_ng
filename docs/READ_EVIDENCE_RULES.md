# Read-evidence rules (fixed before any test run, 2026-12-03)

These parameters were set from published miRNA biogenesis criteria (MirGeneDB / miRBase
annotation criteria; miRDeep2 scoring logic) **before** running them on the simulated benchmark.
They must not be tuned on that benchmark.

## 1. Multi-mapping reads (`fastq-to-peaks --mmap-local`)
* Bowtie reports all equally-best alignments (`-k 50 -m 50 --best --strata`), instead of one random one.
* A read with one alignment is kept as is.
* A read with several alignments is placed at the single location with the most uniquely-mapping
  reads within ±50 nt on the same strand (ShortStack-style "local weighting", Johnson et al. 2016).
  Ties, including the all-zero case, are broken by a fixed pseudo-random choice seeded by the read ID.
* Reads with more than 50 alignments are discarded, as before.

## 2. Novel calls need Dicer-like read evidence (`peaks-to-finalists --read-evidence-reads`)
Reads counted for a candidate are those placed fully inside its best hairpin (±2 nt), same strand.
The hairpin is split at its midpoint into two arms.

| Quantity | Rule | Rationale |
|---|---|---|
| reads in hairpin | ≥ 5 | same as the pipeline's existing min depth |
| fraction of reads 20–24 nt | ≥ 0.6 | Dicer products; tRNA/snoRNA/degradation fragments are broadly distributed |
| 5′ precision of the dominant arm | ≥ 0.5 of its reads start within ±1 nt of its modal 5′ end | miRNA 5′ ends are homogeneous (seed); degradation is not |
| two-arm support | ≥ 1 read on each arm | MirGeneDB requires both arms to be expressed |

Decision for peaks not confirmed by annotation:
* **Novel-High** if Dicer-like (first three rows) AND either
  (a) RF ≥ 0.65 and the model calls it positive (the original rule), or
  (b) RF ≥ 0.30 and two-arm support.
* Repeat-overlapping peaks (LINE/SINE/LTR/DNA) are no longer rejected outright: they are called
  only through route (b), i.e. they need two-arm support. Satellite / Simple_repeat /
  Low_complexity stay blocked.
* Known-Confirmed and Known-Atypical decisions are unchanged.
