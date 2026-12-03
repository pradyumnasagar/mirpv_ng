# miRPV-NG: speed study and tool benchmark (3 December 2026)

All work is in `/home/pradyumna/work/mirpv/speed_and_benchmark/`. The original code and manuscript folders were not modified.

## 1. Speed: why miRPV-NG was slow, and the fix

Both miRPV-NG and miRDeep2 use RNAfold. The difference is how many sequences each one folds, and how.

| Cause, in the released code (`mirpv_run_ready`) | Effect |
|---|---|
| Stage 9 folds **every** 120-nt window, stepping 3 nt, over two pads per peak (about 36 folds per peak) | 242,645 folds for the real tumour library. miRDeep2 folds about one sequence per read stack. |
| All windows go through **one single-threaded RNAfold process**, in serial sub-batches of 4,000 | 20 cores available, 1 used |
| About 30–40% of windows are **identical**: every pad-70 window is also a pad-100 window, and neighbouring peaks overlap | Wasted folds |
| The random forest is called **one row at a time** (`predict_proba` on 1 × 85). The model has `n_jobs=-1`, so each call starts a thread pool. | 63 ms per hairpin, CPU oversubscribed by 18 workers × 20 threads |
| Stage 1 gzips intermediate FASTQ files with Python's gzip at level 9 | Minutes of single-core compression |

**Fix** (`mirpv_fast/mirpv_ng/`: `candidates_to_scored.py`, `fast_fold.py`, `fastq_to_peaks.py`):
- Fold each **unique** window once, splitting the work across 18 parallel RNAfold processes. This calls the original `run_rnafold_batch`, so every structure and MFE is byte-identical.
- Compute tier-1 filtering and hairpin finding once per unique window.
- Compute features once per unique hairpin, then score everything with **one batched** `predict_proba`.
- Use `pigz` for compression and read counting.

**Equivalence check.** On the real tumour candidates (13,482) and on a full simulated 5M-read run, every output file from stages 1 through 14 is **byte-identical** to the original code: peaks, candidates, scores, rejects, finalists, structures, mature predictions and final candidates (`cmp`).

| Measurement | Original | Fast | Speed-up |
|---|---|---|---|
| Stage 9, real tumour library (13,482 candidates) | 3,637 s | 179 s | 20× |
| Stage 9, simulated 5M reads (41,472 candidates) | 9,805 s | 260 s | 38× |
| **Whole pipeline, FASTQ → final report, 5M reads** | **165.6 min** | **5.8 min** | **28×** |
| miRDeep2 on the same library (for reference) | — | 32–38 min | — |

Stage 9 is still about 75% of the remaining time, and RNAfold accounts for nearly all of it. The only way to go much faster is to fold fewer windows, for example a larger step. That would change the outputs, so I did not do it.

**Manuscript note.** The paper says RNAfold is deferred to finalists. In the code, stage 9 folds every window of every peak. The defensible claim is now "end-to-end faster than miRDeep2 (about 6 vs about 35 min per 5M reads)", not "fewer folds".

## 2. Bugs found along the way (fixed only behind opt-in flags, so default outputs stay equivalent)

1. **Known-Confirmed miRNAs are silently dropped.** `candidates-filter` removes peaks that are already Known-Confirmed so they skip RF scoring. Stage 11, however, only iterates over *scored* peaks, so those miRNAs never reach the finalists. On simulated data, known-miRNA sensitivity was **36%**; adding them back (`peaks-to-finalists --include-unscored-known`) brings it to **97%**. This is very likely why the cervical runs reported only 2 and 0 Known-Confirmed loci.
2. **The wrong hairpin is reported per candidate.** Stage 9 keeps the *last* hairpin it scans, not the highest-scoring one. Fix: `candidates-to-scored --best-hairpin max`.
3. **Stage 12 drops every finalist when `--threads` > 1** (the default in `run_pipe.sh` is 4). `run_rnafold_parallel` hands a nested function to a process pool, the function can't be pickled, and every fold is rejected as "RNAfoldFailed". The fast copy uses thread-based folding. For the original-code timing run I used `--threads 1`.
4. **Stage 1 crashes when samtools is on PATH.** It runs `samtools sort` on bowtie's text output, which is not SAM. I passed `--no-bam` to both versions.
5. **Bowtie `-m 50` without `-k`** reports one alignment per read, so every read is labelled "Unique" and multi-mapping reads are placed at random.
6. **Annotation-blind runs crash at stage 10.** `peaks-to-known` fails when no GFF is given. Fix: `--allow-no-annotation`.

## 3. Benchmark on simulated data with a known ground truth

Design, following published practice (see `BENCHMARK_DESIGN_SURVEY.md`):
- **Libraries.** 3 replicates of 5.1M untrimmed 50-nt reads, with the 3′ adapter and 0.2% substitution errors (`benchmark/scripts/simulate_srna.py`).
- **Positives.** 514 MirGeneDB v3.0 human precursors. 407 are expressed, with read counts spanning about 5 orders of magnitude. Each expressed locus has a dominant arm, a star arm, loop reads, isomiRs and A/U tails.
- **Decoys.** Fragments of 500 tRNA and 400 snRNA/scRNA/srpRNA/rRNA loci, 3,000 repeat (piRNA-like) loci and 50,000 degradation regions, plus 2% random genomic reads. All are at least 2 kb from any miRBase locus. Decoy density gives about 2× the peaks per million reads of the real tumour library.
- **Scoring.** A call is a true positive if it overlaps an expressed MirGeneDB precursor on the same strand. Calls on miRBase-only loci count as ambiguous. Every other call is a false positive.
- **Modes.**
  - *Known-assisted*: each tool receives miRBase v22 annotation.
  - *Annotation-blind*: no annotation. miRPV-NG scores each chromosome with a random forest retrained using the released recipe, excluding those chromosomes **and every miRNA family with a member on them** (`benchmark/heldout_models`), so it has never seen the test miRNAs.
- **Thresholds.** Each tool's defaults: miRDeep2 score ≥ 0, ShortStack `MIRNA=Y`, miRPV-NG strict finalists.
- **Hardware.** Same machine for every tool, 18 threads, runs one at a time.

Results, mean ± SD over 3 replicates (`benchmark/results/metrics_summary.tsv`; figure `benchmark/results/benchmark_figure.png`):

| Mode | Tool | Sensitivity | Precision | F1 | Wall time | Peak RAM |
|---|---|---|---|---|---|---|
| Blind | miRDeep2 2.0.1.3 | 0.939 ± 0.005 | 0.949 ± 0.005 | **0.944** | 32.0 min | 2.4 GB |
| Blind | ShortStack 4.1.2 | 0.482 ± 0.009 | 1.000 | 0.651 | 1.9 min | 4.2 GB |
| Blind | miRPV-NG, held-out RF, as released | 0.345 ± 0.006 | 0.679 ± 0.013 | 0.457 | 6.2 min* | 2.6 GB |
| Blind | miRPV-NG, held-out RF, bugs fixed | 0.423 ± 0.003 | 0.614 ± 0.009 | 0.501 | ~7 min* | 2.6 GB |
| Blind | miRPV-NG, released RF (has seen these miRNAs; optimistic) | 0.527 ± 0.005 | 0.688 ± 0.005 | 0.597 | ~7 min* | 2.6 GB |
| Known | miRDeep2 | 0.937 ± 0.003 | 0.949 ± 0.005 | **0.943** | 38.1 min | 2.4 GB |
| Known | ShortStack | 0.578 ± 0.002 | 1.000 | 0.732 | 5.7 min | 4.2 GB |
| Known | miRPV-NG, as released (fast = original output) | 0.358 ± 0.008 | 0.588 ± 0.002 | 0.445 | 5.8 min | 2.6 GB |
| Known | miRPV-NG, bugs fixed | **0.971 ± 0.001** | 0.708 ± 0.009 | 0.819 | ~7 min* | 2.6 GB |

\*These runs overlapped with another job on the machine (the cervical rerun). Uncontended runs of the same code took 5.8–6.3 min.

### What the numbers say

- **Speed.** miRPV-NG is now 5–6× faster than miRDeep2 end to end, and 28× faster than its own original code. ShortStack is the fastest tool.
- **Known-assisted.** With the bugs fixed, miRPV-NG has the **highest sensitivity of any tool (97%)**, including miRNAs with 1–9 reads (62% vs 47% for miRDeep2). Its precision is lower (0.71 vs 0.95), because it also emits about 170 RF-only novel loci, mostly fragments of tRNA, snRNA, rRNA and degradation products.
- **Annotation-blind (novel discovery).** miRPV-NG is **clearly weaker than miRDeep2** (F1 0.50 vs 0.94). Peak detection is not the problem: every expressed miRNA with ≥ 100 reads got a peak. The losses are RF scores below the 0.65 Novel-High cutoff or a negative RF call (44% of those miRNAs) and repeat blocking (about 12%). Sweeping the RF threshold never lifts F1 above about 0.45–0.53 (panel A).
- **Why miRDeep2 wins here.** It scores the Dicer read signature: mature, star and loop reads placed consistently on the hairpin. The miRPV-NG RF scores sequence and structure only. Expression-pattern features (dominance, 5′ precision, star presence) are computed but never enter the model.
- **Training leakage.** The released RF has seen the test miRNAs, and it scores better than the held-out models (F1 0.60 vs 0.50). That gap is how much the "known" classifier metrics are inflated by overlap between training and test sets.

### Implications for the revision
1. Fix bugs 1–3 before rerunning the cervical data. This is also the likely root cause of the "known-miRNA bug" flagged in the revision plan.
2. The fair, honest positioning is a **fast, sensitive known-plus-candidate profiler**, not a better de novo discoverer. Alternatively, improve de novo precision by adding read-signature features (star/loop presence, 5′ homogeneity, dominance) to the RF, then rerun this benchmark. The scripts make that a one-command rerun.
3. Report the held-out (family-aware) numbers, not the released-model numbers.

## 4. What was not done
- **miRDeep\*** (Java GUI with downloadable species packages), **sRNAbench** (web or Docker), and the sequence-level classifiers (**miPIE, HuntMi, deepMiRGene**, which need legacy MATLAB or Theano/Keras stacks) were not run. A sequence-level comparison at genome-like class imbalance, as in Bugnon et al. 2021, is the natural add-on.
- **No real-data validation.** A public Dicer/DROSHA knockout sRNA-seq pair would test whether predicted novel loci are biogenesis-dependent.
- **"Other genomic" false positives** (22 per library for miRDeep2, 40–76 for miRPV-NG) do not overlap any simulated locus. They are most likely multi-mapping reads placed at a paralogous copy. I did not investigate this further.

## 5. How to run

```bash
# whole pipeline, fast version (same stages/parameters as scripts/run_pipe.sh)
bash speed_and_benchmark/benchmark/scripts/run_mirpv.sh speed_and_benchmark/mirpv_fast sample.fastq.gz outdir known 18
# with the bug fixes switched on
BEST_HAIRPIN=max FIX_KNOWN=1 bash speed_and_benchmark/benchmark/scripts/run_mirpv.sh speed_and_benchmark/mirpv_fast sample.fastq.gz outdir known 18
# rerun the whole benchmark and regenerate tables/figure
bash speed_and_benchmark/benchmark/scripts/run_all.sh && bash speed_and_benchmark/benchmark/scripts/run_all2.sh
python speed_and_benchmark/benchmark/scripts/aggregate.py && python speed_and_benchmark/benchmark/scripts/plot.py
```
Conda environments: `mirpv-ng` (Python 3.11, scikit-learn 1.7.2, which matches the model pickle), `mirdeep2`, `shortstack4`. Bowtie index: `speed_and_benchmark/refs/hg38main`.

---

## 6. Update (3 Dec 2026, evening): retrained classifier v1.1, all bug fixes on

**What changed.** The classifier was retrained as v1.1 in `mirpv_ng_v3` (branch `model-v1.1`, 3 commits, not pushed). Details, sources and checksums are in `mirpv_ng_v3/docs/model_v1.1.md`.
- N3 negatives are now class-balanced structured RNAs (tRNA, snoRNA, snRNA, rRNA), as the Methods describe. Previously they were legacy miRBase hairpins.
- N2 and N3 negatives are length-matched to the positives.
- `sample_weight` is no longer used as a feature.
- The same recipe was used to train the family-held-out models for the annotation-blind test.

**Classifier cross-validation** (514 positives vs 4,000 negatives; mean ± SD):

| Metric | v10 negatives | v1.1 negatives |
|---|---|---|
| RF 5×5 CV ROC-AUC | 0.984 ± 0.005 | **0.988 ± 0.003** |
| RF 5×5 CV PR-AUC | 0.910 ± 0.024 | **0.928 ± 0.016** |
| RF precision / recall / F1 @0.5 | 0.893 / 0.730 / 0.802 | **0.908 / 0.762 / 0.827** |
| Family-aware CV ROC-AUC / PR-AUC / F1 | 0.980 / 0.887 / 0.775 | 0.985 / 0.915 / 0.800 |
| N3-specific AUC (positives vs N3) | 0.949 | 0.997 |
| MFE-only baseline AUC | 0.879 | 0.941 |
| Length-only baseline AUC (RF on length) | 0.754 | **0.596** |
| Length-only, positives vs N3 | 0.902 | **0.480** |

Length matching removed the length bias: length alone is now close to chance. The new negatives are also *easier*. The MFE-only baseline rises to 0.94, and N3 structured RNAs are separated almost perfectly. The RF's margin over MFE-only is therefore 0.988 vs 0.941. The hardest bucket is now N2 (genomic hairpins, AUC 0.976).

**Simulated benchmark with v1.1** (same 3 libraries; miRDeep2 and ShortStack results reused because their inputs are unchanged):

| Mode | Tool | Sensitivity | Precision | F1 | Wall time |
|---|---|---|---|---|---|
| Known | miRDeep2 | 0.937 | 0.949 | **0.943** | 38 min |
| Known | ShortStack | 0.578 | 1.000 | 0.732 | 6 min |
| Known | miRPV-NG, v6 model, bugs fixed | 0.971 | 0.708 | 0.819 | 7 min |
| Known | **miRPV-NG v1.1, bugs fixed** | **0.975 ± 0.000** | 0.766 ± 0.000 | **0.858** | 6.6 min |
| Blind | miRDeep2 | 0.939 | 0.949 | **0.944** | 32 min |
| Blind | ShortStack | 0.482 | 1.000 | 0.651 | 2 min |
| Blind | miRPV-NG, held-out v6-recipe RF, bugs fixed | 0.423 | 0.614 | 0.501 | ~7 min |
| Blind | **miRPV-NG v1.1, held-out RF, bugs fixed** | 0.493 ± 0.004 | **0.800 ± 0.011** | **0.610** | 7.4 min |
| Blind | miRPV-NG v1.1, released RF (has seen these miRNAs; optimistic) | 0.654 | 0.691 | 0.672 | 7.6 min |

- **v1.1 improves both modes.** In the known-assisted mode, F1 rises from 0.82 to 0.86, and miRPV-NG keeps the highest sensitivity of the three tools, including miRNAs with 1–9 reads (0.62 vs 0.47 for miRDeep2). In the annotation-blind mode, F1 rises from 0.50 to 0.61 and false positives fall from 116 to 53 per library.
- **De novo discovery is still behind miRDeep2** (F1 0.61 vs 0.94). The RF still uses no read-pattern evidence.
- **Post-hoc sensitivity analysis, not a tuned result.** If the Novel-High RF cutoff in known-assisted mode is raised from 0.65 to 0.95, miRPV-NG v1.1 reaches sensitivity 0.966, precision 0.944 and F1 0.955 ± 0.003 on all 3 replicates, slightly above miRDeep2. That cutoff was picked by looking at this benchmark. Any claim based on it needs the cutoff fixed beforehand, or validated on independent data.
- **Timings.** All v1.1 runs took 6.5–7.7 min per 5M-read library. miRDeep2 took 32–38 min and the original miRPV-NG code took 166 min.

---

## 7. Branch `read-evidence` (4 Dec 2026): multi-mapper placement + Dicer read evidence

Code: `mirpv_fast` git repo, branch `read-evidence` (3 commits on top of the baseline). The rules were committed in `docs/READ_EVIDENCE_RULES.md` *before* any test run and were not tuned afterwards. Settings: v1.1 models, all bug fixes on, 3 simulated libraries. The miRDeep2 and ShortStack results are the same runs as before.

| Mode | Tool | Sensitivity | Precision | F1 | False calls / library | Time |
|---|---|---|---|---|---|---|
| Known | **miRPV-NG v1.1 + read evidence** | 0.937 ± 0.004 | **0.976 ± 0.009** | **0.956 ± 0.005** | 9.7 | 5.8 min |
| Known | miRPV-NG v1.1 (no read evidence) | 0.975 | 0.766 | 0.858 | 128 | 6.6 min |
| Known | miRDeep2 | 0.937 | 0.949 | 0.943 | 21.7 | 38 min |
| Known | ShortStack | 0.578 | 1.000 | 0.732 | 0 | 5.7 min |
| Blind | **miRPV-NG v1.1 + read evidence (held-out RF)** | 0.495 ± 0.007 | **0.973 ± 0.013** | 0.656 ± 0.008 | 5.7 | 6.6 min |
| Blind | miRPV-NG v1.1 (no read evidence) | 0.493 | 0.800 | 0.610 | 53 | 7.4 min |
| Blind | miRDeep2 | 0.939 | 0.949 | 0.944 | 21.7 | 32 min |
| Blind | ShortStack | 0.482 | 1.000 | 0.651 | 0 | 1.9 min |

- **Precision.** It rose to about 0.97–0.98 in both modes, and false calls fell from 128 to 10 per library (known) and from 53 to 6 (blind). The remaining false calls are mostly snRNA/snoRNA processing products, which genuinely look Dicer-like.
- **Known-assisted mode.** miRPV-NG now has the **best F1 of the three tools (0.956 vs 0.943 for miRDeep2)**, with the same sensitivity as miRDeep2 and higher precision, in about one-sixth of the time. Sensitivity fell from 0.975 to 0.937, mainly at 1–9 reads (0.62 → 0.45), because ≥ 5 reads are now required inside the hairpin.
- **Annotation-blind mode.** Sensitivity did not improve (0.495). In replicate 2, of the 405 expressed miRNAs:
  - 200 are called;
  - 19 have no peak;
  - 85 have fewer than 5 reads inside the *chosen* hairpin. Stage 9 picks the highest-scoring fold in the 141–201-nt window, and for these loci that fold does not cover the read stack;
  - 64 have an RF score below 0.30;
  - 30 fail the length, 5′-precision or two-arm tests;
  - 6 are blocked as simple or low-complexity repeats.
- **Next step for blind sensitivity.** Choose the hairpin that contains the read stack (read-anchored hairpin localisation), not just the best-scoring fold. That is a further code change and would need its own pre-registered run.
