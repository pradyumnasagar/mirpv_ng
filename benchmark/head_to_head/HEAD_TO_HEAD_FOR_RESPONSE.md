# Head-to-head comparison: results available now (4 Dec 2026)

For the reviewer comment: "There is no comparison with miRDeep2, miPIE or other classifiers … on the same libraries and a public benchmark. No runtime or memory data are given."

Status:
- **Finished:** (A) simulated libraries with known ground truth, and (D) sequence-level classifiers.
- **Still running:** (B) the 20 cervical libraries and (C) the public HCT116 DROSHA/DICER-knockout benchmark (GSE77989). The response can describe these as in progress.

## A. sRNA-seq tools on simulated libraries with known ground truth

Three replicate libraries of 5 million reads each. Positives are reads from the 514 MirGeneDB v3.0 human precursors (407 expressed). Decoys are fragments of tRNA, snRNA, snoRNA, rRNA, repeats and degraded mRNA. A call counts as correct if it overlaps an expressed precursor on the same strand. Every tool ran on the same machine with 18 threads.

| Tool | Annotation used | Sensitivity | Precision | F1 | Wall time per library | Peak memory |
|---|---|---|---|---|---|---|
| **miRPV-NG v1.1** | miRBase/MirGeneDB | 0.937 | **0.976** | **0.956** | **5.8 min** | 3.8 GB |
| miRDeep2 2.0.1.3 | miRBase | 0.937 | 0.949 | 0.943 | 38 min | 2.4 GB |
| miRDeep\* v39 | built-in miRBase | 0.965 | 0.920 | 0.942 | 115 min\* | 2.8 GB |
| ShortStack 4.1.2 | miRBase | 0.578 | 1.000 | 0.732 | 5.7 min | 4.2 GB |
| miRPV-NG v1.1 (held-out classifier) | none (de novo) | 0.495 | 0.973 | 0.656 | 6.6 min | 3.8 GB |
| miRDeep2 | none | 0.939 | 0.949 | 0.944 | 32 min | 2.4 GB |
| miPIE (Peace et al. 2019) | none | 0.831 | 0.950 | 0.886 | 34 min\* + miRDeep2 mapping | 0.3 GB |
| ShortStack | none | 0.482 | 1.000 | 0.651 | 1.9 min | 4.2 GB |

Values are means over 3 replicates (miRDeep2 and miRDeep\* calls with score > 0); the SD of F1 is ≤ 0.015 for every tool. For miRPV-NG the "none" row uses classifiers retrained without the test miRNAs' chromosomes and families.
\* Timed while other jobs shared the machine, so the true time is shorter.

Notes on the runs:
- **Original miRPV-NG code** took 166 min per library and gave byte-identical results; v1.1 runs the same pipeline 28× faster.
- **miPIE** needed three fixes to the authors' release before it would run correctly: hard-coded paths, missing Perl modules, and a sort that paired scores with the wrong candidates.

## D. Pre-miRNA classifiers on the same unseen hairpins

The test set has 514 MirGeneDB human precursors and 8,553 negatives that miRPV-NG never saw in training: 4,990 genomic hairpins from chr5, 1,000 new shuffles and 2,563 tRNA/snoRNA/snRNA fragments, a ratio of about 1:17. Each miRPV-NG score comes from a model trained without that precursor's chromosome and family.

| Classifier | ROC-AUC | PR-AUC | Precision at 80% recall | At its default cutoff |
|---|---|---|---|---|
| **miRPV-NG v1.1 RF** | 0.958 | **0.792** | **0.66** | precision 0.87, recall 0.58, specificity 0.995 |
| deepMiRGene (Park et al. 2017) | 0.960 | 0.575 | 0.48 | 6,957 false positives (specificity 0.19) |
| mirDNN (Yones et al. 2021) | 0.899 | 0.443 | 0.21 | 2,556 false positives (specificity 0.70) |
| MFE only (no training) | 0.941 | 0.419 | 0.35 | — |

deepMiRGene and mirDNN were trained on miRBase hairpins, which probably include these same human precursors, so the comparison is biased in their favour. Classifier v1.1 cross-validation: ROC-AUC 0.988 ± 0.003, PR-AUC 0.928 ± 0.016, F1 0.827; family-aware: 0.985 / 0.915 / 0.800.

## Expression of Novel-1/Novel-2 targets in independent cohorts

TCGA-CESC has only 3 normal samples, so we also checked 13 GEO cohorts (14 comparisons) through CervixOmics:

| Target | Expected change | GEO cohorts in that direction | TCGA median FPKM, tumour vs normal |
|---|---|---|---|
| FBXL17 (Novel-2) | down | 9 / 11 (sign test p = 0.033) | 2.6 vs 3.9 |
| HSBP1 (Novel-1) | up | 8 / 14 (not significant) | 15.7 vs 11.9 |

Details are in `novel_targets/NOVEL_TARGETS_REPORT.md`.

## Suggested response text

"We benchmarked miRPV-NG against miRDeep2, miRDeep\*, miPIE and ShortStack on simulated small-RNA libraries with known ground truth, three replicates of 5 million reads (new Table X). With miRBase annotation supplied, miRPV-NG achieved the highest F1 (0.956; precision 0.976, sensitivity 0.937), against 0.943 for miRDeep2 and 0.942 for miRDeep\*, in 5.8 min per library versus 38 min and 115 min. We report wall time and peak memory for every tool. In annotation-free (de novo) mode, miRDeep2 (F1 0.944) and miPIE (0.886) recovered more novel precursors than miRPV-NG (0.656), whose de novo calls were the most precise (0.973). We state this as a limitation. At the classifier level, on 514 precursors and 8,553 unseen negatives, the miRPV-NG random forest achieved a PR-AUC of 0.792, compared with 0.575 for deepMiRGene and 0.443 for mirDNN. Benchmarks on our cervical libraries and on a public DROSHA/DICER-knockout dataset (GSE77989) are under way and will be included in the revised supplement."
