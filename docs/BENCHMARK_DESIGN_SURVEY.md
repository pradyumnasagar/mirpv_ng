# How published miRNA discovery tools are benchmarked, and what that means for miRPV-NG

Scope: tools that call miRNA precursors from small-RNA-seq reads (miRDeep2, miRDeep*, ShortStack, miRanalyzer, DSAP, miRPipe) and machine-learning pre-miRNA classifiers that score hairpin sequences (the comparisons by Stegmayer et al. 2019 and Bugnon et al. 2021). The summaries come from the abstracts in PubMed. Points marked "(recalled)" are from memory of the full papers and should be checked against the full text before they are cited.

## 1. What the key papers did

| Paper | Data with ground truth | Truth set | Metrics | Runtime reported |
|---|---|---|---|---|
| **miRDeep2**, Friedländer et al. 2012, *NAR* 40:37, doi:10.1093/nar/gkr688 | Real sRNA-seq from 7 animal clades. A human cell line was sequenced before and after knock-down of the miRNA biogenesis pathway, and true novel miRNAs should drop. | Known miRBase miRNAs; novel calls checked by biogenesis dependence | "Accuracy 98.6–99.9%". The false-positive rate is estimated from permuted ("randomised") controls (recalled). | Yes, time and memory |
| **Li et al. 2012**, *NAR* 40:4298, doi:10.1093/nar/gks043 | 3 real datasets from different species, 8 tools | Known miRBase miRNAs | Sensitivity and accuracy on known miRNAs, number of novel calls, **computational time** | Yes |
| **Williamson et al. 2013**, *Brief Bioinform* 14:36, doi:10.1093/bib/bbs010 | 6 real datasets plus **1 simulated** dataset; miRDeep v1/v2, miRanalyzer, DSAP | Simulated truth plus known miRNAs | Overlap between tools, stringency. Novel calls validated by qPCR (12 tested). | — |
| **Kang & Friedländer 2015**, *Front Bioeng Biotechnol* 3:7, doi:10.3389/fbioe.2015.00007 | Review | — | Reviews how prediction accuracy is benchmarked: known-miRNA recovery, biogenesis knock-downs (Dicer/Drosha/DGCR8), and conservation | — |
| **ShortStack**, Johnson et al. 2016, *G3* 6:2103, doi:10.1534/g3.116.030452 | **Simulated sRNA-seq** with known origins, 3 plant genomes, plus real data | Simulated read origins | Precision and sensitivity of read placement, especially for multi-mapping reads | — |
| **miRDeep\***, An et al. 2013, *NAR* 41:727, doi:10.1093/nar/gks1187 | Real data, compared with miRDeep | Known miRNAs | Precision of novel precursor detection | — |
| **miRPipe / miRSim**, Ruhela et al. 2022, *Front Bioinform* 2:842051, doi:10.3389/fbinf.2022.842051 | **Synthetic sRNA-seq from miRSim** plus 3 cancer datasets | Synthetic truth | **Accuracy and F1** on the synthetic set (95.2% / 94.2%) | — |
| **Stegmayer et al. 2019**, *Brief Bioinform* 20:1607, doi:10.1093/bib/bby037 | Pre-miRNA classifiers (sequence level) | Known pre-miRNAs vs genome hairpins | Performance at **increasing class imbalance**. Balanced test sets give "completely unrealistic" numbers. | — |
| **Bugnon et al. 2021**, *Brief Bioinform* 22(3), doi:10.1093/bib/bbaa184 | Genome-wide hairpin sets for 5 species, including human | Known pre-miRNAs among millions of unlabelled hairpins | Precision/recall/F1 at the **true genome-wide imbalance**; false positives | — |
| **MirGeneDB**, Fromm et al. 2015, *Annu Rev Genet* 49:213, doi:10.1146/annurev-genet-120213-092023 | — | Fewer than a third of the 1,881 human miRBase entries are robustly supported miRNA genes | Argues for a curated truth set | — |

## 2. Common practice we should follow

1. **Report sensitivity and precision together, plus F1.** All the sRNA-seq comparisons report recall of known miRNAs. The better ones also estimate false discoveries, through simulated truth (Williamson; Johnson; Ruhela), permuted controls (miRDeep2), or biogenesis knock-downs (miRDeep2; reviewed by Kang & Friedländer).
2. **Use simulated data with a known ground truth, and real data as well.** Simulation is the only way to count false positives exactly. Real data shows the tool behaves sensibly on real libraries. Reviewers expect both.
3. **Use a curated truth set.** miRBase contains many non-miRNA entries (Fromm et al. 2015). Using MirGeneDB loci as positives, and treating hits on miRBase-only loci as "ambiguous" rather than false positives, is the defensible choice.
4. **Avoid circularity.** If a classifier was trained on the same precursors it is tested on, its sensitivity is inflated. ML papers deal with this through held-out or family-aware splits, and Stegmayer et al. stress honest evaluation. Our held-out models drop whole miRNA families that have members on the test chromosomes.
5. **Test under realistic imbalance.** At the sequence level, classifiers should be evaluated against genome-wide hairpin backgrounds, not balanced sets (Stegmayer 2019; Bugnon 2021). The 5×5 CV from the earlier thread used about 1:8 positives to negatives. It should be presented as balanced-set performance, with a genome-scale estimate alongside, such as false positives per Mb or per library.
6. **Include decoys that cause real false positives.** These are fragments of tRNAs, snoRNAs, snRNAs, Y RNAs and rRNAs, repeat/piRNA-like reads, and mRNA degradation products. Hairpin-forming ncRNA fragments are the classic miRNA false positives.
7. **Run several replicates and report variability**, and break sensitivity down by expression level, since low-count miRNAs are where tools differ.
8. **Report runtime and peak memory with identical inputs and thread counts**, end to end (from raw FASTQ) and per stage (Li et al. 2012; the miRDeep2 paper).
9. **Run every tool in two modes:** *known-assisted*, with miRBase annotation supplied, and *annotation-blind*, de novo with no annotation. The novel-discovery claim rests on the blind mode.
10. **Use each tool's documented defaults**, and in addition sweep each tool's score (miRDeep2 score, miRPV-NG RF probability) to show precision–recall trade-offs. This keeps one arbitrary cutoff from deciding the comparison.

## 3. How our benchmark maps onto this

| Practice | Our design (see `benchmark/`) |
|---|---|
| Simulated truth | 3 replicate libraries of 5 M reads each, untrimmed 50-nt reads with the Illumina 3′ adapter and 0.2% substitution errors |
| Curated positives | All 514 MirGeneDB v3.0 human precursors. 80% are expressed with a 5-order-of-magnitude log-normal range. Each has a dominant arm, a star arm (Beta-distributed fraction), loop reads, 5′/3′ isomiRs and non-templated A/U tails. |
| Decoys | 500 tRNA loci (tRF-5/tRF-3/internal), 400 snRNA/scRNA/srpRNA/rRNA loci with dominant processing products, 600 repeat loci (24–30 nt, 5′U) and 2,500 degradation regions, plus 2% random genomic reads. None lies within 2 kb of any miRBase precursor. |
| Scoring | Same-strand overlap with a precursor. Overlapping calls are merged. Calls on miRBase-only loci count as ambiguous. False positives are labelled by decoy class. Sensitivity is given per read-count bin. |
| Circularity | miRPV-NG blind mode uses two RFs, retrained with the released recipe after removing positives (and their shuffles) on the held-out chromosomes **and every family with a member there**. Each candidate is scored by the model that never saw its chromosome or family. |
| Modes | Known-assisted and annotation-blind, for every tool |
| Runtime | Wall time and peak RSS per stage on the same machine (20 cores, 18 threads) |

## 4. Gaps and suggested additions for the revision

- **Real data:** add one public human sRNA-seq dataset (e.g., a Dicer- or DROSHA-knockout vs wild-type pair, as used for miRDeep2) to show that predicted novel loci are biogenesis-dependent.
- **Sequence-level classifier comparison** (miPIE, HuntMi, deepMiRGene, as in Bugnon et al. 2021): run on the held-out hairpin sets at genome-like imbalance. This needs separately installed legacy software (old Keras/Theano and MATLAB in some cases) and is not done here.
- **miRDeep\*** needs a Java GUI with species packages from the authors' site, and **sRNAbench** runs as a web service or Docker image. Neither was run here (see `RESULTS.md`).
