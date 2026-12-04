# Multi-copy family candidates (separate report)

The main pipeline places each multi-mapping read at one locus. A small RNA whose reads are spread over several near-identical genomic copies (for example repeat-derived miRNAs such as Novel-1) therefore never reaches the 5-read minimum at any single copy.
`miRPV-NG multicopy` (run by `scripts/run_pipeline.sh` after Stage 11, output `11/multicopy/`) works at family level and **does not change the main calls or their precision**. Skip it with `NO_MULTICOPY=1`.

Method: reads mapping to 2–10 loci are clustered into loci and joined into families. Depth is pooled over the copies. A family needs a 18–26 nt modal length and a modal 5′ end. Each copy is scored with the v1.1 random forest. The labels are:

| Label | Rule |
|---|---|
| Multi-copy-High | best-copy RF ≥ 0.65 |
| Multi-copy-Possible | best-copy RF 0.274–0.65 |
| Multi-copy-ReadsOnly | pooled depth ≥ 20 and 5′ homogeneity ≥ 0.8, but RF < 0.274 (reads support it; the classifier does not) |
| AlreadyCalled | a copy is already a main finalist |
| Reject-* | weak 5′ signature or low RF |

Check on the simulated library (rep 1, truth known):

| Label | Families | Overlap an expressed MirGeneDB miRNA | Decoy (tRNA / other ncRNA / degradation) |
|---|---|---|---|
| Multi-copy-High | 1 | 1 | 0 |
| Multi-copy-ReadsOnly | 41 | 22 | 19 |

ReadsOnly is therefore a lower-confidence tier (about half are real) and must be reported as "candidate", not as a miRNA call.

Cervical libraries: the Novel-1 read family (8–10 copies, 21–242 pooled reads per library) is detected as Multi-copy-ReadsOnly in every finished library. Its best-copy RF is only 0.02, and scanning 169 flank-size windows around the chr5, chr14 and chr1 copies gives at most 0.18. Novel-2 (best 0.23 over its flank scan) is below the 0.274 threshold too.
So the v1.1 classifier does not recognise either locus as a pre-miRNA hairpin. The reads support them, the classifier does not.
