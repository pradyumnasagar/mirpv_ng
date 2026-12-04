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

Each copy is scored exactly like the main pipeline (windows of ±70 and ±100 nt around the mature 5′ end, window 120, step 3, best hairpin), so the scores are comparable with the main calls.

Check on the simulated library (rep 1, truth known; only families that are not already main finalists):

| Label | Families | Overlap an expressed MirGeneDB miRNA | Decoy (tRNA / other ncRNA / degradation) |
|---|---|---|---|
| Multi-copy-High | 38 | 24 | 14 |
| Multi-copy-Possible | 25 | 5 | 20 |
| Multi-copy-ReadsOnly | 9 | 0 | 9 |

So "High" is about 63% real and the lower tiers are mostly decoys. These are candidate lists for follow-up, not miRNA calls.

## Window size matters

Scoring the Novel loci with the pipeline's own scorer over pads 40–150 nt and offsets of ±20 nt:

| Locus | pad 40 | 50 | 60 | 70 | 85 | 100 | 120–150 |
|---|---|---|---|---|---|---|---|
| Novel-1 chr5 | 0.03 | 0.06 | 0.16 | 0.33 | 0.46 | 0.46 | 0.46 |
| Novel-2 chr7 | 0.03 | 0.16 | 0.06 | 0.29 | 0.42 | 0.64 | 0.65 |
| Novel-1 chr14 | 0.01 | 0.01 | 0.02 | 0.02 | 0.02 | 0.03 | 0.03 |

Small windows cut the hairpin and the score collapses; ±100 nt (already used by the pipeline) recovers it. With ±100, Novel-2 is at 0.66 (above the 0.65 Novel-High cutoff) and Novel-1 chr5 is at 0.46 (Possible). They are lost in the main run only because each copy has too few reads (LowDepth), which the multi-copy stage fixes.
In the cervical libraries finished so far, Novel-1's family is Multi-copy-Possible (best copy 0.51, on chr17) in all of them.
