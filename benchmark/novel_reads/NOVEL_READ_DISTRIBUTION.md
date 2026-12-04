# Read distribution at the Novel-1 and Novel-2 loci (20 cervical sRNA-seq libraries, hg38)

Method: each library (7 NCE, 6 CIN, 7 SCC; Ion Proton) was adapter-trimmed (cutadapt, 16–30 nt) and aligned to hg38 with bowtie 1.3.1 (`-v 1 -a --best --strata -m 50`, i.e. every best-stratum hit is kept). The reads overlapping a 138-nt window around each annotated mature sequence were then collected. Script: `read_distribution.py`; figure: `novel_read_distribution.png`; table: `novel_read_summary.tsv`.

| | Novel-1 (chr5:101,762,345 +) | Novel-2 (chr7:97,512,533 +) |
|---|---|---|
| Annotated mature (TaqMan design) | AUCCUGCCGACUAUGCCA | CUUGGAGAGAGAGAGCAA |
| Copies of the 18-mer in hg38 | 4 (chr5 ×2, chr10, chr14) | 1 |
| Repeat overlap (RepeatMasker) | HERVL18-int (LTR/ERVL) | LTR81B (LTR/Gypsy) |
| Libraries with reads | 20 / 20 | 3 / 20 (all SCC) |
| Reads, NCE / CIN / SCC | 838 / 1,584 / 820 | 0 / 0 / 109 |
| Mean RPM, NCE / CIN / SCC | 265 / 314 / 165 | 0 / 0 / 29 |
| Reads exactly matching the annotated mature | 1 | 6 |
| Dominant read | AUCCUGCCGACUAC GCCA (1,990 reads); 1 mismatch to every hg38 copy | CUUGGAGAGAGAGAGC CA (54 reads); 1 mismatch to hg38 |
| Reads on the opposite arm (star) or loop | 0 | 0 |
| Reads 18–24 nt | 65% | 60% |
| Reads with a unique genomic hit | 0% | 10% |

## What the reads show

- **Novel-1** is detected in every library. Its level is lower in SCC than in NCE (mean 165 vs 265 RPM), the same direction as the qPCR. However:
  - Nearly all reads are a variant with one mismatch: C instead of U at position 14. That variant sequence is not found anywhere in hg38.
  - The 18-mer itself sits at 4 genomic loci inside HERVL endogenous-retrovirus sequence, and no read maps uniquely.
  - Every read starts at the mature 5′ end ±2 nt. No reads come from the other arm or the loop, so there is no Dicer duplex.
- **Novel-2** reads occur only in 3 of 7 SCC libraries (109 reads), none in NCE or CIN. This is consistent with up-regulation in SCC. However:
  - The dominant read also carries one mismatch to hg38.
  - The sequence is a GA dinucleotide repeat inside an LTR81B element.
  - Again there are no star or loop reads.

## Implication for the manuscript

Neither locus shows the two-arm read signature that miRDeep2, MirGeneDB and the miRPV-NG v1.1 read-evidence rule require for a confident miRNA call. The figure answers the reviewer's request directly, but it supports a careful wording: "small RNAs derived from repeat-associated hairpin loci (HERVL / LTR81B), with expression changes confirmed by qPCR", not "novel miRNAs".

Possible explanations for the recurrent single-base mismatches include an unassembled or polymorphic copy, Ion Proton homopolymer/indel error near "ACU/ACC", or RNA editing. These cannot be told apart with these data.
