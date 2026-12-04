# Do Novel-1 / Novel-2 reads depend on Drosha / Dicer? (HCT116, GSE77989)

Reads (16-30 nt after adapter trimming) starting with each sequence, in reads per million; raw counts in the last column.

| Sequence | parental s1_r1 | s1_r2 | s2 | DROSHA-KO r1 | r2 | DICER-KO 43 | 45 |
|---|---|---|---|---|---|---|---|
| Novel-1, genomic variant ATCCTGCCGACTACGCCA | 256 | 238 | 419 | 2141 | 1837 | 2067 | 1266 |
| Novel-1, manuscript sequence ATCCTGCCGACTATGCCA | 0 | 0 | 0.3 | 0 | 0.3 | 0.3 | 0 |
| Novel-2 CTTGGAGAGAGAGAGCAA | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| miR-21-5p (control) | 83414 | 84156 | 69364 | 468 | 281 | 70845 | 112854 |
| miR-16-5p (control) | 10602 | 9696 | 10380 | 50 | 31 | 151 | 279 |
| let-7a-5p (control) | 9551 | 7683 | 8207 | 36 | 26 | 104 | 175 |
| miR-22-3p (control) | 19575 | 25135 | 18568 | 116 | 69 | 27 | 25 |

Reading: canonical miRNAs fall 100-1000x in the DROSHA knockouts (miR-21 stays high in the DICER-KO clones, a known partial loss). Novel-1 reads go UP about 5-8x in both knockouts, so they do not depend on Drosha or Dicer. Novel-2 is not expressed in HCT116.
