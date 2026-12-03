# Pre-miRNA classifier v1.1 (`models/hsa_premirna_rf_v1.1_sigmoid.pkl`)

Built 2026-12-03. Replaces v10 (`hsa_premirna_rf_v10_sigmoid.pkl`). Same recipe as v10 (RandomForest, 500 trees,
class_weight=balanced_subsample, seed 42, 80/20 split, sigmoid calibration on the 20% split, extended+tier2
features) with three changes:

1. **N3 negatives are structured RNAs, as the Methods describe.** v10's `negatives_v2.fa` N3 bucket held 500
   legacy miRBase hairpins. v1.1 uses 500 class-balanced tRNA/snoRNA/snRNA/rRNA sequences from
   `refs/ncRNA/hsa_structured_rna.fa` (GtRNAdb hg38 high-confidence tRNAs; Ensembl release 116 GRCh38 ncRNA
   snoRNA/scaRNA/snRNA/rRNA; anything sharing a 20-nt exact substring with a MirGeneDB or miRBase human
   hairpin removed; see `refs/ncRNA/SOURCES.md`). The legacy miRBase N3 code path was removed.
2. **Length matching.** N2 scan hairpins are over-generated 4× and sampled to the positives' length histogram;
   N3 sequences are cropped to lengths drawn from the positive distribution. Median lengths: positives
   60 nt; N1/N2/N3 58/60/60 nt (v10: N2 68, N3 78).
3. **`sample_weight` is no longer a feature** (v6–v10 had 85 features + a constant sample_weight column). v1.1 has 85 features.

Decision threshold (max F1 on the calibration split): 0.274. Held-out 20% split: ROC-AUC 0.992, PR-AUC 0.947.

## Cross-validation (`training/evaluate_cv.py`, uncalibrated RF, threshold 0.5)

5×5 = repeated stratified 5-fold, 5 repeats. Family-aware = StratifiedGroupKFold where every MirGeneDB family and
the N1 shuffles derived from it stay in one fold. Positives: 514 MirGeneDB v3.0 human pre-miRNAs; negatives: 4,000
(N1 2,000 / N2 1,500 / N3 500).

| Metric | v10 negatives (`negatives_v2.fa`) | v1.1 negatives |
|---|---|---|
| RF 5×5 CV ROC-AUC | 0.984 ± 0.005 | 0.988 ± 0.003 |
| RF 5×5 CV PR-AUC | 0.910 ± 0.024 | 0.928 ± 0.016 |
| RF 5×5 CV precision @0.5 | 0.893 ± 0.038 | 0.908 ± 0.026 |
| RF 5×5 CV recall @0.5 | 0.730 ± 0.058 | 0.762 ± 0.042 |
| RF 5×5 CV F1 @0.5 | 0.802 ± 0.044 | 0.827 ± 0.024 |
| RF family-aware CV ROC-AUC | 0.980 ± 0.012 | 0.985 ± 0.011 |
| RF family-aware CV PR-AUC | 0.887 ± 0.061 | 0.915 ± 0.046 |
| RF family-aware CV F1 @0.5 | 0.775 ± 0.070 | 0.800 ± 0.053 |
| RF N3-specific ROC-AUC (positives vs N3) | 0.949 ± 0.015 | 0.997 ± 0.002 |
| RF N2-specific ROC-AUC | 0.984 ± 0.006 | 0.976 ± 0.006 |
| MFE-only baseline ROC-AUC (logistic) | 0.879 ± 0.012 | 0.941 ± 0.010 |
| MFE-only baseline, positives vs N3 | 0.418 ± 0.035 | 0.973 ± 0.008 |
| Length-only baseline ROC-AUC (RF on length) | 0.754 ± 0.018 | 0.596 ± 0.024 |
| Length-only, positives vs N3 | 0.902 ± 0.022 | 0.480 ± 0.035 |
| Length-only baseline ROC-AUC (logistic) | 0.544 ± 0.018 | 0.574 ± 0.019 |

Reading: length alone no longer separates the classes (RF-on-length AUC falls to near chance, and to 0.48 for
positives vs N3, from 0.90). Structured-RNA decoys are easier for the full model than the miRBase hairpins were
(they are not miRNA-like), while N2 genomic hairpins are now the hardest bucket.

## Reproduce

```bash
python training/build_negatives_v2.py --positives data/train/hsa_mirgene_premirna.fa \
  --genome <hg38 chr3 FASTA> --exclude-bed refs/known/hsa_mirgenedb_mirbase_exclude.bed \
  --n3-decoys-fasta refs/ncRNA/hsa_structured_rna.fa --n3-balance-sources --length-match --n2-oversample 4 \
  --out data/train/v1.1/negatives_v1.1.fa --report data/train/v1.1/negatives_v1.1_report.tsv \
  --n1-count 2000 --n2-count 1500 --n3-count 500 --seed 42 --threads 12
python training/train_premirna_model.py --pos-fasta data/train/hsa_mirgene_premirna.fa \
  --neg-fasta data/train/v1.1/negatives_v1.1.fa --model-out models/hsa_premirna_rf_v1.1_sigmoid.pkl \
  --metrics-out models/hsa_premirna_rf_v1.1_sigmoid.metrics.txt --feature-set extended --tier2 \
  --calibration sigmoid --model-version v1.1 --seed 42
python training/evaluate_cv.py --pos data/train/hsa_mirgene_premirna.fa --neg data/train/v1.1/negatives_v1.1.fa \
  --out results/v1.1_training/cv_negatives_v1.1.json --threads 12
```
`<hg38 chr3 FASTA>` = chr3 of Ensembl GRCh38 primary assembly, renamed `chr3` (same source as v10's N2).
Environment: Python 3.11, scikit-learn 1.7.2, ViennaRNA 2.7.0, numpy 1.26.

Input checksums (sha256; `refs/`, `data/train/` and `results/` are git-ignored, so files are not in the repo):
```
a49ede9ed9dadc559a72207ed9dca2117c792f4d4fad3c82485e0ad633a86e66  refs/ncRNA/hsa_structured_rna.fa
285343b151d31183de3d159ff56168a0881c999722bfcdb9e50d1653150dac61  data/train/v1.1/negatives_v1.1.fa
ac255c71adcc0b977d41129e1d0b3b5cf5b60c32c734b9e5308ccb65c2eca864  data/train/hsa_mirgene_premirna.fa
c9de04767a85776923eea5414eacc71a3bc68483d5090f6b3ff308ee890cc890  refs/known/hsa_mirgenedb_mirbase_exclude.bed
2dc99bfe9e4f66de68496b7f9fa1cb8d84723656727c39ec1ee2e23dffdd96ca  hg38 chr3 FASTA
0a103d27de6fced76872634bae49638b3cf4b08dc94fd2e106ba3bf96b41de11  models/hsa_premirna_rf_v1.1_sigmoid.pkl
```
