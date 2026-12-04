# Benchmark and head-to-head comparison: data, software and exact commands

Paths are relative to the repository root (`mirpv_ng_v1.1/`, branch `v1.1` of github.com/pradyumnasagar/mirpv_ng) unless they say otherwise. Hardware: one Linux workstation with 20 cores and 30 GB RAM; every tool was run with 18 threads, one tool at a time for the simulated benchmark.

## 1. Data

| Data | Source | Used for | sha256 (first 12) |
|---|---|---|---|
| Human genome hg38 | Ensembl release 116, GRCh38 primary assembly; chr1–22, X, Y, M renamed `chr*` (`scripts/download_refs.sh`) | all tools | `ed20dceeb315` (`hg38.main.fa`) |
| Bowtie1 index | `bowtie-build --threads 8 hg38.main.fa hg38main` (bowtie 1.3.1) | miRPV-NG, miRDeep2, miPIE, ShortStack | — |
| RepeatMasker classes | UCSC hg38 `rmsk.txt.gz` → BED of repClass | miRPV-NG; decoy simulation | — |
| MirGeneDB v3.0 human | `refs/known/hsa_mirgene.gff` (514 precursors; hg38 coordinates checked: 506/506 sequences match) | ground truth; miRPV-NG annotation | — |
| miRBase v22 human | `refs/known/hsa_mirbase.gff3`; `mature_hsa.fa` and `hairpin_hsa.fa` extracted from it | miRDeep2 / ShortStack known mode; the "ambiguous" class in scoring | — |
| Simulated libraries, 3 replicates | `benchmark/scripts/simulate_srna.py` (below) | comparison A | rep1 `829f5afc6181`, rep2 `a8a2711a22d6`, rep3 `16b2a089854b` |
| Simulation truth tables | written by the simulator | comparison A | rep1 `81868a112616`, rep2 `faf26173acb5`, rep3 `ecb7df43b198` |
| Public knockout benchmark | GEO **GSE77989** (Kim, Kim & Kim 2016, PNAS 113:E1881), HCT116 parental, DROSHA-KO, DICER-KO; downloaded from the AWS SRA mirror (`realdata/GSE77989_samples.tsv`: SRR3174960–64, 67, 68) | comparison C (running) | listed in §5 |
| Cervical sRNA-seq, 20 libraries | in-house (Ion Proton): 7 NCE, 6 CIN, 7 SCC | comparison B (running) | — |
| Classifier test set | 514 MirGeneDB precursors + 8,553 unseen negatives (`classifier_cmp/test_set.fa`) | comparison D | `4e5aa617aa1a` |
| Structured-RNA decoys | GtRNAdb hg38 tRNAs + Ensembl 116 snoRNA/snRNA/rRNA (`refs/ncRNA/SOURCES.md`) | v1.1 training (N3) and test negatives | — |
| Human 3′UTRs | TargetScan 8.0 `UTR_Sequences.txt` (species 9606) | Novel-1/2 seed targets | — |
| Cervical cancer mRNA DE | CervixOmics portal, 14 GEO tumour-vs-normal comparisons + TCGA-CESC | Novel-1/2 target expression | `novel_targets/fetch_de.py` |

## 2. Software and versions (conda environments)

| Env | Key versions | Tools |
|---|---|---|
| `mirpv-ng` | python 3.11.18, scikit-learn 1.7.2, ViennaRNA 2.7.0, bowtie 1.3.1, cutadapt 4.9, samtools 1.21, xgboost 2.1.4 | miRPV-NG v1.1 (`env.yml`) |
| `mirdeep2` | mirdeep2 2.0.1.3, bowtie 1.3.1, ViennaRNA 2.4.7, randfold 2.0.1 | miRDeep2 |
| `shortstack4` | ShortStack 4.1.2, bowtie 1.3.1, ViennaRNA 2.4.7 | ShortStack |
| `mipie` | python 2.7.15, mirdeep2 2.0.1.3 (miRDeep2.pl and core algorithm replaced by miPIE's), ViennaRNA 2.5.1, randfold 2.0.1, perl BioPerl, Statistics::Basic, Algorithm::Numerical::Shuffle | miPIE features (github jrgreen7/miPIE @ 87fff27) |
| `mipie_model` | python 2.7.15, scikit-learn 0.17.1 | miPIE random forest (the shipped pickle needs sklearn 0.17) |
| (Java 21) | miRDeep\* v39 (SourceForge `miRDeep_star_v39.zip`, hg38 package) | miRDeep\* |
| `mirdnn` | python 3.9, pytorch 1.13.1 (CPU), ViennaRNA 2.7.2 | mirDNN (github cyones/mirDNN @ 481278c, animal model) |
| `deepmirgene` | python 3.6, keras 2.1.6 + theano 1.0.5, ViennaRNA 2.5.1 | deepMiRGene (github eleventh83/deepMiRGene @ 9fab512) |

```bash
mamba env create -f env.yml                                              # mirpv-ng
mamba create -n mirdeep2 -c conda-forge -c bioconda mirdeep2
mamba create -n shortstack4 -c conda-forge -c bioconda "shortstack>=4"
mamba create -n mipie -c conda-forge -c bioconda python=2.7 numpy=1.16 scipy scikit-learn=0.19.2 mirdeep2 viennarna randfold bowtie=1.2 perl perl-bioperl perl-statistics-basic perl-app-cpanminus
mamba run -n mipie cpanm -n Algorithm::Numerical::Shuffle
mamba create -n mipie_model -c conda-forge python=2.7 scikit-learn=0.17.1 numpy=1.11
mamba create -n mirdnn -c pytorch -c conda-forge -c bioconda python=3.9 pytorch=1.13 cpuonly numpy pandas scikit-learn scipy tqdm biopython viennarna "mkl<2024.1"
mamba create -n deepmirgene -c conda-forge -c bioconda python=3.6 keras=2.1.6 theano=1.0 numpy=1.16 scikit-learn=0.20 biopython viennarna h5py=2.10
```

## 3. Comparison A: simulated libraries (finished)

### 3.1 Simulate (one call per replicate; `--seed` fixes which loci exist and are expressed, `--rep-seed` gives replicate noise)
```bash
for r in 1 2 3; do
  python benchmark/scripts/simulate_srna.py --genome refs/genome/hg38.main.fa \
    --mirgenedb-gff refs/known/hsa_mirgene.gff --mirbase-gff refs/known/hsa_mirbase.gff3 \
    --rmsk-bed refs/genome/hg38.rmsk.repClass.bed --n-reads 5000000 --seed 1 --rep-seed $r \
    --out-prefix benchmark/data/sim_rep$r
done
```
Reads: 50 nt, Illumina 3′ adapter `TGGAATTCTCGGGTGCCAAGG`, 0.2% substitutions. Composition:
- 79% miRNA: 407 of the 514 precursors expressed, log-normal expression, mature/star/loop reads with isomiRs.
- 15% tRNA fragments and 5% other structured-ncRNA fragments.
- 0.5% repeat (piRNA-like) reads and 0.5% mRNA degradation reads.
- 2% random genomic reads.

No decoy lies within 2 kb of a miRBase locus.

### 3.2 Run each tool (all three scripts are in `benchmark/scripts/`)
```bash
FQ=benchmark/data/sim_rep1.fastq.gz          # repeat for rep2, rep3
# miRPV-NG v1.1: known mode, then de novo mode with family/chromosome held-out classifiers
bash scripts/run_pipeline.sh $FQ runs/mirpv_known_rep1 known 18
MODEL_A=benchmark/heldout_models/rf_v1.1_heldoutA.pkl MODEL_B=benchmark/heldout_models/rf_v1.1_heldoutB.pkl \
  bash scripts/run_pipeline.sh $FQ runs/mirpv_blind_rep1 blind 18
# miRDeep2 (mapper.pl -e -h -j -k ADAPTER -l 18 -m -p hg38main; miRDeep2.pl ... -t hsa -P)
bash benchmark/scripts/run_mirdeep2.sh $FQ runs/mirdeep2_known_rep1 known 18     # mature_hsa.fa + hairpin_hsa.fa
bash benchmark/scripts/run_mirdeep2.sh $FQ runs/mirdeep2_blind_rep1 blind 18     # none none none
# ShortStack 4 (--adapter ADAPTER --dn_mirna [--known_miRNAs mature_hsa.fa])
bash benchmark/scripts/run_shortstack.sh $FQ runs/shortstack_known_rep1 known 18
bash benchmark/scripts/run_shortstack.sh $FQ runs/shortstack_blind_rep1 blind 18
# miPIE (miPIE's miRDeep2 on the miRDeep2 mapping, then HeteroMirPred features + RF)
bash benchmark/head_to_head/realdata/run_mipie_queue.sh       # calls tools/run_mipie.sh per library
# miRDeep* v39 (in the unpacked package directory)
java -Xmx24g -cp MD.jar miRDeep.miRDeep_command_line -g hg38 -a TGGAATTCTCGGGTGCCAAGG -t 18 -l 25 reads.fastq
```
`scripts/run_pipeline.sh` defaults: v1.1 model, ShortStack-style multi-mapper placement (`--mmap-local`), read evidence for novel calls, `--best-hairpin max`, `--include-unscored-known`. Stage parameters are the same as the published `run_pipe.sh`: `--max-multimaps 50 --island-gap 50 --min-depth 5 --min-cpm 0.5 --smooth-w 1 --peak-distance 5`, windows of 120 nt with step 3, Novel-High at RF ≥ 0.65.

miPIE: three changes to the authors' release before it would run correctly (`tools/run_mipie.sh`):
- randfold path set to `randfold`;
- missing Perl modules installed;
- the `sorted(allPredictions)` line in `predict.py` removed, because it paired probabilities with the wrong candidate IDs.

Class "1" of the shipped RF is miRNA (checked on simulated truth).

### 3.3 Score
```bash
python benchmark/scripts/extract_preds.py <mirpv|mirdeep2|shortstack|mipie|mirdeepstar> <run dir> <run dir>/preds.tsv
python benchmark/scripts/evaluate.py --preds preds.tsv --truth benchmark/data/sim_rep1.truth.tsv \
  --mirbase-gff refs/known/hsa_mirbase.gff3 [--threshold T]
python benchmark/scripts/aggregate.py && python benchmark/scripts/plot.py
```
Scoring rules (`evaluate.py`):
- Calls on the same strand that overlap are merged.
- A merged call is a TP if it overlaps an expressed MirGeneDB precursor on the same strand.
- A call overlapping only a miRBase-only locus is "ambiguous" and left out of precision.
- Everything else is a FP.
- Sensitivity = expressed precursors found / expressed precursors.

Default thresholds: miRDeep2 score ≥ 0; miRDeep\* score ≥ 0; miPIE probability ≥ 0.5; ShortStack `MIRNA=Y`; miRPV-NG strict finalists. Runtime and peak memory come from `/usr/bin/time` (`timing.tsv` in each run directory).

## 4. Comparison D: sequence-level classifiers (finished)

```bash
# independent negatives: chr5 hairpins, new shuffles (seed 2027); structured-RNA fragments whose source was not used in training
python training/build_negatives_v2.py --positives data/train/hsa_mirgene_premirna.fa --genome chr5.fa \
  --exclude-bed refs/known/hsa_mirgenedb_mirbase_exclude.bed --n3-decoys-fasta refs/ncRNA/hsa_structured_rna.fa \
  --n3-balance-sources --length-match --n2-oversample 3 --out test_negatives_raw.fa \
  --n1-count 1000 --n2-count 5000 --n3-count 1500 --seed 2027 --threads 6
# (sequences identical to, or sharing a source with, v1.1 training negatives were removed -> test_set.fa)
RNAfold --noPS --jobs=8 --infile=test_set.fa --outfile=test_set.fold
python mirDNN/mirdnn_eval.py -i test_set.fold -o pred_mirdnn.csv -m mirDNN/models/animal.pmt -s 160 -d cpu
KERAS_BACKEND=theano python deepMiRGene/inference/deepMiRGene_prob.py -i test_set.fa -o pred_deepmirgene.txt   # writes P(pre-miRNA)
python benchmark/head_to_head/classifiers/score_and_eval.py      # miRPV-NG held-out + released RF, MFE baseline, all metrics
```
`deepMiRGene_prob.py` is `deepMiRGene.py` with one extra line that saves `predictions[:,0]` (the pre-miRNA probability), so AUCs can be computed.

## 5. Comparisons B and C: real data (running)

```bash
bash benchmark/head_to_head/realdata/run_cervical.sh       # 20 cervical libraries; ADAPTER empty for miRDeep2/ShortStack (reads already trimmed)
bash benchmark/head_to_head/realdata/run_hct116.sh         # GSE77989: miRPV-NG known+blind, miRDeep2 known+blind, ShortStack known+blind
bash benchmark/head_to_head/realdata/run_mipie_queue.sh    # miPIE on simulated + HCT116
bash benchmark/head_to_head/realdata/run_mirdeepstar_queue.sh
```
GSE77989 download (SRA via AWS):
```bash
curl -o SRR3174960.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR3174960/SRR3174960
fasterq-dump -e 4 SRR3174960.sra        # repeat for SRR3174961-64, 67, 68
```
sha256 (first 12): parental_s1_r1 `3925397c1c07`, parental_s1_r2 `d85156dd1bda`, parental_s2 `bcf1e6613f07`, DROSHA_KO_r1 `889080660a6e`, DROSHA_KO_r2 `ac572aef686e`, DICER_KO_43 `090940e499ce`, DICER_KO_45 `fb8b8b1cd92b`.

## 6. Novel-1 / Novel-2 targets (finished)

```bash
curl -O https://www.targetscan.org/vert_80/vert_80_data_download/UTR_Sequences.txt.zip
unzip -p UTR_Sequences.txt.zip | awk -F'\t' 'NR==1 || $4==9606' > human_utr.tsv
python benchmark/head_to_head/novel_targets/fetch_de.py     # CervixOmics /api/contrast/<id>, all 14 comparisons
python benchmark/head_to_head/novel_targets/analyse.py      # seed sites, per-cohort shifts, sign tests
```
Mature sequences come from the manuscript's TaqMan designs: Novel-1 `AUCCUGCCGACUAUGCCA`, Novel-2 `CUUGGAGAGAGAGAGCAA`. Sites are 8mer, 7mer-m8 and 7mer-A1 matches to seed nt 2–8 in each gene's longest 3′UTR.
