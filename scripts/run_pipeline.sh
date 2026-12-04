#!/usr/bin/env bash
# miRPV-NG v1.1 sRNA-seq pipeline (stages 1-14), FASTQ -> final report.
#
# usage: scripts/run_pipeline.sh <reads.fastq[.gz]> <outdir> [known|blind] [threads]
#   known : label peaks with MirGeneDB + miRBase annotation (default)
#   blind : annotation-free (de novo) mode
#
# Environment overrides (defaults shown):
#   GENOME_INDEX=refs/genome/hg38main        bowtie1 index prefix (scripts/download_refs.sh)
#   GENOME_FASTA=refs/genome/hg38.main.fa
#   REPEAT_BED=refs/genome/hg38.rmsk.repClass.bed
#   RF_MODEL=models/hsa_premirna_rf_v1.1_sigmoid.pkl
#   MODEL_A / MODEL_B   two models for chromosome-routed scoring (benchmark held-out mode only)
#   ADAPTER=TGGAATTCTCGGGTGCCAAGG
#   NO_MULTICOPY=1      skip the multi-copy family report (11/multicopy/)
#   LEGACY=1            reproduce the original release behaviour (no read evidence, no bug fixes)
set -eo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
FQ=$(readlink -f "$1"); OD=$2; MODE=${3:-known}; T=${4:-8}
[[ -n "$FQ" && -n "$OD" ]] || { sed -n 2,18p "$0"; exit 1; }
GENOME_INDEX=${GENOME_INDEX:-$REPO/refs/genome/hg38main}
GENOME_FASTA=${GENOME_FASTA:-$REPO/refs/genome/hg38.main.fa}
REPEAT_BED=${REPEAT_BED:-$REPO/refs/genome/hg38.rmsk.repClass.bed}
BLOCKLIST_INDEX=$REPO/refs/indexes/blocklist/rfam_trna
MIRGENEDB_GFF=$REPO/refs/known/hsa_mirgene.gff; MIRBASE_GFF=$REPO/refs/known/hsa_mirbase.gff3
RF_MODEL=${RF_MODEL:-$REPO/models/hsa_premirna_rf_v1.1_sigmoid.pkl}
MATURE_MODEL=$REPO/models/hsa_mature_xgbrank_len18_26_v4.pkl
S=sim; [[ -n "${SAMPLE_ID:-}" ]] && S=$SAMPLE_ID
mkdir -p "$OD"; OD=$(cd "$OD" && pwd); TIM=$OD/timing.tsv; echo -e "stage\twall_s\tmax_rss_kb" > $TIM
export PYTHONPATH=$REPO${PYTHONPATH:+:$PYTHONPATH}; cd $REPO
run() { local name=$1; shift; echo "[$(date +%T)] $name"; /usr/bin/time -f "$name\t%e\t%M" -a -o $TIM "$@" > $OD/log_$name.txt 2>&1 || { echo "FAILED: $name (see $OD/log_$name.txt)"; exit 1; }; }

if [[ -n "${LEGACY:-}" ]]; then S1X=(); S9X=(); S11X=(); else
  S1X=(--mmap-local --placed-reads-out $OD/01/placed_reads.tsv.gz)
  S9X=(--best-hairpin max)
  S11X=(--include-unscored-known --read-evidence-reads $OD/01/placed_reads.tsv.gz); fi
ADP=(); [[ -n "${ADAPTER:-}" ]] && ADP=(--adapter "$ADAPTER")
KNOWN=(); S10X=()
if [[ $MODE == known ]]; then KNOWN=(--mirgenedb-gff $MIRGENEDB_GFF --mirbase-gff $MIRBASE_GFF); else S10X=(--allow-no-annotation); fi

mkdir -p $OD/01 $OD/02 $OD/03 $OD/09 $OD/095 $OD/10 $OD/11 $OD/12 $OD/12m $OD/13 $OD/14
run s01_fastq_to_peaks python -m mirpv_ng.cli fastq-to-peaks --fastq "$FQ" --sample-id $S --outdir $OD/01 \
  --bowtie-index $GENOME_INDEX --genome-fasta $GENOME_FASTA --threads $T --max-multimaps 50 --island-gap 50 \
  --min-depth 5 --min-cpm 0.5 --smooth-w 1 --peak-distance 5 --fallback-prom-frac 0.00 --support-window 15 \
  --hard-frac-20-24 0.0 --no-bam "${ADP[@]}" "${S1X[@]}" --blocklist-index $BLOCKLIST_INDEX --repeat-bed $REPEAT_BED
run s02_known_early python -m mirpv_ng.cli peaks-to-known-early --peaks-tsv $OD/01/$S.peaks.tsv --outdir $OD/02 --max-pad 100 "${KNOWN[@]}"
run s03_filter python -m mirpv_ng.cli candidates-filter --candidates-tsv $OD/01/candidates.tsv --candidates-fa $OD/01/candidates.fa \
  --peaks-known-early-tsv $OD/02/peaks.known_early.tsv --outdir $OD/03
CT=$OD/03/candidates.filtered.tsv; CF=$OD/03/candidates.filtered.fa
s9() { run $1 python -m mirpv_ng.cli candidates-to-scored --candidates-tsv $2 --candidates-fa $CF --model $3 --outdir $4 \
  --sample-id $S --species hsa --feature-set extended --tier2 --window-len 120 --step 3 --threads $T "${S9X[@]}"; }
if [[ -n "${MODEL_A:-}" && -n "${MODEL_B:-}" ]]; then
  python - "$CT" $OD/09 <<'PY'
import sys,csv
src,od=sys.argv[1:3]; r=list(csv.reader(open(src),delimiter='\t')); h=r[0]; ci=h.index('chrom')
odd=lambda c: c.replace('chr','').isdigit() and int(c.replace('chr',''))%2==1
for tag,keep in (('A',True),('B',False)):
    with open(f'{od}/cand_{tag}.tsv','w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(h); w.writerows(x for x in r[1:] if odd(x[ci])==keep)
PY
  s9 s09_scoreA $OD/09/cand_A.tsv $MODEL_A $OD/09/A; s9 s09_scoreB $OD/09/cand_B.tsv $MODEL_B $OD/09/B
  (cat $OD/09/A/candidates.scored.tsv; tail -n +2 $OD/09/B/candidates.scored.tsv) > $OD/09/candidates.scored.tsv
  (cat $OD/09/A/rejects.tsv; tail -n +2 $OD/09/B/rejects.tsv) > $OD/09/rejects.tsv; cp $OD/09/A/qc_stage2.json $OD/09/
else s9 s09_score $CT $RF_MODEL $OD/09; fi
run s095_scored_to_peaks python -m mirpv_ng.cli scored-to-peaks --scored-tsv $OD/09/candidates.scored.tsv --outdir $OD/095
run s10_known python -m mirpv_ng.cli peaks-to-known --peaks-tsv $OD/01/$S.peaks.tsv --outdir $OD/10 --sample-id $S "${KNOWN[@]}" "${S10X[@]}"
run s11_finalists python -m mirpv_ng.cli peaks-to-finalists --peaks-scored-tsv $OD/095/peaks.scored.tsv --peaks-known-tsv $OD/10/peaks.known.tsv \
  --outdir $OD/11 --sample-id $S "${S11X[@]}"
if [[ -z "${LEGACY:-}" && -z "${NO_MULTICOPY:-}" ]]; then   # separate multi-copy family report; main calls are not changed
  run s115_multicopy python -m mirpv_ng.cli multicopy --bowtie-txt $OD/01/$S.bowtie.txt --genome-fasta $GENOME_FASTA \
    --model $RF_MODEL --strict-finalists-tsv $OD/11/strict_finalists.tsv --outdir $OD/11/multicopy --threads $T; fi
NF=$(python -c "import json;print(json.load(open('$OD/11/qc_stage11.json'))['strict_finalists'])")
if [[ "$NF" == "0" ]]; then echo "No strict finalists; stopping after stage 11 ($OD/11)"; exit 0; fi
run s12_struct python -m mirpv_ng.cli finalists-to-struct --strict-finalists-tsv $OD/11/strict_finalists.tsv --candidates-fa $CF --outdir $OD/12 --sample-id $S --threads $T --genome-fasta $GENOME_FASTA
run s12m_mature python -m mirpv_ng.cli predict-mature --mature-model $MATURE_MODEL --fasta $OD/12/candidates_struct.fa --out $OD/12m/mature.tsv \
  --rnafold-bin RNAfold --lengths 18,19,20,21,22,23,24 --max-per-arm 40 --min-paired-context 4 --loop-buffer 0 \
  --fallback-loop-buffer 10 --fallback-max-per-arm 160 --fallback-min-paired-context 0
run s13_final python -m mirpv_ng.cli final-candidates --candidates-struct-tsv $OD/12/candidates_struct.tsv --mature-tsv $OD/12m/mature.tsv --outdir $OD/13 --sample-id $S
if [[ -z "${LEGACY:-}" ]]; then
  run s136_read_mature python -m mirpv_ng.cli read-mature --strict-finalists-tsv $OD/11/strict_finalists.tsv \
    --placed-reads $OD/01/placed_reads.tsv.gz --out $OD/13/mature_reads.tsv; fi
run s14_report python -m mirpv_ng.cli final-report --final-candidates-tsv $OD/13/final_candidates.tsv --outdir $OD/14 --sample-id $S \
  --known-early-tsv $OD/02/peaks.known_early.tsv \
  --rejects $OD/01/rejects.tsv $OD/09/rejects.tsv $OD/095/rejects.tsv $OD/10/rejects.tsv $OD/11/rejects.tsv $OD/12/rejects.tsv $OD/13/rejects.tsv \
  --qc-json $OD/01/qc.json $OD/03/qc_filter.json $OD/09/qc_stage2.json $OD/095/qc_stage2p5.json $OD/10/qc_stage10.json $OD/11/qc_stage11.json $OD/12/qc_stage12.json $OD/13/qc_stage13.json
echo "DONE: finalists $OD/11/strict_finalists.tsv, read-based matures $OD/13/mature_reads.tsv, report $OD/14, timing $TIM"
