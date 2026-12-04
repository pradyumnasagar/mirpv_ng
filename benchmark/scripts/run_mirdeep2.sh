#!/usr/bin/env bash
# usage: run_mirdeep2.sh <fastq.gz> <outdir> <known|blind> [threads]
set -eo pipefail
FQ=$(readlink -f $1); OD=$2; MODE=$3; T=${4:-18}
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); B=$REPO
eval "$(mamba shell hook --shell bash)"; mamba activate mirdeep2
mkdir -p $OD; OD=$(cd $OD && pwd); cd $OD; TIM=$OD/timing.tsv; echo -e "stage\twall_s\tmax_rss_kb" > $TIM
run() { local n=$1; shift; /usr/bin/time -f "$n\t%e\t%M" -a -o $TIM "$@" > log_$n.txt 2>&1; }
AD=${ADAPTER-TGGAATTCTCGGGTGCCAAGG}; MD2_CLIP=""; [[ -n "$AD" ]] && MD2_CLIP="-k $AD"
run s00_gunzip bash -c "zcat -f $FQ > reads.fastq"
run s01_mapper mapper.pl reads.fastq -e -h -j ${MD2_CLIP} -l 18 -m -p $B/refs/genome/hg38main -s reads_collapsed.fa -t reads_vs_genome.arf -v -o $T
rm -f reads.fastq
if [[ $MODE == known ]]; then
  MR=$B/refs/known/mature_hsa.fa; MO=none; PR=$B/refs/known/hairpin_hsa.fa
else MR=none; MO=none; PR=none; fi
run s02_mirdeep2 miRDeep2.pl reads_collapsed.fa $B/refs/genome/hg38.main.fa reads_vs_genome.arf $MR $MO $PR -t hsa -P -r sim
echo DONE
