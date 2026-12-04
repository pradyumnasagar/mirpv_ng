#!/usr/bin/env bash
# usage: run_shortstack.sh <fastq.gz> <outdir> <known|blind> [threads]
set -eo pipefail
FQ=$(readlink -f $1); OD=$2; MODE=$3; T=${4:-18}
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); B=$REPO
eval "$(mamba shell hook --shell bash)"; mamba activate shortstack4
mkdir -p $(dirname $OD); [[ -e $B/refs/genome/ss_index/hg38.main.fa ]] || { mkdir -p $B/refs/genome/ss_index; for x in $B/refs/genome/hg38main.*ebwt*; do ln -sf $x $B/refs/genome/ss_index/hg38.main.fa.${x##*/hg38main.}; done; ln -sf $B/refs/genome/hg38.main.fa $B/refs/genome/hg38.main.fa.fai $B/refs/genome/ss_index/; }; TIM=$OD.timing.tsv; echo -e "stage\twall_s\tmax_rss_kb" > $TIM
AD=${ADAPTER-TGGAATTCTCGGGTGCCAAGG}; ADA=(); [[ -n "$AD" ]] && ADA=(--adapter $AD)
K=(); [[ $MODE == known ]] && K=(--known_miRNAs $B/refs/known/mature_hsa.fa)
/usr/bin/time -f "s01_shortstack\t%e\t%M" -a -o $TIM ShortStack --readfile $FQ --genomefile $B/refs/genome/ss_index/hg38.main.fa \
  "${ADA[@]}" --dn_mirna --threads $T --outdir $OD "${K[@]}" > $OD.log 2>&1
echo DONE
