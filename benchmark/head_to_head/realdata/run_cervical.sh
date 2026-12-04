#!/usr/bin/env bash
# Comparison B: all tools on the 20 cervical libraries (known-annotation mode), hg38.
REL=/home/pradyumna/work/mirpv/mirpv_ng_v1.1; FQD=/home/pradyumna/work/mirpv/mirpv_ng_v3/examples/vai/fastqs
O=/home/pradyumna/work/mirpv/speed_and_benchmark/realdata/cervical; T=16; cd $O
log() { echo "$(date '+%F %T') $*" >> queue.log; }
step() { local n=$1; shift; [[ -f $n.done ]] && return; log "start $n"; if "$@"; then touch $n.done; log "done $n"; else log "FAIL $n"; fi; }
eval "$(mamba shell hook --shell bash)"; mamba activate mirpv-ng
for fq in $(ls $FQD/{normal,premalignant,tumor}[0-9]*.fastq); do
  lib=$(basename $fq .fastq)
  SAMPLE_ID=$lib step mirpv_$lib bash $REL/scripts/run_pipeline.sh $fq $O/mirpv_$lib known $T
  ADAPTER= step mirdeep2_$lib bash $REL/benchmark/scripts/run_mirdeep2.sh $fq $O/mirdeep2_$lib known $T
  ADAPTER= step shortstack_$lib bash $REL/benchmark/scripts/run_shortstack.sh $fq $O/shortstack_$lib known $T
done
log ALLDONE_B
