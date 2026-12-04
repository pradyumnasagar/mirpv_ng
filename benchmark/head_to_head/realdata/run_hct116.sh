#!/usr/bin/env bash
# Comparison C: public HCT116 parental / DROSHA-KO / DICER-KO (GSE77989), all tools, known + blind.
REL=/home/pradyumna/work/mirpv/mirpv_ng_v1.1; D=/home/pradyumna/work/mirpv/speed_and_benchmark/public/GSE77989
O=/home/pradyumna/work/mirpv/speed_and_benchmark/realdata/hct116; T=10; cd $O
H=$REL/benchmark/heldout_models
log() { echo "$(date '+%F %T') $*" >> queue.log; }
step() { local n=$1; shift; [[ -f $n.done ]] && return; log "start $n"; if "$@"; then touch $n.done; log "done $n"; else log "FAIL $n"; fi; }
until [[ -f $D/dl.done ]]; do sleep 30; done
eval "$(mamba shell hook --shell bash)"; mamba activate mirpv-ng
export ADAPTER=TGGAATTCTCGGGTGCCAAGG
for lib in parental_s1_r1 parental_s1_r2 parental_s2 DROSHA_KO_r1 DROSHA_KO_r2 DICER_KO_43 DICER_KO_45; do
  fq=$D/$lib.fastq.gz
  SAMPLE_ID=$lib step mirpv_known_$lib bash $REL/scripts/run_pipeline.sh $fq $O/mirpv_known_$lib known $T
  SAMPLE_ID=$lib MODEL_A=$H/rf_v1.1_heldoutA.pkl MODEL_B=$H/rf_v1.1_heldoutB.pkl step mirpv_blind_$lib bash $REL/scripts/run_pipeline.sh $fq $O/mirpv_blind_$lib blind $T
  step mirdeep2_known_$lib bash $REL/benchmark/scripts/run_mirdeep2.sh $fq $O/mirdeep2_known_$lib known $T
  step mirdeep2_blind_$lib bash $REL/benchmark/scripts/run_mirdeep2.sh $fq $O/mirdeep2_blind_$lib blind $T
  step shortstack_known_$lib bash $REL/benchmark/scripts/run_shortstack.sh $fq $O/shortstack_known_$lib known $T
  step shortstack_blind_$lib bash $REL/benchmark/scripts/run_shortstack.sh $fq $O/shortstack_blind_$lib blind $T
done
log ALLDONE_C
