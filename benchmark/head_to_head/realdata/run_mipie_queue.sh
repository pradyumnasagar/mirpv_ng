#!/usr/bin/env bash
# miPIE runs: modified miRDeep2 (no annotation) on the mapped reads of each miRDeep2 run, then miPIE features + RF.
B=/home/pradyumna/work/mirpv/speed_and_benchmark; G=$B/refs/hg38.main.fa; T=12
log() { echo "$(date '+%F %T') $*" >> $B/realdata/mipie_queue.log; }
one() {  # <name> <mirdeep2 run dir with reads_collapsed.fa + reads_vs_genome.arf> <outdir>
  local n=$1 src=$2 od=$3
  [[ -f $od.done ]] && return
  until [[ -s $src/reads_vs_genome.arf && -f $src.done || -s $src/result_*.csv ]]; do sleep 60; done
  log "start $n"; mkdir -p $od; cd $od
  eval "$(mamba shell hook --shell bash)"; mamba activate mipie
  echo -e "stage\twall_s\tmax_rss_kb" > $od/timing.tsv
  /usr/bin/time -f "s01_mipie_mirdeep2\t%e\t%M" -a -o $od/timing.tsv miRDeep2.pl $src/reads_collapsed.fa $G $src/reads_vs_genome.arf none none none -r mipie > md.log 2> md.err \
   && /usr/bin/time -f "s02_mipie_features_rf\t%e\t%M" -a -o $od/timing.tsv bash $B/tools/run_mipie.sh $(ls -d $od/mirdeep_runs/run_* | tail -1) $od/work $T > mipie.log 2>&1 \
   && { rm -rf $od/work; touch $od.done; log "done $n"; } || log "FAIL $n"
}
# A: simulated (rep1 already validated in realdata/mipie_test; re-run all three for consistent timing)
for r in 1 2 3; do one mipie_blind_rep$r $B/benchmark/runs/mirdeep2_blind_rep$r $B/benchmark/runs/mipie_blind_rep$r; done
# C: HCT116
for lib in parental_s1_r1 parental_s1_r2 parental_s2 DROSHA_KO_r1 DROSHA_KO_r2 DICER_KO_43 DICER_KO_45; do
  one mipie_$lib $B/realdata/hct116/mirdeep2_blind_$lib $B/realdata/hct116/mipie_blind_$lib; done
log ALLDONE_MIPIE
