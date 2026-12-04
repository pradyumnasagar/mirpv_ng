#!/usr/bin/env bash
# miRDeep* (v39 package, hg38, its own built-in miRBase) on the simulated and HCT116 libraries.
B=/home/pradyumna/work/mirpv/speed_and_benchmark; PKG=$B/tools/mirdeepstar_v39/miRDeep_star_v39
log() { echo "$(date '+%F %T') $*" >> $B/realdata/mirdeepstar_queue.log; }
one() { # <name> <fastq.gz> <outdir> <adapter>
  local n=$1 fq=$2 od=$3 ad=$4
  [[ -f $od.done ]] && return; log "start $n"; mkdir -p $od
  zcat -f $fq > $od/reads.fastq
  echo -e "stage\twall_s\tmax_rss_kb" > $od/timing.tsv
  ( cd $PKG && /usr/bin/time -f "s01_mirdeepstar\t%e\t%M" -a -o $od/timing.tsv java -Xmx24g -cp MD.jar miRDeep.miRDeep_command_line \
      -g hg38 -a $ad -t 18 -l 25 $od/reads.fastq > $od/run.log 2>&1 ) && { rm -f $od/reads.fastq $od/*.bam $od/*.bai; touch $od.done; log "done $n"; } || log "FAIL $n"
}
for r in 1 2 3; do one mirdeepstar_rep$r $B/benchmark/data/sim_rep$r.fastq.gz $B/benchmark/runs/mirdeepstar_rep$r TGGAATTCTCGGGTGCCAAGG; done
for lib in parental_s1_r1 parental_s1_r2 parental_s2 DROSHA_KO_r1 DROSHA_KO_r2 DICER_KO_43 DICER_KO_45; do
  one mirdeepstar_$lib $B/public/GSE77989/$lib.fastq.gz $B/realdata/hct116/mirdeepstar_$lib TGGAATTCTCGGGTGCCAAGG; done
log ALLDONE_MDS
