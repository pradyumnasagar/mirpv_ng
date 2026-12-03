#!/usr/bin/env bash
# Full simulated benchmark: 3 libraries x (miRPV-NG v1.1, miRDeep2, ShortStack) x (known, blind).
# Needs conda envs: mirpv-ng, mirdeep2, shortstack4 (see README) and refs from scripts/download_refs.sh.
# usage: benchmark/scripts/run_benchmark.sh [threads]
set -eo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); BM=$REPO/benchmark; T=${1:-18}; cd $BM
mkdir -p data runs; eval "$(mamba shell hook --shell bash)"
log() { echo "$(date '+%F %T') $*" | tee -a runs/queue.log; }
step() { local n=$1; shift; [[ -f runs/$n.done ]] && return; rm -rf runs/$n; log "start $n"; if "$@"; then touch runs/$n.done; log "done $n"; else log "FAIL $n"; fi; }
mamba activate mirpv-ng
for r in 1 2 3; do
  [[ -s data/sim_rep$r.fastq.gz ]] || python scripts/simulate_srna.py --genome $REPO/refs/genome/hg38.main.fa \
    --mirgenedb-gff $REPO/refs/known/hsa_mirgene.gff --mirbase-gff $REPO/refs/known/hsa_mirbase.gff3 \
    --rmsk-bed $REPO/refs/genome/hg38.rmsk.repClass.bed --n-reads 5000000 --seed 1 --rep-seed $r --out-prefix data/sim_rep$r
done
for r in 1 2 3; do
  FQ=$BM/data/sim_rep$r.fastq.gz
  step mirpv_known_rep$r bash $REPO/scripts/run_pipeline.sh $FQ runs/mirpv_known_rep$r known $T
  MODEL_A=$BM/heldout_models/rf_v1.1_heldoutA.pkl MODEL_B=$BM/heldout_models/rf_v1.1_heldoutB.pkl \
    step mirpv_blind_rep$r bash $REPO/scripts/run_pipeline.sh $FQ runs/mirpv_blind_rep$r blind $T
  step mirdeep2_known_rep$r bash scripts/run_mirdeep2.sh $FQ runs/mirdeep2_known_rep$r known $T
  step mirdeep2_blind_rep$r bash scripts/run_mirdeep2.sh $FQ runs/mirdeep2_blind_rep$r blind $T
  step shortstack_known_rep$r bash scripts/run_shortstack.sh $FQ runs/shortstack_known_rep$r known $T
  step shortstack_blind_rep$r bash scripts/run_shortstack.sh $FQ runs/shortstack_blind_rep$r blind $T
done
mamba activate mirpv-ng; python scripts/aggregate.py && python scripts/plot.py
