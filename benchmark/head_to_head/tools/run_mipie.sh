#!/usr/bin/env bash
# miPIE on top of a miPIE-modified miRDeep2 run directory (mirdeep_runs/run_*).
# usage: run_mipie.sh <mirdeep_runs/run_dir> <workdir> [threads]
set -eo pipefail
RUN=$(readlink -f $1); W=$2; T=${3:-16}
SRC=/home/pradyumna/work/mirpv/speed_and_benchmark/tools/miPIE/miPIE
eval "$(mamba shell hook --shell bash)"; mamba activate mipie
rm -rf $W; mkdir -p $(dirname $W); cp -r $SRC $W; cd $W
rm -f data/tmp.fa data/tmp.fa.* data/tmp.csv data/tmp_select.csv
# miPIE bug: predict.py sorts the probability rows before pairing them with candidate ids,
# which scrambles which score belongs to which candidate. Remove the sort.
sed -i 's/^allPredictions = sorted(allPredictions, key = lambda x : x\[0\])/# (sort removed: it mis-assigned scores to ids)/' predict.py
python predict.py -d $RUN > /dev/null 2>&1 || true          # writes data/tmp.fa, then stops (no features yet)
[[ -s data/tmp.fa ]] || { echo "no candidates"; exit 1; }
python build_hmp_features.py -i tmp.fa -n $T > hmp.log 2>&1
mamba activate mipie_model                   # the shipped RF was pickled by scikit-learn 0.17
python predict.py -d $RUN
wc -l $RUN/OURMETHOD.results
