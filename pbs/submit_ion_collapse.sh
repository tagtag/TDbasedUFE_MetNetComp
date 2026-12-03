#!/bin/bash
# 繰り返しを NSHARD 本のジョブに分けて同時に投げる。
# 京大化研 SMALL は 1 ジョブ最大 12 コア、ユーザ合計 96 コア。
# 12 コア x 8 ジョブ = 96 で上限ちょうどである。
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf
q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

NSHARD=${NSHARD:-8}
NREP=${NREP:-96}
NCORE=${NCORE:-12}

[ -s hosvd.rds ]      || { echo "hosvd.rds がありません。" >&2; exit 1; }
[ -s tensor_all.rds ] || { echo "tensor_all.rds がありません。" >&2; exit 1; }

for k in $(seq 1 "$NSHARD"); do
  J=$(qsub $(q) -l "$SELECT_ATAC" -l "walltime=$WALL_ATAC" \
           -v SHARD="$k",NSHARD="$NSHARD",NREP="$NREP",NCORE="$NCORE" \
           -o "pbs/46_ion_collapse_${k}.log" \
           pbs/46_ion_collapse.sh)
  echo "46_ion_collapse shard $k  $J"
done
echo
echo "合計 $((NSHARD * NCORE)) コア"
echo "watch: qstat -u \"$USER\""
echo "merge: Rscript ion_collapse_merge.R"
