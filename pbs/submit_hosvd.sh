#!/bin/bash
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf
q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

[ -s tensor_all.rds ] || { echo "tensor_all.rds がありません。先に pbs/submit_compute.sh を。" >&2; exit 1; }

J=$(qsub $(q) -l "$SELECT_ANALYSIS" -l "walltime=$WALL_ANALYSIS" pbs/03_hosvd.sh)
echo "03_hosvd  $J"
echo
echo "watch: qstat -u \"$USER\""
echo "log  : cat pbs/03_hosvd.log   (終了時にコピーされるので tail -f は効かない)"
