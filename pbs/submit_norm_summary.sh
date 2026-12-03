#!/bin/bash
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf
q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

[ -s hosvd.rds ] || { echo "hosvd.rds がありません。先に pbs/submit_hosvd.sh を。" >&2; exit 1; }

J=$(qsub $(q) -l "$SELECT_ANALYSIS" -l "walltime=$WALL_ANALYSIS" pbs/44_norm_summary.sh)
echo "44_norm_summary  $J"
echo
echo "watch: qstat -u \"$USER\""
echo "log  : cat pbs/44_norm_summary.log"
