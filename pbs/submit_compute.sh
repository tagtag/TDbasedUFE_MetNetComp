#!/bin/bash
# =====================================================================
#  submit_compute.sh -- テンソル構築を投げる
#      Rscript get_raw.R           (ログインノードで先に。外に出るので)
#      bash pbs/submit_compute.sh
# =====================================================================
set -eu
cd "$(dirname "$0")/.." || exit 1
. pbs/site.conf

q() { [ -n "$QUEUE" ] && echo "-q $QUEUE" || true; }

for f in fuhrer_data/rawdata_pos_all.tsv fuhrer_data/rawdata_neg_all.tsv; do
  [ -s "$f" ] || { echo "$f がありません。ログインノードで Rscript get_raw.R を先に。" >&2; exit 1; }
done

J1=$(qsub $(q) -l "$SELECT_ANALYSIS" -l "walltime=$WALL_ANALYSIS" pbs/02_tensor.sh)
echo "02_tensor  $J1"

cat <<MSG

watch:  qstat -u "$USER"
logs:   tail -f pbs/02_tensor.log

walltime で kill されたら同じものを投げ直してください。
できている .rds は飛ばして続きから走ります。
MSG
