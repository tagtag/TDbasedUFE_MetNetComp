#!/bin/bash
#PBS -N mnc_hosvd
#PBS -j oe
#PBS -o pbs/03_hosvd.log
# Resources come from pbs/site.conf via pbs/submit_hosvd.sh -- do not put
# -l or -q here, or they will override it.

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env

## 計算ノードの既定 TMPDIR (/scratch/pbs_tmpdir) では R が R_TempDir を
## 作れなかった(job 5193835)。容量ではない。$HOME 配下に置き直す。
TMPDIR="$HOME/tmp/${PBS_JOBID:-$$}"
mkdir -p "$TMPDIR" || { echo "cannot create $TMPDIR"; exit 1; }
export TMPDIR TMP="$TMPDIR" TEMP="$TMPDIR"
trap 'rm -rf "${TMPDIR:-}"' EXIT

command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

[ -s tensor_all.rds ] || { echo "tensor_all.rds がありません"; exit 1; }

## hosvd_mode1.rds / hosvd_mode3.rds がキャッシュ。walltime で kill されても
## 再投入すれば固有値分解を飛ばして続きから走る。
echo "===== hosvd.R ====="
pbs/runR.sh hosvd.R || { echo "FAILED: hosvd.R"; exit 1; }
[ -s hosvd.rds ] || { echo "FAILED: hosvd.rds ができていません"; exit 1; }
