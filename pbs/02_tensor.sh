#!/bin/bash
#PBS -N mnc_tensor
#PBS -j oe
#PBS -o pbs/02_tensor.log
# Resources come from pbs/site.conf via pbs/submit_compute.sh -- do not put
# -l or -q here, or they will override it.

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env

## setup_env を通っても R が R_TempDir を作れなかった(job 5193835)。
## まず計算ノードで何が見えているかを記録する。
echo "after setup_env: TMPDIR=${TMPDIR:-<unset>}"
df -h "${TMPDIR:-/tmp}" 2>/dev/null || echo "df failed"

## そのうえで $HOME 配下の job 専用 temp に置き直す。
## conda の activate スクリプトが TMPDIR を書き換えていた場合もこれで効く。
TMPDIR="$HOME/tmp/${PBS_JOBID:-$$}"
mkdir -p "$TMPDIR" || { echo "cannot create $TMPDIR"; exit 1; }
export TMPDIR TMP="$TMPDIR" TEMP="$TMPDIR"
trap 'rm -rf "${TMPDIR:-}"' EXIT
echo "using TMPDIR=$TMPDIR"

command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }

## 出力の .rds がキャッシュを兼ねる。walltime で kill されても、
## 再投入すればできているものを飛ばして続きから走る。
run_if_missing() {            # run_if_missing <出力> <スクリプト>
  if [ -s "$1" ]; then echo "skip   $2   ($1 あり)"; return 0; fi
  echo "===== $2 ====="
  pbs/runR.sh "$2" || { echo "FAILED: $2"; exit 1; }
  [ -s "$1" ] || { echo "FAILED: $2 が $1 を作りませんでした"; exit 1; }
}

run_if_missing fuhrer_raw_neg.rds build_raw_tensor.R
run_if_missing tensor_neg.rds     build_tensor.R
run_if_missing tensor_all.rds     assemble_tensor.R
