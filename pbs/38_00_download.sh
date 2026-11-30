#!/bin/bash
#PBS -N mnc_00_download
#PBS -j oe
#PBS -o pbs/38_00_download.log
# Resources come from pbs/site.conf via pbs/submit_enrich.sh -- do not put
# -l or -q here, or they will override it.

set -u
cd "$PBS_O_WORKDIR" || exit 1
. pbs/site.conf
setup_env

## 計算ノードの既定 TMPDIR では R が R_TempDir を作れない(job 5193835)。
TMPDIR="$HOME/tmp/${PBS_JOBID:-$$}"
mkdir -p "$TMPDIR" || { echo "cannot create $TMPDIR"; exit 1; }
export TMPDIR TMP="$TMPDIR" TEMP="$TMPDIR"
trap 'rm -rf "${TMPDIR:-}"' EXIT

command -v Rscript >/dev/null || { echo "Rscript not found after setup_env"; exit 1; }


echo "===== 00_download.R ====="
pbs/runR.sh 00_download.R || { echo "FAILED: 00_download.R"; exit 1; }
[ true ] || { echo "FAILED: strategy_enrichment.csv ができていません"; exit 1; }
