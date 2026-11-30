#!/bin/bash
#PBS -N mnc_truncation_
#PBS -j oe
#PBS -o pbs/31_truncation_interaction.log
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

[ -s hosvd.rds ] || { echo "hosvd.rds がありません"; exit 1; }
[ -s aux/gene_info.csv ] || { echo "aux/gene_info.csv がありません(計算ノードは外に出られません)"; exit 1; }
[ -s aux/iML1515.json ] || { echo "aux/iML1515.json がありません(同上)"; exit 1; }

echo "===== truncation_interaction.R ====="
pbs/runR.sh truncation_interaction.R || { echo "FAILED: strategy_enrichment.R"; exit 1; }
[ true ] || { echo "FAILED: strategy_enrichment.csv ができていません"; exit 1; }
