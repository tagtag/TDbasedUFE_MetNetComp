#!/bin/bash
#PBS -N mnc_ion_collap
#PBS -j oe
#PBS -o pbs/46_ion_collapse.log
# Resources come from pbs/site.conf via pbs/submit_ion_collapse.sh -- do not put
# -l or -q here, or they will override it.
# SHARD / NSHARD / NREP / NCORE arrive through qsub -v.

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

export SHARD NSHARD NREP NCORE
echo "===== ion_collapse.R  shard ${SHARD}/${NSHARD} ====="
pbs/runR.sh ion_collapse.R || { echo "FAILED: ion_collapse.R shard ${SHARD}"; exit 1; }
