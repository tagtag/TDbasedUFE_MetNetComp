#!/bin/bash
# Rscript の出力をタイムスタンプ付きログに残す。既存のログは上書きしない。
# 使い方: pbs/runR.sh <script.R> [args...]
set -u
if [ $# -lt 1 ]; then echo "usage: pbs/runR.sh <script.R> [args...]" >&2; exit 2; fi
RS="$1"; shift
mkdir -p logs results
STAMP=$(date +%Y%m%d_%H%M%S)
JID="${PBS_JOBID:-}"; JID="${JID%%.*}"
BASE=$(basename "$RS" .R)
if [ -n "$JID" ]; then LOG="logs/${BASE}_${STAMP}_${JID}.log"
else                 LOG="logs/${BASE}_${STAMP}.log"; fi
{
  echo "### start $(date "+%F %T")"
  echo "### host   $(hostname)"
  echo "### job    ${JID:-(login node)}"
  echo "### script $RS  (mtime $(stat -c %y "$RS" 2>/dev/null))"
  echo "### args   $*"
  echo "###"
} | tee "$LOG"
Rscript "$RS" "$@" 2>&1 | tee -a "$LOG"
rc=${PIPESTATUS[0]}
echo "### exit=$rc  $(date "+%F %T")" | tee -a "$LOG"
ln -sfn "$(basename "$LOG")" "logs/${BASE}_latest.log"
exit $rc
