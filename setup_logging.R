###############################################################################
## ログを上書きしない仕組みを入れる(ログインノードで一度だけ実行)
##
## 今の問題:
##   1. PBS の -o は毎回同じファイル名に書くので、次のジョブで上書きされる
##   2. PBS の -o はジョブ終了時にまとめてコピーされるので tail -f が効かない
##   3. 会話が圧縮されると、ログに出ていた数字がこちらから見えなくなる
##
## 直し方:
##   pbs/runR.sh を置く。Rscript の出力を logs/<名前>_<日時>_<ジョブID>.log に
##   tee する。tee なので実行中も読める。名前に日時が入るので上書きされない。
##   logs/<名前>_latest.log が最新へのシンボリックリンク。
##   既存のジョブスクリプトの Rscript 行を自動で書き換える(元は .bak に保存)。
##
## 実行後:
##   tail -f logs/caveat_1_revised_latest.log      # 実行中でも読める
##   ls -lt logs/ | head                           # 過去のログ一覧
##   grep -l "中央値" logs/*.log                   # 数字を含むログを探す
##
## Rscript setup_logging.R
###############################################################################

if (!dir.exists("pbs")) stop("pbs/ がありません。Tamura_project で実行してください。")
dir.create("logs",    showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

###############################################################################
## 1. pbs/runR.sh を書く
###############################################################################
runR <- c(
'#!/bin/bash',
'# Rscript の出力をタイムスタンプ付きログに残す。既存のログは上書きしない。',
'# 使い方: pbs/runR.sh <script.R> [args...]',
'set -u',
'if [ $# -lt 1 ]; then echo "usage: pbs/runR.sh <script.R> [args...]" >&2; exit 2; fi',
'RS="$1"; shift',
'mkdir -p logs results',
'STAMP=$(date +%Y%m%d_%H%M%S)',
'JID="${PBS_JOBID:-}"; JID="${JID%%.*}"',
'BASE=$(basename "$RS" .R)',
'if [ -n "$JID" ]; then LOG="logs/${BASE}_${STAMP}_${JID}.log"',
'else                 LOG="logs/${BASE}_${STAMP}.log"; fi',
'{',
'  echo "### start $(date "+%F %T")"',
'  echo "### host   $(hostname)"',
'  echo "### job    ${JID:-(login node)}"',
'  echo "### script $RS  (mtime $(stat -c %y "$RS" 2>/dev/null))"',
'  echo "### args   $*"',
'  echo "###"',
'} | tee "$LOG"',
'Rscript "$RS" "$@" 2>&1 | tee -a "$LOG"',
'rc=${PIPESTATUS[0]}',
'echo "### exit=$rc  $(date "+%F %T")" | tee -a "$LOG"',
'ln -sfn "$(basename "$LOG")" "logs/${BASE}_latest.log"',
'exit $rc')
writeLines(runR, "pbs/runR.sh")
Sys.chmod("pbs/runR.sh", "0755")
cat("pbs/runR.sh を書きました。\n")

###############################################################################
## 2. 既存のジョブスクリプトの Rscript 行を書き換える
###############################################################################
js <- list.files("pbs", pattern = "^[0-9].*\\.sh$", full.names = TRUE)
if (!length(js)) cat("pbs/ に番号付きのジョブスクリプトが見つかりません。\n")
for (f in js) {
  x <- readLines(f, warn = FALSE)
  i <- grep("^[[:space:]]*Rscript[[:space:]]+", x)
  if (!length(i)) { cat(sprintf("  %-20s Rscript 行なし。変更しません。\n", basename(f))); next }
  if (!file.exists(paste0(f, ".bak"))) file.copy(f, paste0(f, ".bak"))
  x[i] <- sub("^([[:space:]]*)Rscript[[:space:]]+", "\\1pbs/runR.sh ", x[i])
  writeLines(x, f)
  cat(sprintf("  %-20s %d 行を書き換えました (元は %s.bak)\n",
              basename(f), length(i), basename(f)))
}

###############################################################################
## 3. 既にあるログを一度だけ退避する(上書きで消える前に)
###############################################################################
old <- list.files("pbs", pattern = "\\.log$", full.names = TRUE)
if (length(old)) {
  cat("\n既存のログを logs/ に退避します:\n")
  for (f in old) {
    st <- format(file.info(f)$mtime, "%Y%m%d_%H%M%S")
    dst <- file.path("logs", sprintf("%s_%s.log", sub("\\.log$", "", basename(f)), st))
    if (!file.exists(dst)) { file.copy(f, dst); cat(sprintf("  %s -> %s\n", f, dst)) }
  }
}

###############################################################################
## 4. 使い方を出す
###############################################################################
cat("\n==================== 以後の使い方 ====================\n")
cat("ジョブ:    qsub は今まで通り。ログは logs/ に日時つきで溜まる。\n")
cat("実行中:    tail -f logs/<名前>_latest.log\n")
cat("一覧:      ls -lt logs/ | head -20\n")
cat("探す:      grep -l '<探したい語>' logs/*.log\n")
cat("ログインノードで直接:  pbs/runR.sh foo.R\n")
cat("\nPBS の -o が書くファイル(pbs/*.log)は今まで通り上書きされますが、\n")
cat("中身は logs/ の日時つきファイルに同じものが残ります。\n")
