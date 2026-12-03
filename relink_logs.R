###############################################################################
## logs/<script>_latest.log を最新の実行に張り替える
##
## 経緯（2026-12-03）:
##   21 本の _latest.log が古い実行を指していた。最新はどれも 11/30 なのに、
##   symlink は 10/19・11/02・11/20 のものを指したままだった。
##   たとえば controllability_angle_latest.log は 10/19 の実行を指しており、
##   そこにはオッズ比 1.83 [1.19, 2.81] の表が、戦略を _c のみに絞る前の
##   集合で入っていた。isozyme_alignment_latest.log は G[i,j] のバグを
##   直す前の実行（Wilcoxon p = 3.7e-08）を指していた。
##
##   人が tail logs/*_latest.log で確認すると古い出力を見ることになる。
##   check_numbers.R はファイル名の日時で最新を選ぶようにしたので影響を
##   受けないが、symlink 自体を直しておく。
##
## 張り替えの基準:
##   ファイル名は <script>_YYYYMMDD_HHMMSS[_jobid].log の形なので、
##   名前順の最後が最新である。更新時刻ではなく名前で選ぶ。コピーや
##   チェックアウトで mtime が変わっても順序が狂わないためである。
##
## 出力: 標準出力（何を何に張り替えたか）
##
## Rscript relink_logs.R          張り替える
## Rscript relink_logs.R --dry    何をするかだけ表示する
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
DRY  <- any(args == "--dry")
say  <- function(...) cat(sprintf(...))

if (!dir.exists("logs")) stop("logs ディレクトリがありません。")
scripts <- sub("\\.R$", "", list.files(".", pattern = "\\.R$"))

n_ok <- 0L; n_fix <- 0L; n_none <- 0L
for (b in sort(scripts)) {
  g <- sort(Sys.glob(file.path("logs", sprintf("%s_2*.log", b))))
  if (!length(g)) { n_none <- n_none + 1L; next }
  newest <- basename(g[length(g)])
  link   <- file.path("logs", sprintf("%s_latest.log", b))
  cur    <- if (file.exists(link) || !is.na(Sys.readlink(link))) Sys.readlink(link) else ""
  if (identical(cur, newest)) { n_ok <- n_ok + 1L; next }
  say("  %-26s %s -> %s\n", b, if (nzchar(cur)) cur else "(なし)", newest)
  n_fix <- n_fix + 1L
  if (!DRY) {
    if (file.exists(link) || nzchar(Sys.readlink(link))) unlink(link)
    ok <- file.symlink(newest, link)
    if (!ok) say("    張り替えに失敗しました: %s\n", link) }
}

say("\n最新を指していた %d 本 / 張り替え%s %d 本 / ログなし %d 本\n",
    n_ok, if (DRY) "が必要" else "した", n_fix, n_none)
if (DRY) say("--dry なので実際には変更していません。\n")
