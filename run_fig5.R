###############################################################################
## 図 5 と角度の解析だけをやり直す（2026-12-04）
##
## 代謝物の点と標的の定義を met_points.R に一本化し、細胞質（_c）に限った。
## 影響を受けるのは次の 5 本だけで、テンソル分解と遺伝子側の解析は変わらない。
## run_all.R と同じく、各スクリプトの出力を logs/<名前>_<時刻>.log に残し、
## <名前>_latest.log を張り替える。一つでも失敗したらそこで止まる。
##
## Rscript run_fig5.R          （PBS で投げるなら Rscript make_job.R run_fig5.R）
###############################################################################
## controllability_test.R は controllability_angle_dedup.csv を読む感度分析で、
## 本文の「四つの変更に対して向きが保たれる」の出典（2026-12-04 に追加）。
scripts <- c("angles.R", "controllability_angle.R", "controllability_test.R",
             "interaction_test.R", "biplot_core.R")
if (!file.exists("met_points.R")) stop("met_points.R がありません。")
miss <- scripts[!file.exists(scripts)]
if (length(miss)) stop(sprintf("次のスクリプトがありません: %s", paste(miss, collapse = ", ")))
dir.create("logs", showWarnings = FALSE)
t0 <- Sys.time()
for (i in seq_along(scripts)) {
  f <- scripts[i]; stem <- sub("\\.R$", "", f)
  log <- file.path("logs", sprintf("%s_%s.log", stem, format(Sys.time(), "%Y%m%d_%H%M%S")))
  cat(sprintf("[%d/%d] %-26s -> %s\n", i, length(scripts), f, log))
  link <- file.path("logs", sprintf("%s_latest.log", stem))
  if (file.exists(link) || nzchar(Sys.readlink(link))) unlink(link)
  invisible(file.symlink(basename(log), link))
  ti <- Sys.time()
  st <- system2("Rscript", f, stdout = log, stderr = log)
  dt <- as.numeric(difftime(Sys.time(), ti, units = "mins"))
  if (st != 0L) {
    cat(sprintf("      失敗（終了コード %d、%.1f 分）。ログの末尾:\n", st, dt))
    writeLines(paste0("      ", tail(readLines(log, warn = FALSE), 15)))
    stop(sprintf("%s で止まりました。", f)) }
  cat(sprintf("      完了（%.1f 分）\n", dt))
}
cat(sprintf("\n全 %d 本が完了しました（合計 %.1f 分）\n", length(scripts),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
