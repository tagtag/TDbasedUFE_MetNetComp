###############################################################################
## 生強度ファイルの取得。ネットワークの出る場所(ログインノード等)で実行。
## 計算ノードからは走らせないこと(外に出られないので失敗します)。
##
##   Rscript get_raw.R
##
## 途中で切れても再実行すれば続きから落とします。
## 落とすのは二つだけ:
##   rawdata_pos_all.tsv   300 MB
##   rawdata_neg_all.tsv   219 MB
###############################################################################

DIR  <- "fuhrer_data"
BASE <- "https://www.ebi.ac.uk/biostudies/files/S-BSST5/"
dir.create(DIR, showWarnings = FALSE)

## BioStudies 上の正しいバイト数。これと照合して完全性を判定する。
EXPECTED <- c("rawdata_pos_all.tsv" = 314326485,
              "rawdata_neg_all.tsv" = 229189456)

options(timeout = max(7200, getOption("timeout")))    # 既定 60 秒では落ちない

have <- function(x) nzchar(Sys.which(x))

get_file <- function(fname, tries = 5) {
  dest <- file.path(DIR, fname)
  want <- EXPECTED[[fname]]
  url  <- paste0(BASE, fname)

  if (file.exists(dest) && file.size(dest) == want) {
    message(sprintf("ok (完全): %-22s %.0f MB", fname, want/1024^2))
    return(invisible(TRUE))
  }
  if (file.exists(dest))
    message(sprintf("途中まで: %s  %.0f / %.0f MB -> 続きから",
                    fname, file.size(dest)/1024^2, want/1024^2))

  for (k in seq_len(tries)) {
    if (have("wget")) {
      system2("wget", c("-c", "-O", shQuote(dest), shQuote(url)))
    } else if (have("curl")) {
      system2("curl", c("-L", "-C", "-", "--fail", "--retry", "5",
                        "--retry-delay", "5", "--connect-timeout", "60",
                        "-o", shQuote(dest), shQuote(url)))
    } else {
      ## wget も curl も無い環境。レジュームは効かないので最初から。
      try(download.file(url, dest, mode = "wb"), silent = TRUE)
    }
    got <- if (file.exists(dest)) file.size(dest) else 0
    if (got == want) {
      message(sprintf("完了: %-22s %.0f MB", fname, want/1024^2))
      return(invisible(TRUE))
    }
    message(sprintf("  試行 %d/%d  %.0f / %.0f MB。再開します",
                    k, tries, got/1024^2, want/1024^2))
  }
  message(sprintf("!! %s を取得できませんでした。シェルで次を試してください:\n   wget -c -O %s %s",
                  fname, file.path(DIR, fname), paste0(BASE, fname)))
  invisible(FALSE)
}

ok <- vapply(names(EXPECTED), get_file, TRUE)

cat("\n===== 結果 =====\n")
for (f in names(EXPECTED)) {
  p <- file.path(DIR, f)
  g <- if (file.exists(p)) file.size(p) else 0
  cat(sprintf("%s  %-22s %.0f / %.0f MB\n",
              if (g == EXPECTED[[f]]) "ok" else "NG", f, g/1024^2, EXPECTED[[f]]/1024^2))
}
if (all(ok)) cat("\n次: Rscript build_raw_tensor.R\n")
