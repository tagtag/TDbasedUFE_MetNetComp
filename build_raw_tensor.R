###############################################################################
## 生強度をテンソル用にそのまま保存する  [畳み込みなし]
##
## 前提: get_raw.sh で rawdata_pos_all.tsv / rawdata_neg_all.tsv を
##       fuhrer_data/ に落としてあること。このスクリプトは外に出ません。
##
## 方針:
##   反復はモードとして残す。平均にも平方和にも畳まない。
##   保存するのは生の強度行列そのもの(イオン x 15,540 サンプル)と、
##   サンプル -> (株, 反復番号) の対応表だけ。変換も正規化も解析側で決める。
##
## 出力:
##   fuhrer_raw_pos.rds        整数行列 イオン x 15,540
##   fuhrer_raw_neg.rds        整数行列 イオン x 15,540
##   fuhrer_tensor_index.rds   株・反復の対応、矩形部分集合、wt の位置
##
## メモリ: 行チャンクで埋めるのでピークは pos で ~600MB
##         (行列 251MB + 診断用の部分配列)。pos を書き出してから neg に移る。
##
## Rscript build_raw_tensor.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(1)

DIR    <- "fuhrer_data"
CHUNK  <- 400L      # 一度に読むイオン数
DIAG_N <- 1200L     # 診断に使うイオン数(全部は要らない。メモリ節約)

EXPECTED <- c("rawdata_pos_all.tsv" = 314326485,
              "rawdata_neg_all.tsv" = 229189456)

read_tbl <- function(stem) {
  csv <- file.path(DIR, paste0(stem, ".csv")); xls <- file.path(DIR, paste0(stem, ".xls"))
  if (file.exists(csv)) return(fread(csv, header = FALSE, data.table = FALSE))
  as.data.frame(readxl::read_xls(xls, col_names = FALSE))
}

###############################################################################
## 0. サンプル -> (株, 反復) の対応
###############################################################################
sa    <- read_tbl("sample_id_all")
aname <- trimws(as.character(sa[[1]]))
stopifnot(length(aname) == 15540L)

rl <- rle(aname)
if (length(rl$values) != uniqueN(aname))
  stop("同名サンプルが離れた位置に出ています。連続ブロック前提が崩れています。")
grp_name <- rl$values; grp_n <- rl$lengths
grp_end  <- cumsum(grp_n); grp_beg <- grp_end - grp_n + 1L
NG <- length(grp_name)

rep_idx <- unlist(lapply(grp_n, seq_len), use.names = FALSE)   # 株内で何本目か
stopifnot(length(rep_idx) == 15540L)

cat(sprintf("株 %d / サンプル %d\n反復数の内訳: %s\n", NG, length(aname),
            paste(sprintf("%d反復 x %d株", as.integer(names(table(grp_n))),
                          as.integer(table(grp_n))), collapse = ", ")))

## 矩形テンソル用の部分集合: ちょうど4反復の株(列は株ごとに4本連続)
g4    <- which(grp_n == 4L)
col4  <- as.integer(unlist(lapply(g4, function(g) grp_beg[g]:grp_end[g])))
wtcol <- if (any(grp_name == "wt")) {
           g <- which(grp_name == "wt"); grp_beg[g]:grp_end[g] } else integer(0)
cat(sprintf("矩形部分集合: %d 株 x 4 反復 = %d サンプル\n", length(g4), length(col4)))
cat(sprintf("wt: %d 反復(矩形集合には入れず別に持つ)\n", length(wtcol)))
cat(sprintf("4反復でない株 %d 件: %s\n", NG - length(g4),
            paste(utils::head(grp_name[grp_n != 4L], 12), collapse = ", ")))

idx <- list(
  sample_strain = aname, sample_rep = rep_idx,
  strain_name = grp_name, strain_nrep = grp_n,
  strain_beg = grp_beg, strain_end = grp_end,
  rect_strains = grp_name[g4], rect_cols = col4, wt_cols = wtcol
)
saveRDS(idx, "fuhrer_tensor_index.rds")
cat("fuhrer_tensor_index.rds を書きました。\n")

###############################################################################
## 1. 行チャンクで読み、生のまま行列に積む
###############################################################################
count_lines <- function(path) {
  if (!nzchar(Sys.which("wc"))) return(NA_integer_)
  out <- tryCatch(system2("wc", c("-l", shQuote(path)), stdout = TRUE), error = function(e) NA)
  if (is.na(out[1])) return(NA_integer_)
  as.integer(sub("^\\s*([0-9]+).*$", "\\1", out[1]))
}

load_mode <- function(tag) {
  f    <- sprintf("rawdata_%s_all.tsv", tag)
  path <- file.path(DIR, f)
  if (!file.exists(path)) stop(sprintf("%s がありません。先に get_raw.sh を。", path))
  got <- file.size(path); want <- EXPECTED[[f]]
  if (got != want)
    stop(sprintf("%s が %.0f / %.0f MB で不完全です。get_raw.sh を再実行してください。",
                 f, got/1024^2, want/1024^2))

  cat(sprintf("\n===== %s =====\n", tag))
  t0 <- Sys.time()
  nline <- count_lines(path)
  cat(if (is.na(nline)) "  行数不明(wc 無し)。逐次に積みます。\n"
      else sprintf("  %d 行\n", nline))

  M <- if (is.na(nline)) NULL else matrix(NA_integer_, nline, 15540L)
  acc <- list(); skip <- 0L; ci <- 0L; as_double <- FALSE

  repeat {
    DT <- fread(path, header = FALSE, skip = skip, nrows = CHUNK, showProgress = FALSE)
    nr <- nrow(DT); if (nr == 0L) break
    if (ncol(DT) != 15540L) stop(sprintf("列数が %d です(15540 のはず)。", ncol(DT)))
    X <- as.matrix(DT); rm(DT)

    ## 整数で保てるかを毎チャンク確認する(黙って丸めないため)
    if (!as_double) {
      fin <- X[is.finite(X)]
      if (length(fin) && (any(fin != round(fin)) || max(abs(fin)) > .Machine$integer.max)) {
        cat("\n  整数でない値を検出。double に切り替えます。\n")
        if (!is.null(M)) storage.mode(M) <- "double"
        as_double <- TRUE
      }
    }
    Xs <- if (as_double) X else matrix(as.integer(X), nr)
    if (is.null(M)) acc[[length(acc) + 1L]] <- Xs
    else            M[(skip + 1L):(skip + nr), ] <- Xs

    rm(X, Xs); gc(verbose = FALSE)
    ci <- ci + 1L; skip <- skip + nr
    cat(sprintf("\r  チャンク %d  累計 %d 行  %.0f 秒", ci, skip,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    flush.console()
    if (nr < CHUNK) break
  }
  cat("\n")
  if (is.null(M)) { M <- do.call(rbind, acc); rm(acc); gc(verbose = FALSE) }
  else if (skip != nline) stop(sprintf("読めた行数 %d が wc の %d と違います。", skip, nline))

  cat(sprintf("  %d イオン x %d サンプル / %s / %s\n", nrow(M), ncol(M),
              storage.mode(M), format(object.size(M), units = "MB")))
  cat(sprintf("  値域 %.0f 〜 %.0f / 0以下 %d 個 (%.4f%%) / NA %d 個\n",
              min(M, na.rm = TRUE), max(M, na.rm = TRUE),
              sum(M <= 0, na.rm = TRUE), 100*mean(M <= 0, na.rm = TRUE), sum(is.na(M))))
  M
}

###############################################################################
## 2. 診断(表示するだけ。生データには手を触れない)
###############################################################################
diagnose <- function(M, tag) {
  cat(sprintf("\n----- %s の診断 (イオン %d 本を抽出) -----\n", tag, DIAG_N))
  ri <- sort(sample.int(nrow(M), min(DIAG_N, nrow(M))))
  NI <- length(ri); NS <- length(idx$rect_strains)

  L <- log2(pmax(M[ri, idx$rect_cols, drop = FALSE], 1))
  dim(L) <- c(NI, 4L, NS)                    # イオン x 反復 x 株
  mu <- apply(L, c(1, 3), mean)              # イオン x 株
  L  <- sweep(L, c(1, 3), mu, "-")           # 株内中心化(以降 L は残差)
  dim(L) <- c(NI, 4L * NS)                   # 列 = 反復 + 4*(株-1)

  ## (a) 反復番号に系統的な効果があるか
  ##     = 反復の並び順が測定順やバッチを含んでいないか
  rep_mean <- sapply(1:4, function(r) rowMeans(L[, seq(r, 4L*NS, by = 4L), drop = FALSE]))
  sd_w     <- sqrt(rowSums(L^2) / (NS * 3))
  ratio    <- sqrt(rowMeans(rep_mean^2)) / sd_w
  expect   <- sqrt(1/NS)
  cat("反復番号ごとの平均(株内中心化後)の中央値:\n")
  cat(sprintf("  %s\n", paste(sprintf("rep%d %+.5f", 1:4,
                                      apply(rep_mean, 2, median)), collapse = "  ")))
  cat(sprintf("RMS / 反復内SD: 中央値 %.4f  (交換可能なら ~%.4f)\n",
              median(ratio, na.rm = TRUE), expect))
  cat(if (median(ratio, na.rm = TRUE) > 3 * expect)
        "→ 反復番号に系統的な効果があります。測定順やバッチを含んでいる可能性が高い。\n"
      else
        "→ 反復番号に系統的な効果は見えません。反復は交換可能として扱えます。\n")

  ## (b) 技術ノイズと生物変動の大きさ
  s2w <- rowSums(L^2) / (NS * 3)
  s2b <- apply(mu, 1, var)
  cat(sprintf("\n反復内分散の中央値 %.4f / 株間分散の中央値 %.4f (log2 scale)\n",
              median(s2w), median(s2b)))
  cat(sprintf("株平均の分散がノイズ期待値を超えないイオン: %d / %d (%.1f%%)\n",
              sum(s2b - s2w/4 <= 0), NI, 100*mean(s2b - s2w/4 <= 0)))
  qs <- quantile((s2b - s2w/4) / (s2w/4), c(.1, .25, .5, .75, .9), na.rm = TRUE)
  cat(sprintf("信号/ノイズ比の分位点 10/25/50/75/90%%: %s\n",
              paste(sprintf("%.2f", qs), collapse = " / ")))
  invisible(NULL)
}

###############################################################################
## 3. 実行(モードごとに読んで、診断して、書いて、捨てる)
###############################################################################
for (tag in c("pos", "neg")) {
  M <- load_mode(tag)
  diagnose(M, tag)
  out <- sprintf("fuhrer_raw_%s.rds", tag)
  saveRDS(M, out)
  cat(sprintf("%s を書きました (%.0f MB)\n", out, file.size(out)/1024^2))
  rm(M); gc(verbose = FALSE)
}

cat("\n完了。テンソルの組み方:\n")
cat("  idx <- readRDS('fuhrer_tensor_index.rds')\n")
cat("  M   <- readRDS('fuhrer_raw_pos.rds')\n")
cat("  L   <- log2(pmax(M[, idx$rect_cols], 1))\n")
cat("  dim(L) <- c(nrow(M), 4L, length(idx$rect_strains))   # イオン x 反復 x 株\n")
cat("生値は M のまま残っています。変換も正規化も解析側で決めてください。\n")
