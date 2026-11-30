###############################################################################
## 生データ側のサンプルラベルを調べる
##
## 目的: rawdata_*_all.tsv を落とす価値があるかを、落とす前に判定する。
##   知りたいのは一点だけ:
##     「生データ側には、z-score 側にない繰り返し測定(レプリケート)が入っているか」
##   入っていれば、イオンごとのノイズ水準を直接推定できる。
##   入っていなければ、生に戻る利点は fold change が残ることだけになる。
##
## 前半はダウンロード不要(手元の .xls / .csv だけ)。
## 後半はヘッダ部分だけを範囲リクエストで覗く(数百 KB)。
##
## Rscript check_raw_labels.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

DIR  <- "fuhrer_data"
BASE <- "https://www.ebi.ac.uk/biostudies/files/S-BSST5/"

read_tbl <- function(stem) {
  csv <- file.path(DIR, paste0(stem, ".csv"))
  xls <- file.path(DIR, paste0(stem, ".xls"))
  if (file.exists(csv)) return(fread(csv, header = FALSE, data.table = FALSE))
  if (!file.exists(xls))
    stop(sprintf("%s が見つかりません。download_fuhrer_metnetcomp.R を先に。", xls))
  if (!requireNamespace("readxl", quietly = TRUE))
    stop("readxl が無く csv もありません。python convert_xls.py fuhrer_data を先に。")
  as.data.frame(readxl::read_xls(xls, col_names = FALSE))
}

###############################################################################
## 1. 二つのラベル表の形
###############################################################################
cat("===== 1. ラベル表の形 =====\n")
sz <- read_tbl("sample_id_zscore")
sa <- read_tbl("sample_id_all")
cat(sprintf("sample_id_zscore : %d 行 x %d 列\n", nrow(sz), ncol(sz)))
cat(sprintf("sample_id_all    : %d 行 x %d 列\n", nrow(sa), ncol(sa)))

cat("\n-- sample_id_zscore の先頭5行 --\n"); print(utils::head(sz, 5))
cat("\n-- sample_id_all の先頭5行 --\n");    print(utils::head(sa, 5))

## 列が増えているなら、それはメタデータ(プレート・ウェル・バッチ等)
if (ncol(sa) > ncol(sz)) {
  cat(sprintf("\n列が %d -> %d に増えています。追加列の中身:\n", ncol(sz), ncol(sa)))
  for (j in seq_len(ncol(sa))) {
    v <- as.character(sa[[j]])
    cat(sprintf("  列%d: ユニーク %d 種  例: %s\n", j, length(unique(v)),
                paste(utils::head(unique(v), 5), collapse=", ")))
  }
}

###############################################################################
## 2. レプリケートの有無
###############################################################################
cat("\n===== 2. レプリケート =====\n")
zname <- trimws(as.character(sz[[1]]))
aname <- trimws(as.character(sa[[1]]))

cat(sprintf("z-score 側: %d 件 / ユニーク %d 件\n", length(zname), uniqueN(zname)))
cat(sprintf("生側      : %d 件 / ユニーク %d 件\n", length(aname), uniqueN(aname)))

tb <- sort(table(aname), decreasing = TRUE)
cat(sprintf("\n生側で同名が複数回出る件数: %d 名\n", sum(tb > 1)))
if (sum(tb > 1)) {
  cat("出現回数の分布:\n"); print(table(as.integer(tb)))
  cat("\n繰り返しが多い例(上位10):\n"); print(utils::head(tb, 10))
} else {
  cat("→ 1列目では重複なし。レプリケートがあるなら別列か、名前に接尾辞が付いている。\n")
  ## 接尾辞を剥がしてみる
  stem <- sub("[._-]?(r|rep|R|REP)?[0-9]+$", "", aname)
  if (uniqueN(stem) < uniqueN(aname)) {
    cat(sprintf("接尾辞を剥がすと %d -> %d 種に減ります。\n", uniqueN(aname), uniqueN(stem)))
    print(utils::head(sort(table(stem), decreasing=TRUE), 10))
  }
}

cat(sprintf("\n両者の重なり: 生側にあって z-score 側に無い名前 %d 件\n",
            length(setdiff(unique(aname), unique(zname)))))
cat("その例:\n")
print(utils::head(setdiff(unique(aname), unique(zname)), 20))
cat(sprintf("\nz-score 側にあって生側に無い名前 %d 件\n",
            length(setdiff(unique(zname), unique(aname)))))

###############################################################################
## 3. 生ファイルの先頭だけを範囲リクエストで覗く(ダウンロードはしない)
###############################################################################
cat("\n===== 3. rawdata_pos_all.tsv の先頭 =====\n")
if (!nzchar(Sys.which("curl"))) {
  cat("curl が無いので省略します。\n")
} else {
  tmp <- tempfile(fileext=".txt")
  st <- system2("curl", c("-sSL","--fail","--connect-timeout","60",
                          "-r","0-400000","-o",shQuote(tmp),
                          shQuote(paste0(BASE,"rawdata_pos_all.tsv"))))
  if (st != 0 || !file.exists(tmp)) {
    cat("取得できませんでした(ネットワーク)。手動で確認してください。\n")
  } else {
    ln <- readLines(tmp, n = 3, warn = FALSE)
    cat(sprintf("取得 %.0f KB / 行数 %d\n", file.size(tmp)/1024, length(ln)))
    for (i in seq_along(ln)) {
      f <- strsplit(ln[i], "\t", fixed=TRUE)[[1]]
      cat(sprintf("  行%d: %d フィールド  先頭5つ: %s\n",
                  i, length(f), paste(utils::head(f,5), collapse=" | ")))
    }
    ## 最初の完全な行のフィールド数が、生側の列数(= サンプル数)のはず
    if (length(ln) >= 2) {
      nf <- length(strsplit(ln[1], "\t", fixed=TRUE)[[1]])
      cat(sprintf("\n1行目のフィールド数 %d\n", nf))
      cat(sprintf("sample_id_all の行数 %d\n", nrow(sa)))
      cat(if (nf == nrow(sa))
            "→ 一致。列 = sample_id_all の行、ヘッダ行なし。\n"
          else
            "→ 不一致。ヘッダ行があるか、行/列が転置されている可能性。要確認。\n")
    }
  }
}

cat("\n===== 判定の目安 =====\n")
cat("レプリケートあり → 生を落とす価値が高い(イオンごとのノイズを直接推定できる)\n")
cat("レプリケートなし → 利点は fold change が残ることのみ。540MB に見合うかは別途判断\n")
