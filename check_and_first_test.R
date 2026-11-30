###############################################################################
## 単独で動く版。Rscript check_and_first_test.R で実行できます。
##
## 前提: download_fuhrer_metnetcomp.R を一度流してあること
##        fuhrer_data/ に .xls と zscore_*.tsv
##        metnetcomp/iML1515_all_minimal_strategies.csv
##
## (A) MetNetComp の戦略数ずれ(26,792 vs 26,714)の切り分け
## (B) 最初のテスト: cysQ 単一欠損で PAP (C00054) が上がるか
###############################################################################
library(data.table)

DIR   <- "fuhrer_data"
MNC   <- "metnetcomp"
CACHE <- "fuhrer_cache.rds"       # 2回目以降はここから読む(206MB の再読込を避ける)

###############################################################################
## 0. 読み込み
###############################################################################
read_tbl <- function(stem) {
  csv <- file.path(DIR, paste0(stem, ".csv"))
  xls <- file.path(DIR, paste0(stem, ".xls"))
  if (file.exists(csv)) return(fread(csv, header = FALSE, data.table = FALSE))
  if (!requireNamespace("readxl", quietly = TRUE))
    stop(sprintf("%s.csv も readxl もありません", stem))
  as.data.frame(readxl::read_xls(xls, col_names = FALSE, .name_repair = "minimal"))
}

if (file.exists(CACHE)) {
  message("cache から読み込み: ", CACHE)
  D <- readRDS(CACHE)
} else {
  message("初回読み込み中(数分かかります)...")
  D <- list(
    samp   = read_tbl("sample_id_zscore"),
    mz_p   = read_tbl("pos_ionMz"),
    mz_n   = read_tbl("neg_ionMz"),
    kegg_p = read_tbl("pos_kegg_all_3mD"),
    kegg_n = read_tbl("neg_kegg_all_3mD"),
    Zp = as.matrix(fread(file.path(DIR, "zscore_pos.tsv"), header = FALSE,
                         sep = "\t", data.table = FALSE)),
    Zn = as.matrix(fread(file.path(DIR, "zscore_neg.tsv"), header = FALSE,
                         sep = "\t", data.table = FALSE))
  )
  saveRDS(D, CACHE)
  message("cache を書きました: ", CACHE)
}

samp <- D$samp; mz_p <- D$mz_p; mz_n <- D$mz_n
kegg_p <- D$kegg_p; kegg_n <- D$kegg_n
Zp <- D$Zp; Zn <- D$Zn
strain_names <- as.character(samp[[1]])

cat(sprintf("Zp: %d x %d   Zn: %d x %d   strains: %d\n",
            nrow(Zp), ncol(Zp), nrow(Zn), ncol(Zn), length(strain_names)))
stopifnot(ncol(Zp) == length(strain_names), ncol(Zn) == length(strain_names))
stopifnot(nrow(mz_p) == nrow(Zp), nrow(mz_n) == nrow(Zn))

f_strat <- file.path(MNC, "iML1515_all_minimal_strategies.csv")
if (!file.exists(f_strat))
  stop("先に download_fuhrer_metnetcomp.R を流して ", f_strat, " を作ってください")
strategies <- fread(f_strat)

###############################################################################
## (A) 戦略数の切り分け
###############################################################################
cat("\n===== (A) MetNetComp 戦略数 =====\n")
cat("total:", nrow(strategies), " targets:", uniqueN(strategies$target_id), "\n")

## 右の ref は私のブラウザからの実測値(合計 26,714)
ref <- c("1"=1102,"2"=2604,"3"=67,"4"=407,"5"=553,"6"=177,
         "A"=2067,"B"=312,"C"=1467,"D"=3194,"E"=103,"F"=481,"G"=1694,
         "H"=821,"I"=628,"K"=80,"L"=121,"M"=435,"N"=1027,"O"=315,
         "P"=5075,"Q"=275,"R"=47,"S"=391,"T"=560,"U"=2379,"W"=1,"X"=331)
obs <- strategies[, .N, by = .(k = toupper(substr(target_id, 1, 1)))]
cmp <- merge(data.table(k = names(ref), ref = as.integer(ref)), obs, by = "k", all = TRUE)
cmp[is.na(ref), ref := 0L][is.na(N), N := 0L][, diff := N - ref]
cat("\n頭文字ごとの差(0でない行だけ):\n")
print(cmp[diff != 0][order(-abs(diff))])
cat("差の合計:", sum(cmp$diff), "\n")

## 単一ファイルでの直接確認(ブラウザでは csn_c = 10 戦略)
n_csn <- tryCatch(
  length(readLines("https://metnetcomp.github.io/database1/csv/iML1515&csn_c.csv",
                   warn = FALSE)) - 1, error = function(e) NA)
cat("csn_c rows (R いま取得):", n_csn, "  / 先生の手元のテーブル:",
    strategies[target_id == "csn_c", .N], "  / 私のブラウザ: 10\n")
cat("'_c' がテーブルに入っているか:", "_c" %in% strategies$target_id, "\n")

###############################################################################
## (B) cysQ ノックアウトで PAP は上がるか
###############################################################################
cat("\n===== (B) cysQ / PAP =====\n")
## kegg_* の1行目が列名(header=FALSE で読んだため)
## id, name, formula, mz, mod, score, rank, mzDelta, ion, TIC correl, average int
## ion が z-score 行列の行番号。
tidy_kegg <- function(x) {
  hdr <- as.character(unlist(x[1, ]))
  y <- x[-1, , drop = FALSE]
  names(y) <- make.names(hdr, unique = TRUE)
  y$ion <- as.integer(y$ion); y$score <- as.numeric(y$score)
  y$rank <- as.integer(y$rank); y$mzDelta <- as.numeric(y$mzDelta)
  y
}
kp <- tidy_kegg(kegg_p); kn <- tidy_kegg(kegg_n)

cat("pos ion range:", range(kp$ion), "/ nrow(Zp) =", nrow(Zp), "\n")
cat("neg ion range:", range(kn$ion), "/ nrow(Zn) =", nrow(Zn), "\n")
stopifnot(min(kp$ion) >= 1, max(kp$ion) <= nrow(Zp),
          min(kn$ion) >= 1, max(kn$ion) <= nrow(Zn))

## 遺伝子 KO × KEGG 化合物 の z-score と、全株中での順位を出す
probe <- function(gene, cid, label = "") {
  j <- which(strain_names == gene)
  if (!length(j)) { cat(sprintf("  %-6s %s : 株なし\n", gene, cid)); return(invisible()) }
  for (md in c("pos", "neg")) {
    K <- if (md == "pos") kp else kn
    Z <- if (md == "pos") Zp else Zn
    ions <- unique(K$ion[K$id == cid])
    for (i in ions) {
      v <- Z[i, ]; zz <- v[j]
      rk <- sum(v > zz, na.rm = TRUE) + 1
      cat(sprintf("  %-6s %s %s ion#%-5d z=%+7.3f  rank %5d/%d (上位 %5.2f%%) %s\n",
                  gene, cid, md, i, zz, rk, length(v), 100*rk/length(v), label))
    }
  }
}

cat("\n-- 本命: MetNetComp が pap_c に対して cysQ 単独欠損を予測 --\n")
probe("cysQ", "C00054", "<- PAP。正で上位なら予測的中")

cat("\n-- 対照: 生化学的に自明なもの --\n")
probe("zwf",  "C00345", "<- 6-P-gluconate。zwf欠損で下がるはず(負)")
probe("gnd",  "C00345", "<- 6-P-gluconate。gnd欠損で溜まるはず(正)")
probe("pgi",  "C00085", "<- F6P")
probe("talB", "C00447", "<- sedoheptulose-1,7-bisP")

cat("\n解釈: 対照が常識と合う符号で出れば、行(ion)と列(株)の対応付けは正しい。\n")
cat("      合わなければ対応付けを疑ってください。\n")
