###############################################################################
## 00_download.R — 再現に必要な公開データをすべて取得する
##
## 取得するもの:
##   1. Fuhrer ら 2017 の代謝物データ（EBI BioStudies S-BSST5）
##        生強度 2 本（計 540 MB）、z 値 2 本（計 215 MB）、ラベル類 6 本
##   2. MetNetComp iML1515 の全最小戦略（26,792 件・443 標的）
##   3. MetNetComp の等価遺伝子ファイル（443 標的ぶん）
##   4. BiGG の iML1515 モデル（GPR 規則と subsystem 注釈）
##
## 出典:
##   Fuhrer T, Zampieri M, Sevin DC, Sauer U, Zamboni N (2017)
##     "Genomewide landscape of gene-metabolome associations in Escherichia coli"
##     Mol Syst Biol 13:907. EBI BioStudies S-BSST5
##   Tamura T (2023) "MetNetComp: Database for minimal and maximal gene-deletion
##     strategies for growth-coupled production of genome-scale metabolic
##     networks" IEEE/ACM TCBB 20(6):3748-3758
##   King ZA et al. (2016) "BiGG Models" Nucleic Acids Res 44:D515-D522
##
## 設計:
##   - R のみ。Python に依存しない（.xls は readxl で読む）
##   - 大きいファイルは期待バイト数と照合し、途中で切れたものは再開して取り直す
##   - 取得件数を stopifnot で検証する。黙って減ったまま進まないようにする
##
## 注意（MetNetComp の取得でいちばん嵌まるところ）:
##   index ページのリンクは HTML 実体参照 &amp; を含む。素朴に正規表現を当てると
##   &_c という不正なキーが混入し、amp_c を標的とする 78 戦略が欠落する。
##   実体参照を先に戻してから切り出すこと。
##
## 出力:
##   fuhrer_data/   取得した代謝物データ
##   metnetcomp/iML1515_all_minimal_strategies.csv
##   metnetcomp/alt/*.html
##   aux/iML1515.json
##
## Rscript 00_download.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

DIR  <- "fuhrer_data"; MNC <- "metnetcomp"; ALT <- file.path(MNC, "alt")
AUX  <- "aux"
for (d in c(DIR, MNC, ALT, AUX)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

options(timeout = max(7200, getOption("timeout")))   # 既定 60 秒では 300 MB は落ちない
HAVE_CURL <- nzchar(Sys.which("curl"))
SLEEP <- 0.3                                         # GitHub Pages への礼儀

###############################################################################
## 1. 取得の部品
###############################################################################
## BioStudies 上の正しいバイト数。完全性の判定に使う。
EXPECTED <- c(
  "sample_id_zscore.xls"  =    192512,
  "sample_id_all.xls"     =    622592,
  "pos_ionMz.xls"         =    203264,
  "neg_ionMz.xls"         =    154112,
  "pos_kegg_all_3mD.xls"  =   1333760,
  "neg_kegg_all_3mD.xls"  =   1417216,
  "zscore_pos.tsv"        = 124636326,
  "zscore_neg.tsv"        =  90485873,
  "rawdata_pos_all.tsv"   = 314326485,
  "rawdata_neg_all.tsv"   = 229189456
)
BASE <- "https://www.ebi.ac.uk/biostudies/files/S-BSST5/"

get_file <- function(fname, tries = 3L) {
  dest <- file.path(DIR, fname); want <- EXPECTED[[fname]]
  url  <- paste0(BASE, fname)
  if (file.exists(dest) && file.size(dest) == want) {
    message(sprintf("  ok        %-22s %7.1f MB", fname, want/1024^2))
    return(invisible(dest)) }
  for (k in seq_len(tries)) {
    if (HAVE_CURL) {
      ## -C - で途中から再開する。切れても部分ファイルを残し次の試行で続きから
      system2("curl", c("-L", "-C", "-", "--fail", "--retry", "5",
                        "--retry-delay", "5", "--connect-timeout", "60",
                        "-s", "-o", shQuote(dest), shQuote(url)))
    } else {
      tryCatch(download.file(url, dest, mode = "wb", quiet = TRUE),
               error = function(e) NULL, warning = function(w) NULL) }
    got <- if (file.exists(dest)) file.size(dest) else 0
    if (got == want) {
      message(sprintf("  取得      %-22s %7.1f MB", fname, got/1024^2))
      return(invisible(dest)) }
    message(sprintf("  試行 %d/%d  %-22s %.1f / %.1f MB",
                    k, tries, fname, got/1024^2, want/1024^2)) }
  stop(sprintf("%s を取得できません。シェルで `wget -c %s` を試してください",
               fname, url))
}

get_url <- function(url, dest, min_size = 200L) {
  if (file.exists(dest) && file.size(dest) > min_size) return(TRUE)
  st <- tryCatch({ download.file(url, dest, quiet = TRUE, mode = "wb"); 0L },
                 error = function(e) 1L, warning = function(w) 1L)
  isTRUE(st == 0L) && file.exists(dest) && file.size(dest) > min_size
}

###############################################################################
## 2. Fuhrer 2017
###############################################################################
cat("========== 1. Fuhrer 2017（EBI BioStudies S-BSST5）==========\n")
cat("ラベル類\n")
invisible(lapply(c("sample_id_zscore.xls", "sample_id_all.xls",
                   "pos_ionMz.xls", "neg_ionMz.xls",
                   "pos_kegg_all_3mD.xls", "neg_kegg_all_3mD.xls"), get_file))
cat("z 値（215 MB）\n")
invisible(lapply(c("zscore_pos.tsv", "zscore_neg.tsv"), get_file))
cat("生強度（540 MB。反復が残っているのはこちらだけ）\n")
invisible(lapply(c("rawdata_pos_all.tsv", "rawdata_neg_all.tsv"), get_file))

## .xls を R だけで読む。readxl は CRAN の標準的なパッケージである。
if (!requireNamespace("readxl", quietly = TRUE))
  stop("readxl が要ります。install.packages(\"readxl\") を実行してください。")
read_xls_tbl <- function(stem)
  as.data.frame(readxl::read_xls(file.path(DIR, paste0(stem, ".xls")),
                                 col_names = FALSE))

samp   <- read_xls_tbl("sample_id_all")
mz_p   <- read_xls_tbl("pos_ionMz");  mz_n   <- read_xls_tbl("neg_ionMz")
kegg_p <- read_xls_tbl("pos_kegg_all_3mD"); kegg_n <- read_xls_tbl("neg_kegg_all_3mD")
cat(sprintf("サンプル %d / 正イオン %d / 負イオン %d\n",
            nrow(samp), nrow(mz_p), nrow(mz_n)))
stopifnot(nrow(mz_p) == 4365L, nrow(mz_n) == 3169L)

## 既存の fuhrer_cache.rds は下流のスクリプト（angles.R など）が参照している。
## 構造が違うものを書くと解析が全部壊れるので、あるときは上書きしない。
## 必要な要素が揃っていることだけ確かめる。
if (file.exists("fuhrer_cache.rds")) {
  D <- readRDS("fuhrer_cache.rds")
  miss <- setdiff(c("kegg_p", "kegg_n"), names(D))
  if (length(miss))
    stop(sprintf("既存の fuhrer_cache.rds に %s がありません。退避してから再実行してください。",
                 paste(miss, collapse = ", ")))
  cat(sprintf("fuhrer_cache.rds は既にあります（要素: %s）。上書きしません。\n",
              paste(names(D), collapse = ", ")))
} else {
  saveRDS(list(samp = samp, mz_p = mz_p, mz_n = mz_n,
               kegg_p = kegg_p, kegg_n = kegg_n), "fuhrer_cache.rds")
  cat("fuhrer_cache.rds を書きました\n")
}

###############################################################################
## 3. MetNetComp の戦略
###############################################################################
cat("\n========== 2. MetNetComp iML1515 の最小戦略 ==========\n")
MODEL <- "iML1515"
idx <- paste(readLines(sprintf(
  "https://metnetcomp.github.io/database1/indexFiles/index_%s.html", MODEL),
  warn = FALSE), collapse = "\n")
## ここが要点。実体参照を先に戻す。戻さないと amp_c の 78 戦略が落ちる。
idx <- gsub("&amp;", "&", idx, fixed = TRUE)
mets <- unique(regmatches(idx, gregexpr(
  sprintf("(?<=%s&)[^&\"]+(?=&1\\.html)", MODEL), idx, perl = TRUE))[[1]])
cat(sprintf("標的代謝物 %d 件\n", length(mets)))
stopifnot(length(mets) == 443L)
stopifnot("amp_c" %in% mets)        # 実体参照の処理が効いていることの確認

fetch_strategies <- function(met) {
  u <- sprintf("https://metnetcomp.github.io/database1/csv/%s&%s.csv", MODEL, met)
  x <- tryCatch(readLines(u, warn = FALSE), error = function(e) NULL)
  if (is.null(x) || length(x) < 2L) return(NULL)
  body <- x[-1]; f <- strsplit(body, ",")
  data.table(target_id = met, strategy_id = seq_along(body),
    deletion_size       = as.integer(vapply(f, `[`, "", 1)),
    max_growth_rate     = as.numeric(vapply(f, `[`, "", 2)),
    min_production_rate = as.numeric(vapply(f, `[`, "", 3)),
    genes_b = vapply(f, function(v) { g <- v[-(1:3)]
      paste(g[nzchar(g)], collapse = " ") }, "")) }

## 取得済みなら作り直さない。443 件の往復で毎回十数分かかるため。
SCSV <- file.path(MNC, "iML1515_all_minimal_strategies.csv")
S <- NULL
if (file.exists(SCSV)) {
  S <- fread(SCSV)
  if (nrow(S) == 26792L && uniqueN(S$target_id) == 443L) {
    cat("metnetcomp/iML1515_all_minimal_strategies.csv は取得済みです。再取得しません。\n")
  } else {
    cat(sprintf("既存の csv が不完全です（%d 件 / %d 標的）。取り直します。\n",
                nrow(S), uniqueN(S$target_id)))
    S <- NULL } }
if (is.null(S)) {
  cat(sprintf("443 標的ぶんの csv を取得します（%.0f 分程度）...\n", 443*SLEEP/60 + 3))
  S <- rbindlist(lapply(mets, function(m) { Sys.sleep(SLEEP); fetch_strategies(m) })) }
cat(sprintf("戦略 %s 件 / 標的 %d 件\n",
            format(nrow(S), big.mark = ","), uniqueN(S$target_id)))
cat(sprintf("区画別: _c %s / _p %s / _e %s\n",
            format(S[grepl("_c$", target_id), .N], big.mark = ","),
            format(S[grepl("_p$", target_id), .N], big.mark = ","),
            format(S[grepl("_e$", target_id), .N], big.mark = ",")))
stopifnot(nrow(S) == 26792L, uniqueN(S$target_id) == 443L,
          S[target_id == "amp_c", .N] == 78L,
          S[grepl("_c$", target_id), .N] == 20967L)
fwrite(S, file.path(MNC, "iML1515_all_minimal_strategies.csv"))
cat("metnetcomp/iML1515_all_minimal_strategies.csv を書きました\n")

###############################################################################
## 4. 等価遺伝子（複合体のサブユニット）
###############################################################################
cat("\n========== 3. 等価遺伝子 ==========\n")
## ID を変えても内容は同じなので、実質は標的ごとの情報である（&1 で足りる）。
ALTURL <- paste0("https://metnetcomp.github.io/database1/alternativeGenes/",
                 "alternative_genes&%s&%s&1&minimal.html")
ok <- fail <- skip <- 0L
for (t in sort(unique(S$target_id))) {
  dest <- file.path(ALT, sprintf("%s.html", gsub("[^A-Za-z0-9_]", "-", t)))
  ## 既にあるものは待たずに飛ばす。待つのは実際に取りにいくときだけ。
  if (file.exists(dest) && file.size(dest) > 200L) { skip <- skip + 1L; next }
  if (get_url(sprintf(ALTURL, MODEL, t), dest)) ok <- ok + 1L
  else { fail <- fail + 1L; cat(sprintf("  取得できず: %s\n", t)) }
  Sys.sleep(SLEEP) }
cat(sprintf("取得 %d / 取得済み %d / 失敗 %d\n", ok, skip, fail))
stopifnot(ok + skip == 443L)

###############################################################################
## 5. BiGG の iML1515（GPR 規則と subsystem 注釈）
###############################################################################
cat("\n========== 4. BiGG iML1515 ==========\n")
if (!get_url("http://bigg.ucsd.edu/static/models/iML1515.json",
             file.path(AUX, "iML1515.json"), min_size = 1e6))
  stop("iML1515.json を取得できません。http://bigg.ucsd.edu/models/iML1515 から手動で取得し aux/ に置いてください。")
if (!requireNamespace("jsonlite", quietly = TRUE))
  stop("jsonlite が要ります。install.packages(\"jsonlite\") を実行してください。")
mod <- jsonlite::fromJSON(file.path(AUX, "iML1515.json"), simplifyVector = FALSE)
ng <- length(mod$genes); nr <- length(mod$reactions)
cat(sprintf("遺伝子 %d / 反応 %d\n", ng, nr))
stopifnot(ng == 1516L || ng == 1515L)   # BiGG の版により s0001 を含むことがある

###############################################################################
## 6. 遺伝子注釈表（b 番号と遺伝子名・同義語の対応）
###############################################################################
## 出所: SBRG (UCSD Palsson lab) PRECISE-1K リポジトリ data/annotation/gene_info.csv
##   Lamoureux CR et al. (2023) "A multi-scale expression and regulation
##   knowledge base for Escherichia coli" Nucleic Acids Res 51(19):10176-10193
##   https://github.com/SBRG/precise1k  (MIT License)
##   README によれば K-12 MG1655 の遺伝子メタデータで、主に NCBI RefSeq
##   NC_000913.3 から組み立てられている。
##
## 要点: synonyms 列が必須である。gene_name 列だけで b 番号を引くと、
##       全遺伝子が測定済みの戦略が 216 件しか残らない。
###############################################################################
cat("\n========== 5. 遺伝子注釈表 ==========\n")
GI_URL <- paste0("https://raw.githubusercontent.com/SBRG/precise1k/master/",
                 "data/annotation/gene_info.csv")
GI <- file.path(AUX, "gene_info.csv")

if (!file.exists(GI)) {
  if (!get_url(GI_URL, GI, min_size = 1e5))
    stop(sprintf("gene_info.csv を取得できません。手動で取得し %s に置いてください:\n  %s",
                 GI, GI_URL))
  cat("aux/gene_info.csv を取得しました\n")
} else {
  ## 既存のものは上書きしない。上流と一致するかだけ確かめる。
  tmp <- tempfile(fileext = ".csv")
  if (get_url(GI_URL, tmp, min_size = 1e5)) {
    a <- fread(GI); b <- fread(tmp)
    cat(sprintf("手元 %d 行 %d 列 / 上流 %d 行 %d 列\n",
                nrow(a), ncol(a), nrow(b), ncol(b)))
    cat(sprintf("列名が一致: %s / 中身が一致: %s\n",
                identical(names(a), names(b)),
                isTRUE(all.equal(a, b, check.attributes = FALSE))))
  } else {
    cat("上流を取得できなかったので照合は飛ばします。\n") }
  unlink(tmp) }

gi <- fread(GI)
stopifnot(all(c("locus_tag", "gene_name", "synonyms") %in% names(gi)))
cat(sprintf("aux/gene_info.csv: %d 行、必須の 3 列を確認\n", nrow(gi)))

cat("\n取得が完了しました。次は 01_build_tensor.R です。\n")
cat("\n--- 実行環境 ---\n"); print(sessionInfo())
