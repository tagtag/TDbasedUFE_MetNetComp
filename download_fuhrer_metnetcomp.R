###############################################################################
## Fuhrer et al. 2017 (Mol Syst Biol) メタボローム × MetNetComp 戦略
## データ取得・読み込みスクリプト  [readxl 非依存 / 大容量ダウンロード対応版]
##
## 出典:
##   Fuhrer T, Zampieri M, Sevin DC, Sauer U, Zamboni N (2017)
##   "Genomewide landscape of gene-metabolome associations in Escherichia coli"
##   Mol Syst Biol 13:907.  PMID 28093455 / EBI BioStudies S-BSST5
##   Tamura T (2023) MetNetComp, IEEE/ACM TCBB
##
## 変更点:
##   - options(timeout=) を伸ばした(既定60秒では 124MB は落ちない)
##   - 期待バイト数と照合し、途中で切れたファイルは落とし直す
##   - curl があれば -C - でレジューム(途中から再開)
###############################################################################

## ---- 0. 準備 ---------------------------------------------------------------
library(data.table)

DIR  <- "fuhrer_data"
dir.create(DIR, showWarnings = FALSE)
BASE <- "https://www.ebi.ac.uk/biostudies/files/S-BSST5/"

options(timeout = max(7200, getOption("timeout")))   # 2時間。ここが今回の直接原因

## BioStudies 上の正しいバイト数。これと照合して完全性を判定する。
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

have_curl <- nzchar(Sys.which("curl"))

get_file <- function(fname, dest_dir = DIR, tries = 3) {
  dest <- file.path(dest_dir, fname)
  want <- EXPECTED[[fname]]
  url  <- paste0(BASE, fname)

  if (file.exists(dest)) {
    got <- file.size(dest)
    if (got == want) {
      message(sprintf("ok (complete): %-22s %.1f MB", fname, got/1024^2))
      return(invisible(dest))
    }
    message(sprintf("incomplete: %s  %.1f / %.1f MB -> 再取得",
                    fname, got/1024^2, want/1024^2))
  }

  for (k in seq_len(tries)) {
    if (have_curl) {
      ## -C - で途中から再開。失敗しても部分ファイルを残して次の試行で続きから。
      st <- system2("curl", c("-L", "-C", "-", "--fail", "--retry", "5",
                              "--retry-delay", "5", "--connect-timeout", "60",
                              "-o", shQuote(dest), shQuote(url)))
    } else {
      st <- tryCatch({ download.file(url, dest, mode = "wb", quiet = FALSE); 0L },
                     error = function(e) 1L, warning = function(w) 1L)
    }
    got <- if (file.exists(dest)) file.size(dest) else 0
    if (got == want) {
      message(sprintf("downloaded: %-22s %.1f MB", fname, got/1024^2))
      return(invisible(dest))
    }
    message(sprintf("  試行 %d/%d 失敗 (%.1f / %.1f MB)。再開します",
                    k, tries, got/1024^2, want/1024^2))
  }
  stop(sprintf("%s を取得できませんでした。シェルで `wget -c %s` を試してください",
               fname, url))
}

## ---- 1. ダウンロード -------------------------------------------------------
small <- c("sample_id_zscore.xls",   # z-score 行列の「列」= 株のラベル
           "sample_id_all.xls",      # 生データ側のサンプル一覧
           "pos_ionMz.xls",          # positive の「行」= イオンの m/z
           "neg_ionMz.xls",          # negative の「行」= イオンの m/z
           "pos_kegg_all_3mD.xls",   # positive イオン → KEGG 化合物(3 mDa 以内)
           "neg_kegg_all_3mD.xls")
invisible(lapply(small, get_file))
invisible(lapply(c("zscore_pos.tsv", "zscore_neg.tsv"), get_file))

## 生強度(pos 300MB / neg 219MB)。z-score で足りるなら不要。
# invisible(lapply(c("rawdata_pos_all.tsv","rawdata_neg_all.tsv"), get_file))


## ---- 2. ラベルを読む(CSV 優先、無ければ readxl) ---------------------------
read_tbl <- function(stem) {
  csv <- file.path(DIR, paste0(stem, ".csv"))
  xls <- file.path(DIR, paste0(stem, ".xls"))
  if (file.exists(csv)) return(fread(csv, header = FALSE, data.table = FALSE))
  if (!requireNamespace("readxl", quietly = TRUE))
    stop(sprintf("%s.csv がなく readxl も使えません。先に次のどれかを:\n%s", stem,
      "  conda install -c conda-forge r-readxl\n  python convert_xls.py fuhrer_data"))
  as.data.frame(readxl::read_xls(xls, col_names = FALSE))
}

samp   <- read_tbl("sample_id_zscore")
mz_p   <- read_tbl("pos_ionMz")
mz_n   <- read_tbl("neg_ionMz")
kegg_p <- read_tbl("pos_kegg_all_3mD")
kegg_n <- read_tbl("neg_kegg_all_3mD")

for (nm in c("samp","mz_p","mz_n","kegg_p","kegg_n")) {
  x <- get(nm)
  cat(sprintf("\n--- %s : %d x %d ---\n", nm, nrow(x), ncol(x)))
  print(utils::head(x, 3))
}


## ---- 3. z-score 行列を読む -------------------------------------------------
## ヘッダ行なし・行名なしの純粋な数値行列(確認済み)。header=FALSE 必須。
Zp <- as.matrix(fread(file.path(DIR, "zscore_pos.tsv"), header = FALSE,
                      sep = "\t", data.table = FALSE))
Zn <- as.matrix(fread(file.path(DIR, "zscore_neg.tsv"), header = FALSE,
                      sep = "\t", data.table = FALSE))

cat(sprintf("\nZp: %d ions x %d strains  (期待 ~4365 x 3807)\n", nrow(Zp), ncol(Zp)))
cat(sprintf(  "Zn: %d ions x %d strains  (期待 ~3169 x 3807)\n", nrow(Zn), ncol(Zn)))


## ---- 4. 整合性チェック(最初の関門) ---------------------------------------
## 「行 = イオン、列 = 株」がファイル記載順どおり、という前提は未検証。
## 次元一致は必要条件にすぎません。
dim_ok <- function(x, n) nrow(x) == n || ncol(x) == n
stopifnot(ncol(Zp) == ncol(Zn))
if (!dim_ok(samp, ncol(Zp))) warning("株ラベル数が z-score の列数と不一致")
if (!dim_ok(mz_p, nrow(Zp))) warning("positive の m/z 数が行数と不一致")
if (!dim_ok(mz_n, nrow(Zn))) warning("negative の m/z 数が行数と不一致")

strain_names <- as.character(samp[[1]])   # samp の向きは head() を見て調整
# colnames(Zp) <- strain_names ; colnames(Zn) <- strain_names
# rownames(Zp) <- as.character(mz_p[[1]]) ; rownames(Zn) <- as.character(mz_n[[1]])


## ---- 5. MetNetComp (手元に CSV があれば不要) -------------------------------
MODEL <- "iML1515"
MNC   <- "metnetcomp"; dir.create(MNC, showWarnings = FALSE)

idx_html <- paste(readLines(
  sprintf("https://metnetcomp.github.io/database1/indexFiles/index_%s.html", MODEL),
  warn = FALSE), collapse = "\n")
mets <- unique(regmatches(idx_html,
  gregexpr(sprintf("(?<=%s&)[^&\"]+(?=&1\\.html)", MODEL), idx_html, perl = TRUE))[[1]])
cat(sprintf("\n%s: %d target metabolites (期待 443)\n", MODEL, length(mets)))

fetch_strategies <- function(met) {
  u <- sprintf("https://metnetcomp.github.io/database1/csv/%s&%s.csv", MODEL, met)
  x <- tryCatch(readLines(u, warn = FALSE), error = function(e) NULL)
  if (is.null(x) || length(x) < 2) return(NULL)
  body <- x[-1]; f <- strsplit(body, ",")
  data.table(
    target_id           = met,
    strategy_id         = seq_along(body),   # 代謝物内の行番号 = MetNetComp の戦略ID
    deletion_size       = as.integer(sapply(f, `[`, 1)),
    max_growth_rate     = as.numeric(sapply(f, `[`, 2)),
    min_production_rate = as.numeric(sapply(f, `[`, 3)),
    genes_b = sapply(f, function(v) { g <- v[-(1:3)]; paste(g[nzchar(g)], collapse = " ") })
  )
}
strategies <- rbindlist(lapply(mets, fetch_strategies))
cat(sprintf("%s: %d strategies (期待 26714)\n", MODEL, nrow(strategies)))
fwrite(strategies, file.path(MNC, "iML1515_all_minimal_strategies.csv"))


## ---- 6. 最初のテスト: cysQ 単一欠損で PAP (C00054) は上がるか --------------
## MetNetComp は pap_c に対し cysQ 単独欠損を予測 (iML1515&pap_c&minimal&1)。
## CysQ は PAP を分解するホスファターゼなので、当たっていれば z-score は正。
##
## j <- grep("^cysQ$", strain_names)
## i <- which(apply(kegg_p, 1, function(r) any(grepl("C00054", r))))
## Zp[i, j]


## ---- 7. 保存 ---------------------------------------------------------------
# saveRDS(list(Zp = Zp, Zn = Zn, strains = strain_names), "fuhrer_zscore.rds")
