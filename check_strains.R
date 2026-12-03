###############################################################################
## 株の数が 3 通りある件の確認
##
## 本文には 3 つの株数が出る。取り違えると母数がずれるので、出どころを
## それぞれ確かめ、差集合の中身まで出す。
##
##   3,810  生データのファイルにある株（fuhrer_tensor_index.rds）
##   3,807  公開 z 値の行列にある株（fuhrer_cache.rds）→ 第一段階の N
##   3,784  反復がちょうど 4 本の株（hosvd.rds）→ テンソルの K
##
## fuhrer_cache.rds を読むので数百 MB を使う。ログインノードで走るが、
## 毎回流す必要はない。株の定義を変えたときだけでよい。
##
## 出力: 標準出力のみ
##
## Rscript check_strains.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

say <- function(...) cat(sprintf(...))

need <- function(f) { if (!file.exists(f)) stop(sprintf("%s がありません。", f)); f }

###############################################################################
## 1. 生データ側
###############################################################################
idx <- readRDS(need("fuhrer_tensor_index.rds"))
raw_names <- idx$strain_name
raw_nrep  <- idx$strain_nrep
rect      <- idx$rect_strains

say("===== 生データ（fuhrer_tensor_index.rds） =====\n")
say("  株 %d / サンプル %d\n", length(raw_names), sum(raw_nrep))
say("  反復数の内訳:\n")
tb <- table(raw_nrep)
for (k in names(tb)) say("    %3s 反復 x %4d 株\n", k, tb[[k]])
say("  ちょうど 4 反復の株 %d（テンソルに入るもの）\n", length(rect))

###############################################################################
## 2. テンソル側
###############################################################################
H <- readRDS(need("hosvd.rds")); tensor_names <- H$meta$strain; rm(H); invisible(gc())
say("\n===== テンソル（hosvd.rds） =====\n")
say("  K = %d\n", length(tensor_names))
say("  生データの 4 反復の株と一致するか: %s\n",
    if (setequal(tensor_names, rect)) "一致" else "一致しない")
if (!setequal(tensor_names, rect)) {
  say("    テンソルだけ: %s\n", paste(head(setdiff(tensor_names, rect), 10), collapse=", "))
  say("    生データだけ: %s\n", paste(head(setdiff(rect, tensor_names), 10), collapse=", ")) }

###############################################################################
## 3. z 値側
###############################################################################
say("\n===== 公開 z 値（fuhrer_cache.rds） =====\n")
say("  読み込み中（数百 MB）...\n")
D <- readRDS(need("fuhrer_cache.rds"))
z_names <- as.character(D$samp[[1]])
say("  N = %d（Zp の列 %d / Zn の列 %d）\n", length(z_names), ncol(D$Zp), ncol(D$Zn))
rm(D); invisible(gc())

###############################################################################
## 4. 差集合
###############################################################################
say("\n===== 生データと z 値の差 =====\n")
only_raw <- setdiff(raw_names, z_names)
only_z   <- setdiff(z_names, raw_names)
say("  生データにあって z 値に無い株 %d:\n", length(only_raw))
for (nm in only_raw)
  say("    %-18s 反復 %d\n", nm, raw_nrep[match(nm, raw_names)])
say("  z 値にあって生データに無い株 %d:\n", length(only_z))
if (length(only_z)) for (nm in head(only_z, 20)) say("    %s\n", nm)

###############################################################################
## 5. 落ちている株が解析に効くか
###############################################################################
say("\n===== 落ちている株は母集団に入るか =====\n")
if (length(only_raw)) {
  suppressPackageStartupMessages(library(jsonlite))
  gi <- fread(need(file.path("aux", "gene_info.csv"))); name2b <- c()
  for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
    nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
              trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
    nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
  mod <- fromJSON(need(file.path("aux", "iML1515.json")), simplifyVector = FALSE)
  all_b <- unique(vapply(mod$genes, function(g) g$id, ""))
  for (nm in only_raw) {
    b <- unname(name2b[nm])
    say("  %-8s b 番号 %-8s iML1515 に %s\n", nm,
        if (is.na(b)) "解決せず" else b,
        if (!is.na(b) && b %in% all_b) "載っている → 母集団に入る" else "載っていない") }
  say("  すべて「載っていない」なら、z 値に無いことは解析に影響しない。\n")
} else say("  差は無い。\n")

say("\n===== 読み方 =====\n")
say("3 つの数はそれぞれ別の場面で母数になる。\n")
say("  生データの株数     反復数の内訳を述べるとき\n")
say("  z 値の N           第一段階の統計量の分母（式 6）\n")
say("  テンソルの K       テンソルの次元（2.6 節）\n")
say("取り違えると分母がずれるので、本文のどの数がどれかを必ず確かめること。\n")
