###############################################################################
## 母集団の数え方の確認
##
## Methods に次の 2 つが並んでいる。
##   「iML1515 の 1,515 遺伝子のうち 1,333 が Keio で測定されている（0.880）」
##   「帰無分布は、部分系の注釈があり測定されている 1,338 株から引く」
## 注釈のある遺伝子は iML1515 の遺伝子の部分集合なので、母集団が遺伝子の数なら
## 1,333 を超えられない。1,338 が株の数で、同じ遺伝子に複数の Keio 株が
## 対応していれば矛盾しない。どちらかを確かめる。
##
## 出力: 標準出力のみ（ログに残す）
## 読むのは hosvd.rds の株名、aux/gene_info.csv、aux/iML1515.json だけで、
## tensor_all.rds は読まない。ログインノードで走る。
##
## Rscript check_universe.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

H <- readRDS("hosvd.rds"); strain <- H$meta$strain

## 株名 -> b 番号（別名欄を使う。使わないと対応が激減する）
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
s2b <- name2b[strain]

## iML1515 の遺伝子と、部分系の注釈がつく遺伝子
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
all_b <- unique(vapply(mod$genes, function(g) g$id, ""))
annot_b <- character(0)
for (rx in mod$reactions) {
  ru <- rx$gene_reaction_rule; sub <- rx$subsystem
  if (is.null(ru) || !nzchar(trimws(ru))) next
  if (is.null(sub) || !nzchar(sub)) next
  annot_b <- c(annot_b, unlist(regmatches(ru, gregexpr("b[0-9]{4}", ru)))) }
annot_b <- unique(annot_b)

measured_b <- unique(s2b[!is.na(s2b)])
univ <- which(!is.na(s2b) & (s2b %in% annot_b))

cat("=========== 遺伝子の数 ===========\n")
cat(sprintf("iML1515 の遺伝子                       %5d\n", length(all_b)))
cat(sprintf("うち部分系の注釈がつくもの             %5d\n",
            length(intersect(annot_b, all_b))))
cat(sprintf("Keio で測定されている iML1515 遺伝子   %5d  （割合 %.4f）\n",
            length(intersect(measured_b, all_b)),
            length(intersect(measured_b, all_b)) / length(all_b)))

cat("\n=========== 母集団 ===========\n")
cat(sprintf("母集団の株                             %5d\n", length(univ)))
cat(sprintf("母集団に現れる異なる遺伝子             %5d\n", length(unique(s2b[univ]))))

dup <- table(s2b[univ]); dup <- dup[dup > 1L]
cat(sprintf("複数の株が対応する遺伝子               %5d （株にして %d 本）\n",
            length(dup), sum(dup)))
if (length(dup)) {
  cat("  内訳（株数ごと）: ")
  print(table(as.integer(dup)))
  cat("  例: \n")
  for (b in head(names(sort(dup, decreasing = TRUE)), 5))
    cat(sprintf("    %s  %d 株: %s\n", b, dup[[b]],
                paste(strain[univ][s2b[univ] == b], collapse = ", "))) }

cat("\n=========== 読み方 ===========\n")
cat("母集団の株 > 母集団の異なる遺伝子 なら、1,338 は株の数であり、\n")
cat("1,333 遺伝子と矛盾しない。Methods に複数株の件を 1 文足せばよい。\n")
cat("両者が等しいなら、0.880 の分母か分子の数え方を見直す必要がある。\n")
