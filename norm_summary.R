###############################################################################
## 戦略の遺伝子のノルムが母集団よりどれだけ大きいか
##
## なぜ別のスクリプトにするか:
##   この量は norm_matched.R が標準出力に書くだけで、CSV に残っていなかった。
##   本文（結果・考察）はこの比 1.13 / 1.11 を引用するので、検証できる形で
##   残す必要がある。norm_matched.R の再抽出（戦略ごとに 200 回、全体で
##   数時間）はこの量に無関係なので、材料の読み込みとノルムの計算だけを
##   切り出した。norm_matched.R の第 0 節・第 1 節と同じ手順である。
##
## 出力: norm_summary.csv
##   space        c23 / full
##   n_universe   母集団の株数
##   n_strategy   戦略に現れる株数
##   med_universe 母集団のノルム中央値
##   med_strategy 戦略に現れる株のノルム中央値
##   ratio        med_strategy / med_universe
##   p_wilcox     Wilcoxon（戦略の遺伝子 > その他）
##
## Rscript norm_summary.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(12)

BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料（norm_matched.R と同じ）
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; NI <- nrow(H$U1)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    if (!is.null(sub) && nzchar(sub)) g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
ub <- strain2b[univ]

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]
cat(sprintf("母集団 %d / 戦略 %d 件\n", NU, length(strat)))

###############################################################################
## 1. プロファイル（norm_matched.R と同じ）
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

###############################################################################
## 2. 表現ごとのノルム中央値
###############################################################################
gset <- unique(unlist(strat))
OUT <- list()
for (sp in c("c23", "full")) {
  Y <- if (sp == "c23") A[2:3, , drop=FALSE] else P
  nrm <- sqrt(colSums(Y^2))
  mu <- median(nrm); mg <- median(nrm[gset])
  pw <- wilcox.test(nrm[gset], nrm[-gset], alternative = "greater")$p.value
  cat(sprintf("\n%s  母集団 %.4g / 戦略の遺伝子 %.4g （比 %.4f）  p = %s\n",
              sp, mu, mg, mg/mu, format.pval(pw, digits = 3)))
  OUT[[length(OUT)+1L]] <- data.table(space = sp, n_universe = NU,
    n_strategy = length(gset), med_universe = mu, med_strategy = mg,
    ratio = mg/mu, p_wilcox = pw)
}
fwrite(rbindlist(OUT), "norm_summary.csv")
cat("\nnorm_summary.csv を書きました。\n")
cat("本文が引用するのは ratio（成分 2-3 と全階数）である。\n")
