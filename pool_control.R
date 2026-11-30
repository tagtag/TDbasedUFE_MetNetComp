###############################################################################
## 戦略のまとまりは、戦略そのものの性質か、プールの性質か
##
## これまでの経緯:
##   帰無を 252 遺伝子(戦略が使う遺伝子の和集合)から引くと、どの戦略も
##   突出しない。帰無を 1,338(注釈のある代謝遺伝子)から引くと、88% の戦略が
##   無作為より上に出る(符号検定 p < 2.2e-16)。
##   どちらも「この戦略がプール以上にまとまっているか」には答えていない。
##   252 それ自体が一貫した核なら、そこから無作為に引いただけでもまとまって見える。
##
## 決着:
##   252 から無作為に n 個引いた集合を、1,338 を帰無として評価する。
##   実際の戦略と分布が同じ -> プールで全部説明がつく
##   実際の戦略の方が高い   -> 戦略そのものに情報がある
##
## あわせて:
##   - 252 プール自体のまとまり(1,338 を帰無として)
##   - 経路も同じ扱いで並べる
##   - 戦略の大きさごとに分けて見る(大きい戦略ほどプールを食い尽くすので)
##
## 出力: pool_control.csv
##
## Rscript pool_control.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(2)

R1 <- 4000L; BLK <- 500L; MINN <- 5L; NMATCH <- 1103L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料(coherence_same_ground.R と同じ)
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
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

subs  <- sort(unique(unlist(g2s[strain2b[univ]])))
pways <- lapply(subs, function(s)
           which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); NP <- length(POOL)
cat(sprintf("母集団 %d / 戦略 %d 件 / 戦略が使う遺伝子 %d (%.1f%%)\n",
            NU, length(strat), NP, 100*NP/NU))

###############################################################################
## 1. グラム行列
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
G <- crossprod(P); dg <- diag(G); rm(P); invisible(gc())
coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }

###############################################################################
## 2. 帰無(1,338 から。大きさごとに一度)
###############################################################################
sizes <- sort(unique(c(lengths(pways), lengths(strat))))
cat(sprintf("帰無を作成(大きさ %d 種、各 %d 回)...\n", length(sizes), R1))
nc <- list()
for (n in sizes) { v <- numeric(R1)
  for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); nc[[as.character(n)]] <- v }
pct <- function(ix) mean(nc[[as.character(length(ix))]] < coh(ix))

###############################################################################
## 3. 三つを並べる
###############################################################################
## (a) 実際の戦略
pa <- vapply(strat, pct, 0)
## (b) プール 252 から、戦略と同じ大きさ分布で無作為抽出
ns_match <- lengths(strat)
pb <- vapply(ns_match, function(n) pct(sample(POOL, n)), 0)
## (c) 経路
pc <- vapply(pways, pct, 0)

cat("\n========== 1,338 を帰無としたときの分位 ==========\n")
f <- function(x, lab) cat(sprintf("%-28s n=%4d  中央値 %.3f  0.5超 %5.1f%%  0.95超 %5.1f%%\n",
                                  lab, length(x), median(x), 100*mean(x>.5), 100*mean(x>.95)))
f(pa, "(a) 実際の戦略")
f(pb, "(b) プール252からの無作為")
f(pc, "(c) 経路")

cat(sprintf("\nWilcoxon (a) > (b) : p = %s\n",
            format.pval(wilcox.test(pa, pb, alternative="greater")$p.value)))
cat(sprintf("Wilcoxon (b) > 0.5 の側: プール自体が特別か -> 符号検定 p = %s\n",
            format.pval(binom.test(sum(pb > .5), length(pb), alternative="greater")$p.value)))

## プール自体
cat(sprintf("\n252 プール全体のまとまり coh = %.4f\n", coh(POOL)))
vp <- numeric(R1); for (r in seq_len(R1)) vp[r] <- coh(sample.int(NU, NP))
cat(sprintf("  1,338 から %d 個引いた帰無の中央値 %.4f -> 分位 %.4f\n",
            NP, median(vp), mean(vp < coh(POOL))))

###############################################################################
## 4. 大きさ別
###############################################################################
cat("\n========== 大きさ別 ==========\n")
br <- c(0, 10, 20, 30, 50, 1000)
lab <- c("5-10","11-20","21-30","31-50","51+")
bin <- cut(ns_match, br, labels = lab)
cat(sprintf("%8s %6s %10s %10s %10s\n", "大きさ", "件数", "(a)戦略", "(b)プール", "差"))
for (l in lab) {
  i <- which(bin == l); if (!length(i)) next
  cat(sprintf("%8s %6d %10.3f %10.3f %+10.3f\n", l, length(i),
              median(pa[i]), median(pb[i]), median(pa[i]) - median(pb[i])))
}

fwrite(rbind(data.table(kind="strategy", n=ns_match, pctile=pa),
             data.table(kind="pool_random", n=ns_match, pctile=pb),
             data.table(kind="pathway", n=lengths(pways), pctile=pc)),
       "pool_control.csv")
cat("\npool_control.csv を書きました。\n")
cat("\n(a) と (b) が同じ -> プールで説明がつく。戦略そのものに情報は無い。\n")
cat("(a) が (b) より高い -> 戦略そのものに情報がある。\n")
