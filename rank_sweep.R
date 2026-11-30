###############################################################################
## テンソル分解は仕事をしているか - イオンモードのランク掃引
##
## 問題:
##   coherence_same_ground.R 以降、hosvd.rds は株名とイオン数を取るためだけに
##   読んでいた。Gram 行列は tensor_all.rds から直接作っており、分解を通して
##   いない。唯一の陽性結果が分解抜きで出ている。
##
## つながり:
##   P を イオン x 株 の行列、P = U S V' とすると G = P'P = V S^2 V'。
##   coh(S) = sum(G[S,S]) / (n * sum(diag(G)[S])) は株モード特異ベクトルで
##   書ける。今のものは打ち切りなしの全ランク版である。
##   反復モードは 4 反復平均 = 一定ベクトルへの射影として既に入っている。
##   欠けているのはイオンモードの打ち切り、すなわち TD-UFE の特徴抽出。
##
## イオンモードを上位 L 成分に絞る:
##   p_k^(L) = U1_L U1_L' p_k  なので
##   G_L = P' U1_L U1_L' P = (U1_L' P)' (U1_L' P) = crossprod(Y),  Y = U1_L' P
##   L x NU の小さい行列を一度作れば済む。
##
## 問い:
##   L を変えると、戦略のまとまりの検出は良くなるか。
##     良くなる   -> 分解は仕事をしている
##     変わらない -> このデータでは分解は何も足していない
##
##   第1成分を落とす版も並べる(大きい第1成分は使わなければよい、という規約)。
##
## 出力: rank_sweep.csv
##
## Rscript rank_sweep.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(5)

R1 <- 1500L; BLK <- 500L; MINN <- 5L; NB <- 10L
LS <- c(1L,2L,3L,5L,8L,12L,20L,30L,50L)     # 1:L
LD <- c(3L,5L,8L,12L,20L,30L,50L)           # 2:L (第1成分を落とす)
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
if (is.null(H$U1)) stop("hosvd.rds に U1 がありません。")
NI <- nrow(H$U1); L1 <- ncol(H$U1)
cat(sprintf("U1: %d x %d (イオン x 成分)\n", NI, L1))
LS <- LS[LS <= L1]; LD <- LD[LD <= L1]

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

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); ns <- lengths(strat); NSTR <- length(strat)
sizes <- sort(unique(ns))
cat(sprintf("母集団 %d / 戦略 %d 件 / プール %d / 大きさ %d 種\n",
            NU, NSTR, length(POOL), length(sizes)))

cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())

## イオンモードの係数を一度だけ(L1 x NU)。以後は行を切るだけ。
A <- crossprod(H$U1, P)        # U1' P
cat(sprintf("U1' P: %d x %d。全ランクの寄与のうち上位 %d 成分が %.1f%%\n",
            nrow(A), ncol(A), L1, 100*sum(A^2)/sum(P^2)))
rm(P); invisible(gc())

###############################################################################
## 1. ランクごとに同じ検定を回す
###############################################################################
one_rank <- function(lab, rows, Amat) {
  Y  <- if (is.null(rows)) Amat else Amat[rows, , drop = FALSE]
  G  <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  nc <- list()
  for (n in sizes) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); nc[[as.character(n)]] <- v }
  pct <- function(ix) mean(nc[[as.character(length(ix))]] < coh(ix))
  pa <- vapply(strat, pct, 0)
  pb <- vapply(ns, function(n) mean(replicate(NB, pct(sample(POOL, n)))), 0)
  w  <- wilcox.test(pa, pb, alternative = "greater")$p.value
  sg <- binom.test(sum(pa > .5), NSTR, alternative = "greater")$p.value
  cat(sprintf("%-12s 戦略 %.3f  対照 %.3f  差 %+.3f  0.5超 %4.1f%%  ",
              lab, median(pa), median(pb), median(pa)-median(pb), 100*mean(pa>.5)))
  cat(sprintf("符号 p = %-10s Wilcoxon p = %s\n", format.pval(sg, digits=2),
              format.pval(w, digits=2)))
  data.table(rank = lab, med_strategy = median(pa), med_control = median(pb),
             diff = median(pa) - median(pb), frac_above = mean(pa > .5),
             p_sign = sg, p_wilcox = w,
             med_small = median(pa[ns <= 10]) - median(pb[ns <= 10]),
             med_large = median(pa[ns > 10])  - median(pb[ns > 10]))
}

cat("\n========== イオンモードの上位 L 成分だけ使う ==========\n")
cat(sprintf("%-12s %-12s %-10s %-9s %-9s %s\n",
            "ランク", "戦略の分位", "対照", "差", "0.5超", "検定"))
out <- list()
for (L in LS) out[[length(out)+1L]] <- one_rank(sprintf("1:%d", L), 1:L, A)
cat("\n---------- 第1成分を落とす ----------\n")
for (L in LD) out[[length(out)+1L]] <- one_rank(sprintf("2:%d", L), 2:L, A)
cat("\n---------- 比較: 打ち切りなし(今までの結果) ----------\n")
## 全ランク = 元の P。A は L1 成分までしか持たないので P を作り直す
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
Pf <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  Pf[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
out[[length(out)+1L]] <- one_rank("full", NULL, Pf)

RS <- rbindlist(out)
fwrite(RS, "rank_sweep.csv")

###############################################################################
## 2. 読み出し
###############################################################################
cat("\n========== まとめ ==========\n")
best <- RS[which.max(diff)]
cat(sprintf("差が最大なのは %s (差 %+.3f、full は %+.3f)\n",
            best$rank, best$diff, RS[rank=="full", diff]))
cat(sprintf("Wilcoxon p が最小なのは %s (p = %s、full は %s)\n",
            RS[which.min(p_wilcox), rank], format.pval(min(RS$p_wilcox), digits=2),
            format.pval(RS[rank=="full", p_wilcox], digits=2)))
cat("\n大きさ別の差(小 = n<=10、大 = n>10):\n")
print(RS[, .(rank, diff=round(diff,3), small=round(med_small,3),
             large=round(med_large,3), p_wilcox=signif(p_wilcox,2))])
cat("\nrank_sweep.csv を書きました。\n")
cat("\n判定:\n")
cat("  ある L で full を明確に上回る -> 分解の打ち切りは仕事をしている。\n")
cat("  どの L も full 以下           -> このデータで分解は何も足していない。\n")
cat("  2:L が 1:L を上回る           -> 第1成分は捨てるべき、という規約が効いている。\n")
