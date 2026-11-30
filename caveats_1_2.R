###############################################################################
## 留保 1(多重度)と 2(小さい戦略の逆転)
##
## 1. 多重度
##    1,103 戦略は入れ子で独立でない(252 遺伝子を共有)。Jaccard クラスタに
##    畳んで代表だけで検定し直す。代表の選び方はデータに依らない規則
##    (集合が最小、同点なら名前順)。クラスタ内の平均を使う版も出す。
##
## 2. 小さい戦略の逆転
##    5-10 遺伝子の 94 件が、プールからの無作為(0.567)を下回る(0.393)。
##    まず分解能を疑う: n が小さいと coh の取りうる値も帰無分布も粗い。
##      - 大きさごとに帰無分布の広がりを出す
##      - 5-10 の戦略が何を標的にしているか、どのクラスタに属するかを並べる
##      - 大きさと分位の関係を、戦略とプール無作為で並べて見る
##
## 出力: caveats_1_2.csv
##
## Rscript caveats_1_2.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(3)

R1 <- 4000L; BLK <- 500L; MINN <- 5L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料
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
POOL <- sort(unique(unlist(strat)))
ns <- lengths(strat)
cat(sprintf("母集団 %d / 戦略 %d 件 / プール %d\n", NU, length(strat), length(POOL)))

cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
G <- crossprod(P); dg <- diag(G); rm(P); invisible(gc())
coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }

sizes <- sort(unique(c(ns, lengths(pways))))
cat(sprintf("帰無を作成(大きさ %d 種)...\n", length(sizes)))
nc <- list()
for (n in sizes) { v <- numeric(R1)
  for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); nc[[as.character(n)]] <- v }
pct <- function(ix) mean(nc[[as.character(length(ix))]] < coh(ix))

cohS <- vapply(strat, coh, 0); pctS <- vapply(strat, pct, 0)
pctB <- vapply(ns, function(n) pct(sample(POOL, n)), 0)

###############################################################################
## 1. 多重度: クラスタに畳む
###############################################################################
cat("\n========== 1. 多重度 ==========\n")
B <- matrix(0L, length(strat), NU)
for (i in seq_along(strat)) B[i, strat[[i]]] <- 1L
inter <- tcrossprod(B); uni <- outer(ns, ns, "+") - inter
J <- inter/uni; diag(J) <- 1
for (h in c(0.5, 0.3)) {
  grp <- cutree(hclust(as.dist(1-J), method="average"), h = 1-h)
  NG <- max(grp)
  repi <- vapply(seq_len(NG), function(g) {
    ix <- which(grp==g); ix[order(ns[ix], U$gkey[ix])][1] }, 0L)
  pr <- pctS[repi]
  ## クラスタ内の平均を使う版(代表の選び方に依らない)
  pm <- vapply(seq_len(NG), function(g) mean(pctS[grp==g]), 0)
  cat(sprintf("\nJaccard > %.1f -> %d クラスタ\n", h, NG))
  cat(sprintf("  代表  : 中央値 %.3f  0.5超 %d/%d (%.0f%%)  符号検定 p = %s\n",
              median(pr), sum(pr>.5), NG, 100*mean(pr>.5),
              format.pval(binom.test(sum(pr>.5), NG, alternative="greater")$p.value)))
  cat(sprintf("  内平均: 中央値 %.3f  0.5超 %d/%d (%.0f%%)  符号検定 p = %s\n",
              median(pm), sum(pm>.5), NG, 100*mean(pm>.5),
              format.pval(binom.test(sum(pm>.5), NG, alternative="greater")$p.value)))
  ## 同じクラスタ構造でプール無作為も畳む
  pb <- vapply(seq_len(NG), function(g) mean(pctB[grp==g]), 0)
  cat(sprintf("  対照(プール無作為、内平均): 中央値 %.3f  0.5超 %.0f%%\n",
              median(pb), 100*mean(pb>.5)))
  cat(sprintf("  Wilcoxon (戦略 > 対照, クラスタ単位): p = %s\n",
              format.pval(wilcox.test(pm, pb, alternative="greater")$p.value)))
  if (h == 0.5) { GRP <- grp; REP <- repi }
}

###############################################################################
## 2. 小さい戦略の逆転
###############################################################################
cat("\n========== 2. 小さい戦略 ==========\n")
cat("\n-- 帰無分布の広がり(大きさ別) --\n")
cat(sprintf("%6s %10s %10s %10s %10s\n", "n", "中央値", "SD", "5%点", "95%点"))
for (n in c(5,6,7,8,9,10,15,20,24,30,40)) {
  if (is.null(nc[[as.character(n)]])) next
  v <- nc[[as.character(n)]]
  cat(sprintf("%6d %10.4f %10.4f %10.4f %10.4f\n", n, median(v), sd(v),
              quantile(v,.05), quantile(v,.95)))
}
cat("n が小さいほど帰無が広い。分位の分解能が落ちるだけなのか、本当に低いのか。\n")

cat("\n-- 大きさごとの分位 --\n")
cat(sprintf("%6s %6s %10s %10s %10s\n", "n", "件数", "戦略中央", "対照中央", "差"))
for (n in sort(unique(ns))) {
  i <- which(ns == n); if (length(i) < 3) next
  cat(sprintf("%6d %6d %10.3f %10.3f %+10.3f\n", n, length(i),
              median(pctS[i]), median(pctB[i]), median(pctS[i]) - median(pctB[i])))
}

sm <- which(ns <= 10)
cat(sprintf("\n-- 5-10 遺伝子の戦略 %d 件 --\n", length(sm)))
cat(sprintf("分位 中央値 %.3f / 対照 %.3f\n", median(pctS[sm]), median(pctB[sm])))
cat(sprintf("coh 中央値 %.4f / 同じ大きさの帰無中央値 %.4f\n",
            median(cohS[sm]), median(vapply(ns[sm], function(n) median(nc[[as.character(n)]]), 0))))
cat(sprintf("所属クラスタ数: %d (全 %d クラスタ中)\n",
            uniqueN(GRP[sm]), max(GRP)))
dt <- data.table(target = U$target_id[sm], n = ns[sm], coh = round(cohS[sm],4),
                 pctile = round(pctS[sm],3), cluster = GRP[sm])[order(pctile)]
cat("\n分位が低い方から15件:\n"); print(head(dt, 15))
cat("\n分位が高い方から10件:\n"); print(tail(dt, 10))
cat("\n標的の内訳:\n"); print(head(dt[, .N, by=target][order(-N)], 12))

fwrite(data.table(target=U$target_id, n=ns, coh=cohS, pctile=pctS,
                  pctile_control=pctB, cluster=GRP,
                  is_rep=seq_along(strat) %in% REP), "caveats_1_2.csv")
cat("\ncaveats_1_2.csv を書きました。\n")
