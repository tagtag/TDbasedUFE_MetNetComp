###############################################################################
## 経路と戦略を同じ土俵で測る
##
## 直す誤り:
##   経路の検定は「PPP 13 遺伝子 vs 注釈のある代謝遺伝子 1,338 個からの無作為集合」。
##   戦略の検定は「戦略 24 遺伝子 vs 戦略に現れる 268 遺伝子からの無作為集合」。
##   268 個は 1,132 戦略の和集合で、各遺伝子が平均 100 戦略に現れるほど重なる。
##   そこから引いた無作為集合もほとんど戦略なので、どの戦略も突出できない。
##   PPP を「他の PPP 遺伝子と比べて特別か」と問うのと同じことをしていた。
##
##   また「単一欠損データにエピスタシスが無いから戦略が見えない」という説明は
##   誤り。経路の検出も戦略の検定も「この遺伝子群の単一欠損プロファイルが
##   互いに似ているか」を問う同じ型であり、どちらもエピスタシスを要しない。
##
## 統計量(経路にも戦略にも同じものを使う):
##   集合 S のまとまり
##     coh(S) = || mean_{k in S} p_k ||^2 / ( (1/n) sum_k || p_k ||^2 )
##   p_k は株 k の代謝物プロファイル(反復平均、全株平均からのずれ)。
##   メンバーが完全に同じ向きなら 1、直交なら 1/n。
##   グラム行列 G = P'P を一度作れば coh(S) = sum(G[S,S]) / (n * sum(diag(G)[S]))
##   なので、帰無の抽出も行列の部分和だけで済む。
##
## 母集団はどちらも 1,338(注釈のある代謝遺伝子)。
##
## 出力: coherence_same_ground.csv
##
## Rscript coherence_same_ground.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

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
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- nrow(H$U3)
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

## 母集団 = 注釈のある代謝遺伝子
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ  <- which(annot); NU <- length(univ)
loc   <- setNames(seq_len(NU), strain[univ])
cat(sprintf("母集団: 注釈のある代謝遺伝子 %d\n", NU))

## 経路の集合
subs  <- sort(unique(unlist(g2s[strain2b[univ]])))
pways <- lapply(subs, function(s)
           which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]
cat(sprintf("経路: %d 種 (大きさ中央値 %.0f)\n", length(pways), median(lengths(pways))))

## 戦略の集合(母集団に入るものだけ)
S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[univ])
b2strain <- setNames(strain[univ], strain2b[univ])
S[, ok := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[ok == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
cat(sprintf("戦略: %d 件 (大きさ中央値 %.0f)\n", length(strat), median(lengths(strat))))
cat(sprintf("戦略が使う遺伝子の和集合: %d (母集団の %.1f%%)\n",
            length(unique(unlist(strat))), 100*length(unique(unlist(strat)))/NU))

###############################################################################
## 1. プロファイルのグラム行列
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop = FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
G <- crossprod(P); dg <- diag(G); rm(P); invisible(gc())
cat(sprintf("グラム行列 %d x %d\n", nrow(G), ncol(G)))

coh <- function(ix) { n <- length(ix); sum(G[ix, ix]) / (n * sum(dg[ix])) }

###############################################################################
## 2. 帰無(大きさごとに一度だけ作って使い回す)
###############################################################################
sizes <- sort(unique(c(lengths(pways), lengths(strat))))
cat(sprintf("必要な大きさ %d 種 (%d 〜 %d)。帰無 %d 回ずつ...\n",
            length(sizes), min(sizes), max(sizes), R1))
nc <- list()
for (n in sizes) {
  v <- numeric(R1)
  for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n))
  nc[[as.character(n)]] <- v
}
pct <- function(ix) { v <- nc[[as.character(length(ix))]]; mean(v < coh(ix)) }

###############################################################################
## 3. 比べる
###############################################################################
PW <- data.table(kind="pathway", name=names(pways), n=lengths(pways),
                 coh=vapply(pways, coh, 0),
                 pctile=vapply(pways, pct, 0))
ST <- data.table(kind="strategy", name=U$target_id, n=lengths(strat),
                 coh=vapply(strat, coh, 0),
                 pctile=vapply(strat, pct, 0))
PW[, p := 1 - pctile]; ST[, p := 1 - pctile]

cat("\n========== まとまりの分位(1 に近いほど無作為よりまとまっている) ==========\n")
cat(sprintf("経路 %d 種  : 中央値 %.3f   0.95 超 %d (%.0f%%)   0.99 超 %d\n",
            nrow(PW), median(PW$pctile), sum(PW$pctile>.95),
            100*mean(PW$pctile>.95), sum(PW$pctile>.99)))
cat(sprintf("戦略 %d 件 : 中央値 %.3f   0.95 超 %d (%.0f%%)   0.99 超 %d\n",
            nrow(ST), median(ST$pctile), sum(ST$pctile>.95),
            100*mean(ST$pctile>.95), sum(ST$pctile>.99)))
cat(sprintf("\nWilcoxon (経路 > 戦略): p = %s\n",
            format.pval(wilcox.test(PW$pctile, ST$pctile, alternative="greater")$p.value)))
cat(sprintf("戦略が無作為より上に出る割合: %.1f%% (帰無なら 50%%)  符号検定 p = %s\n",
            100*mean(ST$pctile > .5),
            format.pval(binom.test(sum(ST$pctile > .5), nrow(ST),
                                   alternative="greater")$p.value)))

## 戦略の多重度はクラスタで畳む
B <- matrix(0L, length(strat), NU)
for (i in seq_along(strat)) B[i, strat[[i]]] <- 1L
inter <- tcrossprod(B); uni <- outer(lengths(strat), lengths(strat), "+") - inter
J <- inter/uni; diag(J) <- 1
grp <- cutree(hclust(as.dist(1-J), method="average"), h=0.5)
repi <- vapply(seq_len(max(grp)), function(g) {
  ix <- which(grp==g); ix[order(lengths(strat)[ix], U$gkey[ix])][1] }, 0L)
q <- p.adjust(ST$p[repi], "BH")
cat(sprintf("\nクラスタ代表 %d 件で BH: p<0.05 %d (期待 %.1f)  最小 q = %.4f  q<0.1 %d\n",
            length(repi), sum(ST$p[repi]<.05), .05*length(repi), min(q), sum(q<.1)))

cat("\n--- 経路(分位の降順) ---\n")
print(PW[order(-pctile), .(name=substr(name,1,38), n, coh=round(coh,4),
                           pctile=round(pctile,4))])
cat("\n--- 戦略 上位15 ---\n")
ST2 <- copy(ST); ST2[, is_rep := seq_len(.N) %in% repi]
print(head(ST2[order(-pctile)][is_rep==TRUE,
         .(target=name, n, coh=round(coh,4), pctile=round(pctile,4))], 15))

fwrite(rbind(PW, ST2[, .(kind,name,n,coh,pctile,p)]), "coherence_same_ground.csv")
cat("\ncoherence_same_ground.csv を書きました。\n")
cat("\n経路が高く戦略が 0.5 付近なら、戦略は経路ほどまとまっていない。\n")
cat("戦略も高く出るなら、268 に絞っていたのが原因で、前の null は人工物だった。\n")
