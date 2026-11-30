###############################################################################
## 留保 1 の作り直し + 大きさ依存性を結果として定量する
##
## 直す誤り:
##   caveats_1_2.R のクラスタ代表規則は「集合が最小、同点なら名前順」。
##   データには依らないが、大きさには依る。coherence が n とともに上がるなら、
##   各クラスタから最小の集合を選ぶことは、各クラスタから最も coherence の
##   低いメンバーを系統的に選ぶことになる。
##   したがって「代表版」の中央値は、多重度の補正と、この下向きの偏りの
##   両方を被っている。分離できない。採用しない。
##
## やること:
##   A. 偏りのないクラスタ内規則で多重度を補正し直す
##        (i)  クラスタ内平均            … 大きさに中立
##        (ii) クラスタ内から無作為に1件 … B 回繰り返して中央値と p の分布を見る
##        (iii)最小規則                  … 偏りの大きさを示すためだけに併記
##   B. 大きさ依存性を、中央値ではなく傾きで出す
##        クラスタ単位で d = mean(戦略の分位) - mean(プール無作為の分位)
##        d ~ n の回帰。傾き・CI・p。Spearman も。
##        プール無作為を引いてあるので、「252 プールが大きい集合ほど
##        自分自身に収束する」分は除かれている。
##   C. 小さい戦略の逆転がコリスミ酸族で説明できるか
##        コリスミ酸分岐に属する標的を除いて n<=10 を測り直す
##
## 出力: caveat_1_revised.csv
##
## Rscript caveat_1_revised.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(4)

R1 <- 4000L; BLK <- 500L; MINN <- 5L; BOOT <- 1000L
## コリスミ酸分岐の標的(caveats_1_2.R の低分位側を占めていたもの)
CHOR <- c("2dmmq8_c","23dhbzs_c","23ddhb_c","chor_c","phe__L_c","phe__L_e",
          "3psme_c","tyr__L_c","tyr__L_e","trp__L_c","trp__L_e","mql8_c",
          "q8_c","enter_c","4hbz_c","34hpp_c","pphn_c","anth_c")
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料(これまでと同じ)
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
cat(sprintf("母集団 %d / 戦略 %d 件 / プール %d\n", NU, NSTR, length(POOL)))

cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
G <- crossprod(P); dg <- diag(G); rm(P); invisible(gc())
coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }

sizes <- sort(unique(ns))
cat(sprintf("帰無を作成(大きさ %d 種 x %d 回)...\n", length(sizes), R1))
nc <- list()
for (n in sizes) { v <- numeric(R1)
  for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); nc[[as.character(n)]] <- v }
pct <- function(ix) mean(nc[[as.character(length(ix))]] < coh(ix))

cohS <- vapply(strat, coh, 0); pctS <- vapply(strat, pct, 0)
## プール無作為は 1 件につき 1 本だと揺れるので、同じ大きさで複数本引いて平均する
NB <- 20L
pctB <- vapply(ns, function(n) mean(replicate(NB, pct(sample(POOL, n)))), 0)
cat(sprintf("\n畳む前: 戦略の分位 中央値 %.3f / プール無作為 %.3f / 差 %+.3f\n",
            median(pctS), median(pctB), median(pctS) - median(pctB)))

###############################################################################
## A. 多重度 - 偏りのないクラスタ内規則で
###############################################################################
B <- matrix(0L, NSTR, NU)
for (i in seq_len(NSTR)) B[i, strat[[i]]] <- 1L
inter <- tcrossprod(B); uni <- outer(ns, ns, "+") - inter
J <- inter/uni; diag(J) <- 1
hc <- hclust(as.dist(1-J), method="average")

res <- list()
for (h in c(0.5, 0.3)) {
  grp <- cutree(hc, h = 1-h); NG <- max(grp)
  gl <- split(seq_len(NSTR), grp)
  cat(sprintf("\n========== Jaccard > %.1f -> %d クラスタ ==========\n", h, NG))

  ## (i) クラスタ内平均(大きさに中立)
  pm <- vapply(gl, function(ix) mean(pctS[ix]), 0)
  bm <- vapply(gl, function(ix) mean(pctB[ix]), 0)
  st <- binom.test(sum(pm>.5), NG, alternative="greater")$p.value
  wt <- wilcox.test(pm, bm, alternative="greater")$p.value
  cat(sprintf("(i)  内平均  : 中央値 %.3f  対照 %.3f  0.5超 %d/%d (%.0f%%)\n",
              median(pm), median(bm), sum(pm>.5), NG, 100*mean(pm>.5)))
  cat(sprintf("              符号検定 p = %s   Wilcoxon(戦略>対照) p = %s\n",
              format.pval(st), format.pval(wt)))

  ## (ii) クラスタ内から無作為に 1 件。BOOT 回
  md <- numeric(BOOT); wp <- numeric(BOOT); sp <- numeric(BOOT)
  for (bb in seq_len(BOOT)) {
    pick <- vapply(gl, function(ix) if (length(ix)==1L) ix else sample(ix,1L), 0L)
    a <- pctS[pick]; c0 <- pctB[pick]
    md[bb] <- median(a)
    wp[bb] <- wilcox.test(a, c0, alternative="greater")$p.value
    sp[bb] <- binom.test(sum(a>.5), NG, alternative="greater")$p.value
  }
  cat(sprintf("(ii) 無作為代表 %d 回: 中央値 %.3f [%.3f, %.3f]\n",
              BOOT, median(md), quantile(md,.025), quantile(md,.975)))
  cat(sprintf("              Wilcoxon p 中央値 %.4f (p<0.05 の割合 %.0f%%)\n",
              median(wp), 100*mean(wp<.05)))
  cat(sprintf("              符号検定 p 中央値 %.4f (p<0.05 の割合 %.0f%%)\n",
              median(sp), 100*mean(sp<.05)))

  ## (iii) 最小規則(偏りを見るためだけ)
  rsm <- vapply(gl, function(ix) ix[order(ns[ix], U$gkey[ix])][1], 0L)
  rlg <- vapply(gl, function(ix) ix[order(-ns[ix], U$gkey[ix])][1], 0L)
  cat(sprintf("(iii)最小規則: 中央値 %.3f (平均の大きさ %.1f)\n",
              median(pctS[rsm]), mean(ns[rsm])))
  cat(sprintf("     最大規則: 中央値 %.3f (平均の大きさ %.1f)  <- 規則だけでこれだけ動く\n",
              median(pctS[rlg]), mean(ns[rlg])))

  #############################################################################
  ## B. 大きさ依存性を傾きで
  #############################################################################
  nn <- vapply(gl, function(ix) mean(ns[ix]), 0)
  d  <- pm - bm
  fit <- lm(d ~ nn); ci <- confint(fit)["nn",]
  sp2 <- suppressWarnings(cor.test(nn, d, method="spearman"))
  cat(sprintf("\n-- 大きさ依存性(クラスタ単位、対照を引いた差 d = 戦略 - プール無作為) --\n"))
  cat(sprintf("   d ~ n の傾き %+.5f [%.5f, %.5f]  p = %s\n",
              coef(fit)["nn"], ci[1], ci[2],
              format.pval(summary(fit)$coefficients["nn","Pr(>|t|)"])))
  cat(sprintf("   n=10 での予測 d = %+.3f / n=25 で %+.3f / n=40 で %+.3f\n",
              predict(fit, data.frame(nn=10)), predict(fit, data.frame(nn=25)),
              predict(fit, data.frame(nn=40))))
  cat(sprintf("   Spearman rho = %+.3f  p = %s\n",
              sp2$estimate, format.pval(sp2$p.value)))
  cat(sprintf("   d > 0 となる n の下限(回帰から) = %.1f\n",
              -coef(fit)[1]/coef(fit)["nn"]))

  res[[as.character(h)]] <- data.table(h=h, cluster=seq_len(NG), n=nn,
                                       pct_strategy=pm, pct_control=bm, d=d,
                                       size=lengths(gl))
  if (h == 0.5) GRP <- grp
}

###############################################################################
## C. 小さい戦略の逆転はコリスミ酸族か
###############################################################################
cat("\n========== C. 小さい戦略(n<=10)の内訳 ==========\n")
sm <- which(ns <= 10L)
ischor <- U$target_id %in% CHOR
cat(sprintf("n<=10 は %d 件。うちコリスミ酸族の標的 %d 件 (%.0f%%)\n",
            length(sm), sum(ischor[sm]), 100*mean(ischor[sm])))
cat(sprintf("全体に占めるコリスミ酸族: %d/%d (%.0f%%)\n",
            sum(ischor), NSTR, 100*mean(ischor)))
cat(sprintf("\n%-26s %6s %10s %10s %10s\n", "部分集合", "件数", "戦略", "対照", "差"))
show <- function(lab, ix) {
  if (!length(ix)) return(invisible())
  cat(sprintf("%-26s %6d %10.3f %10.3f %+10.3f\n", lab, length(ix),
              median(pctS[ix]), median(pctB[ix]), median(pctS[ix]-pctB[ix]))) }
show("n<=10 全部",            sm)
show("n<=10 コリスミ酸族のみ", sm[ischor[sm]])
show("n<=10 それ以外",        sm[!ischor[sm]])
show("n>10 全部",             which(ns > 10L))
show("n>10 コリスミ酸族のみ", which(ns > 10L & ischor))
show("n>10 それ以外",         which(ns > 10L & !ischor))
i1 <- sm[!ischor[sm]]
if (length(i1) >= 5) {
  w <- wilcox.test(pctS[i1], pctB[i1], alternative="greater")
  cat(sprintf("\nコリスミ酸族を除いた n<=10: Wilcoxon(戦略>対照) p = %s\n",
              format.pval(w$p.value)))
  cat(sprintf("  0.5 を超える割合 %.0f%% (符号検定 p = %s)\n", 100*mean(pctS[i1]>.5),
              format.pval(binom.test(sum(pctS[i1]>.5), length(i1),
                                     alternative="greater")$p.value)))
}
cat("\n-- n<=10 の標的の内訳(分位の低い順に12件) --\n")
print(head(data.table(target=U$target_id[sm], n=ns[sm], pct=round(pctS[sm],3),
                      ctrl=round(pctB[sm],3), chor=ischor[sm],
                      cluster=GRP[sm])[order(pct)], 12))

fwrite(rbindlist(res), "caveat_1_revised_clusters.csv")
fwrite(data.table(target=U$target_id, n=ns, coh=cohS, pctile=pctS,
                  pctile_control=pctB, cluster=GRP, is_chor=ischor),
       "caveat_1_revised.csv")
cat("\ncaveat_1_revised.csv / caveat_1_revised_clusters.csv を書きました。\n")
cat("\n読み方:\n")
cat("  (iii) の最小規則と最大規則の差が大きいほど、前回の 0.678 は規則の産物。\n")
cat("  B の傾きが正で有意なら、「遺伝子数が多い戦略ほど有望」が結果として立つ。\n")
cat("  C でコリスミ酸族を除いて逆転が消えるなら、小さい戦略の問題は大きさではない。\n")
