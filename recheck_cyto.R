###############################################################################
## 宣言した設計に戻して、結果が保つか
##
## 破れた箇所:
##   strategy_enrichment.R:86  E <- S[all_meas == TRUE]
##   同 89 行に「標的代謝物が細胞内のものかどうかは第二段で使う」と自分で
##   書いておきながら、第二段で使わなかった。以降のスクリプトはこの選択
##   ブロックをそのまま複製している。第一期（analysis_*.R）は
##   grepl("_c$", target_id) で細胞内に限定していた。
##
##   同 102 行 U <- E[!duplicated(gkey)] も同じ出所。同一遺伝子集合が複数の
##   標的に出ることを認識した上で大域的に畳んでいる。遺伝子側の検定としては
##   正しいが、標的側に持ち込むと戦略が失われ標的ラベルが入れ替わる。
##
## 四通りで測り直す:
##   (a) 現状     全区画 x 大域除去
##   (b) 細胞内   _c のみ x 大域除去
##   (c) 標的内除去 全区画 x 標的ごとの除去
##   (d) 宣言どおり _c のみ x 標的ごとの除去
##
## 見るもの: 戦略数・標的数と、本線の数字（成分 2:3 の coherence 分位、
##           プール無作為との差、Wilcoxon）。
##
## 出力: recheck_cyto.csv
##
## Rscript recheck_cyto.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(18)

R1 <- 2000L; BLK <- 500L; MINN <- 5L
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

## 経路（subsystem 注釈のみ。MetNetComp を使わないので設計の破れとは無関係）
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
subs  <- sort(unique(unlist(g2s[strain2b[univ]])))
pways <- lapply(subs, function(s)
           which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]
cat(sprintf("経路 %d 種（大きさ中央値 %.0f）— 設計の破れの影響を受けない\n",
            length(pways), median(lengths(pways))))

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk  := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
S0[, cyto := grepl("_c$", target_id)]

cat("========== 区画の内訳 ==========\n")
print(S0[, .N, by=.(suffix = sub("^.*_([a-z])$", "\\1", target_id))][order(-N)])
cat(sprintf("\n測定済み遺伝子だけで構成される戦略 %d / 全 %d\n", sum(S0$okk), nrow(S0)))
E <- S0[okk == TRUE]
cat(sprintf("うち _c 標的 %d (%.0f%%)\n", sum(E$cyto), 100*mean(E$cyto)))
d <- E[, .(n_row=.N, n_target=uniqueN(target_id)), by=gkey]
cat(sprintf("異なる遺伝子集合 %d 種。複数の標的に現れるもの %d 種（行 %d、%.1f%%）\n",
            nrow(d), sum(d$n_target>1), sum(d$n_row[d$n_target>1]),
            100*sum(d$n_row[d$n_target>1])/sum(d$n_row)))
cat("最も多くの標的を持つ遺伝子集合:\n"); print(head(d[order(-n_target)], 5)[, .(n_row, n_target)])

###############################################################################
## 1. 四通りの戦略集合
###############################################################################
build <- function(cyto_only, within_target) {
  X <- if (cyto_only) E[cyto == TRUE] else E
  X <- if (within_target) X[!duplicated(paste(target_id, gkey))] else X[!duplicated(gkey)]
  st <- lapply(strsplit(X$gkey, " "), function(g) unname(loc[g]))
  k  <- vapply(st, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
  list(strat = st[k], U = X[k]) }
V <- list(a = build(FALSE, FALSE), b = build(TRUE, FALSE),
          c = build(FALSE, TRUE),  d = build(TRUE, TRUE))
lab <- c(a="現状（全区画 x 大域除去）", b="_c のみ x 大域除去",
         c="全区画 x 標的内除去",       d="宣言どおり（_c のみ x 標的内除去）")
cat("\n========== 四通りの規模 ==========\n")
for (k in names(V))
  cat(sprintf("  %-32s 戦略 %5d  標的 %4d  大きさ中央値 %.0f\n", lab[k],
              length(V[[k]]$strat), uniqueN(V[[k]]$U$target_id),
              median(lengths(V[[k]]$strat))))

###############################################################################
## 2. 本線の数字を測り直す
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

## 必要な大きさを先に全部集めて、帰無を一度だけ作る
allsz <- sort(unique(c(unlist(lapply(V, function(z) lengths(z$strat))),
                       lengths(pways))))
OUT <- list()
for (sp in c("c23","full")) {
  Y <- if (sp=="c23") A[2:3,,drop=FALSE] else P
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n<-length(ix); sum(G[ix,ix])/(n*sum(dg[ix])) }
  ncl <- list()
  for (n in allsz) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); ncl[[as.character(n)]] <- v }
  pct <- function(ix) mean(ncl[[as.character(length(ix))]] < coh(ix))
  pw <- vapply(pways, pct, 0)
  cat(sprintf("\n========== %s ==========\n", sp))
  cat(sprintf("  経路 %d 種: 分位 中央値 %.3f（設計の破れの影響なし）\n",
              length(pw), median(pw)))
  cat(sprintf("  %-32s %8s %8s %8s %10s %10s\n",
              "", "戦略", "プール", "差", "vs プール", "vs 経路"))
  for (k in names(V)) {
    st <- V[[k]]$strat; ns <- lengths(st)
    POOL <- sort(unique(unlist(st)))
    pa <- vapply(st, pct, 0); pb <- vapply(ns, function(n) pct(sample(POOL, n)), 0)
    w  <- wilcox.test(pa, pb, alternative="greater")$p.value
    wp <- wilcox.test(pa, pw, alternative="greater")$p.value
    cat(sprintf("  %-32s %8.3f %8.3f %+8.3f %10s %10s\n", lab[k],
                median(pa), median(pb), median(pa)-median(pb),
                format.pval(w, digits=3), format.pval(wp, digits=3)))
    OUT[[length(OUT)+1L]] <- data.table(space=sp, variant=k, label=lab[k],
                                        n_strategy=length(st),
                                        n_target=uniqueN(V[[k]]$U$target_id),
                                        med_strategy=median(pa), med_pool=median(pb),
                                        med_pathway=median(pw),
                                        diff=median(pa)-median(pb),
                                        p_vs_pool=w, p_vs_pathway=wp)
  }
  cat(sprintf("  （経路の分位の中央値 %.3f。戦略がこれを上回るかが「戦略 >= 経路」）\n",
              median(pw)))
}
fwrite(rbindlist(OUT), "recheck_cyto.csv")
cat("\nrecheck_cyto.csv を書きました。\n")
cat("\n(d) が (a) と同程度なら、本線の数字は設計の破れに依らない。\n")
cat("大きく動くなら、第二期の数字をすべて (d) で出し直す必要がある。\n")
