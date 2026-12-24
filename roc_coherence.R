###############################################################################
## まとまりで戦略をどれだけ選び分けられるか — ROC と AUC（2026-12-19）
##
## 問い（田村先生）:
##   まとまりの足切りを厳しくすると、通ったものに占める戦略の割合が上がる。
##   ならば閾値を動かして ROC を描き、AUC を出せるはずである。
##
## 何を分けるのか:
##   陽性  945 欠損遺伝子集合
##   陰性  四通り作る。どれを「偽物」とみなすかで答えが変わるので、結果を見て
##         から選ぶことのないよう、ここで四つとも固定する。
##           rand_univ  母集団 1,338 から引いた同じ大きさの無作為集合
##           rand_pool  プール 245 から引いた同じ大きさの無作為集合
##           subset     戦略から遺伝子を 1 個抜いた集合（極小性より成長共役しない）。
##                      データベースの遺伝子集合と一致するものは除く
##           greedy     プールからまとまりを最大化して組んだ同じ大きさの集合
##
## 尺度:
##   集合の大きさが違うと生のまとまりは比べられないので、陽性・陰性とも
##   「自分と同じ大きさの無作為集合に対する分位」を点数にする。論文の分位と
##   同じ量である。帰無の引き元は母集団とプールの二通りを両方出す。
##
## AUC:
##   Mann-Whitney 統計量（同点は 0.5 と数える）。陽性 1 個と陰性 1 個を無作為に
##   取ったとき、陽性のほうが点数が高い確率に等しい。
##
## 注意:
##   AUC は「陽性 1 個 対 陰性 1 個」の量であって、探索の採算ではない。実際の
##   探索では陰性が陽性より桁違いに多いので、同じ AUC でも通過後に占める戦略の
##   割合はまったく違う。採算のほうは search_value.R が別に出す。
##
## 出力: roc_coherence_auc.csv、roc_coherence_points.csv、
##       roc_coherence.pdf、roc_coherence.png
##
## Rscript roc_coherence.R            本番（クラスタ）
## Rscript roc_coherence.R --selftest 合成データで経路だけ確かめる
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(29)

SELFTEST <- "--selftest" %in% commandArgs(trailingOnly = TRUE)
R1  <- if (SELFTEST) 200L else 4000L   # 帰無の引き数（大きさごと）
NEG <- if (SELFTEST)   3L else   5L    # 陰性を陽性 1 件あたり何個作るか
BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
say <- function(...) cat(sprintf(...))

###############################################################################
## 0. 材料（search_value.R と同じ読み方）
###############################################################################
if (SELFTEST) {
  NU <- 60L; NI <- 12L
  ub <- sprintf("b%04d", seq_len(NU))
  g2s <- setNames(lapply(seq_len(NU), function(i) sprintf("sub%d", 1 + i %% 7)), ub)
  Pf <- matrix(rnorm(NI*NU), NI, NU)
  GG <- list(c23 = crossprod(Pf[1:2, , drop = FALSE]), full = crossprod(Pf))
  POOL <- sort(sample.int(NU, 20L))
  strat <- lapply(1:12, function(i) sort(sample(POOL, sample(6:9, 1))))
  strat <- unique(strat); NSTR <- length(strat)
  POOL <- sort(unique(unlist(strat)))
  db_key <- vapply(strat, function(ix) paste(sort(unique(ub[ix])), collapse = " "), "")
  say("自己診断: 母集団 %d / プール %d / 集合 %d 件\n", NU, length(POOL), NSTR)
} else {
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1)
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
univ <- which(annot); NU <- length(univ)
loc  <- setNames(seq_len(NU), strain[univ])
ub   <- strain2b[univ]
say("母集団 %d 遺伝子\n", NU)

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse = " "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]
NSTR <- length(strat); POOL <- sort(unique(unlist(strat)))
say("戦略 %d 件 / プール %d 遺伝子 / 大きさ %d〜%d（中央値 %d）\n",
    NSTR, length(POOL), min(lengths(strat)), max(lengths(strat)),
    as.integer(median(lengths(strat))))
stopifnot(NSTR == 945L, length(POOL) == 245L, NU == 1338L)

db_key <- unique(vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""))
say("データベースの相異なる遺伝子集合 %d\n", length(db_key))

say("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop = FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A23 <- crossprod(H$U1, P)[2:3, , drop = FALSE]
GG <- list(c23 = crossprod(A23), full = crossprod(P))
rm(P, A23); invisible(gc())
say("グラム行列 2 つ（%d x %d）\n", NU, NU)
}

## 集合を b 番号の並びにする（データベースとの照合用）
as_key <- function(ix) paste(sort(unique(ub[ix])), collapse = " ")

###############################################################################
## 1. 陰性集合を作る（表現によらないので先に一度だけ）
###############################################################################
sizes_pos <- lengths(strat)
## 陰性はどれも「どの陽性から作ったか」を覚えておく。帯ごとの AUC で、
## 陽性と陰性を同じ帯の中で突き合わせるために要る。
mk_neg <- function() {
  ru <- rp <- su <- vector("list", 0); pu <- pp <- ps <- integer(0)
  for (i in seq_along(strat)) { n <- sizes_pos[i]
    for (k in seq_len(NEG)) {
      ru[[length(ru)+1L]] <- sample.int(NU, n); pu <- c(pu, i)
      rp[[length(rp)+1L]] <- sample(POOL, n);   pp <- c(pp, i) }
    ## 1 個抜き。重複しない抜き方を最大 NEG 通り。
    drop <- sample(strat[[i]], min(NEG, n))
    for (d in drop) { s <- setdiff(strat[[i]], d)
      if (length(s) >= MINN && !(as_key(s) %in% db_key)) {
        su[[length(su)+1L]] <- s; ps <- c(ps, i) } } }
  list(rand_univ = list(sets = ru, par = pu),
       rand_pool = list(sets = rp, par = pp),
       subset    = list(sets = su, par = ps)) }
NEGS <- mk_neg()
say("\n陰性: 母集団無作為 %d / プール無作為 %d / 部分集合 %d\n",
    length(NEGS$rand_univ$sets), length(NEGS$rand_pool$sets),
    length(NEGS$subset$sets))

## 大きさの帯。結果節 3.2 と同じ切り方を使う（後から選び直さないため）。
BANDS <- function(n) cut(n, breaks = c(0, 10, 20, 30, 50, Inf),
                         labels = c("<=10", "11-20", "21-30", "31-50", ">50"))

###############################################################################
## 2. 表現ごとの計算
###############################################################################
## Mann-Whitney の AUC（同点は 0.5）
auc_mw <- function(pos, neg) {
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos)*(length(pos)+1)/2) /
    (length(pos) * length(neg)) }

## ROC の折れ線。閾値は「点数 > t」で通す。
roc_points <- function(pos, neg) {
  t <- sort(unique(c(pos, neg)), decreasing = TRUE)
  t <- c(Inf, t)
  data.table(thr = t,
             tpr = vapply(t, function(x) mean(pos >= x), 0),
             fpr = vapply(t, function(x) mean(neg >= x), 0)) }

roc_one <- function(lab) {
  G <- GG[[lab]]; dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix, ix]) / (n * sum(dg[ix])) }

  ## -- 2a. 貪欲集合（この表現のまとまりを最大化するので表現ごとに作る）------
  NMAX <- max(sizes_pos)
  grow <- function(seed) {
    ix <- seed; sg <- dg[seed]; sd_ <- dg[seed]; cs <- G[seed, ]
    out <- vector("list", NMAX)
    for (n in 2:NMAX) {
      cand <- setdiff(POOL, ix)
      if (!length(cand)) break
      v <- (sg + 2*cs[cand] + dg[cand]) / (n * (sd_ + dg[cand]))
      j <- cand[which.max(v)]
      sg <- sg + 2*cs[j] + dg[j]; sd_ <- sd_ + dg[j]
      cs <- cs + G[j, ]; ix <- c(ix, j); out[[n]] <- ix }
    out }
  seeds <- sample(POOL, min(NEG, length(POOL)))
  chains <- lapply(seeds, grow)
  gre <- vector("list", 0); pg <- integer(0)
  for (i in seq_along(strat)) { n <- sizes_pos[i]
    for (ch in chains) if (n <= length(ch) && !is.null(ch[[n]])) {
      gre[[length(gre)+1L]] <- ch[[n]]; pg <- c(pg, i) } }
  negs <- c(NEGS, list(greedy = list(sets = gre, par = pg)))

  ## -- 2b. 帰無（必要な大きさを全部）----------------------------------------
  need <- sort(unique(c(sizes_pos,
                        unlist(lapply(negs, function(z) lengths(z$sets))))))
  nullU <- nullP <- list()
  for (n in need) {
    vu <- vp <- numeric(R1)
    for (r in seq_len(R1)) { vu[r] <- coh(sample.int(NU, n))
                             vp[r] <- coh(sample(POOL, n)) }
    nullU[[as.character(n)]] <- sort(vu); nullP[[as.character(n)]] <- sort(vp) }
  pct <- function(ix, src) { nl <- if (src == "univ") nullU else nullP
    mean(nl[[as.character(length(ix))]] < coh(ix)) }

  ## -- 2c. 点数 --------------------------------------------------------------
  bpos <- BANDS(sizes_pos)
  main <- list(); band <- list()
  for (src in c("univ", "pool")) {
    pos <- vapply(strat, pct, 0, src = src)
    for (cl in names(negs)) {
      neg <- vapply(negs[[cl]]$sets, pct, 0, src = src)
      par <- negs[[cl]]$par
      main[[length(main)+1L]] <- data.table(
        rank = lab, null = src, class = cl,
        n_pos = length(pos), n_neg = length(neg),
        auc = auc_mw(pos, neg), curve = list(roc_points(pos, neg)))
      for (b in levels(bpos)) {
        ip <- which(bpos == b); jn <- which(bpos[par] == b)
        if (!length(ip) || !length(jn)) next
        band[[length(band)+1L]] <- data.table(
          rank = lab, null = src, class = cl, band = b,
          n_pos = length(ip), n_neg = length(jn),
          auc = auc_mw(pos[ip], neg[jn])) }
      ## 真ん中の三つの帯をまとめた行。両端の帯は偶然の水準にいるので、
      ## 「分位が意味を持つ大きさに限ると幾つか」を一つの数で出す。
      ip <- which(sizes_pos >= 11L & sizes_pos <= 50L)
      jn <- which(sizes_pos[par] >= 11L & sizes_pos[par] <= 50L)
      if (length(ip) && length(jn))
        band[[length(band)+1L]] <- data.table(
          rank = lab, null = src, class = cl, band = "11-50",
          n_pos = length(ip), n_neg = length(jn),
          auc = auc_mw(pos[ip], neg[jn])) } }
  list(main = rbindlist(main), band = rbindlist(band)) }

RL  <- lapply(names(GG), roc_one)
RES <- rbindlist(lapply(RL, `[[`, "main"))
BND <- rbindlist(lapply(RL, `[[`, "band"))

###############################################################################
## 3. 書き出し
###############################################################################
pre <- if (SELFTEST) "selftest_" else ""
AUC <- RES[, .(rank, null, class, n_pos, n_neg, auc)]
fwrite(AUC, paste0(pre, "roc_coherence_auc.csv"))

PTS <- rbindlist(lapply(seq_len(nrow(RES)), function(i) {
  d <- copy(RES$curve[[i]]); d[, `:=`(rank = RES$rank[i], null = RES$null[i],
                                      class = RES$class[i])][] }))
fwrite(PTS, paste0(pre, "roc_coherence_points.csv"))

fwrite(BND, paste0(pre, "roc_coherence_band.csv"))

say("\n帯ごとの AUC（帰無は母集団、成分 2-3）\n")
say("  %-10s %-8s %6s %7s %7s\n", "陰性", "帯", "陽性", "陰性", "AUC")
for (i in which(BND$rank == "c23" & BND$null == "univ"))
  say("  %-10s %-8s %6d %7d %7.3f\n", BND$class[i], BND$band[i],
      BND$n_pos[i], BND$n_neg[i], BND$auc[i])

say("\nAUC（陽性 1 個と陰性 1 個を取って陽性が上に来る確率）\n")
say("  %-5s %-5s %-10s %6s %7s %7s\n", "表現", "帰無", "陰性", "陽性", "陰性", "AUC")
for (i in seq_len(nrow(AUC)))
  say("  %-5s %-5s %-10s %6d %7d %7.3f\n", AUC$rank[i], AUC$null[i], AUC$class[i],
      AUC$n_pos[i], AUC$n_neg[i], AUC$auc[i])

###############################################################################
## 4. 図
###############################################################################
CLS <- c(rand_univ = "#2b6cb0", rand_pool = "#2f855a",
         subset = "#b7791f", greedy = "#c53030")
draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.0, 4.0, 2.2, 1.0), mgp = c(2.3, 0.7, 0),
      tcl = -0.3, cex.axis = 0.85)
  for (lab in names(GG)) {
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "false positive rate",
         ylab = "true positive rate",
         main = if (lab == "c23") "components 2-3" else "full rank", las = 1)
    abline(0, 1, col = "grey70", lty = 2)
    for (cl in names(CLS)) {
      d <- PTS[rank == lab & null == "univ" & class == cl][order(fpr, tpr)]
      if (nrow(d)) lines(d$fpr, d$tpr, col = CLS[cl], lwd = 2) }
    if (lab == "c23")
      legend("bottomright", inset = c(0.10, 0.10), bg = "white",
             box.col = "white", cex = 0.7, lwd = 2, col = CLS,
             legend = vapply(names(CLS), function(cl) {
               a <- AUC[rank == lab & null == "univ" & class == cl]$auc
               dg <- if (cl == "greedy") 4L else 3L
               sprintf("%s  AUC=%s", cl,
                       formatC(round(a, dg), format = "f", digits = dg)) }, "")) } }

pdf(paste0(pre, "roc_coherence.pdf"), width = 7.2, height = 3.6, pointsize = 9)
draw(); dev.off()
png(paste0(pre, "roc_coherence.png"), width = 7.2, height = 3.6, units = "in",
    res = 160, pointsize = 9); draw(); dev.off()

say("\n%sroc_coherence_{auc,band,points}.csv と %sroc_coherence.{pdf,png} を書きました。\n",
    pre, pre)
say("帰無は母集団からの引きを図にしている（本文 2.7 節の分位と同じ採点）。\n")
