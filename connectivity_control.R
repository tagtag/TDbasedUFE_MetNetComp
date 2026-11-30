###############################################################################
## 留保 3 — まとまりは「戦略だから」か「繋がっているから」か
##
## 生き残っている陽性結果はただ一つ:
##   戦略の遺伝子集合は無作為より内部的にまとまっている
##   （成分 2:3 で差 +0.448、多重度補正後 J>0.5 で p = 6.3e-5）。
##
## 脅威:
##   戦略は代謝ネットワーク上で繋がった遺伝子群である。隣り合う酵素の欠損が
##   似た代謝物変化を起こすのは当然かもしれない。もしそうなら、まとまりは
##   MetNetComp が選んだことの結果ではなく、ただの連結性の結果である。
##
## 対照:
##   iML1515 の遺伝子隣接グラフ（共有代謝物。ハブ代謝物は除く）の上で、
##   同じ大きさの連結部分グラフを無作為に生成し、それを帰無にする。
##     戦略 > 連結無作為 -> MetNetComp は連結性を超えた何かを選んでいる
##     戦略 = 連結無作為 -> まとまりは連結性で説明がつく
##
## あわせて:
##   - 戦略自身がどれだけ連結しているか（最大連結成分の割合）
##   - 三つの帰無を並べる（母集団無作為 / プール無作為 / 連結無作為）
##
## 出力: connectivity_control.csv
##
## Rscript connectivity_control.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(11)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; HUB <- 30L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- length(strain)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); g2r <- list(); rxm <- list()
for (rx in mod$reactions) {
  rid <- rx$id; sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (!is.null(rx$metabolites)) rxm[[rid]] <- names(rx$metabolites)
  if (is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule))))) {
    g2r[[b]] <- unique(c(g2r[[b]], rid))
    if (!is.null(sub) && nzchar(sub)) g2s[[b]] <- unique(c(g2s[[b]], sub)) } }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
ub <- strain2b[univ]

###############################################################################
## 1. 遺伝子隣接グラフ
###############################################################################
## ハブ代謝物を外す（多くの反応に出るもの = 補因子・水・プロトンなど）
mcount <- table(unlist(rxm))
hub <- names(mcount)[mcount > HUB]
cat(sprintf("代謝物 %d のうちハブ（%d 反応超） %d を除外\n",
            length(mcount), HUB, length(hub)))

## 代謝物 -> その代謝物に触る母集団遺伝子（添字 1..NU）
m2g <- list()
for (k in seq_len(NU)) {
  ms <- unique(unlist(rxm[g2r[[ub[k]]]]))
  ms <- setdiff(ms, hub)
  for (m in ms) m2g[[m]] <- c(m2g[[m]], k) }
m2g <- lapply(m2g, unique)
m2g <- m2g[lengths(m2g) >= 2L]
## 遺伝子 -> 辺を作る代謝物（星度・直径の計算に使う）
g2m <- vector("list", NU)
for (m in names(m2g)) for (k in m2g[[m]]) g2m[[k]] <- c(g2m[[k]], m)
## 隣接リスト
adj <- vector("list", NU)
for (v in m2g) for (k in v) adj[[k]] <- c(adj[[k]], v)
adj <- lapply(seq_len(NU), function(k) setdiff(unique(adj[[k]]), k))
deg <- lengths(adj)
cat(sprintf("隣接グラフ: 節点 %d / 平均次数 %.1f / 孤立 %d\n",
            NU, mean(deg), sum(deg == 0)))

## 連結成分
comp <- integer(NU); nc <- 0L
for (s in seq_len(NU)) if (comp[s] == 0L) { nc <- nc + 1L
  q <- s; comp[s] <- nc
  while (length(q)) { x <- q[1]; q <- q[-1]
    nb <- adj[[x]][comp[adj[[x]]] == 0L]
    comp[nb] <- nc; q <- c(q, nb) } }
big <- which.max(tabulate(comp)); NBIG <- sum(comp == big)
cat(sprintf("連結成分 %d 個。最大 %d (%.0f%%)\n", nc, NBIG, 100*NBIG/NU))

## 大きさ n の連結部分グラフを無作為に
rand_conn <- function(n) {
  repeat {
    st <- sample(which(comp == big), 1L)
    S <- st; fr <- adj[[st]]
    while (length(S) < n && length(fr)) {
      x <- fr[sample.int(length(fr), 1L)]
      S <- c(S, x); fr <- setdiff(unique(c(fr, adj[[x]])), S) }
    if (length(S) == n) return(S) } }

###############################################################################
## 2. 戦略
###############################################################################
S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); ns <- lengths(strat); NSTR <- length(strat)
sizes <- sort(unique(ns))
cat(sprintf("戦略 %d 件 / プール %d / 大きさ %d 種\n", NSTR, length(POOL), length(sizes)))

## 戦略はどれだけ連結しているか
lcc <- function(ix) {
  sub <- setNames(seq_along(ix), as.character(ix)); seen <- rep(FALSE, length(ix)); best <- 0L
  for (s in seq_along(ix)) if (!seen[s]) { q <- s; seen[s] <- TRUE; sz <- 0L
    while (length(q)) { x <- q[1]; q <- q[-1]; sz <- sz + 1L
      nb <- sub[as.character(intersect(adj[[ix[x]]], ix))]
      nb <- nb[!seen[nb]]; seen[nb] <- TRUE; q <- c(q, nb) }
    best <- max(best, sz) }
  best / length(ix) }
## 主張 1: 戦略は連結しているか。FBA は連結性を保証しないので、これ自体が
## MetNetComp についての独立した主張になる。プール無作為も並べる
## （252 遺伝子のプールが小さく繋がっているだけ、という説明を潰すため）。
lcc_s <- vapply(strat, lcc, 0)
lcc_r <- vapply(ns, function(n) lcc(sample.int(NU, n)), 0)
lcc_p <- vapply(ns, function(n) lcc(sample(POOL, n)), 0)
lcc_c <- vapply(ns, function(n) lcc(rand_conn(n)), 0)
cat("\n========== 主張 1: 戦略は連結しているか ==========\n")
cat(sprintf("%-14s %10s %12s %12s\n", "", "最大成分", "完全連結", "孤立点なし"))
iso <- function(ixs) mean(vapply(ixs, function(ix)
         all(vapply(ix, function(k) length(intersect(adj[[k]], ix)) > 0L, TRUE)), TRUE))
sets_r <- lapply(ns, function(n) sample.int(NU, n))
sets_p <- lapply(ns, function(n) sample(POOL, n))
sets_c <- lapply(ns, rand_conn)
for (z in list(list("戦略", lcc_s, strat), list("プール無作為", lcc_p, sets_p),
               list("母集団無作為", lcc_r, sets_r), list("連結無作為", lcc_c, sets_c)))
  cat(sprintf("%-14s %10.3f %11.0f%% %11.0f%%\n", z[[1]], median(z[[2]]),
              100*mean(z[[2]] == 1), 100*iso(z[[3]])))
cat(sprintf("\nWilcoxon (戦略 > プール無作為)   p = %s\n",
            format.pval(wilcox.test(lcc_s, lcc_p, alternative="greater")$p.value, digits=3)))
cat(sprintf("Wilcoxon (戦略 > 母集団無作為) p = %s\n",
            format.pval(wilcox.test(lcc_s, lcc_r, alternative="greater")$p.value, digits=3)))
cat("FBA は削除遺伝子の連結性を保証しない。戦略が無作為より連結していれば、\n")
cat("それは次の coherence の結果とは独立に成り立つ MetNetComp の性質である。\n")

###############################################################################
## 3. coherence（成分 2:3 と打ち切りなし）
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

OUT <- list()
for (sp in c("c23", "full")) {
  Y <- if (sp == "c23") A[2:3, , drop=FALSE] else P
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  ncl <- list()
  for (n in sizes) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); ncl[[as.character(n)]] <- v }
  pct <- function(ix) mean(ncl[[as.character(length(ix))]] < coh(ix))
  pa <- vapply(strat, pct, 0)                                   # 戦略
  pb <- vapply(ns, function(n) pct(sample(POOL, n)), 0)         # プール無作為
  pcn <- vapply(ns, function(n) pct(rand_conn(n)), 0)           # 連結無作為

  cat(sprintf("\n========== %s ==========\n", sp))
  f <- function(x, lab) cat(sprintf("  %-16s 中央値 %.3f  0.5超 %4.1f%%\n",
                                    lab, median(x), 100*mean(x>.5)))
  f(pa, "戦略"); f(pcn, "連結無作為"); f(pb, "プール無作為")
  cat(sprintf("  戦略 - 連結無作為 = %+.3f   Wilcoxon p = %s\n",
              median(pa)-median(pcn),
              format.pval(wilcox.test(pa, pcn, alternative="greater")$p.value, digits=3)))
  cat(sprintf("  戦略 - プール無作為 = %+.3f   Wilcoxon p = %s\n",
              median(pa)-median(pb),
              format.pval(wilcox.test(pa, pb, alternative="greater")$p.value, digits=3)))
  ## 大きさ別
  cat(sprintf("\n  %8s %6s %9s %9s %9s\n", "大きさ","件数","戦略","連結","差"))
  for (l in list(c(5,10),c(11,20),c(21,30),c(31,50),c(51,999))) {
    i <- which(ns >= l[1] & ns <= l[2]); if (!length(i)) next
    cat(sprintf("  %3d-%4d %6d %9.3f %9.3f %+9.3f\n", l[1], l[2], length(i),
                median(pa[i]), median(pcn[i]), median(pa[i])-median(pcn[i]))) }
  OUT[[sp]] <- data.table(space=sp, target=U$target_id, n=ns, lcc=lcc_s,
                          pct_strategy=pa, pct_connected=pcn, pct_pool=pb)
  if (sp == "c23") PA23 <<- pa
}

###############################################################################
## 4. 「連結」の中身 — 星形か鎖形か
###############################################################################
## 隣接連結(2)と同一フラックス経路(3)は別物である。コリスミ酸族は chorismate を
## 共有するので (2) の意味では完全に連結だが、分岐点から別々の枝へ散るので (3)
## ではなく、実際に分位 0.005-0.03 と逆向きに出た。区別は星形/鎖形で測れる。
##   星度   = 一つの代謝物で説明される辺の割合の最大値（星形なら 1 に近い）
##   直径   = 最大連結成分の最長最短路（星形なら 2、鎖形なら長い）
shape <- function(ix) {
  ms <- unique(unlist(g2m[ix]))
  pr <- list(); best <- 0L; E <- new.env(hash=TRUE, parent=emptyenv())
  for (m in ms) {
    v <- intersect(m2g[[m]], ix); if (length(v) < 2L) next
    cnt <- 0L
    for (a in seq_along(v)) for (b in seq_len(a-1L)) {
      key <- paste0(min(v[a],v[b]), "_", max(v[a],v[b]))
      assign(key, TRUE, envir = E); cnt <- cnt + 1L }
    best <- max(best, cnt) }
  ne <- length(ls(E)); if (!ne) return(c(NA_real_, NA_real_, 0))
  ## 直径（最大連結成分内）
  sub <- setNames(seq_along(ix), as.character(ix))
  nbr <- lapply(ix, function(k) unname(sub[as.character(intersect(adj[[k]], ix))]))
  dia <- 0L
  for (s in seq_along(ix)) {
    d <- rep(NA_integer_, length(ix)); d[s] <- 0L; q <- s
    while (length(q)) { x <- q[1]; q <- q[-1]
      for (y in nbr[[x]]) if (is.na(d[y])) { d[y] <- d[x] + 1L; q <- c(q, y) } }
    dia <- max(dia, max(d, na.rm = TRUE)) }
  c(min(1, best/ne), dia, ne) }

cat("\n========== 「連結」の中身: 星形か鎖形か ==========\n")
SH <- t(vapply(strat, shape, numeric(3)))
SHc <- t(vapply(sets_c, shape, numeric(3)))
colnames(SH) <- colnames(SHc) <- c("star","diam","nedge")
cat(sprintf("%-14s %10s %10s %10s\n", "", "星度", "直径", "辺数"))
cat(sprintf("%-14s %10.3f %10.1f %10.0f\n", "戦略",
            median(SH[,1],na.rm=TRUE), median(SH[,2],na.rm=TRUE), median(SH[,3])))
cat(sprintf("%-14s %10.3f %10.1f %10.0f\n", "連結無作為",
            median(SHc[,1],na.rm=TRUE), median(SHc[,2],na.rm=TRUE), median(SHc[,3])))

CHOR <- c("2dmmq8_c","23dhbzs_c","23ddhb_c","chor_c","phe__L_c","phe__L_e","3psme_c")
ic <- U$target_id %in% CHOR
if (sum(ic) >= 3) {
  cat(sprintf("\nコリスミ酸族 %d 件: 星度 %.3f / 直径 %.1f（その他 %.3f / %.1f）\n",
              sum(ic), median(SH[ic,1],na.rm=TRUE), median(SH[ic,2],na.rm=TRUE),
              median(SH[!ic,1],na.rm=TRUE), median(SH[!ic,2],na.rm=TRUE)))
  cat(sprintf("Wilcoxon（コリスミ酸族の星度 > その他）p = %s\n",
              format.pval(wilcox.test(SH[ic,1], SH[!ic,1],
                                      alternative="greater")$p.value, digits=3))) }

cat("\n-- 予測の検定（成分 2:3 の分位との Spearman）--\n")
for (v in c("star","diam","nedge")) {
  ct <- suppressWarnings(cor.test(SH[,v], PA23, method="spearman"))
  cat(sprintf("  %-6s rho = %+.3f  p = %s\n", v, ct$estimate,
              format.pval(ct$p.value, digits=3))) }
cat("  予測: star は負、diam は正。当たれば「連結」を測れる量に置き換えられる。\n")
OUT <- lapply(OUT, function(d) { d[, `:=`(star=SH[,1], diam=SH[,2], nedge=SH[,3])]; d })
fwrite(rbindlist(OUT), "connectivity_control.csv")

cat("\nconnectivity_control.csv を書きました。\n")
cat("\n読み方（pass/fail ではなく、二つの独立な主張への分解）:\n")
cat("  主張1 戦略 > 無作為（連結性）  FBA は連結性を保証しないので、\n")
cat("        成り立てばそれだけで MetNetComp についての結果である。\n")
cat("  主張2 戦略 > 連結無作為（まとまり）成り立てば連結性を超えた選択がある。\n")
cat("  1 のみ成立 -> 「戦略は連結部分ネットワークであり、連結部分ネットワークは\n")
cat("                代謝物応答がまとまる」。前半は MetNetComp、後半は代謝の\n")
cat("                性質で、どちらも独立した主張。後半は coherence 統計量の\n")
cat("                妥当性確認にもなる（隣接酵素の欠損は似た変化を起こす）。\n")
cat("  1 も不成立 -> まとまりは連結性とは別の何かから来ている。その場合は\n")
cat("                何から来ているかを別途探す。\n")
