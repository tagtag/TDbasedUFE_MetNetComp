###############################################################################
## まとまりは「効果の大きい遺伝子を選んでいる」だけで説明がつくか
##
## 交絡:
##   coh(S) = ||mean p||^2 / ((1/n) sum ||p_k||^2)
##   プロファイルがほぼ雑音の遺伝子（||p_k|| が小さい）が混ざると、分子の平均を
##   薄めつつ分母には効くので coh は下がる。逆に効果の大きい遺伝子ばかり集めた
##   集合は、中身が何であれ coh が上がる。
##   MetNetComp は成長共役に効く遺伝子を選んでいるので、単に表現型の大きい
##   遺伝子を選んでいるだけかもしれない。これまでの帰無は大きさだけ揃えていて、
##   ノルムを揃えていなかった。
##
## 対照:
##   母集団を ||p_k|| の十分位に層別し、戦略と同じ層構成で無作為抽出する。
##     戦略 > ノルム一致無作為 -> 内容に情報がある
##     戦略 = ノルム一致無作為 -> 効果の大きさだけで説明がつく
##
## あわせて:
##   - 戦略の遺伝子のノルムが母集団よりどれだけ大きいか（それ自体が知見）
##   - フラックス共役の代理指標: 反応数の少ない「線形」代謝物でだけ繋いだ
##     グラフ。そこで連結なら定常状態でフラックスが連動せざるを得ない。
##     大きさを統制した偏相関で見る（前回は統制せず外した）。
##
## 出力: norm_matched.csv
##
## Rscript norm_matched.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(12)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; NQ <- 10L; KLIN <- c(2L, 3L, 4L)
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
pcor <- function(x, y, z) {   # 偏 Spearman（z を統制）
  ok <- !is.na(x) & !is.na(y) & !is.na(z); x<-rank(x[ok]); y<-rank(y[ok]); z<-rank(z[ok])
  rxz <- resid(lm(x ~ z)); ryz <- resid(lm(y ~ z))
  ct <- cor.test(rxz, ryz); c(ct$estimate, ct$p.value) }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; NI <- nrow(H$U1); NS <- length(strain)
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

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
## 設計 (b): _c のみ x 大域除去（遺伝子側の検定ではこれが正しい）
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
ns <- lengths(strat); NSTR <- length(strat); sizes <- sort(unique(ns))
cat(sprintf("母集団 %d / 戦略 %d 件\n", NU, NSTR))

###############################################################################
## 1. プロファイルとノルム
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
## 2. 表現ごとに、ノルム一致帰無で測り直す
###############################################################################
OUT <- list(); PCT <- list()
for (sp in c("c23", "full")) {
  Y <- if (sp == "c23") A[2:3, , drop=FALSE] else P
  G <- crossprod(Y); dg <- diag(G)          # dg[k] = ||p_k||^2
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  nrm <- sqrt(dg)
  q <- cut(rank(nrm, ties.method="first"), breaks = NQ, labels = FALSE)
  byq <- split(seq_len(NU), q)

  cat(sprintf("\n========== %s ==========\n", sp))
  ## 梯子の第1段: 戦略の遺伝子は表現型が大きいか。
  ## FBA は「代謝物表現型の大きい遺伝子を選べ」とは言っていないので、
  ## これが成り立つこと自体が MetNetComp についての非自明な主張である。
  gset <- unique(unlist(strat))
  cat("-- 第1段: 戦略の遺伝子は表現型が大きいか --\n")
  cat(sprintf("  ノルム中央値: 母集団 %.3g / 戦略の遺伝子 %.3g （比 %.2f）\n",
              median(nrm), median(nrm[gset]), median(nrm[gset])/median(nrm)))
  cat(sprintf("  Wilcoxon（戦略の遺伝子 > その他）p = %s\n",
              format.pval(wilcox.test(nrm[gset], nrm[-gset],
                                      alternative="greater")$p.value, digits=3)))
  ## 集合単位でも（遺伝子の重みを揃える）
  sn  <- vapply(strat, function(ix) median(nrm[ix]), 0)
  snr <- vapply(ns, function(n) median(nrm[sample.int(NU, n)]), 0)
  cat(sprintf("  集合単位: 戦略 %.3g / 大きさ一致無作為 %.3g  Wilcoxon p = %s\n",
              median(sn), median(snr),
              format.pval(wilcox.test(sn, snr, alternative="greater")$p.value, digits=3)))
  tq <- table(factor(q[unlist(strat)], levels=seq_len(NQ)))
  cat("  十分位分布（一様なら各 10%）:\n    ")
  cat(sprintf("%.0f%% ", 100*tq/sum(tq)), "\n")

  ## 層構成を保った無作為抽出
  draw_matched <- function(ix) {
    qq <- q[ix]
    unlist(lapply(split(qq, qq), function(v) sample(byq[[as.character(v[1])]], length(v))))
  }
  ncl <- list()
  for (n in sizes) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); ncl[[as.character(n)]] <- v }
  pct <- function(ix) mean(ncl[[as.character(length(ix))]] < coh(ix))

  pa <- vapply(strat, pct, 0)
  ## ノルム一致帰無は集合ごとに作る（層構成が集合依存のため）
  pm <- numeric(NSTR); cm <- numeric(NSTR)
  for (i in seq_len(NSTR)) {
    v <- replicate(200L, coh(draw_matched(strat[[i]])))
    cm[i] <- median(v); pm[i] <- mean(v < coh(strat[[i]])) }
  ## 観測側を置き換える形のノルム対照。
  ## 他の対照（プール無作為・連結無作為・経路）はいずれも
  ## 「別の集合を母集団の帰無で測る」形なので、ノルムも同じ形を用意する。
  ## 既存の pm は「戦略をノルム一致帰無で測る」形で、量の意味が違う。
  pn <- vapply(strat, function(ix) pct(draw_matched(ix)), 0)

  cat(sprintf("\n  戦略の分位（大きさのみ一致）   中央値 %.3f  0.5超 %.0f%%\n",
              median(pa), 100*mean(pa>.5)))
  cat(sprintf("  ノルム一致集合の分位           中央値 %.3f  0.5超 %.0f%%\n",
              median(pn), 100*mean(pn>.5)))
  cat(sprintf("    （観測側を置き換える形。プール無作為・連結無作為と同じ量）\n"))
  cat(sprintf("  戦略をノルム一致帰無で測った分位 中央値 %.3f  0.5超 %.0f%%  符号検定 p = %s\n",
              median(pm), 100*mean(pm>.5),
              format.pval(binom.test(sum(pm>.5), NSTR, alternative="greater")$p.value, digits=3)))
  cat(sprintf("  大きさ別:\n"))
  for (l in list(c(5,10),c(11,20),c(21,30),c(31,50),c(51,999))) {
    i <- which(ns >= l[1] & ns <= l[2]); if (!length(i)) next
    cat(sprintf("    %3d-%4d %5d 件  大きさのみ %.3f  ノルム一致 %.3f\n",
                l[1], l[2], length(i), median(pa[i]), median(pm[i]))) }
  OUT[[sp]] <- data.table(space=sp, target=U$target_id, n=ns,
                          pct_size=pa, pct_norm=pm, pct_norm_set=pn,
                          coh=vapply(strat, coh, 0))
  PCT[[sp]] <- pm
}

###############################################################################
## 3. フラックス共役の代理 — 反応数の少ない代謝物でだけ繋ぐ
###############################################################################
mcount <- table(unlist(rxm))
g2mall <- lapply(seq_len(NU), function(k) unique(unlist(rxm[g2r[[ub[k]]]])))
cat("\n========== フラックス共役の代理 ==========\n")
cat("反応数の少ない代謝物は、定常状態でその生産と消費が連動せざるを得ない。\n")
LINK <- matrix(NA_real_, NSTR, length(KLIN))
for (j in seq_along(KLIN)) {
  K <- KLIN[j]
  lin <- names(mcount)[mcount <= K]
  m2g <- list()
  for (k in seq_len(NU)) for (m in intersect(g2mall[[k]], lin)) m2g[[m]] <- c(m2g[[m]], k)
  m2g <- m2g[lengths(m2g) >= 2L]
  LINK[, j] <- vapply(strat, function(ix) {
    e <- 0L
    for (m in names(m2g)) { v <- intersect(m2g[[m]], ix)
      if (length(v) >= 2L) e <- e + length(v)*(length(v)-1L)/2L }
    2*e / (length(ix)*(length(ix)-1L)) }, 0)
  cat(sprintf("  反応数<=%d の代謝物 %d 個: 戦略の連結辺密度 中央値 %.4f（0 の割合 %.0f%%）\n",
              K, length(lin), median(LINK[,j]), 100*mean(LINK[,j] == 0)))
}
cat("\n-- 大きさを統制した偏 Spearman（ノルム一致分位との相関）--\n")
for (j in seq_along(KLIN)) for (sp in c("c23","full")) {
  r <- pcor(LINK[,j], PCT[[sp]], ns)
  cat(sprintf("  K<=%d  %-5s  rho = %+.3f  p = %s\n", KLIN[j], sp, r[1],
              format.pval(r[2], digits=3))) }

D <- rbindlist(OUT)
nrep <- nrow(D) / NSTR          # 表現の数だけ各戦略が繰り返されている
D[, `:=`(link2 = rep(LINK[,1], nrep), link3 = rep(LINK[,2], nrep),
         link4 = rep(LINK[,3], nrep))]
fwrite(D, "norm_matched.csv")
cat("\nnorm_matched.csv を書きました。\n")
cat("\n読み方（関門ではなく梯子。どの段で止まってもその段までが結果）:\n")
cat("  第1段 戦略の遺伝子は母集団より表現型が大きい\n")
cat("        FBA は「表現型の大きい遺伝子を選べ」と言っていない。成り立てば\n")
cat("        それ自体が MetNetComp についての非自明な主張である。\n")
cat("  第2段 戦略は無作為より連結している（connectivity_control.R で成立）\n")
cat("        FBA は連結性も保証しない。独立した主張。\n")
cat("  第3段 ノルムを揃えてもなおまとまっている\n")
cat("        成り立てば、まとまりは「効果の大きさ」でも「連結性」でも\n")
cat("        説明できず、MetNetComp の選択そのものに情報があることになる。\n")
cat("  第3段が不成立でも第1段・第2段は残る。その場合の主張は\n")
cat("  「FBA による成長共役戦略の選択は、代謝物表現型の大きい、互いに連結した\n")
cat("   遺伝子群に着地する」であり、これも公開データだけで示せる結果である。\n")
