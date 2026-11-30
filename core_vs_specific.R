###############################################################################
## 戦略の揃いは「中核」の揃いに還元されるか
##
## 緊張（指摘されて初めて認めた）:
##   1 戦略の遺伝子群は揃っている（p < 2e-16。ノルム・連結性・プールを統制しても）
##   2 その揃いは標的について何の情報も持たない（p = 0.67〜0.91）
##   3 しかし戦略は標的のためにしか存在しない
##   この三つは同時に成り立たないはずである。「両立する」と二度書いたが、
##   両立を説明したのではなく二つの否定を並べただけだった。
##
##   原論文（Fuhrer 2017）が揃いを示したのは既知の経路・モジュールであり、
##   あれは指標が既知の生物学を再現するという妥当性確認である。戦略はモジュール
##   ではないので、揃いの意味は別に説明が要る。原論文の援用は誤った類推だった。
##
## 決着させる問い:
##   戦略の遺伝子には、多数の戦略に共有される中核と、その戦略に固有の部分が
##   ある。945 戦略が 245 遺伝子から作られ、109 の遺伝子集合が複数標的に
##   またがる（最多 24 標的）以上、中核は大きいはずである。
##
##     中核を除いたとき、残りの戦略固有の遺伝子はまだ揃っているか。
##
##     揃っている   -> 戦略ごとの構造が実在する。緊張は本物であり、
##                     エピスタシスで説明する必要がある。
##     揃っていない -> 「戦略が揃っている」は「中核が揃っている」に還元される。
##                     緊張は解消し、同時に本線の主張は大幅に弱まる。
##
## 測り方:
##   遺伝子 g の出現率 f(g) = g を含む戦略の割合。閾値 t で中核と固有に分ける。
##     core(t)     = { g : f(g) >= t }
##     specific(t) = { g : f(g) <  t }
##   各戦略について S ∩ specific(t) の coherence を測る。帰無は同じ大きさで
##   specific(t) から引いた無作為集合（母集団を揃える。ここを 1,338 にすると
##   「固有遺伝子は珍しい遺伝子だから」で差が出てしまう）。
##   対照として S ∩ core(t) も測る。
##
##   t を掃引し、固有部分が何個残るかと分位を並べる。
##
## 出力: core_vs_specific.csv
##
## Rscript core_vs_specific.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(20)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; MINLEFT <- 5L
TH <- c(0.50, 0.30, 0.20, 0.10, 0.05, 0.02)   # 中核の閾値（出現率）
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料（設計 (b): _c のみ x 大域除去）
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

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); ns <- lengths(strat); NSTR <- length(strat)
cat(sprintf("戦略 %d / プール %d / 母集団 %d\n", NSTR, length(POOL), NU))

###############################################################################
## 1. 出現率
###############################################################################
cnt <- tabulate(unlist(strat), nbins = NU)
frq <- cnt / NSTR
cat("\n========== 遺伝子の出現率 ==========\n")
cat(sprintf("プール %d 遺伝子の出現率: 中央値 %.3f / 最大 %.3f\n",
            length(POOL), median(frq[POOL]), max(frq)))
cat(sprintf("%8s %10s %12s\n", "閾値", "中核の数", "固有の数"))
for (t in TH) cat(sprintf("%8.2f %10d %12d\n", t, sum(frq >= t & cnt > 0),
                          sum(frq < t & cnt > 0)))
cat("\n戦略あたりの内訳:\n")
cat(sprintf("%8s %12s %12s %14s\n", "閾値", "中核の中央値", "固有の中央値", "固有>=5 の戦略"))
for (t in TH) {
  nc <- vapply(strat, function(ix) sum(frq[ix] >= t), 0)
  nsp <- ns - nc
  cat(sprintf("%8.2f %12.0f %12.0f %13.0f%%\n", t, median(nc), median(nsp),
              100*mean(nsp >= MINLEFT))) }

###############################################################################
## 2. 中核を除いて測り直す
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
  cat(sprintf("\n========== %s ==========\n", sp))
  cat(sprintf("%8s %7s %10s %10s %10s %12s\n",
              "閾値", "件数", "固有部分", "帰無", "差", "符号検定 p"))

  ## 参考: 全体（中核を除かない）
  ncl <- list()
  for (n in sort(unique(ns))) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample(POOL, n)); ncl[[as.character(n)]] <- v }
  pa <- vapply(seq_len(NSTR), function(i)
          mean(ncl[[as.character(ns[i])]] < coh(strat[[i]])), 0)
  cat(sprintf("%8s %7d %10.3f %10.3f %+10.3f %12s\n", "(全体)", NSTR, median(pa), 0.5,
              median(pa)-0.5,
              format.pval(binom.test(sum(pa>.5), NSTR, alternative="greater")$p.value,
                          digits=3)))

  for (t in TH) {
    SPEC <- which(frq < t & cnt > 0)
    if (length(SPEC) < 20) { cat(sprintf("%8.2f  固有遺伝子が足りない\n", t)); next }
    sub <- lapply(strat, function(ix) ix[frq[ix] < t])
    keep <- which(lengths(sub) >= MINLEFT)
    if (length(keep) < 20) { cat(sprintf("%8.2f  対象戦略が足りない\n", t)); next }
    sz <- lengths(sub[keep])
    ## 帰無は同じ母集団（固有遺伝子の集合）から引く
    nc2 <- list()
    for (n in sort(unique(sz))) { v <- numeric(R1)
      for (r in seq_len(R1)) v[r] <- coh(sample(SPEC, n)); nc2[[as.character(n)]] <- v }
    ps <- vapply(keep, function(i)
            mean(nc2[[as.character(length(sub[[i]]))]] < coh(sub[[i]])), 0)
    bp <- binom.test(sum(ps > .5), length(ps), alternative = "greater")$p.value
    cat(sprintf("%8.2f %7d %10.3f %10.3f %+10.3f %12s\n", t, length(keep),
                median(ps), 0.5, median(ps)-0.5, format.pval(bp, digits=3)))
    ## 対照: 中核部分
    subc <- lapply(strat, function(ix) ix[frq[ix] >= t])
    kc <- which(lengths(subc) >= MINLEFT)
    pc <- NA_real_
    if (length(kc) >= 20) {
      CORE <- which(frq >= t & cnt > 0)
      nc3 <- list()
      for (n in sort(unique(lengths(subc[kc])))) { v <- numeric(R1)
        for (r in seq_len(R1)) v[r] <- coh(sample(CORE, min(n, length(CORE))))
        nc3[[as.character(n)]] <- v }
      pc <- median(vapply(kc, function(i)
              mean(nc3[[as.character(length(subc[[i]]))]] < coh(subc[[i]])), 0)) }
    OUT[[length(OUT)+1L]] <- data.table(space=sp, th=t, n_spec_gene=length(SPEC),
                                        n_strategy=length(keep),
                                        med_size=median(sz),
                                        pct_specific=median(ps), p=bp,
                                        pct_core=pc)
  }
}
fwrite(rbindlist(OUT), "core_vs_specific.csv")
cat("\ncore_vs_specific.csv を書きました。\n")
cat("\n読み方:\n")
cat("  固有部分の分位が 0.5 から有意に離れる -> 戦略ごとの構造が実在する。\n")
cat("    その場合、揃いが標的の情報を持たないことはエピスタシスで説明する\n")
cat("    必要があり、緊張は本物として残る。\n")
cat("  0.5 付近にとどまる -> 「戦略が揃っている」は「中核が揃っている」に\n")
cat("    還元される。緊張は解消するが、本線の主張は大幅に弱まる。\n")
cat("  帰無は固有遺伝子の集合から引いているので、「固有遺伝子は珍しいから」\n")
cat("  では説明がつかない。\n")
