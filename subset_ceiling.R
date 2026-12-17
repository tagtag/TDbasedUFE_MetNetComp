###############################################################################
## 「部分集合は親より分位が下がる」は天井効果か（2026-12-17）
##
## 経緯:
##   subset_decoys.R で、極小戦略から遺伝子を 1 個抜くと、分位が親より高くなるのは
##   39% だった（中央値 -0.006、p < 2e-16、n = 22,881）。方向は「抜くと下がる」。
##
##   しかし分位は 1 で頭打ちになる。親の分位の中央値は 0.930 で、上には 0.07 しか
##   余地がないのに下には 0.93 ある。帰無分布の上端では分位の変換が圧縮されるので、
##   まとまりが左右対称にゆらいでも、分位に直すと下向きに偏る。
##   つまり「分位 0.93 付近の集合から 1 個抜けば何であれ 39% しか上がらない」
##   可能性がある。それなら戦略に固有の性質ではない。
##
## 対照:
##   945 戦略のそれぞれについて、同じ大きさで分位も同じくらい（±TOL）の
##   無作為な集合を引き、同じように 1 個抜いて同じ統計を取る。
##   無作為な集合の分位は構成上一様なので、1/(2*TOL) 回ほど引けば一つ当たる。
##
## 読み方:
##   対照も 39% 前後 -> 天井効果。戦略に固有ではない。
##   対照が 50% 前後 -> 戦略の 39% は本物。
##
## 戦略と対照を同じ実行の中で測るので、帰無も乱数も共通になる。
##
## 出力: subset_ceiling.csv
##
## Rscript subset_ceiling.R            （本番）
## Rscript subset_ceiling.R --selftest （合成データで経路を確かめる。投げる前に必ず）
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(31)

SELFTEST <- "--selftest" %in% commandArgs(trailingOnly = TRUE)
R1   <- if (SELFTEST) 200L else 4000L
TOL  <- 0.02        # 分位をこの範囲で合わせる
TRY  <- 600L        # 合う集合を引くまでの最大回数
BLK  <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
say <- function(...) cat(sprintf(...))

###############################################################################
## 0. 材料（subset_decoys.R と同じ）
###############################################################################
if (SELFTEST) {
  NU <- 60L; NI <- 12L
  ub <- sprintf("b%04d", seq_len(NU))
  Pf <- matrix(rnorm(NI*NU), NI, NU)
  GG <- list(c23 = crossprod(Pf[1:2, , drop = FALSE]), full = crossprod(Pf))
  POOL0 <- sort(sample.int(NU, 20L))
  strat <- unique(lapply(1:12, function(i) sort(sample(POOL0, sample(6:9, 1)))))
  NSTR <- length(strat); POOL <- sort(unique(unlist(strat)))
  db_key <- vapply(strat, function(ix) paste(sort(unique(ub[ix])), collapse = " "), "")
  say("自己診断: 母集団 %d / プール %d / 戦略 %d 件\n", NU, length(POOL), NSTR)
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
  univ <- which(!is.na(strain2b) & (strain2b %in% names(g2s)))
  NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ]); ub <- strain2b[univ]

  S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
  gb <- strsplit(S0$genes_b, " ")
  measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
  S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
  S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse = " "), "")]
  U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
  strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
  strat <- strat[vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)]
  NSTR <- length(strat); POOL <- sort(unique(unlist(strat)))
  db_key <- unique(vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""))
  say("母集団 %d / 戦略 %d 件 / プール %d\n", NU, NSTR, length(POOL))
  stopifnot(NSTR == 945L, length(POOL) == 245L, NU == 1338L)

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

###############################################################################
## 1. 一つの表現・一つの帰無について、戦略と対照を測る
###############################################################################
OUT <- list()
for (lab in c("c23", "full")) {
  G <- GG[[lab]]; dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix, ix]) / (n * sum(dg[ix])) }

  sizes <- sort(unique(c(lengths(strat), lengths(strat) - 1L)))
  sizes <- sizes[sizes >= 2L]
  say("\n[%s] 帰無を %d 種の大きさについて %d 回ずつ...\n", lab, length(sizes), R1)
  NUL <- list(univ = list(), pool = list())
  for (n in sizes) {
    vu <- vp <- numeric(R1)
    for (r in seq_len(R1)) { vu[r] <- coh(sample.int(NU, n))
                             vp[r] <- coh(sample(POOL, n)) }
    NUL$univ[[as.character(n)]] <- sort(vu); NUL$pool[[as.character(n)]] <- sort(vp) }

  for (sp in c("univ", "pool")) {
    nl  <- NUL[[sp]]
    pct <- function(ix) mean(nl[[as.character(length(ix))]] < coh(ix))
    draw <- function(n) if (sp == "pool") sample(POOL, n) else sample.int(NU, n)

    ## 一つの集合について、1 個抜いた全通りと親の分位を比べる
    arm <- function(ix, q) {
      n <- length(ix)
      subs <- lapply(seq_len(n), function(j) ix[-j])
      kk <- vapply(subs, function(z) paste(sort(unique(ub[z])), collapse = " "), "")
      keep <- !(kk %in% db_key)                 # 別の標的の戦略だったものは偽物でない
      if (!any(keep)) return(NULL)
      v <- vapply(subs[keep], pct, 0)
      data.table(n_sub = n - 1L, pct_parent = q, pct_sub = v) }

    say("[%s/%s] 戦略 %d 件を処理中...\n", lab, sp, NSTR)
    qs <- vapply(strat, pct, 0)
    ST <- rbindlist(lapply(seq_len(NSTR), function(i) arm(strat[[i]], qs[i])))

    say("[%s/%s] 分位を合わせた対照を探しています（±%.2f、最大 %d 回）...\n",
        lab, sp, TOL, TRY)
    miss <- 0L
    CT <- rbindlist(lapply(seq_len(NSTR), function(i) {
      n <- length(strat[[i]]); q <- qs[i]
      for (t in seq_len(TRY)) {
        ix <- draw(n); p <- pct(ix)
        if (abs(p - q) <= TOL) return(arm(sort(ix), p)) }
      miss <<- miss + 1L; NULL }))
    if (miss) say("[%s/%s] 分位を合わせられなかった戦略 %d 件\n", lab, sp, miss)

    ST[, `:=`(rank = lab, null = sp, arm = "戦略")]
    CT[, `:=`(rank = lab, null = sp, arm = "対照")]
    OUT[[length(OUT)+1L]] <- rbind(ST, CT)
  }
}
D <- rbindlist(OUT)

###############################################################################
## 2. 読み出し
###############################################################################
say("\n========== 1 個抜いたときの分位の変化 ==========\n")
say("対照も戦略と同じ割合なら天井効果。対照が 50%% 前後なら戦略の低下は本物。\n")
say("%-6s %-6s %-6s %8s %10s %12s %12s %10s\n",
    "表現", "帰無", "群", "件数", "親の分位", "親より高い", "分位差の中央", "符号検定 p")
for (lab in c("c23", "full")) for (sp in c("univ", "pool")) for (a in c("戦略", "対照")) {
  Z <- D[rank == lab & null == sp & arm == a]
  if (!nrow(Z)) next
  hi <- Z[, sum(pct_sub > pct_parent)]; ne <- Z[, sum(pct_sub != pct_parent)]
  pv <- if (ne > 0) binom.test(hi, ne)$p.value else NA_real_
  say("%-6s %-6s %-6s %8d %10.3f %11.0f%% %+12.4f %10s\n", lab, sp, a, nrow(Z),
      median(Z$pct_parent), 100*hi/ne, median(Z$pct_sub - Z$pct_parent),
      format.pval(pv, digits = 2)) }

say("\n========== 戦略と対照の差（成分 2-3）==========\n")
for (sp in c("univ", "pool")) {
  s <- D[rank == "c23" & null == sp & arm == "戦略"]
  c0 <- D[rank == "c23" & null == sp & arm == "対照"]
  if (!nrow(s) || !nrow(c0)) next
  ds <- s[, pct_sub - pct_parent]; dc <- c0[, pct_sub - pct_parent]
  w <- wilcox.test(ds, dc)$p.value
  say("%-6s 戦略 %+.4f / 対照 %+.4f / 差 %+.4f  Wilcoxon p = %s\n", sp,
      median(ds), median(dc), median(ds) - median(dc), format.pval(w, digits = 2)) }

fwrite(D, if (SELFTEST) "selftest_subset_ceiling.csv" else "subset_ceiling.csv")
say("\n%ssubset_ceiling.csv を書きました。\n", if (SELFTEST) "selftest_" else "")
