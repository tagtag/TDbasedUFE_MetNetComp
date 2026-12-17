###############################################################################
## 極小戦略の部分集合を偽物として、まとまりが見分けられるかを測る（2026-12-17）
##
## 田村先生のご指摘:
##   MetNetComp が持つのは極小戦略なので、有効な戦略から遺伝子を一つ以上減らした
##   集合は、定義から成長共役しない。FBA も探索の中間結果も要らず、945 戦略から
##   保証つきの偽物を手元で作れる。
##
## なぜ厳しい試験か:
##   25 遺伝子の戦略から 1 個減らした集合は、本物と 24 遺伝子を共有する。
##   無作為な集合とは比べものにならない。ここで分離できるなら強い結果になる。
##
## 走らせる前の予想（2026-12-17 に記録。結果を見てから解釈を選ばないため）:
##   まとまりは集合のメンバーの向きの揃い方なので、揃った集合から 1 個抜いても
##   残りの揃い方は変わらない。最も揃っていない遺伝子を抜けばむしろ上がる。
##   よって 1 個減らした集合のおよそ半分は親より分位が高くなり、系統的な低下は
##   見られない、と予想する。論文の leave-one-out（群に属する遺伝子は戦略の
##   残りとの cos が +0.576、属さない遺伝子より高い、p = 1.8e-15）とも整合する。
##
## 測るもの:
##   1. 親（戦略）と部分集合の対比較。親より高い割合、分位差の中央値、符号検定。
##   2. 偽物を部分集合にしたときのふるいの採算。
##   3. 部分集合がたまたま別の標的の戦略としてデータベースに載っていないかの照合。
##      載っているものは偽物ではないので除く。
##
## 出力: subset_decoys_pairs.csv, subset_decoys_screen.csv
##
## Rscript subset_decoys.R            （本番）
## Rscript subset_decoys.R --selftest （合成データで経路を確かめる。投げる前に必ず）
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(23)

SELFTEST <- "--selftest" %in% commandArgs(trailingOnly = TRUE)
R1   <- if (SELFTEST) 200L else 4000L
NSAM <- if (SELFTEST) 5L else 20L     # 2 個・3 個減らしは 1 戦略あたりこの件数まで
DROP <- 1:3                            # 減らす遺伝子の数
BLK  <- 500L; MINN <- 5L
RECALL <- c(0.99, 0.95, 0.90, 0.80, 0.50)
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
say <- function(...) cat(sprintf(...))

###############################################################################
## 0. 材料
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
  keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
  strat <- strat[keepS]; U <- U[keepS]
  NSTR <- length(strat); POOL <- sort(unique(unlist(strat)))
  db_key <- unique(vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""))
  say("母集団 %d / 戦略 %d 件 / プール %d / 大きさ %d〜%d（中央値 %d）\n",
      NU, NSTR, length(POOL), min(lengths(strat)), max(lengths(strat)),
      as.integer(median(lengths(strat))))
  say("データベースの相異なる遺伝子集合 %d\n", length(db_key))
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
## 1. 部分集合を作る（表現によらないので一度だけ）
###############################################################################
## 1 個減らしは全通り。2 個・3 個減らしは 1 戦略あたり NSAM 件まで。
say("\n部分集合を作成中...\n")
SUB <- list(); k <- 0L
for (i in seq_len(NSTR)) {
  ix <- strat[[i]]; n <- length(ix)
  for (d in DROP) {
    if (n - d < 2L) next
    combos <- if (d == 1L) lapply(seq_len(n), function(j) ix[-j]) else {
      m <- min(NSAM, choose(n, d))
      unique(lapply(seq_len(m), function(.) sort(ix[-sample.int(n, d)]))) }
    for (cc in combos) { k <- k + 1L
      SUB[[k]] <- list(parent = i, drop = d, ix = sort(cc)) } } }
say("部分集合 %d 件\n", length(SUB))

## データベースに載っているものは偽物ではないので除く
sub_key <- vapply(SUB, function(z) paste(sort(unique(ub[z$ix])), collapse = " "), "")
is_db <- sub_key %in% db_key
say("うちデータベースに載っていたもの %d 件（除外）\n", sum(is_db))
SUB <- SUB[!is_db]
SP <- vapply(SUB, function(z) z$parent, 0L)
SD <- vapply(SUB, function(z) z$drop, 0L)
SN <- vapply(SUB, function(z) length(z$ix), 0L)

###############################################################################
## 2. 表現ごとに測る
###############################################################################
one_rank <- function(lab) {
  G <- GG[[lab]]; dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix, ix]) / (n * sum(dg[ix])) }

  sizes <- sort(unique(c(lengths(strat), SN)))
  sizes <- sizes[sizes >= 2L]
  say("[%s] 帰無を %d 種の大きさについて %d 回ずつ...\n", lab, length(sizes), R1)
  nullU <- nullP <- list()
  for (n in sizes) {
    vu <- vp <- numeric(R1)
    for (r in seq_len(R1)) { vu[r] <- coh(sample.int(NU, n))
                             vp[r] <- coh(sample(POOL, n)) }
    nullU[[as.character(n)]] <- sort(vu); nullP[[as.character(n)]] <- sort(vp) }
  pctU <- function(ix) mean(nullU[[as.character(length(ix))]] < coh(ix))
  pctP <- function(ix) mean(nullP[[as.character(length(ix))]] < coh(ix))

  say("[%s] 親と部分集合の分位を計算中...\n", lab)
  par_u <- vapply(strat, pctU, 0); par_p <- vapply(strat, pctP, 0)
  sub_u <- vapply(SUB, function(z) pctU(z$ix), 0)
  sub_p <- vapply(SUB, function(z) pctP(z$ix), 0)

  PAIR <- data.table(rank = lab, parent = SP, drop = SD, n_sub = SN,
                     pct_univ_parent = par_u[SP], pct_univ_sub = sub_u,
                     pct_pool_parent = par_p[SP], pct_pool_sub = sub_p)

  ## ふるいの採算。本物＝945 戦略、偽物＝部分集合。閾値は分位。
  econ <- rbindlist(lapply(c("univ", "pool"), function(sp) {
    pp <- if (sp == "univ") par_u else par_p
    ss <- if (sp == "univ") sub_u else sub_p
    rbindlist(lapply(c(DROP, 0L), function(d) {        # 0 は 1-3 をまとめたもの
      sel <- if (d == 0L) rep(TRUE, length(ss)) else SD == d
      rbindlist(lapply(RECALL, function(r) {
        thr <- unname(quantile(pp, 1 - r, type = 1))
        a <- mean(ss[sel] > thr)
        data.table(rank = lab, null = sp, drop = d, n_decoy = sum(sel),
                   recall = r, recall_obs = mean(pp > thr), thr_pctile = thr,
                   fpr = a, speedup = if (a > 0) 1/a else NA_real_) })) })) }))
  list(PAIR = PAIR, econ = econ)
}

RES  <- lapply(c("c23", "full"), one_rank); names(RES) <- c("c23", "full")
PAIR <- rbindlist(lapply(RES, `[[`, "PAIR"))
ECON <- rbindlist(lapply(RES, `[[`, "econ"))

###############################################################################
## 3. 読み出し
###############################################################################
say("\n========== 1. 親（戦略）と部分集合の対比較 ==========\n")
say("「親より高い」が 50%% 前後なら、遺伝子を抜いてもまとまりは下がらない。\n")
say("%-6s %-6s %4s %7s %12s %12s %10s\n",
    "表現", "帰無", "削除", "件数", "親より高い", "分位差の中央", "符号検定 p")
for (lab in c("c23", "full")) for (sp in c("univ", "pool")) for (d in DROP) {
  D <- PAIR[rank == lab & drop == d]
  if (!nrow(D)) next
  a <- D[[paste0("pct_", sp, "_sub")]]; b <- D[[paste0("pct_", sp, "_parent")]]
  hi <- sum(a > b); ne <- sum(a != b)
  pv <- if (ne > 0) binom.test(hi, ne)$p.value else NA_real_
  say("%-6s %-6s %4d %7d %11.0f%% %+12.3f %10s\n", lab, sp, d, nrow(D),
      100*hi/ne, median(a - b), format.pval(pv, digits = 2)) }

say("\n========== 2. ふるいの採算（偽物＝極小戦略の部分集合） ==========\n")
say("%-6s %-6s %4s %8s %8s %10s %10s\n",
    "表現", "帰無", "削除", "残す割合", "実際", "偽陽性率", "加速率")
for (i in seq_len(nrow(ECON))) { r <- ECON[i]
  say("%-6s %-6s %4s %7.0f%% %7.0f%% %9.1f%% %9s\n", r$rank, r$null,
      if (r$drop == 0L) "1-3" else as.character(r$drop),
      100*r$recall, 100*r$recall_obs, 100*r$fpr,
      if (is.na(r$speedup)) ">4000 倍" else sprintf("%.1f 倍", r$speedup)) }

say("\n========== 3. 参考：親の分位と部分集合の分位の分布 ==========\n")
for (lab in c("c23", "full")) {
  D <- PAIR[rank == lab & drop == 1L]
  say("[%s] 親 中央値 %.3f / 1 個減らし 中央値 %.3f（プール帰無）\n", lab,
      median(D$pct_pool_parent), median(D$pct_pool_sub)) }

fwrite(PAIR, if (SELFTEST) "selftest_subset_decoys_pairs.csv" else "subset_decoys_pairs.csv")
fwrite(ECON, if (SELFTEST) "selftest_subset_decoys_screen.csv" else "subset_decoys_screen.csv")
say("\n%ssubset_decoys_{pairs,screen}.csv を書きました。\n", if (SELFTEST) "selftest_" else "")

say("\n========== 読み方 ==========\n")
say("「親より高い」が 50%% 前後で、分位差の中央値が 0 付近なら、予想どおり。\n")
say("まとまりは成長共役の有無を見分けない、ということになる。\n")
say("「親より高い」が明確に 50%% を下回り、採算の加速率が大きければ、予想が外れ、\n")
say("まとまりは探索のふるいとして使える。\n")
