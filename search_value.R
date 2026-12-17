###############################################################################
## コヒーレンスは戦略の探索に使えるか（2026-12-17）
##
## 問い（田村先生）:
##   論文が示したのは P(まとまりが高い | 戦略) である。探索に使いたいのは逆向きの
##   P(戦略 | まとまりが高い)。「まとまりの高い遺伝子を集めたら戦略の候補になって
##   いる」なら、FBA を呼ぶ前にふるいにかけて探索を速くできる。
##
## ここで答えられること / 答えられないこと:
##   答えられる  ふるいの採算。分位はそのまま偽陽性率なので、「真の戦略の r 割を
##               残すには偽物の何割を通すことになるか」が既存の量から厳密に出る。
##               その逆数が FBA の呼び出し回数の削減率である。
##   答えられる  まとまりを最大化して組んだ集合が何になるか。戦略と重なるのか、
##               別物（アイソザイム群など）に収束するのか。
##   答えられない ある集合が成長共役するかの判定。これは iML1515 上の FBA が要る。
##               データベースに無いことは「戦略でない」を意味しない（MetNetComp が
##               持つのは 443 標的の極小戦略だけなので、極小でない共役集合や別の
##               標的のものは載っていない）。否定側は田村先生の側の計算になる。
##
## 帰無を二つ使う:
##   母集団無作為  1,338 遺伝子から引く。論文の分位と同じ土俵。
##   プール無作為  戦略が実際に使う 245 遺伝子から引く。探索がすでに候補を
##                 絞った後に相当する、こちらが現実的な土俵である。
##
## 出力: search_value_screen.csv（ふるいの採算）、search_value_greedy.csv（貪欲集合）
##
## Rscript search_value.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(11)

## --selftest で、小さな合成データを材料にして最後まで通す。計算の中身（第 2 節と
## 第 3 節）は本番とまったく同じ経路を通るので、列名や引数の取り違えはここで落ちる。
## 本番を京大化研のキューに投げる前に、必ず手元で一度走らせること。
SELFTEST <- "--selftest" %in% commandArgs(trailingOnly = TRUE)

R1 <- if (SELFTEST) 200L else 4000L
BLK <- 500L; MINN <- 5L
RECALL <- c(0.99, 0.95, 0.90, 0.80, 0.50)   # 真の戦略をこれだけ残したい
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
say <- function(...) cat(sprintf(...))

###############################################################################
## 0. 材料（coherence_same_ground.R と同じ読み方）
###############################################################################
if (SELFTEST) {
  ## 合成材料。大きさだけ本番に似せる（母集団 > プール > 集合）。
  NU <- 60L; NI <- 12L
  ub <- sprintf("b%04d", seq_len(NU))
  g2s <- setNames(lapply(seq_len(NU), function(i) sprintf("sub%d", 1 + i %% 7)), ub)
  Pf <- matrix(rnorm(NI*NU), NI, NU)
  GG <- list(c23 = crossprod(Pf[1:2, , drop = FALSE]), full = crossprod(Pf))
  POOL <- sort(sample.int(NU, 20L))
  strat <- lapply(1:12, function(i) sort(sample(POOL, sample(5:9, 1))))
  strat <- unique(strat); NSTR <- length(strat)
  POOL <- sort(unique(unlist(strat)))
  db_key <- c(vapply(strat, function(ix) paste(sort(unique(ub[ix])), collapse = " "), ""),
              "b0001 b0002 b0003 b0004 b0005")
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
ub   <- strain2b[univ]                      # 母集団の各位置の b 番号
say("母集団 %d 遺伝子\n", NU)

## 945 欠損遺伝子集合（他のスクリプトと同じ選択行）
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
say("戦略 %d 件 / プール %d 遺伝子 / 大きさ %d〜%d（中央値 %d）\n",
    NSTR, length(POOL), min(lengths(strat)), max(lengths(strat)),
    as.integer(median(lengths(strat))))
if (!SELFTEST) stopifnot(NSTR == 945L, length(POOL) == 245L, NU == 1338L)

## データベース全体の遺伝子集合（b 番号の並び）。「組んだ集合が既知の戦略か」の照合用。
db_key <- unique(vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""))
say("データベースの相異なる遺伝子集合 %d\n", length(db_key))

###############################################################################
## 1. 二つの表現のグラム行列
###############################################################################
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
## 2. ある表現について全部やる
###############################################################################
one_rank <- function(lab) {
  G <- GG[[lab]]; dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix, ix]) / (n * sum(dg[ix])) }

  ## -- 2a. 帰無（大きさごと、母集団とプールの二通り）------------------------
  sizes <- sort(unique(lengths(strat)))
  nullU <- nullP <- list()
  for (n in sizes) {
    vu <- vp <- numeric(R1)
    for (r in seq_len(R1)) { vu[r] <- coh(sample.int(NU, n))
                             vp[r] <- coh(sample(POOL, n)) }
    nullU[[as.character(n)]] <- sort(vu); nullP[[as.character(n)]] <- sort(vp) }
  pctU <- function(ix) mean(nullU[[as.character(length(ix))]] < coh(ix))
  pctP <- function(ix) mean(nullP[[as.character(length(ix))]] < coh(ix))

  cs <- vapply(strat, coh, 0)
  ST <- data.table(rank = lab, n = lengths(strat), coh = cs,
                   pct_univ = vapply(strat, pctU, 0),
                   pct_pool = vapply(strat, pctP, 0))

  ## -- 2b. ふるいの採算 ------------------------------------------------------
  ## 分位 q の戦略を通す閾値は、偽物の (1-q) を通す。真の戦略の r 割を残すには
  ## 分位の下から (1-r) 分位点を閾値にすればよく、そのときの偽陽性率は
  ## alpha = 1 - （その分位点）。FBA の呼び出しは 1/alpha に減る。
  econ <- rbindlist(lapply(c("univ", "pool"), function(sp) {
    q <- ST[[paste0("pct_", sp)]]
    rbindlist(lapply(RECALL, function(r) {
      thr <- unname(quantile(q, 1 - r, type = 1))   # この分位を閾値にすると r 割残る
      alpha <- 1 - thr
      ## 帰無は R1 回しか引いていないので、alpha = 0 は「0」ではなく「1/R1 より小」。
      floored <- alpha <= 0
      if (floored) alpha <- 1/R1
      data.table(rank = lab, null = sp, recall = r, recall_obs = mean(q > thr),
                 thr_pctile = thr, fpr = alpha, floored = floored,
                 speedup = 1/alpha) })) }))

  ## -- 2c. 貪欲法でまとまりを最大化する -------------------------------------
  ## 種から始めて、まとまりが最も上がる遺伝子を足していく。入れ子になるので
  ## 一度最大の大きさまで走らせれば、途中の大きさの集合も全部得られる。
  NMAX <- max(sizes)
  greedy <- function(seed, allowed) {
    ix <- seed; sg <- dg[seed]; sd <- dg[seed]
    cs <- G[seed, ]                                  # 現集合と各遺伝子の内積の和
    out <- vector("list", NMAX)
    for (n in 2:NMAX) {
      cand <- setdiff(allowed, ix)
      v <- (sg + 2*cs[cand] + dg[cand]) / (n * (sd + dg[cand]))
      j <- cand[which.max(v)]
      sg <- sg + 2*cs[j] + dg[j]; sd <- sd + dg[j]; cs <- cs + G[j, ]
      ix <- c(ix, j); out[[n]] <- ix }
    out }

  ## 945 戦略との最大 Jaccard（行列積で一度に）
  Bs <- matrix(0, NSTR, NU); for (i in seq_len(NSTR)) Bs[i, strat[[i]]] <- 1
  tBs <- t(Bs); ns <- lengths(strat)
  jaccard_max <- function(sets) {
    Bg <- matrix(0, length(sets), NU)
    for (i in seq_along(sets)) Bg[i, sets[[i]]] <- 1
    inter <- Bg %*% tBs
    uni <- outer(lengths(sets), ns, "+") - inter
    apply(inter/uni, 1, max) }

  ## 注意: data.table() の key= は予約引数なので、集合の並びの列名は gset にする。
  mk <- function(allowed, tag) {
    runs <- lapply(allowed, greedy, allowed = allowed)
    rbindlist(lapply(sizes, function(n) {
      sets <- unique(lapply(runs, function(r) sort(r[[n]])))
      keyb <- vapply(sets, function(ix) paste(sort(unique(ub[ix])), collapse = " "), "")
      dup  <- !duplicated(keyb); sets <- sets[dup]; keyb <- keyb[dup]
      data.table(rank = lab, source = tag, n = n, gset = keyb,
                 coh = vapply(sets, coh, 0),
                 pct_univ = vapply(sets, pctU, 0),
                 pct_pool = vapply(sets, pctP, 0),
                 in_pool = vapply(sets, function(ix) mean(ix %in% POOL), 0),
                 in_db = keyb %in% db_key,
                 jac = jaccard_max(sets),
                 n_sub = vapply(sets, function(ix) length(unique(unlist(g2s[ub[ix]]))), 0L))
    })) }

  GR <- rbind(mk(seq_len(NU), "universe"), mk(POOL, "pool"))
  list(ST = ST, econ = econ, GR = GR)
}

RES <- lapply(c("c23", "full"), one_rank); names(RES) <- c("c23", "full")

###############################################################################
## 3. 読み出し
###############################################################################
ST   <- rbindlist(lapply(RES, `[[`, "ST"))
ECON <- rbindlist(lapply(RES, `[[`, "econ"))
GR   <- rbindlist(lapply(RES, `[[`, "GR"))

say("\n========== 1. 戦略の分位 ==========\n")
say("%-6s %-6s %8s %8s\n", "表現", "帰無", "中央値", "0.5 超")
for (lab in c("c23", "full")) for (sp in c("univ", "pool")) {
  q <- ST[rank == lab][[paste0("pct_", sp)]]
  say("%-6s %-6s %8.3f %7.0f%%\n", lab, sp, median(q), 100*mean(q > .5)) }

say("\n========== 2. ふるいの採算 ==========\n")
say("真の戦略を r 割残す閾値で、偽物の alpha 割が通る。FBA の呼び出しは 1/alpha に減る。\n")
say("%-6s %-6s %8s %8s %10s %10s\n", "表現", "帰無", "残す割合", "実際", "偽陽性率", "加速率")
for (i in seq_len(nrow(ECON))) { r <- ECON[i]
  say("%-6s %-6s %7.0f%% %7.0f%% %9.2f%% %7s%.0f 倍\n", r$rank, r$null, 100*r$recall,
      100*r$recall_obs, 100*r$fpr, if (r$floored) ">" else "", r$speedup) }

say("\n========== 3. 貪欲法で組んだ集合 ==========\n")
say("%-6s %-9s %4s %6s %8s %8s %8s %7s %7s\n",
    "表現", "材料", "大きさ", "個数", "分位(母)", "分位(プ)", "プール率", "最大 J", "DB 一致")
for (lab in c("c23", "full")) for (tg in c("universe", "pool")) {
  D <- GR[rank == lab & source == tg]
  for (sz in sort(unique(D$n))) { d <- D[n == sz]
    say("%-6s %-9s %4d %6d %8.3f %8.3f %7.0f%% %7.3f %7d\n", lab, tg, sz, nrow(d),
        median(d$pct_univ), median(d$pct_pool), 100*median(d$in_pool),
        max(d$jac), sum(d$in_db)) } }

say("\n-- 戦略の分位と、貪欲集合の分位（成分 2-3、プール帰無）--\n")
for (sz in sort(unique(ST$n))) {
  a <- ST[rank == "c23" & n == sz, median(pct_pool)]
  b <- GR[rank == "c23" & source == "pool" & n == sz, median(pct_pool)]
  if (isTRUE(length(b) == 1L && !is.na(b))) say("  大きさ %2d  戦略 %.3f / 貪欲 %.3f\n", sz, a, b) }

say("\n-- 貪欲集合のうち、データベースの遺伝子集合と一致したもの --\n")
hit <- GR[in_db == TRUE]
if (nrow(hit)) print(hit[, .(rank, source, n, gset, pct_pool = round(pct_pool, 3))]) else
  say("  なし。既知の戦略をひとつも再現しない。\n")

## 自己診断では本番の出力を上書きしない
pre <- if (SELFTEST) "selftest_" else ""
fwrite(ECON, paste0(pre, "search_value_screen.csv"))
fwrite(GR[, .(rank, source, n, coh, pct_univ, pct_pool, in_pool, in_db, jac, n_sub, gset)],
       paste0(pre, "search_value_greedy.csv"))
fwrite(ST, paste0(pre, "search_value_strategies.csv"))
say("\n%ssearch_value_{screen,greedy,strategies}.csv を書きました。\n", pre)

say("\n========== 読み方 ==========\n")
say("加速率が大きければ、FBA を呼ぶ前のふるいとして使える。\n")
say("貪欲集合の分位が戦略より高く、DB 一致も Jaccard も低いなら、\n")
say("「最大化」ではなく「帯で絞る」使い方になる。\n")
