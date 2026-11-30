###############################################################################
## 代表の選び方に結果は依存するか
##
## 背景:
##   MetNetComp の「等価な遺伝子」は複合体(AND 群)のサブユニットで、群から
##   一つだけが代表として戦略に載っている。どれを載せるかは任意なので、
##   「coherence が高いのは代表の選び方の産物ではないか」という批判があり得る。
##
##   core_as_complex.R の結果:
##     プール 245 のうち複合体の代表は 17 (6.9%)、中核 13 では aceE のみ。
##     17 のうち 16 は同じ群に測定済みのメンバーが 2 つ以上ある(aceE だけ不可、
##     aceF が Keio にない)。
##
## やること:
##   戦略の遺伝子リストのうち複合体の代表を、同じ群の別メンバーに差し替えて
##   coherence の分位を測り直す。二通りやる。
##     random : 群の中から一様に選ぶ(元のまま選ばれることもある)
##     forced : 元の代表以外から選ぶ(より厳しい)
##
##   全体の中央値は差し替え対象を含まない戦略に薄められるので、
##   「差し替え対象を含む戦略」に限った中央値も併せて出す。
##
## 判定:
##   動かない -> coherence は代表の選び方の産物ではない。
##   下がる   -> 代表の選び方に依存している。本文に書く必要がある。
##
## 設計 (b): _c 標的のみ x 大域重複排除(遺伝子側の検定なので大域が正しい)
##
## 出力: swap_representative.csv
##
## Rscript swap_representative.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(11)

R1 <- 1500L      # 帰無標本の数(大きさごと)
RSWAP <- 200L    # 差し替えの繰り返し
BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
if (!file.exists("alternatives.csv"))
  stop("alternatives.csv がありません。fetch_alternatives.R を先に。")

###############################################################################
## 0. 材料(rank_sweep.R と同じ作り方)
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); L1 <- ncol(H$U1)

gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- b2name[b]; ifelse(is.na(v) | !nzchar(v), b, v) }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
measured_b <- unique(strain2b[univ])
b2strain <- setNames(strain[univ], strain2b[univ])

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]

sb <- lapply(strsplit(U$genes_b, " "), unique)
tostrain <- function(v) unname(loc[unique(unname(b2strain[v]))])
keep <- vapply(sb, function(v) all(v %in% names(b2strain)) &&
                 length(unique(b2strain[v])) >= MINN, TRUE)
sb <- sb[keep]; U <- U[keep]; NSTR <- length(sb)
base_ix <- lapply(sb, tostrain)
POOL <- sort(unique(unlist(base_ix)))
cat(sprintf("母集団 %d / 戦略 %d / プール %d\n", NU, NSTR, length(POOL)))

###############################################################################
## 1. 差し替え表
###############################################################################
AL <- fread("alternatives.csv")
grp <- unique(AL$members)
g2grp <- list()
for (m in grp) for (b in strsplit(m, " ")[[1]]) g2grp[[b]] <- unique(c(g2grp[[b]], m))

## 遺伝子 -> 同じ群の、測定済みかつ注釈ありのメンバー(自分を含む)
altmap <- list()
for (b in names(g2grp)) {
  gs <- g2grp[[b]]
  sz <- vapply(gs, function(m) length(strsplit(m, " ")[[1]]), 0L)
  mm <- strsplit(gs[which.max(sz)], " ")[[1]]
  cand <- mm[mm %in% names(b2strain)]
  if (length(cand) >= 2L) altmap[[b]] <- cand }

swappable <- vapply(sb, function(v) any(v %in% names(altmap)), TRUE)
nsw <- vapply(sb, function(v) sum(v %in% names(altmap)), 0L)
cat(sprintf("差し替え可能な遺伝子 %d 個(注釈・測定の両方を満たす群のみ)\n",
            length(altmap)))
cat(sprintf("差し替え対象を含む戦略: %d / %d (%.1f%%)\n",
            sum(swappable), NSTR, 100*mean(swappable)))
if (length(altmap)) {
  tb <- data.table(gene = nm_of(names(altmap)),
                   n_cand = vapply(altmap, length, 0L),
                   n_strategy = vapply(names(altmap),
                     function(b) sum(vapply(sb, function(v) b %in% v, TRUE)), 0L))
  print(tb[order(-n_strategy)]) }
if (!sum(swappable)) stop("差し替えられる戦略がありません。")

###############################################################################
## 2. 射影係数
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

###############################################################################
## 3. 一つのランク設定について回す
###############################################################################
one_rank <- function(lab, Y) {
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  CACHE <- new.env(hash = TRUE)
  nulls <- function(n) { k <- as.character(n)
    if (!exists(k, CACHE, inherits = FALSE)) {
      v <- numeric(R1); for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n))
      assign(k, v, CACHE) }
    get(k, CACHE, inherits = FALSE) }
  pct <- function(ix) mean(nulls(length(ix)) < coh(ix))

  p0 <- vapply(base_ix, pct, 0)

  draw <- function(v, forced) {
    for (b in intersect(v, names(altmap))) {
      cand <- altmap[[b]]
      if (forced) cand <- setdiff(cand, b)
      if (!length(cand)) next
      v[v == b] <- cand[sample.int(length(cand), 1L)] }
    tostrain(unique(v)) }

  run <- function(forced) {
    idx <- which(swappable)
    M <- matrix(NA_real_, RSWAP, NSTR)
    for (r in seq_len(RSWAP)) {
      pr <- p0
      for (i in idx) pr[i] <- pct(draw(sb[[i]], forced))
      M[r, ] <- pr }
    M }

  out <- list()
  for (fo in c(FALSE, TRUE)) {
    M <- run(fo); mode <- if (fo) "forced" else "random"
    all_med <- apply(M, 1, median)
    sw_med  <- apply(M[, swappable, drop = FALSE], 1, median)
    out[[length(out)+1L]] <- data.table(
      rank = lab, mode = mode,
      base_all = median(p0), base_swappable = median(p0[swappable]),
      swap_all = mean(all_med),
      swap_all_lo = quantile(all_med, .025), swap_all_hi = quantile(all_med, .975),
      swap_sw = mean(sw_med),
      swap_sw_lo = quantile(sw_med, .025), swap_sw_hi = quantile(sw_med, .975),
      frac_above_base = mean(p0 > .5),
      frac_above_swap = mean(apply(M, 1, function(x) mean(x > .5))))
    cat(sprintf("%-6s %-7s 全体 %.3f -> %.3f [%.3f, %.3f]   対象のみ %.3f -> %.3f [%.3f, %.3f]\n",
                lab, mode, median(p0), mean(all_med),
                quantile(all_med,.025), quantile(all_med,.975),
                median(p0[swappable]), mean(sw_med),
                quantile(sw_med,.025), quantile(sw_med,.975))) }
  rbindlist(out)
}

cat("\n========== 代表を差し替えたときの coherence 分位 ==========\n")
cat(sprintf("%-6s %-7s %s\n", "ランク", "方式", "基準値 -> 差し替え後 [95%]"))
RES <- rbindlist(list(
  one_rank("c23",  A[2:3, , drop = FALSE]),
  one_rank("full", P)))
fwrite(RES, "swap_representative.csv")

###############################################################################
## 4. 読み出し
###############################################################################
cat("\n========== 判定 ==========\n")
for (i in seq_len(nrow(RES))) { r <- RES[i]
  d <- r$swap_sw - r$base_swappable
  within <- r$base_swappable >= r$swap_sw_lo && r$base_swappable <= r$swap_sw_hi
  cat(sprintf("%-6s %-7s 対象戦略の中央値 %+.3f  基準値は 95%% 区間の%s\n",
              r$rank, r$mode, d, if (within) "中" else "外")) }
cat("\n区間の中に基準値が入っていれば、代表の選び方は結果を動かしていない。\n")
cat("外に出て下がっていれば、coherence は代表の選び方に依存している。\n")
cat("\nswap_representative.csv を書きました。\n")
