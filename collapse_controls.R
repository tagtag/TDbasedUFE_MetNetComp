###############################################################################
## アイソザイムを畳んだときの低下は、何によるものか
##
## collapse_isozymes.R の結果:
##   畳むと c23 で 0.964 -> 0.793、full で 0.907 -> 0.654。
##   プール対照(0.504 / 0.488)よりは明確に高いが、低下は大きい。
##
## しかしこの低下には二つの別の原因が混ざっている。
##   (1) 大きさ   畳むと 25 遺伝子が 16 に縮む。大きさの傾きは +0.0066/遺伝子
##                なので、9 個減るだけで約 -0.06 は自動的に落ちる。
##   (2) 群の作り方 異なる節どうしを辺で結んで連結成分を取ったため、
##                鎖で繋がって畳みすぎている。sdaA...tdcG の 5 個に metC が
##                CYSDS 経由で加わって 6 個になっているのがその例で、
##                metC と sdaA は同じ反応のアイソザイムではない。
##
## そこで三通りを並べる（すべて同じ戦略、同じ帰無）。
##   chain   連結成分で畳む（collapse_isozymes.R と同じ。畳みすぎの側）
##   local   反応ごとに閉じた群で畳む（鎖で繋がない。控えめな側）
##   random  同じ個数だけ無作為に落とす（大きさだけの効果）
##
## 読み方:
##   chain/local が random より明確に低ければ、低下はアイソザイム固有である。
##   random と同程度なら、低下は単に遺伝子が減ったことによる。
##
## 設計 (b): _c のみ x 大域重複排除
##
## 出力: collapse_controls.csv
##
## Rscript collapse_controls.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(29)

R1 <- 1500L; BLK <- 500L; MINN <- 5L; RREP <- 200L; MAXDNF <- 20000L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 1. GPR -> DNF（collapse_isozymes.R と同じ）
###############################################################################
tokz <- function(s) { s <- gsub("\\(", " ( ", s); s <- gsub("\\)", " ) ", s)
  t <- strsplit(trimws(s), "[[:space:]]+")[[1]]; t[nzchar(t)] }
parse_gpr <- function(s) {
  tk <- tokz(s); i <- 1L
  peek <- function() if (i <= length(tk)) tk[i] else NA_character_
  eat  <- function() { v <- tk[i]; i <<- i + 1L; v }
  p_atom <- function() {
    if (!is.na(peek()) && peek() == "(") { eat(); v <- p_expr()
      if (!is.na(peek()) && peek() == ")") eat(); v } else eat() }
  p_term <- function() { k <- list(p_atom())
    while (!is.na(peek()) && tolower(peek()) == "and") { eat(); k <- c(k, list(p_atom())) }
    if (length(k) == 1L) k[[1]] else list(op="and", kids=k) }
  p_expr <- function() { k <- list(p_term())
    while (!is.na(peek()) && tolower(peek()) == "or") { eat(); k <- c(k, list(p_term())) }
    if (length(k) == 1L) k[[1]] else list(op="or", kids=k) }
  if (!length(tk)) NULL else p_expr() }
to_dnf <- function(nd) {
  if (is.null(nd)) return(NULL)
  if (is.character(nd)) return(list(nd))
  if (nd$op == "or") return(unlist(lapply(nd$kids, to_dnf), recursive = FALSE))
  out <- list(character(0))
  for (p in lapply(nd$kids, to_dnf)) {
    nw <- vector("list", length(out)*length(p)); z <- 0L
    for (a in out) for (b in p) { z <- z + 1L; nw[[z]] <- unique(c(a, b)) }
    out <- nw; if (length(out) > MAXDNF) return(NULL) }
  out }
minimize <- function(cl) { cl <- unique(lapply(cl, sort))
  keep <- rep(TRUE, length(cl))
  for (i in seq_along(cl)) if (keep[i]) for (j in seq_along(cl))
    if (i != j && keep[j] && all(cl[[i]] %in% cl[[j]])) keep[j] <- FALSE
  cl[keep] }

###############################################################################
## 2. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- unname(b2name[b]); ifelse(is.na(v) | !nzchar(v), b, v) }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); CLS <- list()
for (rx in mod$reactions) {
  ru <- rx$gene_reaction_rule; sub <- rx$subsystem
  if (is.null(ru) || !nzchar(trimws(ru))) next
  gs <- unique(unlist(regmatches(ru, gregexpr("b[0-9]{4}", ru))))
  if (!is.null(sub) && nzchar(sub)) for (b in gs) g2s[[b]] <- unique(c(g2s[[b]], sub))
  cl <- to_dnf(parse_gpr(ru))
  if (!is.null(cl)) { cl <- minimize(cl); if (length(cl) >= 2L) CLS[[rx$id]] <- cl } }

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sb <- lapply(strsplit(U$genes_b, " "), unique)
keep <- vapply(sb, function(v) all(v %in% names(b2strain)) &&
                 length(unique(b2strain[v])) >= MINN, TRUE)
sb <- sb[keep]; NSTR <- length(sb)
POOLB <- sort(unique(unlist(sb)))
cat(sprintf("戦略 %d / プール %d / 母集団 %d\n", NSTR, length(POOLB), NU))

###############################################################################
## 3. 二通りの群
###############################################################################
## (a) chain: 連結成分
prnt <- setNames(POOLB, POOLB)
root <- function(x) { while (prnt[[x]] != x) x <- prnt[[x]]; x }
## (b) local: 反応ごとに閉じた群。遺伝子は自分を含む最大の群に属するとする。
LOCAL <- list()
for (nmr in names(CLS)) { cl <- CLS[[nmr]]
  w <- lapply(cl, function(c) intersect(c, POOLB))
  ok <- which(lengths(w) > 0L)
  if (length(ok) < 2L) next
  reps <- vapply(ok, function(k) w[[k]][1], "")
  for (a in seq_along(reps)) for (b in seq_along(reps)) if (a < b) {
    ra <- root(reps[a]); rb <- root(reps[b]); if (ra != rb) prnt[[ra]] <- rb }
  ## local 群: この反応で「別々の節を占める」プール遺伝子たち
  LOCAL[[length(LOCAL)+1L]] <- sort(unique(unlist(w[ok]))) }
LOCAL <- unique(LOCAL)
comp <- split(POOLB, vapply(POOLB, root, ""))
grp_chain <- setNames(vapply(POOLB, root, ""), POOLB)

## local: 各遺伝子を、自分を含む最大の local 群に割り当てる
big <- setNames(rep(NA_character_, length(POOLB)), POOLB)
bsz <- setNames(rep(1L, length(POOLB)), POOLB)
for (k in seq_along(LOCAL)) { g <- LOCAL[[k]]
  for (x in g) if (length(g) > bsz[[x]]) { bsz[[x]] <- length(g); big[[x]] <- as.character(k) } }
grp_local <- ifelse(is.na(big), POOLB, paste0("L", big)); names(grp_local) <- POOLB

cat(sprintf("chain 群 %d（2 個以上 %d、最大 %d）\n", length(comp),
            sum(lengths(comp) >= 2L), max(lengths(comp))))
cat(sprintf("local 群 %d（2 個以上 %d、最大 %d）\n", uniqueN(grp_local),
            sum(table(grp_local) >= 2L), max(table(grp_local))))

n0 <- vapply(sb, function(v) length(unique(unname(b2strain[v]))), 0L)
nc <- vapply(sb, function(v) uniqueN(grp_chain[v]), 0L)
nl <- vapply(sb, function(v) uniqueN(grp_local[v]), 0L)
cat(sprintf("戦略の大きさ 中央値: 元 %.0f / chain %.0f / local %.0f\n",
            median(n0), median(nc), median(nl)))

###############################################################################
## 4. 射影係数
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
## 5. 三通りを並べる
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
  tox <- function(v) unname(loc[unique(unname(b2strain[v]))])
  pick <- function(v, g) unname(vapply(split(v, g[v]),
                        function(z) z[sample.int(length(z), 1L)], ""))

  p0 <- vapply(sb, function(v) pct(tox(v)), 0)
  run <- function(f) { M <- matrix(NA_real_, RREP, NSTR)
    for (r in seq_len(RREP)) M[r, ] <- vapply(seq_len(NSTR),
      function(i) pct(tox(f(sb[[i]], i))), 0)
    apply(M, 1, median) }

  mc <- run(function(v, i) pick(v, grp_chain))
  ml <- run(function(v, i) pick(v, grp_local))
  mrc <- run(function(v, i) sample(v, min(nc[i], length(v))))   # chain と同じ大きさ
  mrl <- run(function(v, i) sample(v, min(nl[i], length(v))))   # local と同じ大きさ

  f <- function(x) sprintf("%.3f [%.3f, %.3f]", mean(x), quantile(x,.025), quantile(x,.975))
  cat(sprintf("\n[%s] 元 %.3f\n", lab, median(p0)))
  cat(sprintf("  chain  %s   無作為に同数落とす %s   差 %+.3f\n",
              f(mc), f(mrc), mean(mc) - mean(mrc)))
  cat(sprintf("  local  %s   無作為に同数落とす %s   差 %+.3f\n",
              f(ml), f(mrl), mean(ml) - mean(mrl)))
  data.table(rank = lab, base = median(p0),
             chain = mean(mc), chain_random = mean(mrc), chain_diff = mean(mc)-mean(mrc),
             local = mean(ml), local_random = mean(mrl), local_diff = mean(ml)-mean(mrl),
             chain_lo = quantile(mc,.025), chain_hi = quantile(mc,.975),
             local_lo = quantile(ml,.025), local_hi = quantile(ml,.975))
}

cat("\n========== 三通りの比較 ==========\n")
RES <- rbindlist(list(one_rank("c23",  A[2:3, , drop = FALSE]),
                      one_rank("full", P)))
fwrite(RES, "collapse_controls.csv")

cat("\n========== 判定 ==========\n")
for (i in seq_len(nrow(RES))) { r <- RES[i]
  cat(sprintf("%-5s 元 %.3f -> chain %.3f / local %.3f。大きさで説明できない分は chain %+.3f / local %+.3f\n",
              r$rank, r$base, r$chain, r$local, r$chain_diff, r$local_diff)) }
cat("\n差が 0 に近ければ、低下は遺伝子が減ったことによるもので、\n")
cat("アイソザイムの共起が揃いを作っていたわけではない。\n")
cat("差が負に大きければ、揃いの相当部分はアイソザイムの共起である。\n")
cat("\ncollapse_controls.csv を書きました。\n")
