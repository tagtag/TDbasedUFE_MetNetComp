###############################################################################
## アイソザイムを畳んでも戦略は揃っているか
##
## 田村先生の指摘から出た問い:
##   アイソザイム(OR 群)は全員消さないと反応が止まらないので、戦略に揃って載る。
##   中核 13 遺伝子は 7 単位にすぎなかった(core_isozymes.R)。
##   同じ反応を触媒する酵素の欠損株は代謝物プロファイルも似ている可能性があり、
##   揃っているのはアイソザイムが束で入っているせいかもしれない。
##
## やること:
##   各アイソザイム群を代表一つに畳んでから coherence の分位を測り直す。
##   複合体(AND)でやった差し替え検証の OR 版である。
##   どの代表を残すかは任意なので、無作為に選び直して繰り返す。
##
## アイソザイム群の定義(GPR の DNF から):
##   反応 R の節が複数あれば、各節から一つずつ消さないと R は止まらない。
##   異なる節に属する遺伝子どうしを辺で結び、連結成分を群とする。
##   (core_isozymes.R と同じ定義をプール 245 遺伝子全体に広げる)
##
## 対照:
##   プール無作為も同じく畳んだプールから引く。畳むと戦略が小さくなるので、
##   帰無も縮んだ大きさに合わせる(大きさごとの帰無を使っているので自動)。
##
## 判定:
##   畳んでも分位が高いまま -> 揃いはアイソザイムの束では説明されない。
##   畳むと落ちる           -> 揃いの相当部分はアイソザイムの共起である。
##
## 設計 (b): _c のみ x 大域重複排除
##
## 出力: collapse_isozymes.csv
##
## Rscript collapse_isozymes.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(23)

R1 <- 1500L; BLK <- 500L; MINN <- 5L; RREP <- 200L; NB <- 10L; MAXDNF <- 20000L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 1. GPR -> DNF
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
  if (!is.null(cl)) { cl <- minimize(cl)
    if (length(cl) >= 2L) CLS[[rx$id]] <- cl } }
cat(sprintf("節が 2 つ以上ある反応 %d\n", length(CLS)))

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
cat(sprintf("戦略 %d / プール %d 遺伝子 / 母集団 %d\n", NSTR, length(POOLB), NU))

###############################################################################
## 3. アイソザイム群（プール全体）
###############################################################################
prnt <- setNames(POOLB, POOLB)
root <- function(x) { while (prnt[[x]] != x) x <- prnt[[x]]; x }
nedge <- 0L
for (cl in CLS) {
  ## プールに入っている遺伝子を節ごとにまとめる
  w <- lapply(cl, function(c) intersect(c, POOLB))
  ok <- which(lengths(w) > 0L)
  if (length(ok) < 2L) next
  reps <- vapply(ok, function(k) w[[k]][1], "")
  for (a in seq_along(reps)) for (b in seq_along(reps)) if (a < b) {
    ra <- root(reps[a]); rb <- root(reps[b])
    if (ra != rb) { prnt[[ra]] <- rb; nedge <- nedge + 1L } } }
comp <- split(POOLB, vapply(POOLB, root, ""))
sz <- lengths(comp)
cat(sprintf("\nアイソザイム群(連結成分) %d / そのうち 2 遺伝子以上 %d / 最大 %d\n",
            length(comp), sum(sz >= 2L), max(sz)))
cat("大きさの分布:\n"); print(table(sz))
cat("\n2 遺伝子以上の群:\n")
for (g in comp[sz >= 2L][order(-sz[sz >= 2L])])
  cat(sprintf("  %2d  %s\n", length(g), paste(nm_of(g), collapse = " ")))
grp_of <- setNames(vapply(POOLB, root, ""), POOLB)

## 畳んだあとの大きさ
n0 <- vapply(sb, function(v) length(unique(unname(b2strain[v]))), 0L)
n1 <- vapply(sb, function(v) uniqueN(grp_of[v]), 0L)
cat(sprintf("\n戦略の大きさ: 畳む前 中央値 %.0f / 畳んだ後 中央値 %.0f（%.0f%% に縮む）\n",
            median(n0), median(n1), 100*median(n1)/median(n0)))
cat(sprintf("縮む戦略 %d / %d (%.0f%%)\n", sum(n1 < n0), NSTR, 100*mean(n1 < n0)))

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
## 5. 検定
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

  p0 <- vapply(sb, function(v) pct(tox(v)), 0)

  ## 各群から一つを無作為に残す
  collapse1 <- function(v) {
    g <- grp_of[v]
    unname(vapply(split(v, g), function(z) z[sample.int(length(z), 1L)], "")) }
  M <- matrix(NA_real_, RREP, NSTR)
  for (r in seq_len(RREP))
    M[r, ] <- vapply(sb, function(v) pct(tox(collapse1(v))), 0)
  med <- apply(M, 1, median)
  shr <- n1 < n0
  med_s <- apply(M[, shr, drop = FALSE], 1, median)

  ## プール対照も畳んだプールから（各群の代表を無作為に一つ）
  poolrep <- function() unname(vapply(comp, function(z) z[sample.int(length(z),1L)], ""))
  ctl <- vapply(seq_len(NSTR), function(i) {
    mean(replicate(NB, { pr <- poolrep()
      k <- min(n1[i], length(pr)); pct(tox(sample(pr, k))) })) }, 0)

  cat(sprintf("%-5s 畳む前 %.3f  畳んだ後 %.3f [%.3f, %.3f]  縮んだ戦略のみ %.3f -> %.3f  プール対照 %.3f\n",
              lab, median(p0), mean(med), quantile(med,.025), quantile(med,.975),
              median(p0[shr]), mean(med_s), median(ctl)))
  data.table(rank = lab, base = median(p0), collapsed = mean(med),
             lo = quantile(med,.025), hi = quantile(med,.975),
             base_shrunk = median(p0[shr]), collapsed_shrunk = mean(med_s),
             pool_control = median(ctl),
             frac_above_base = mean(p0 > .5),
             frac_above_collapsed = mean(apply(M, 1, function(x) mean(x > .5))))
}

cat("\n========== アイソザイムを畳んだときの分位 ==========\n")
RES <- rbindlist(list(one_rank("c23",  A[2:3, , drop = FALSE]),
                      one_rank("full", P)))
fwrite(RES, "collapse_isozymes.csv")

cat("\n========== 判定 ==========\n")
for (i in seq_len(nrow(RES))) { r <- RES[i]
  cat(sprintf("%-5s 縮んだ戦略の中央値 %+.3f  0.5 超 %.0f%% -> %.0f%%  対照との差 %+.3f\n",
              r$rank, r$collapsed_shrunk - r$base_shrunk,
              100*r$frac_above_base, 100*r$frac_above_collapsed,
              r$collapsed - r$pool_control)) }
cat("\n畳んでも対照より明確に高ければ、揃いはアイソザイムの共起では説明されない。\n")
cat("\ncollapse_isozymes.csv を書きました。\n")
