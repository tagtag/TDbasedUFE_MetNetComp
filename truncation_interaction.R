###############################################################################
## 打ち切りは戦略と経路に逆向きに効くか（差の差の検定）
##
## 経緯:
##   pathway_collapsed.R で「戦略 >= 経路」は畳むと成立しなくなった
##   （c23 で +0.085, p = 0.15／full で -0.090）。
##   しかし打ち切りの効き方は非対称に見える。
##     c23 - full :  戦略 +0.120 / 経路 -0.055
##   成分 2-3 は経路の構造が乗っている場所ではなく、戦略の構造が乗っている
##   場所だ、という主張になる。絶対水準の比較ではないので、アイソザイムの
##   冗長とも独立である。これを検定する。
##
## 統計量:
##   各集合について Delta = 分位(c23) - 分位(full)
##   帰無: Delta は戦略と経路で同じ
##   対立: Delta(戦略) > Delta(経路)
##   Wilcoxon（片側）で検定する。Delta を取ることで集合ごとの水準が落ちるので、
##   「戦略は経路より揃っている」という主張とは独立になる。
##
## 要点:
##   畳み方の乱数は c23 と full で\textbf{同じ実現}を使う。別々に引くと
##   対にならない。pathway_collapsed.R はランクごとに別々に引いていたので、
##   差の差には使えない。
##
## 三通り出す:
##   raw      畳まない（乱数なし、1 回の検定）
##   local    反応ごとに閉じた群で畳む（200 回）
##   random   同数を無作為に落とす（200 回。大きさの効果の対照）
##
## 出力: truncation_interaction.csv
##
## Rscript truncation_interaction.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(37)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; RREP <- 200L; MAXDNF <- 20000L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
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
ub <- unname(strain2b[univ])
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])

subs  <- sort(unique(unlist(g2s[ub])))
pways <- lapply(subs, function(s) which(vapply(ub, function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
strat <- strat[vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)]
NS <- length(strat); NP <- length(pways)
cat(sprintf("母集団 %d / 戦略 %d / 経路 %d\n", NU, NS, NP))

## local 群
LOCAL <- list()
for (nmr in names(CLS)) { cl <- CLS[[nmr]]
  w <- lapply(cl, function(c) intersect(c, ub)); ok <- which(lengths(w) > 0L)
  if (length(ok) >= 2L) LOCAL[[length(LOCAL)+1L]] <- sort(unique(unlist(w[ok]))) }
LOCAL <- unique(LOCAL)
big <- setNames(rep(NA_character_, length(ub)), ub)
bsz <- setNames(rep(1L, length(ub)), ub)
for (k in seq_along(LOCAL)) { g <- intersect(LOCAL[[k]], ub)
  for (x in g) if (length(g) > bsz[[x]]) { bsz[[x]] <- length(g); big[[x]] <- as.character(k) } }
gb_of <- ifelse(is.na(big[ub]), ub, paste0("L", big[ub]))
nS1 <- vapply(strat, function(v) uniqueN(gb_of[v]), 0L)
nP1 <- vapply(pways, function(v) uniqueN(gb_of[v]), 0L)
cat(sprintf("local 群 %d（2 個以上 %d、最大 %d）\n", uniqueN(gb_of),
            sum(table(gb_of) >= 2L), max(table(gb_of))))

###############################################################################
## 3. 二つのランクの分位関数
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

mk_pct <- function(Y) {
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  CA <- new.env(hash = TRUE)
  function(ix) { k <- as.character(length(ix))
    if (!exists(k, CA, inherits = FALSE)) {
      v <- numeric(R1); for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, length(ix)))
      assign(k, v, CA) }
    mean(get(k, CA, inherits = FALSE) < coh(ix)) } }
pct_c <- mk_pct(A[2:3, , drop = FALSE])
pct_f <- mk_pct(P)
rm(A); invisible(gc())

###############################################################################
## 4. 差の差
###############################################################################
pick <- function(v) unname(vapply(split(v, gb_of[v]),
                    function(z) z[sample.int(length(z), 1L)], 0L))

## 同じ実現に対して c23 と full を両方測る
dd <- function(sets_s, sets_p) {
  ds <- vapply(sets_s, function(v) pct_c(v) - pct_f(v), 0)
  dp <- vapply(sets_p, function(v) pct_c(v) - pct_f(v), 0)
  list(ds = ds, dp = dp,
       med_s = median(ds), med_p = median(dp),
       diff = median(ds) - median(dp),
       p = wilcox.test(ds, dp, alternative = "greater")$p.value) }

cat("\n========== raw（畳まない）==========\n")
r0 <- dd(strat, pways)
cat(sprintf("Delta = 分位(c23) - 分位(full)\n"))
cat(sprintf("  戦略 中央値 %+.3f / 経路 中央値 %+.3f / 差の差 %+.3f  Wilcoxon p = %s\n",
            r0$med_s, r0$med_p, r0$diff, format.pval(r0$p, digits = 2)))

run <- function(f, lab) {
  M <- matrix(NA_real_, RREP, 4,
              dimnames = list(NULL, c("med_s","med_p","diff","p")))
  for (r in seq_len(RREP)) {
    ss <- lapply(seq_len(NS), function(i) f(strat[[i]], nS1[i]))
    pp <- lapply(seq_len(NP), function(i) f(pways[[i]], nP1[i]))
    z <- dd(ss, pp); M[r, ] <- c(z$med_s, z$med_p, z$diff, z$p) }
  q <- function(x) sprintf("%+.3f [%+.3f, %+.3f]", mean(x),
                           quantile(x,.025), quantile(x,.975))
  cat(sprintf("\n========== %s ==========\n", lab))
  cat(sprintf("  戦略 %s\n", q(M[,"med_s"])))
  cat(sprintf("  経路 %s\n", q(M[,"med_p"])))
  cat(sprintf("  差の差 %s\n", q(M[,"diff"])))
  cat(sprintf("  Wilcoxon p の中央値 %s（p < 0.05 は %.0f%%、p < 0.01 は %.0f%%）\n",
              format.pval(median(M[,"p"]), digits=2),
              100*mean(M[,"p"] < 0.05), 100*mean(M[,"p"] < 0.01)))
  data.table(kind = lab, med_s = mean(M[,"med_s"]), med_p = mean(M[,"med_p"]),
             diff = mean(M[,"diff"]),
             diff_lo = quantile(M[,"diff"],.025), diff_hi = quantile(M[,"diff"],.975),
             p_med = median(M[,"p"]), frac_sig05 = mean(M[,"p"] < 0.05),
             frac_sig01 = mean(M[,"p"] < 0.01)) }

RES <- rbindlist(list(
  data.table(kind = "raw", med_s = r0$med_s, med_p = r0$med_p, diff = r0$diff,
             diff_lo = NA_real_, diff_hi = NA_real_, p_med = r0$p,
             frac_sig05 = as.numeric(r0$p < 0.05), frac_sig01 = as.numeric(r0$p < 0.01)),
  run(function(v, k) pick(v), "local（アイソザイムを畳む）"),
  run(function(v, k) sample(v, min(k, length(v))), "random（同数を無作為に落とす）")))
fwrite(RES, "truncation_interaction.csv")

cat("\n========== まとめ ==========\n")
print(RES[, .(kind, 戦略 = round(med_s,3), 経路 = round(med_p,3),
              差の差 = round(diff,3), p = signif(p_med,2),
              有意割合 = round(frac_sig05,2))])
cat("\n差の差が正で有意なら、打ち切りは戦略を持ち上げ経路を持ち上げない。\n")
cat("成分 2-3 は経路の構造ではなく戦略の構造が乗っている場所、ということになる。\n")
cat("local と random がどちらも同じ符号なら、この主張はアイソザイムの冗長とも\n")
cat("大きさとも独立である。\n")
cat("\ntruncation_interaction.csv を書きました。\n")
