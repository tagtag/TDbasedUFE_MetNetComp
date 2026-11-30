###############################################################################
## 戦略 vs 経路 — アイソザイムを畳んだうえで比べ直す
##
## なぜやり直すか:
##   collapse_controls.R で、揃いの一部がアイソザイムの共起によることが分かった
##   （大きさで説明できない分が c23 で -0.064、full で -0.113）。
##   保守的な数字を本線にするなら、中心的な比較である「戦略 >= 経路」も
##   畳んだうえで出し直さなければならない。経路（subsystem）にもアイソザイムは
##   含まれるので、片側だけ畳むのは不公平である。
##
## 畳み方は local（反応ごとに閉じた群。鎖で繋がない）を用いる。
##   chain は畳みすぎであることが分かっているので、保守的すぎる側に倒れる。
##   群はプール 245 ではなく母集団 1,338 全体に対して作る（経路が母集団を使うため）。
##
## 四つを並べる（すべて同じ帰無、大きさごと）:
##   戦略 元 / 戦略 畳んだ後 / 経路 元 / 経路 畳んだ後
##   加えて、両方について「同数を無作為に落とす」対照も出す。
##
## 設計 (b): _c のみ x 大域重複排除
##
## 出力: pathway_collapsed.csv
##
## Rscript pathway_collapsed.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(31)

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
ub <- unname(strain2b[univ])               # 母集団の各位置の b 番号
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
cat(sprintf("母集団 %d\n", NU))

## 経路
subs  <- sort(unique(unlist(g2s[ub])))
pways <- lapply(subs, function(s) which(vapply(ub, function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]
cat(sprintf("経路 %d 種（大きさ中央値 %.0f）\n", length(pways), median(lengths(pways))))

## 戦略（設計 b）
S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]
cat(sprintf("戦略 %d 件（大きさ中央値 %.0f）\n", length(strat), median(lengths(strat))))

###############################################################################
## 3. local 群（母集団全体）
###############################################################################
LOCAL <- list()
for (nmr in names(CLS)) { cl <- CLS[[nmr]]
  w <- lapply(cl, function(c) intersect(c, ub))
  ok <- which(lengths(w) > 0L)
  if (length(ok) < 2L) next
  LOCAL[[length(LOCAL)+1L]] <- sort(unique(unlist(w[ok]))) }
LOCAL <- unique(LOCAL)
big <- setNames(rep(NA_character_, length(ub)), ub)
bsz <- setNames(rep(1L, length(ub)), ub)
for (k in seq_along(LOCAL)) { g <- intersect(LOCAL[[k]], ub)
  for (x in g) if (length(g) > bsz[[x]]) { bsz[[x]] <- length(g); big[[x]] <- as.character(k) } }
gb_of <- ifelse(is.na(big[ub]), ub, paste0("L", big[ub]))   # 位置ごとの群 id
cat(sprintf("local 群 %d（2 個以上 %d、最大 %d）\n", uniqueN(gb_of),
            sum(table(gb_of) >= 2L), max(table(gb_of))))

nS0 <- lengths(strat);  nS1 <- vapply(strat, function(v) uniqueN(gb_of[v]), 0L)
nP0 <- lengths(pways);  nP1 <- vapply(pways, function(v) uniqueN(gb_of[v]), 0L)
cat(sprintf("大きさ中央値: 戦略 %.0f -> %.0f / 経路 %.0f -> %.0f\n",
            median(nS0), median(nS1), median(nP0), median(nP1)))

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
## 5. 比較
###############################################################################
## 図 3 が成分 2-3 の戦略と経路の分位を必要とするので、集合ごとの値も残す。
## 中央値だけでは分布も信頼区間も描けない。
SETS <- list()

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
  pick <- function(v) unname(vapply(split(v, gb_of[v]),
                       function(z) z[sample.int(length(z), 1L)], 0L))

  s0 <- vapply(strat, pct, 0); p0 <- vapply(pways, pct, 0)
  run <- function(sets, f) { M <- matrix(NA_real_, RREP, length(sets))
    for (r in seq_len(RREP)) M[r, ] <- vapply(seq_along(sets),
      function(i) pct(f(sets[[i]], i)), 0)
    M }
  Ms <- run(strat, function(v, i) pick(v))
  Mp <- run(pways, function(v, i) pick(v))
  Rs <- run(strat, function(v, i) sample(v, min(nS1[i], length(v))))
  Rp <- run(pways, function(v, i) sample(v, min(nP1[i], length(v))))
  ms <- apply(Ms,1,median); mp <- apply(Mp,1,median)
  rs <- apply(Rs,1,median); rp <- apply(Rp,1,median)

  ## 畳んだ状態での Wilcoxon（繰り返しごとに検定し、p の中央値を取る）
  pw <- vapply(seq_len(RREP), function(r)
         wilcox.test(Ms[r,], Mp[r,], alternative="greater")$p.value, 0)
  pw0 <- wilcox.test(s0, p0, alternative="greater")$p.value

  f <- function(x) sprintf("%.3f [%.3f, %.3f]", mean(x), quantile(x,.025), quantile(x,.975))
  cat(sprintf("\n[%s]\n", lab))
  cat(sprintf("  戦略  元 %.3f -> 畳んだ後 %s （無作為に同数 %s）\n",
              median(s0), f(ms), f(rs)))
  cat(sprintf("  経路  元 %.3f -> 畳んだ後 %s （無作為に同数 %s）\n",
              median(p0), f(mp), f(rp)))
  cat(sprintf("  差（戦略 - 経路）  元 %+.3f -> 畳んだ後 %+.3f\n",
              median(s0)-median(p0), mean(ms)-mean(mp)))
  cat(sprintf("  Wilcoxon（戦略 > 経路）  元 p = %s -> 畳んだ後 p の中央値 %s\n",
              format.pval(pw0, digits=2), format.pval(median(pw), digits=2)))
  cat(sprintf("  （繰り返し 200 回のうち p < 0.05 は %.0f%%）\n", 100*mean(pw < 0.05)))
  SETS[[length(SETS)+1L]] <<- rbind(
    data.table(rank = lab, kind = "strategy", n = lengths(strat), pctile = s0),
    data.table(rank = lab, kind = "pathway",  n = lengths(pways), pctile = p0))

  data.table(rank = lab,
    strat_base = median(s0), strat_collapsed = mean(ms),
    strat_lo = quantile(ms,.025), strat_hi = quantile(ms,.975),
    strat_random = mean(rs),
    path_base = median(p0), path_collapsed = mean(mp),
    path_lo = quantile(mp,.025), path_hi = quantile(mp,.975),
    path_random = mean(rp),
    diff_base = median(s0)-median(p0), diff_collapsed = mean(ms)-mean(mp),
    p_base = pw0, p_collapsed_med = median(pw), p_frac_sig = mean(pw < 0.05))
}

cat("\n========== 戦略 vs 経路（畳んだうえで）==========\n")
RES <- rbindlist(list(one_rank("c23",  A[2:3, , drop = FALSE]),
                      one_rank("full", P)))
fwrite(RES, "pathway_collapsed.csv")
fwrite(rbindlist(SETS), "pathway_collapsed_sets.csv")

cat("\npathway_collapsed_sets.csv（集合ごとの分位）も書きました。\n")

cat("\n========== まとめ ==========\n")
for (i in seq_len(nrow(RES))) { r <- RES[i]
  cat(sprintf("%-5s 戦略 %.3f / 経路 %.3f / 差 %+.3f / p = %s\n",
              r$rank, r$strat_collapsed, r$path_collapsed, r$diff_collapsed,
              format.pval(r$p_collapsed_med, digits=2))) }
cat(sprintf("\n打ち切りの優位（c23 - full、畳んだ後の戦略）: %+.3f\n",
            RES[rank=="c23", strat_collapsed] - RES[rank=="full", strat_collapsed]))
cat("\npathway_collapsed.csv を書きました。\n")
