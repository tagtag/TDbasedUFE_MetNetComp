###############################################################################
## アイソザイムを畳むと分位が下がるのはなぜか
##
## 矛盾:
##   biplot_core.R のログで、中核のアイソザイム群は群の中で方向がばらついていた。
##     focA 321 度 / focB 187 度（開き 134 度）
##     sdaA 294 / sdaB 278 / tdcB 38 / tnaA 319 / tdcG 291（開き 120 度）
##     deoD 252 / xapA 341（開き 90 度）
##   群の中が反対向きなら、両方含めることは coh を下げる。畳めば上がるはず。
##   ところが collapse_controls.R では、畳むと無作為除去より下がった
##   （c23 -0.064、full -0.113）。どちらかの理解が間違っている。
##
## coh の作り: coh(S) = ||sum_k p_k||^2 / (n * sum_k ||p_k||^2)
##   遺伝子を一つ抜いたときの増減を決めるのは、その遺伝子が\textbf{戦略の残り}と
##   どれだけ揃っているかであって、同じ群の相手と揃っているかではない。
##   よって見るべきは「群に属する遺伝子は、戦略の残りとよく揃っているか」である。
##
## 出すもの:
##   1 群内の対どうしの cos（無作為な対と比べる）
##   2 戦略の中での leave-one-out の揃い具合
##       cos(p_g, 残りの平均) を、群に属する遺伝子と属さない遺伝子で比べる
##   3 中核の 3 群について個別に
##   4 畳むと coh 自体はどちらへ動くか（分位ではなく生の coh）
##
## 出力: isozyme_alignment.csv
##
## Rscript isozyme_alignment.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(41)

BLK <- 500L; MINN <- 5L; NPAIR <- 20000L; RREP <- 100L; MAXDNF <- 20000L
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
  if (!is.null(cl)) { cl <- minimize(cl); if (length(cl) >= 2L) CLS[[rx$id]] <- cl } }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
ub <- unname(strain2b[univ])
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

## local 群（母集団全体）
LOCAL <- list()
for (nmr in names(CLS)) { cl <- CLS[[nmr]]
  w <- lapply(cl, function(c) intersect(c, ub)); ok <- which(lengths(w) > 0L)
  if (length(ok) >= 2L) LOCAL[[length(LOCAL)+1L]] <- sort(unique(unlist(w[ok]))) }
LOCAL <- unique(LOCAL)
big <- setNames(rep(NA_character_, length(ub)), ub)
bsz <- setNames(rep(1L, length(ub)), ub)
for (k in seq_along(LOCAL)) { g <- intersect(LOCAL[[k]], ub)
  for (x in g) if (length(g) > bsz[[x]]) { bsz[[x]] <- length(g); big[[x]] <- as.character(k) } }
gid <- ifelse(is.na(big[ub]), ub, paste0("L", big[ub]))   # 母集団の位置ごとの群 id
names(gid) <- NULL
gsz <- table(gid)
cat(sprintf("戦略 %d / プール %d / 母集団 %d / 群 %d（2 個以上 %d、最大 %d）\n",
            NSTR, length(POOLB), NU, length(gsz), sum(gsz >= 2L), max(gsz)))

###############################################################################
## 3. 射影
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

OUT <- list()
analyze <- function(lab, Y) {
  G <- crossprod(Y); dg <- diag(G); sdg <- sqrt(dg)
  ## 対ごとの cos。G[i, j] と書くと部分行列になり、値も誤るうえ
  ## 20,000 対で 3.2 GB を確保してしまう。cbind で対ごとに取り出す。
  cs <- function(i, j) G[cbind(i, j)] / (sdg[i]*sdg[j])
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }

  ## --- 1. 群内の対 vs 無作為な対 ---
  inpair <- do.call(rbind, lapply(which(gsz >= 2L), function(k) {
    ii <- which(gid == names(gsz)[k])
    if (length(ii) < 2L) return(NULL)
    t(combn(ii, 2)) }))
  cin <- cs(inpair[,1], inpair[,2])
  r1 <- sample.int(NU, NPAIR, TRUE); r2 <- sample.int(NU, NPAIR, TRUE)
  ok <- r1 != r2; crn <- cs(r1[ok], r2[ok])
  cat(sprintf("\n[%s] 1. 対どうしの cos\n", lab))
  cat(sprintf("   群内の対 n=%d  中央値 %+.3f  平均 %+.3f\n",
              nrow(inpair), median(cin), mean(cin)))
  cat(sprintf("   無作為な対     中央値 %+.3f  平均 %+.3f   Wilcoxon p = %s\n",
              median(crn), mean(crn),
              format.pval(wilcox.test(cin, crn)$p.value, digits=2)))

  ## --- 2. 戦略の中での leave-one-out の揃い ---
  LO <- rbindlist(lapply(seq_len(NSTR), function(i) {
    ix <- unname(loc[unique(unname(b2strain[sb[[i]]]))])
    if (length(ix) < 3L) return(NULL)
    S <- rowSums(Y[, ix, drop = FALSE])
    inz <- gsz[gid[ix]] >= 2L
    v <- vapply(seq_along(ix), function(k) {
      rest <- S - Y[, ix[k]]
      nr <- sqrt(sum(rest^2)); if (nr <= 0) return(NA_real_)
      sum(Y[, ix[k]]*rest) / (sdg[ix[k]] * nr) }, 0)
    data.table(strategy = i, idx = ix, in_group = inz, cosrest = v,
               nrm = sdg[ix]) }))
  LO <- LO[!is.na(cosrest)]
  cat(sprintf("[%s] 2. 戦略の残りとの cos（leave-one-out）\n", lab))
  cat(sprintf("   群に属する遺伝子   n=%d  中央値 %+.3f  平均 %+.3f  ||p|| 中央 %.2f\n",
              LO[in_group==TRUE,.N], LO[in_group==TRUE, median(cosrest)],
              LO[in_group==TRUE, mean(cosrest)], LO[in_group==TRUE, median(nrm)]))
  cat(sprintf("   属さない遺伝子     n=%d  中央値 %+.3f  平均 %+.3f  ||p|| 中央 %.2f\n",
              LO[in_group==FALSE,.N], LO[in_group==FALSE, median(cosrest)],
              LO[in_group==FALSE, mean(cosrest)], LO[in_group==FALSE, median(nrm)]))
  cat(sprintf("   Wilcoxon（群に属するほうが大きい）p = %s\n",
              format.pval(wilcox.test(LO[in_group==TRUE, cosrest],
                                      LO[in_group==FALSE, cosrest],
                                      alternative="greater")$p.value, digits=2)))

  ## --- 3. 畳むと生の coh はどちらへ動くか ---
  c0 <- vapply(sb, function(v) coh(unname(loc[unique(unname(b2strain[v]))])), 0)
  cc <- rowMeans(vapply(seq_len(RREP), function(r)
    vapply(sb, function(v) { ix <- unname(loc[unique(unname(b2strain[v]))])
      sel <- unname(vapply(split(ix, gid[ix]),
                    function(z) z[sample.int(length(z),1L)], 0L))
      coh(sel) }, 0), numeric(NSTR)))
  cat(sprintf("[%s] 3. 生の coh: 畳む前 中央値 %.4f -> 畳んだ後 %.4f（%s）\n",
              lab, median(c0), median(cc),
              if (median(cc) > median(c0)) "上がる" else "下がる"))
  cat(sprintf("   上がった戦略 %.0f%%\n", 100*mean(cc > c0)))

  OUT[[length(OUT)+1L]] <<- data.table(rank = lab,
    cos_in = median(cin), cos_rand = median(crn),
    lo_in = LO[in_group==TRUE, median(cosrest)],
    lo_out = LO[in_group==FALSE, median(cosrest)],
    nrm_in = LO[in_group==TRUE, median(nrm)], nrm_out = LO[in_group==FALSE, median(nrm)],
    coh_before = median(c0), coh_after = median(cc), frac_up = mean(cc > c0))
  invisible(LO) }

cat("\n========== 診断 ==========")
analyze("c23",  A[2:3, , drop = FALSE])
analyze("full", P)
fwrite(rbindlist(OUT), "isozyme_alignment.csv")

###############################################################################
## 4. 中核の 3 群だけ個別に
###############################################################################
cat("\n========== 中核 3 群の個別 ==========\n")
Y <- A[2:3, , drop = FALSE]; G <- crossprod(Y); sdg <- sqrt(diag(G))
for (g in list(c("focA","focB"), c("sdaA","sdaB","tdcB","tnaA","tdcG"),
               c("deoD","xapA"))) {
  bb <- gi$locus_tag[match(g, gi$gene_name)]
  ii <- unname(loc[unname(b2strain[bb])])
  pr <- t(combn(seq_along(ii), 2))
  cat(sprintf("  %-26s 群内 cos 中央値 %+.3f（%s）\n", paste(g, collapse=" "),
              median(G[cbind(ii[pr[,1]], ii[pr[,2]])] / (sdg[ii[pr[,1]]]*sdg[ii[pr[,2]]])),
              paste(sprintf("%s %.2f", g, sdg[ii]), collapse=" / "))) }

cat("\n========== 読み方 ==========\n")
cat("2 の leave-one-out が群に属する遺伝子で大きいなら、畳むと下がるのは当然である。\n")
cat("群の相手と反対を向いていても、戦略の残りとは揃っていることがありうる。\n")
cat("1 と 2 が逆を向くなら、「群の中でばらついている」と「畳むと下がる」は両立する。\n")
cat("3 で生の coh が上がるのに分位が下がるなら、効いているのは大きさの効果である。\n")
cat("\nisozyme_alignment.csv を書きました。\n")
