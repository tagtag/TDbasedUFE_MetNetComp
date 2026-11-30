###############################################################################
## 畳んだときの低下は、どの群によるものか
##
## 分かっていること（isozyme_alignment.R）:
##   - プール全体では、アイソザイム群の中の対は無作為な対と同程度にしか似ていない
##     （c23 の cos 中央値 +0.007 対 +0.007）。「同じ反応の酵素はプロファイルも
##     似ている」という前提は一般には成り立たない。
##   - 畳むと下がるのは、群に属する遺伝子が戦略の残りとよく揃っているため
##     （leave-one-out の cos +0.576 対 +0.394）。冗長ではなく信号を落としている。
##   - ただし群ごとの差が大きい。中核 3 群では
##       focA/focB            -0.700（反対向き）
##       deoD/xapA            +0.005（直交）
##       sdaA sdaB tdcB tnaA tdcG  +0.816（よく揃っている＝本当に重複）
##
## 問い:
##   低下はセリン脱アミノ群のような「本当に重複している群」で説明できるか。
##   できるなら、報告書には意味のある一つの補正だけを書けばよい。
##   できないなら、畳むこと自体が補正として不適切である。
##
## やること:
##   群を一つずつ畳んで（他は触らない）分位の変化を測る。
##   同数を無作為に落とす対照と対にして、大きさの効果を差し引く。
##   群内の cos と寄与の関係を見る。
##
## メモリ:
##   前回 32GB を超えて kill された。P からグラム行列を作ったら即座に捨てる。
##
## 出力: collapse_by_group.csv
##
## Rscript collapse_by_group.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(43)

R1 <- 1500L; BLK <- 500L; MINN <- 5L; RREP <- 50L; MINHIT <- 10L; MAXDNF <- 20000L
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
gbl <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gbl, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gbl, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sbl <- lapply(strsplit(U$genes_b, " "), unique)
keep <- vapply(sbl, function(v) all(v %in% names(b2strain)) &&
                 length(unique(b2strain[v])) >= MINN, TRUE)
sbl <- sbl[keep]; NSTR <- length(sbl)
SIX <- lapply(sbl, function(v) unname(loc[unique(unname(b2strain[v]))]))   # 母集団の位置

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
gid <- unname(ifelse(is.na(big[ub]), ub, paste0("L", big[ub])))

## 戦略の中で実際に 2 個以上現れる群だけを対象にする
hits <- list()
for (i in seq_len(NSTR)) { tb <- table(gid[SIX[[i]]])
  for (g in names(tb)[tb >= 2L]) hits[[g]] <- c(hits[[g]], i) }
hits <- hits[lengths(hits) >= MINHIT]
cat(sprintf("戦略 %d / 母集団 %d\n", NSTR, NU))
cat(sprintf("戦略の中で 2 個以上そろって現れる群 %d（%d 戦略以上に現れるもの）\n",
            length(hits), MINHIT))

###############################################################################
## 3. グラム行列（P は即座に捨てる）
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A23 <- crossprod(H$U1, P)[2:3, , drop = FALSE]
G_full <- crossprod(P)
rm(P); invisible(gc())
G_c23  <- crossprod(A23)
cat(sprintf("グラム行列 2 つ作成。メモリ %.1f GB\n", sum(gc()[,2])/1024))

###############################################################################
## 4. 群ごとの寄与
###############################################################################
mk <- function(G) {
  dg <- diag(G); sdg <- sqrt(dg)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  CA <- new.env(hash = TRUE)
  pct <- function(ix) { k <- as.character(length(ix))
    if (!exists(k, CA, inherits = FALSE)) {
      v <- numeric(R1); for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, length(ix)))
      assign(k, v, CA) }
    mean(get(k, CA, inherits = FALSE) < coh(ix)) }
  list(pct = pct, sdg = sdg, G = G) }

one <- function(lab, Z) {
  pct <- Z$pct; G <- Z$G; sdg <- Z$sdg
  p0 <- vapply(SIX, pct, 0)
  res <- list()
  for (g in names(hits)) {
    ii <- hits[[g]]
    dc <- dr <- numeric(RREP)
    for (r in seq_len(RREP)) {
      vc <- vr <- numeric(length(ii))
      for (q in seq_along(ii)) { ix <- SIX[[ii[q]]]
        mem <- ix[gid[ix] == g]
        kp  <- mem[sample.int(length(mem), 1L)]
        vc[q] <- pct(c(setdiff(ix, mem), kp))                       # その群だけ畳む
        vr[q] <- pct(sample(ix, length(ix) - length(mem) + 1L)) }   # 同数を無作為に
      dc[r] <- median(vc); dr[r] <- median(vr) }
    ## 群内の cos（母集団全体のメンバーで）
    mm <- which(gid == g)
    cw <- if (length(mm) >= 2L) { pr <- t(combn(mm, 2))
      median(G[cbind(pr[,1], pr[,2])] / (sdg[pr[,1]]*sdg[pr[,2]])) } else NA_real_
    res[[length(res)+1L]] <- data.table(rank = lab, group = g,
      genes = paste(nm_of(ub[mm]), collapse = " "), size = length(mm),
      n_strategy = length(ii), base = median(p0[ii]),
      collapsed = mean(dc), random = mean(dr),
      net = mean(dc) - mean(dr), cos_within = cw) }
  rbindlist(res) }

cat("\n========== 群ごとの寄与 ==========\n")
RES <- rbindlist(list(one("c23", mk(G_c23)), one("full", mk(G_full))))
fwrite(RES, "collapse_by_group.csv")

for (lab in c("c23","full")) {
  D <- RES[rank == lab][order(net)]
  cat(sprintf("\n[%s] 基準 %.3f\n", lab, RES[rank==lab, median(base)]))
  cat(sprintf("%-5s %6s %7s %7s %7s %7s  %s\n",
              "大きさ","戦略数","畳む前","畳んだ後","無作為","正味","遺伝子（群内 cos）"))
  for (i in seq_len(nrow(D))) { r <- D[i]
    cat(sprintf("%5d %6d %7.3f %7.3f %7.3f %+7.3f  %s (%+.2f)\n",
                r$size, r$n_strategy, r$base, r$collapsed, r$random, r$net,
                substr(r$genes, 1, 38), r$cos_within)) }
  cat(sprintf("  正味の合計 %+.3f（上位 3 群で %+.3f）\n",
              sum(D$net), sum(head(D$net, 3)))) }

cat("\n========== 群内 cos と正味の寄与 ==========\n")
for (lab in c("c23","full")) { D <- RES[rank == lab][!is.na(cos_within)]
  ct <- cor.test(D$cos_within, D$net, method = "spearman")
  cat(sprintf("%-5s rho = %+.3f (p = %s, n = %d)\n", lab, unname(ct$estimate),
              format.pval(ct$p.value, digits = 2), nrow(D))) }

cat("\n========== 読み方 ==========\n")
cat("群内 cos が大きい群（本当に重複している群）ほど正味の低下が大きいなら、\n")
cat("畳むことは意味のある補正である。相関がなければ、低下は重複ではなく\n")
cat("「揃っている遺伝子を落とした」ことによるもので、補正として不適切である。\n")
cat("\ncollapse_by_group.csv を書きました。\n")
