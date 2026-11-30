###############################################################################
## 標的の制御性と、代謝物データの標的主効果は繋がるか
##
## これまでの位置:
##   交互作用の検定は否定だった（戦略ごとの情報はない、p = 0.81 / 0.22）。
##   しかし加法モデルの「標的の主効果」は実在し、二つの表現で再現していた
##   （上位 dcamp_c, fprica_c, アデノシン類 / 下位 dCMP, XTP, 2omph_c）。
##   それを「データについての記述」と片付けたが、MetNetComp 側には標的ごとの
##   制御性の情報がある。一度も使っていない。
##
## 制御性（MetNetComp が標的ごとに持っているもの）:
##   - 最小戦略が何通りあるか（多いほど制御しやすい）
##   - 最小で何遺伝子必要か（少ないほど制御しやすい）
##   - 生産速度・増殖速度（CSV の数値列。列名はデータで確認する）
##
## 問い:
##   標的の主効果は制御性と相関するか。
##     する   -> 代謝物データとモデルが標的の水準で繋がる。戦略ごとの特異性が
##               無くても成立する主張である。
##     しない -> 主効果はイオンの性質（どのイオンか、負荷量はどうか）だけで
##               決まっており、MetNetComp とは無関係。
##
## 交絡の統制: 標的のイオン数と、その標的の戦略の大きさを偏相関で外す。
##
## 出力: controllability.csv
##
## Rscript controllability.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(13)

BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
pcor <- function(x, y, Z) {     # 偏 Spearman。Z は行列（複数の統制変数）
  ok <- stats::complete.cases(x, y, Z); if (sum(ok) < 10) return(c(NA, NA))
  x <- rank(x[ok]); y <- rank(y[ok]); Z <- apply(as.matrix(Z)[ok,,drop=FALSE], 2, rank)
  rx <- resid(lm(x ~ Z)); ry <- resid(lm(y ~ Z))
  ct <- suppressWarnings(cor.test(rx, ry)); c(ct$estimate, ct$p.value) }

###############################################################################
## 0. MetNetComp の中身を確認する（列名を仮定しない）
###############################################################################
S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
cat("========== metnetcomp CSV の列 ==========\n")
for (cn in names(S0)) cat(sprintf("  %-22s %-10s  例: %s\n", cn, class(S0[[cn]])[1],
                                  substr(paste(head(unique(S0[[cn]]), 3), collapse=" | "), 1, 60)))
numcol <- names(S0)[vapply(S0, is.numeric, TRUE)]
cat(sprintf("\n数値列: %s\n", paste(numcol, collapse=", ")))
cat(sprintf("全戦略 %d / 標的 %d\n", nrow(S0), uniqueN(S0$target_id)))

###############################################################################
## 1. 制御性（全データベースから。測定の有無で絞らない）
###############################################################################
S0[, ngene_all := vapply(strsplit(genes_b, " "), length, 0L)]
CTL <- S0[, c(list(n_strategy = .N,
                   min_gene   = as.double(min(ngene_all)),
                   med_gene   = as.double(median(ngene_all))),
              lapply(.SD, function(v) as.double(median(v, na.rm = TRUE)))),
          by = target_id, .SDcols = setdiff(numcol, "ngene_all")]
cat(sprintf("\n制御性の表: %d 標的 x %d 列\n", nrow(CTL), ncol(CTL)-1L))
cat("戦略数の分布: "); print(summary(CTL$n_strategy))
cat("最小遺伝子数の分布: "); print(summary(CTL$min_gene))

###############################################################################
## 2. 材料（これまでと同じ）
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- length(strain); NPOS <- H$meta$n_pos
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
met2kegg <- list(); met_name <- c()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
  if (!is.null(mt$name)) met_name[mt$id] <- mt$name }
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + NPOS))[row <= NI]
kegg2ion <- split(KK$row, KK$id)
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]; ns <- lengths(strat); NSTR <- length(strat)
ion_of <- function(t) { cs <- met2kegg[[t]]
  if (is.null(cs)) { base <- sub("_[a-z]$", "", t)
    hit <- names(met2kegg)[sub("_[a-z]$", "", names(met2kegg)) == base]
    cs <- unique(unlist(met2kegg[hit])) }
  if (is.null(cs) || !length(cs)) return(integer(0))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) }
TGT <- sort(unique(U$target_id)); TI <- lapply(TGT, ion_of); names(TI) <- TGT
keepT <- lengths(TI) >= 1L
cat(sprintf("\n解析対象: 戦略 %d / 標的 %d（イオンに落とせたもの %d）\n",
            NSTR, length(TGT), sum(keepT)))

###############################################################################
## 3. 標的の主効果と、標的ごとの coherence
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)
MU <- MM[, univ, drop=FALSE]; rm(MM); invisible(gc())
A <- crossprod(H$U1, MU)
sdi <- apply(MU, 1, sd); sdi[sdi <= 0] <- NA_real_
U23 <- H$U1[, 2:3, drop=FALSE]

TT2 <- TGT[keepT]; TI2 <- TI[keepT]; ti <- match(U$target_id, TT2)
EFF <- list(); COH <- list()
for (sp in c("c23","full")) {
  pf <- if (sp=="full") function(ix) rowMeans(MU[, ix, drop=FALSE])
        else            function(ix) as.vector(U23 %*% rowMeans(A[2:3, ix, drop=FALSE]))
  P <- vapply(strat, pf, numeric(NI))
  SM <- matrix(0, NSTR, length(TT2))
  for (t in seq_along(TT2)) { ii <- TI2[[t]]
    SM[, t] <- colMeans(P[ii, , drop=FALSE] / sdi[ii], na.rm=TRUE) }
  mp <- medpolish(SM, eps=1e-6, maxiter=30, trace.iter=FALSE)
  EFF[[sp]] <- mp$col
  ## 標的ごとの coherence（その標的の戦略の分位の中央値）
  Y <- if (sp=="c23") A[2:3,,drop=FALSE] else MU
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n<-length(ix); sum(G[ix,ix])/(n*sum(dg[ix])) }
  ncl <- list()
  for (n in sort(unique(ns))) { v <- numeric(1000L)
    for (r in 1:1000L) v[r] <- coh(sample.int(NU, n)); ncl[[as.character(n)]] <- v }
  pa <- vapply(strat, function(ix) mean(ncl[[as.character(length(ix))]] < coh(ix)), 0)
  COH[[sp]] <- vapply(seq_along(TT2), function(t) {
    k <- which(ti == t); if (!length(k)) NA_real_ else median(pa[k]) }, 0)
}
rm(MU); invisible(gc())

###############################################################################
## 4. 突き合わせ
###############################################################################
R <- data.table(target = TT2,
                name = substr(ifelse(TT2 %in% names(met_name), met_name[TT2], TT2), 1, 26),
                n_ion = as.double(lengths(TI2)),
                n_strat_used = as.double(tabulate(ti, nbins = length(TT2))),
                med_size_used = vapply(seq_along(TT2), function(t) {
                  k <- which(ti == t); if (!length(k)) NA_real_ else median(ns[k]) }, 0),
                eff_c23 = EFF$c23, eff_full = EFF$full,
                coh_c23 = COH$c23, coh_full = COH$full)
R <- merge(R, CTL, by.x = "target", by.y = "target_id", all.x = TRUE)
fwrite(R, "controllability.csv")

CTLV <- setdiff(names(CTL), "target_id")
cat("\n========== 制御性 vs 標的の主効果（偏 Spearman、イオン数と戦略の大きさを統制）==========\n")
for (y in c("eff_c23","eff_full","coh_c23","coh_full")) {
  cat(sprintf("\n-- %s --\n", y))
  for (x in CTLV) {
    if (all(is.na(R[[x]])) || length(unique(R[[x]])) < 5) next
    r0 <- suppressWarnings(cor.test(R[[x]], R[[y]], method="spearman"))
    r1 <- pcor(R[[x]], R[[y]], R[, .(n_ion, med_size_used)])
    cat(sprintf("  %-16s 単純 rho = %+.3f (p = %-9s)   偏 rho = %+.3f (p = %s)\n",
                x, r0$estimate, format.pval(r0$p.value, digits=2),
                r1[1], format.pval(r1[2], digits=2))) }
}

cat("\n========== 主効果の上位・下位と、その制御性 ==========\n")
show <- function(sp) {
  cat(sprintf("\n-- %s 主効果の上位10 --\n", sp))
  print(head(R[order(-get(paste0("eff_",sp)))][, .(target, name,
        eff=round(get(paste0("eff_",sp)),3), n_ion, n_strategy, min_gene,
        coh=round(get(paste0("coh_",sp)),3))], 10))
  cat(sprintf("-- %s 主効果の下位10 --\n", sp))
  print(head(R[order(get(paste0("eff_",sp)))][, .(target, name,
        eff=round(get(paste0("eff_",sp)),3), n_ion, n_strategy, min_gene,
        coh=round(get(paste0("coh_",sp)),3))], 10)) }
show("c23"); show("full")

cat("\ncontrollability.csv を書きました。\n")
cat("\n相関があれば、代謝物データとモデルは標的の水準で繋がっている。\n")
cat("戦略ごとの特異性が無くても成立する主張であり、交互作用の否定とは両立する。\n")
cat("相関が無ければ、主効果はイオンの性質だけで決まっており、MetNetComp とは無関係。\n")
