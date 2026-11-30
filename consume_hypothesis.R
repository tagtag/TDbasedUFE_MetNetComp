###############################################################################
## 当たる戦略は「標的を分解する酵素を潰す」戦略か
##
## target_shortlist.R で見えたこと:
##   両方 0.95 超は 14 件（独立な標的は 4 種: ditp_c, dpcoa_c, dimp_c, gua_c）。
##   上位はプリン代謝（DITP, DIMP, グアニン, アデノシン, イノシン,
##   デオキシグアノシン, GTP, アデニロコハク酸, 5aizc, fprica）、
##   下位は葉酸・プテリン・パントテン酸・キノン。
##   ditp_c の戦略は deoA deoD xapA rihC amn を並べて潰している。
##   いずれもプリンヌクレオシドを分解する酵素である。
##
## 仮説:
##   単一欠損データで見えるのは加算的な効果だけである。
##   標的を「消費する」酵素を潰す戦略は、一遺伝子ずつでも標的を溜めるので
##   加算的に見える。標的を分岐点から「振り替える」戦略はエピスタシスを
##   要するので見えない。したがって
##     消費酵素の割合が高い戦略ほど、(A') の分位が高い
##   が成り立つはずである。
##
## 分類（iML1515 の化学量論から）:
##   遺伝子 g が標的 T に対して
##     consume  : g の反応のどれかが T を基質として使う（係数 < 0、順方向可）
##     produce  : T を生成する（係数 > 0、順方向可）
##     touch    : どちらか
##     far      : T に触れない
##   可逆反応は両方に数える。
##
## あわせて:
##   - 14 件の当たりが打ち切りなしでも残るか（2:3 の射影の産物でないか）
##
## 出力: consume_hypothesis.csv
##
## Rscript consume_hypothesis.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(9)

NPERM <- 4000L; NGENE <- 1000L; BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料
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

## 遺伝子 -> 反応、反応 -> (代謝物, 係数, 方向)
g2r <- list(); rxm <- list(); rxlb <- c(); rxub <- c()
for (rx in mod$reactions) {
  rid <- rx$id
  rule <- rx$gene_reaction_rule
  if (!is.null(rule) && nzchar(rule))
    for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
      g2r[[b]] <- unique(c(g2r[[b]], rid))
  if (!is.null(rx$metabolites)) rxm[[rid]] <- unlist(rx$metabolites)
  rxlb[rid] <- if (is.null(rx$lower_bound)) -1000 else rx$lower_bound
  rxub[rid] <- if (is.null(rx$upper_bound))  1000 else rx$upper_bound
}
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

###############################################################################
## 1. 戦略
###############################################################################
S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
tgt_ion <- lapply(U$target_id, function(t) {
  cs <- met2kegg[[t]]
  if (is.null(cs)) { base <- sub("_[a-z]$", "", t)
    hit <- names(met2kegg)[sub("_[a-z]$", "", names(met2kegg)) == base]
    cs <- unique(unlist(met2kegg[hit])) }
  if (is.null(cs) || !length(cs)) return(integer(0))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) })
ok <- lengths(tgt_ion) >= 1L
strat <- strat[ok]; U <- U[ok]; tgt_ion <- tgt_ion[ok]
ns <- lengths(strat); NSTR <- length(strat)
cat(sprintf("戦略 %d 件 / 標的 %d 種\n", NSTR, uniqueN(U$target_id)))

###############################################################################
## 2. consume / produce の分類
###############################################################################
## 標的 T と同じ骨格（区画違いを含む）の代謝物 id
tgt_mets <- lapply(U$target_id, function(t) {
  base <- sub("_[a-z]$", "", t)
  ids <- names(rxm); allm <- unique(unlist(lapply(rxm, names)))
  allm[sub("_[a-z]$", "", allm) == base] })

classify <- function(gi_b, tm) {
  rs <- g2r[[gi_b]]; if (is.null(rs)) return(c(0L, 0L))
  cons <- prod <- 0L
  for (r in rs) {
    m <- rxm[[r]]; if (is.null(m)) next
    hit <- intersect(names(m), tm); if (!length(hit)) next
    for (h in hit) {
      s <- m[[h]]
      ## 順方向(ub>0)で係数<0 なら消費、係数>0 なら生成。逆方向(lb<0)は逆
      if ((rxub[r] > 0 && s < 0) || (rxlb[r] < 0 && s > 0)) cons <- 1L
      if ((rxub[r] > 0 && s > 0) || (rxlb[r] < 0 && s < 0)) prod <- 1L } }
  c(cons, prod) }

cat("consume/produce を分類中...\n")
CL <- t(vapply(seq_len(NSTR), function(i) {
  bs <- strain2b[univ][strat[[i]]]; tm <- tgt_mets[[i]]
  if (!length(tm)) return(c(NA_real_, NA_real_, NA_real_))
  m <- vapply(bs, classify, integer(2), tm = tm)
  c(mean(m[1,]), mean(m[2,]), mean(m[1,] | m[2,])) }, numeric(3)))
colnames(CL) <- c("frac_consume", "frac_produce", "frac_touch")
cat(sprintf("標的に触れる遺伝子の割合 中央値 %.3f / 消費側 %.3f\n",
            median(CL[,"frac_touch"], na.rm=TRUE), median(CL[,"frac_consume"], na.rm=TRUE)))
cat(sprintf("消費遺伝子を1つ以上含む戦略 %.0f%%\n", 100*mean(CL[,"frac_consume"] > 0, na.rm=TRUE)))

###############################################################################
## 3. スコアと (A')、打ち切りなしと 2:3 の両方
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
score <- function(p, ii) mean(p[ii]/sdi[ii], na.rm=TRUE)

both <- list()
for (sp in c("full", "c23")) {
  pf <- if (sp == "full") function(ix) rowMeans(MU[, ix, drop=FALSE])
        else               function(ix) as.vector(U23 %*% rowMeans(A[2:3, ix, drop=FALSE]))
  P <- vapply(strat, pf, numeric(NI))
  obs <- vapply(seq_len(NSTR), function(i) score(P[,i], tgt_ion[[i]]), 0)
  pA <- vapply(seq_len(NSTR), function(i) {
    cand <- which(vapply(tgt_ion, function(v) !length(intersect(v, tgt_ion[[i]])), TRUE))
    if (length(cand) < 20L) return(NA_real_)
    j <- sample(cand, min(NPERM, length(cand)))
    mean(vapply(j, function(k) score(P[,i], tgt_ion[[k]]), 0) < obs[i]) }, 0)
  nc <- list()
  for (n in sort(unique(ns))) {
    Mn <- matrix(0, NI, NGENE)
    for (r in seq_len(NGENE)) Mn[, r] <- pf(sample.int(NU, n))
    nc[[as.character(n)]] <- Mn }
  pB <- vapply(seq_len(NSTR), function(i)
          mean(apply(nc[[as.character(ns[i])]], 2, function(p) score(p, tgt_ion[[i]])) < obs[i]), 0)
  both[[sp]] <- data.table(space=sp, obs=obs, pA=pA, pB=pB)
  cat(sprintf("\n[%s] (A') 中央値 %.3f  (B) 中央値 %.3f  両方0.95超 %d 件（期待 %.1f）\n",
              sp, median(pA, na.rm=TRUE), median(pB),
              sum(pA>.95 & pB>.95, na.rm=TRUE), 0.0025*sum(!is.na(pA))))
}

R <- data.table(target=U$target_id, name=ifelse(U$target_id %in% names(met_name),
                 met_name[U$target_id], U$target_id), n_gene=ns,
                frac_consume=CL[,1], frac_produce=CL[,2], frac_touch=CL[,3],
                pA_full=both$full$pA, pB_full=both$full$pB,
                pA_23=both$c23$pA,  pB_23=both$c23$pB,
                genes=vapply(strat, function(v) paste(strain[univ][v], collapse=" "), ""))
fwrite(R, "consume_hypothesis.csv")

###############################################################################
## 4. 仮説の検定
###############################################################################
cat("\n========== 消費酵素の割合と当たりやすさ ==========\n")
for (v in c("pA_23","pA_full","pB_23","pB_full")) {
  for (w in c("frac_consume","frac_produce","frac_touch")) {
    ct <- suppressWarnings(cor.test(R[[w]], R[[v]], method="spearman"))
    cat(sprintf("  %-9s ~ %-13s rho = %+.3f  p = %s\n", v, w,
                ct$estimate, format.pval(ct$p.value, digits=2))) }
  cat("\n") }

cat("-- 消費遺伝子を含むか別 --\n")
R[, grp := ifelse(is.na(frac_consume), "不明",
           ifelse(frac_consume > 0, "消費酵素あり", "消費酵素なし"))]
print(R[, .(件数=.N, pA_23=round(median(pA_23, na.rm=TRUE),3),
            pB_23=round(median(pB_23, na.rm=TRUE),3),
            当たり=sum(pA_23>.95 & pB_23>.95, na.rm=TRUE)), by=grp])
g1 <- R[grp=="消費酵素あり", pA_23]; g0 <- R[grp=="消費酵素なし", pA_23]
if (length(g1) >= 5 && length(g0) >= 5)
  cat(sprintf("\nWilcoxon(消費酵素あり > なし): p = %s\n",
              format.pval(wilcox.test(g1, g0, alternative="greater")$p.value, digits=3)))

cat("\n-- 当たり（2:3 で両方 0.95 超）の内訳 --\n")
TOP <- R[pA_23 > .95 & pB_23 > .95][order(-pA_23)]
if (nrow(TOP)) print(TOP[, .(target, name=substr(name,1,22), n_gene,
                             consume=round(frac_consume,2), touch=round(frac_touch,2),
                             pA_23=round(pA_23,3), pA_full=round(pA_full,3),
                             pB_full=round(pB_full,3))])
cat(sprintf("\nそのうち打ち切りなしでも両方 0.95 超: %d 件\n",
            TOP[pA_full>.95 & pB_full>.95, .N]))
cat("\nconsume_hypothesis.csv を書きました。\n")
cat("\nrho が正で有意なら、単一欠損データが見ているのは加算的な分解阻害であり、\n")
cat("MetNetComp のうち検証できるのはその型の戦略に限られる、と言える。\n")
