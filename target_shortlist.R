###############################################################################
## 当たりを名指しする - 戦略ごとの候補リスト
##
## target_direction.R で分かったこと:
##   (B) 遺伝子入れ替え  0.660 / p = 2.0e-7 (成分 2:3)  -> 通る
##   (A) 標的入れ替え    0.512 / p = 0.16              -> 通らない
##
##   (A) が通らないのは否定ではなく検出力の問題である。戦略の 90% が
##   270-360 度の同じ扇形を向いており、標的も ade_e / amet_c / dgtp_c /
##   ametam_c / dgsn_c と核酸・SAM 族に集中している。無作為に入れ替えても
##   別の核酸と交換するだけで差が出ない。
##
## 設計を変える:
##   1. (A) を化学的に離れた標的だけで回す。イオン集合が重ならない標的に
##      限れば入れ替えに意味が出る。退化の程度も数字で出す。
##   2. 平均の有意性をやめ、個別の当たりを順位つきで出す。26,792 戦略から
##      「代謝物データが支持する数件」を名指しできればそれが成果物である。
##      全戦略が成功する必要はない。
##
## 出力: target_shortlist.csv（全戦略）/ target_shortlist_top.csv（候補）
##
## Rscript target_shortlist.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(8)

NPERM <- 2000L; NGENE <- 500L; BLK <- 500L; MINN <- 5L; MINION <- 1L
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
## 1. 戦略と標的イオン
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
ok <- lengths(tgt_ion) >= MINION
strat <- strat[ok]; U <- U[ok]; tgt_ion <- tgt_ion[ok]
ns <- lengths(strat); NSTR <- length(strat)
cat(sprintf("戦略 %d 件 / 標的 %d 種\n", NSTR, uniqueN(U$target_id)))

###############################################################################
## 2. (A) が退化していることを数字で示す
###############################################################################
tt <- unique(U$target_id); TI <- tgt_ion[match(tt, U$target_id)]
names(TI) <- tt
jac <- function(a, b) length(intersect(a,b)) / length(union(a,b))
M <- outer(seq_along(tt), seq_along(tt), Vectorize(function(a,b) jac(TI[[a]], TI[[b]])))
diag(M) <- NA
cat(sprintf("\n標的どうしのイオン集合の Jaccard: 中央値 %.3f / 0 の割合 %.0f%%\n",
            median(M, na.rm=TRUE), 100*mean(M == 0, na.rm=TRUE)))
cat(sprintf("イオン集合が完全に一致する標的の組 %.0f%%\n", 100*mean(M == 1, na.rm=TRUE)))

###############################################################################
## 3. プロファイル
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)
MU <- MM[, univ, drop = FALSE]; rm(MM); invisible(gc())
A  <- crossprod(H$U1, MU)
sdi <- apply(MU, 1, sd); sdi[sdi <= 0] <- NA_real_
U23 <- H$U1[, 2:3, drop = FALSE]

prof23 <- function(ix) as.vector(U23 %*% rowMeans(A[2:3, ix, drop = FALSE]))
score  <- function(p, ii) mean(p[ii] / sdi[ii], na.rm = TRUE)

P <- vapply(strat, prof23, numeric(NI))
obs <- vapply(seq_len(NSTR), function(i) score(P[, i], tgt_ion[[i]]), 0)

###############################################################################
## 4. (A') 化学的に離れた標的だけで入れ替える
###############################################################################
cat("\n(A') イオン集合が重ならない標的だけで入れ替え...\n")
pA <- rep(NA_real_, NSTR); nA <- integer(NSTR)
for (i in seq_len(NSTR)) {
  cand <- which(vapply(tgt_ion, function(v) length(intersect(v, tgt_ion[[i]])) == 0L, TRUE))
  nA[i] <- length(cand)
  if (length(cand) < 20L) next
  j <- sample(cand, min(NPERM, length(cand)))
  v <- vapply(j, function(k) score(P[, i], tgt_ion[[k]]), 0)
  pA[i] <- mean(v < obs[i]) }
cat(sprintf("  入れ替え候補数 中央値 %d。検定できた戦略 %d/%d\n",
            median(nA), sum(!is.na(pA)), NSTR))

###############################################################################
## 5. (B) 遺伝子入れ替え
###############################################################################
cat("(B) 遺伝子入れ替え...\n")
nc <- list()
for (n in sort(unique(ns))) {
  Mn <- matrix(0, NI, NGENE)
  for (r in seq_len(NGENE)) Mn[, r] <- prof23(sample.int(NU, n))
  nc[[as.character(n)]] <- Mn }
pB <- vapply(seq_len(NSTR), function(i)
        mean(apply(nc[[as.character(ns[i])]], 2, function(p) score(p, tgt_ion[[i]])) < obs[i]), 0)

cat(sprintf("\n(A') 分位 中央値 %.3f  0.5超 %.0f%%  符号検定 p = %s\n",
            median(pA, na.rm=TRUE), 100*mean(pA>.5, na.rm=TRUE),
            format.pval(binom.test(sum(pA>.5, na.rm=TRUE), sum(!is.na(pA)),
                                   alternative="greater")$p.value)))
cat(sprintf("(B)  分位 中央値 %.3f  0.5超 %.0f%%  符号検定 p = %s\n",
            median(pB), 100*mean(pB>.5),
            format.pval(binom.test(sum(pB>.5), NSTR, alternative="greater")$p.value)))

###############################################################################
## 6. 候補リスト
###############################################################################
RES <- data.table(target = U$target_id,
                  target_name = ifelse(U$target_id %in% names(met_name),
                                       met_name[U$target_id], U$target_id),
                  n_gene = ns, n_ion = as.double(lengths(tgt_ion)),
                  genes = vapply(strat, function(v) paste(strain[univ][v], collapse=" "), ""),
                  effect = obs, pA = pA, pB = pB)
RES[, both := pmin(pA, pB)]
setorder(RES, -both, -effect)
fwrite(RES, "target_shortlist.csv")

TOP <- RES[!is.na(pA) & pA > .95 & pB > .95]
cat(sprintf("\n========== 両方 0.95 超の戦略 %d 件（期待 %.1f 件）==========\n",
            nrow(TOP), 0.0025 * sum(!is.na(pA))))
if (nrow(TOP)) {
  print(TOP[1:min(25, .N), .(target, name = substr(target_name, 1, 26), n_gene,
                             n_ion, effect = round(effect, 3),
                             pA = round(pA, 3), pB = round(pB, 3))])
  cat("\n-- 標的ごとの件数 --\n")
  print(TOP[, .N, by = .(target, name = substr(target_name,1,30))][order(-N)])
  cat("\n-- 上位5件の遺伝子 --\n")
  for (k in seq_len(min(5, nrow(TOP))))
    cat(sprintf("  %-12s (%2d 遺伝子) %s\n", TOP$target[k], TOP$n_gene[k],
                substr(TOP$genes[k], 1, 110)))
}
fwrite(TOP, "target_shortlist_top.csv")

cat("\n-- 標的ごとの中央値（A' の降順、上位15）--\n")
bt <- RES[!is.na(pA), .(件数 = .N, イオン数 = as.double(median(n_ion)),
                        A = round(median(pA), 3), B = round(median(pB), 3),
                        最良A = round(max(pA), 3)),
          by = .(target, name = substr(target_name, 1, 24))][order(-A)]
print(head(bt, 15))
cat("\n-- 同 下位8 --\n"); print(tail(bt, 8))

cat("\ntarget_shortlist.csv / target_shortlist_top.csv を書きました。\n")
cat("\n全戦略が当たる必要はない。両方 0.95 超の戦略が期待件数を明確に上回れば、\n")
cat("その個別の戦略が、代謝物データに支持された実験候補である。\n")
