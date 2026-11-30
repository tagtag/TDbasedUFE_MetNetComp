###############################################################################
## 戦略が向いている方向に、その戦略の標的化合物が乗っているか
##
## component_2_3.R で見えたこと:
##   戦略の 62% が 300-330 度の扇形に集まる。その扇形の戦略の標的は
##   ade_e, amet_c, dgtp_c, ametam_c, dgsn_c。
##   第2成分の正極はアデニン・アデノシン/AMP/デオキシグアノシン・
##   プトレシン・スペルミジン。標的そのものである。
##   ただし 10 個の目視一致にすぎない。形式化する。
##
## 問い:
##   戦略 i の遗伝子を欠損させた株の平均プロファイルにおいて、
##   戦略 i 自身の標的化合物のイオンは上がるか。
##
##   これは多重欠損の実測ではないので「生産の予測」そのものではない。
##   単一欠損の平均が標的の方向を向いているか、という弱い版である。
##   それでも標的ラベルはこれまで一切使っていないので、情報は独立している。
##
## 帰無(二つ立てる。どちらも必要):
##   (A) 標的の入れ替え  - 戦略の遺伝子集合はそのまま、標的だけ他の戦略のものに
##       入れ替える。「どの戦略でも上がるイオンがある」を潰す。
##   (B) 遺伝子の入れ替え - 標的はそのまま、遺伝子集合を母集団から無作為に。
##       「その標的のイオンはいつも上がる」を潰す。
##
## 符号に意味がある。成長共役生産なら標的は溜まる方向。|変化| ではなく符号つき。
##
## 出力: target_direction.csv
##
## Rscript target_direction.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(7)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; MINION <- 1L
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
## 代謝物 id -> KEGG
met2kegg <- list()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs }
cat(sprintf("iML1515: KEGG のついた代謝物 %d\n", length(met2kegg)))

## KEGG -> イオン
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + NPOS))[row <= NI]
kegg2ion <- split(KK$row, KK$id)
cat(sprintf("イオンに紐づく KEGG 化合物 %d\n", length(kegg2ion)))

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

###############################################################################
## 1. 戦略と、その標的のイオン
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

## 標的 -> イオン。MetNetComp の target_id は BiGG の代謝物 id
tgt_ion <- lapply(U$target_id, function(t) {
  cs <- met2kegg[[t]]
  if (is.null(cs)) {                      # ade_e と ade_c のような区画違いを許す
    base <- sub("_[a-z]$", "", t)
    hit <- names(met2kegg)[sub("_[a-z]$", "", names(met2kegg)) == base]
    cs <- unique(unlist(met2kegg[hit])) }
  if (is.null(cs) || !length(cs)) return(integer(0))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) })
ok <- lengths(tgt_ion) >= MINION
cat(sprintf("戦略 %d 件のうち、標的をイオンに落とせたもの %d 件（標的 %d 種）\n",
            length(strat), sum(ok), uniqueN(U$target_id[ok])))
strat <- strat[ok]; U <- U[ok]; tgt_ion <- tgt_ion[ok]
ns <- lengths(strat); NSTR <- length(strat)
POOL <- sort(unique(unlist(strat)))
cat(sprintf("標的のイオン数 中央値 %.0f（1-%d）\n",
            median(lengths(tgt_ion)), max(lengths(tgt_ion))))

###############################################################################
## 2. プロファイル
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)
MU <- MM[, univ, drop = FALSE]                       # NI x NU
A  <- crossprod(H$U1, MU)                            # 50 x NU
rm(MM); invisible(gc())

## イオンごとに尺度をそろえる(高強度イオンが常に勝つのを防ぐ)
sdi <- apply(MU, 1, sd); sdi[sdi <= 0] <- NA_real_

## 戦略の平均プロファイル。打ち切りなしと 2:3 の二通り
prof_full <- function(ix) rowMeans(MU[, ix, drop = FALSE])
prof_23   <- function(ix) as.vector(H$U1[, 2:3] %*% rowMeans(A[2:3, ix, drop = FALSE]))
## 標的イオンでの符号つきの動き(イオン方向に標準化して平均)
score <- function(p, ii) mean(p[ii] / sdi[ii], na.rm = TRUE)

###############################################################################
## 3. 検定
###############################################################################
run <- function(profun, lab) {
  P <- vapply(strat, profun, numeric(NI))             # NI x NSTR
  obs <- vapply(seq_len(NSTR), function(i) score(P[, i], tgt_ion[[i]]), 0)

  ## (A) 標的の入れ替え
  pa <- numeric(NSTR)
  for (i in seq_len(NSTR)) {
    j <- sample(setdiff(seq_len(NSTR), i), min(R1, NSTR-1L))
    v <- vapply(j, function(k) score(P[, i], tgt_ion[[k]]), 0)
    pa[i] <- mean(v < obs[i]) }

  ## (B) 遺伝子の入れ替え(大きさごとに帰無を作って使い回す)
  nc <- list()
  for (n in sort(unique(ns))) {
    M <- matrix(0, NI, 200L)
    for (r in 1:200L) M[, r] <- profun(sample.int(NU, n))
    nc[[as.character(n)]] <- M }
  pb <- vapply(seq_len(NSTR), function(i) {
    M <- nc[[as.character(ns[i])]]
    mean(apply(M, 2, function(p) score(p, tgt_ion[[i]])) < obs[i]) }, 0)

  cat(sprintf("\n========== %s ==========\n", lab))
  cat(sprintf("標的の動き(符号つき、イオン方向に標準化) 中央値 %+.4f\n", median(obs)))
  cat(sprintf("(A) 標的入れ替え : 分位 中央値 %.3f  0.5超 %.0f%%  符号検定 p = %s\n",
              median(pa), 100*mean(pa>.5),
              format.pval(binom.test(sum(pa>.5), NSTR, alternative="greater")$p.value)))
  cat(sprintf("(B) 遺伝子入れ替え: 分位 中央値 %.3f  0.5超 %.0f%%  符号検定 p = %s\n",
              median(pb), 100*mean(pb>.5),
              format.pval(binom.test(sum(pb>.5), NSTR, alternative="greater")$p.value)))
  cat(sprintf("両方 0.5 超 %.0f%% (独立なら 25%%)\n", 100*mean(pa>.5 & pb>.5)))
  data.table(space=lab, target=U$target_id, n=ns, n_ion=lengths(tgt_ion),
             obs=obs, pct_targetperm=pa, pct_geneperm=pb)
}

RES <- rbindlist(list(run(prof_full, "打ち切りなし"), run(prof_23, "成分 2:3")))
fwrite(RES, "target_direction.csv")

###############################################################################
## 4. 標的ごと
###############################################################################
for (sp in unique(RES$space)) {
  R <- RES[space == sp]
  bt <- R[, .(件数=.N, イオン数=median(n_ion), A=round(median(pct_targetperm),3),
              B=round(median(pct_geneperm),3)), by=target][order(-A)]
  cat(sprintf("\n-- %s 標的ごと(A の上位12と下位6) --\n", sp))
  print(head(bt, 12)); cat("   ...\n"); print(tail(bt, 6))
}
cat("\ntarget_direction.csv を書きました。\n")
cat("\n読み方: (A) と (B) の両方が 0.5 を超えるなら、戦略の遺伝子群は\n")
cat("自分の標的が溜まる方向を向いている。片方だけなら交絡が残っている。\n")
