###############################################################################
## 特異性が出ないのは、生物学の問題か、測定の分解能の問題か
##
## 分かっていること:
##   subsystem の遺伝子を欠損させると、その subsystem の代謝物は確かに動く
##   (AUC 中央値 0.596, t検定 p = 1.8e-13)。しかし 28 経路の中での順位は
##   チャンスレベル(中央値 12、無関係なら 14)。
##   順位の内訳には規則性があり、上位が中心炭素代謝とアミノ酸、
##   下位が Pentose Phosphate(糖リン酸)と Cysteine。
##   糖リン酸は異性体衝突が最悪の領域である(ヘキソースリン酸 21 化合物が 1 行)。
##
## 問い:
##   順位は、その subsystem のイオン集合の曖昧さで説明できるか。
##     できる   -> 測定の分解能の問題。このデータでは経路特異性は見えない
##     できない -> 生物学の問題。欠損の効果は本当に非特異的
##
## 曖昧さの指標(いずれも大きいほど曖昧):
##   amb_cand  その集合のイオン 1 本あたりの KEGG 候補数(中央値)
##   amb_ion   その集合の化合物 1 個あたりのイオン数(中央値)
##   amb_share 集合のイオンのうち、他の subsystem とも共有されているものの割合
##   purity    集合のイオンのうち、候補 KEGG がその集合の化合物だけのものの割合
##
## Rscript resolution_vs_rank.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

MINN <- 5L; MINM <- 5L; BLK <- 500L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
auc_of <- function(x, ix) { n <- length(x); m <- length(ix); r <- rank(x)
  (sum(r[ix]) - m*(m+1)/2) / (m*(n-m)) }

###############################################################################
## 0. 材料(これまでと同じ)
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- nrow(H$U3)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); s2m <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; if (is.null(sub) || !nzchar(sub)) next
  rule <- rx$gene_reaction_rule
  if (!is.null(rule) && nzchar(rule))
    for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
      g2s[[b]] <- unique(c(g2s[[b]], sub))
  if (!is.null(rx$metabolites)) s2m[[sub]] <- unique(c(s2m[[sub]], names(rx$metabolites)))
}
met2kegg <- list()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs }
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + H$meta$n_pos))[row <= NI]
ion_univ <- sort(unique(KK$row)); ipos <- setNames(seq_along(ion_univ), as.character(ion_univ))
kegg2ion <- split(KK$row, KK$id); ion2kegg <- split(KK$id, KK$row)

annot <- !is.na(strain2b) & (strain2b %in% names(g2s)); guniv <- which(annot)
subs <- sort(unique(unlist(g2s[strain2b[guniv]])))
gmemb <- lapply(subs, function(s)
           which(vapply(strain2b[guniv], function(b) s %in% g2s[[b]], TRUE)))
skegg <- lapply(subs, function(s) if (is.null(s2m[[s]])) character(0) else
                 unique(unlist(met2kegg[s2m[[s]]])))
imemb <- lapply(seq_along(subs), function(i) {
  cs <- skegg[[i]]; v <- sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]])))
  unname(ipos[as.character(v)]) })
names(gmemb) <- names(imemb) <- names(skegg) <- subs
ok  <- which(lengths(gmemb) >= MINN & lengths(imemb) >= MINM)
sel <- ok[!(subs[ok] %in% NONPATH)]
cat(sprintf("経路 %d 種\n", length(sel)))

###############################################################################
## 1. 順位(直接法。metabolite_direct.R の B と同じ)
###############################################################################
cat("\ntensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)

AUCm <- matrix(NA_real_, length(sel), length(sel))
for (a in seq_along(sel)) {
  prof <- rowMeans(MM[, guniv[gmemb[[sel[a]]]], drop = FALSE])
  ri <- abs(prof[ion_univ])
  AUCm[a, ] <- vapply(sel, function(kk) auc_of(ri, imemb[[kk]]), 0)
}
rm(MM); invisible(gc())
auc_own  <- diag(AUCm)
rank_own <- vapply(seq_along(sel), function(a) sum(AUCm[a, ] >= AUCm[a, a]), 0L)

###############################################################################
## 2. 曖昧さの指標
###############################################################################
ncand <- lengths(ion2kegg)                      # イオンごとの KEGG 候補数
nion  <- lengths(kegg2ion)                      # 化合物ごとのイオン数
inmany <- table(unlist(lapply(sel, function(k) imemb[[k]])))  # 何経路に属するか

amb <- rbindlist(lapply(seq_along(sel), function(a) {
  k <- sel[a]; ii <- imemb[[k]]
  rows <- ion_univ[ii]
  cs <- skegg[[k]]; cs <- cs[cs %in% names(kegg2ion)]
  ## そのイオンの候補 KEGG が、この集合の化合物だけか
  pure <- vapply(as.character(rows), function(r)
            all(ion2kegg[[r]] %in% cs), TRUE)
  data.table(subsystem = subs[k], n_gene = length(gmemb[[k]]), n_ion = length(ii),
             amb_cand = median(ncand[as.character(rows)]),
             amb_ion  = if (length(cs)) median(nion[cs]) else NA_real_,
             amb_share = mean(inmany[as.character(rows)] > 1),
             purity   = mean(pure),
             auc_own = auc_own[a], rank_own = rank_own[a])
}))
setorder(amb, rank_own)

cat("\n========== 曖昧さと順位 ==========\n")
print(amb[, .(subsystem = substr(subsystem, 1, 30), n_ion,
              amb_cand = round(amb_cand,1), amb_ion = round(amb_ion,1),
              purity = round(purity,3), auc = round(auc_own,3), rank = rank_own)])

cat("\n--- 順位との相関(Spearman。負なら曖昧なほど順位が悪い) ---\n")
for (v in c("amb_cand","amb_ion","amb_share","purity","n_ion","n_gene")) {
  x <- amb[[v]]; y <- amb$rank_own
  if (all(is.na(x))) next
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  cat(sprintf("  %-10s rho = %+.3f   p = %.3g\n", v, ct$estimate, ct$p.value))
}
cat("\n--- AUC との相関 ---\n")
for (v in c("amb_cand","amb_ion","amb_share","purity")) {
  x <- amb[[v]]; if (all(is.na(x))) next
  ct <- suppressWarnings(cor.test(x, amb$auc_own, method = "spearman"))
  cat(sprintf("  %-10s rho = %+.3f   p = %.3g\n", v, ct$estimate, ct$p.value))
}

cat("\n--- 上位10 と下位10 の比較 ---\n")
top <- amb[1:10]; bot <- amb[(.N-9):.N]
for (v in c("amb_cand","amb_ion","amb_share","purity","n_ion")) {
  if (all(is.na(amb[[v]]))) next
  cat(sprintf("  %-10s 上位 %7.2f / 下位 %7.2f   Wilcoxon p = %.3g\n", v,
              median(top[[v]], na.rm=TRUE), median(bot[[v]], na.rm=TRUE),
              suppressWarnings(wilcox.test(top[[v]], bot[[v]])$p.value)))
}

fwrite(amb, "resolution_vs_rank.csv")
cat("\nresolution_vs_rank.csv を書きました。\n")
cat("\npurity と順位が正の相関(純度が高いほど順位が良い=数字が小さい なら rho は負)\n")
cat("を示すなら、特異性が見えないのは測定の分解能の問題。\n")
cat("どの指標も相関しないなら、生物学的に非特異的ということになる。\n")
