###############################################################################
## 代謝物側を正しく見る
##
## 直す誤り:
##   成分 l3 の代謝物署名を、|G| が最大の l1 一本で代表させていた。
##   正しくはコアで重みづけた和である:
##     sig_l3(i) = sum_l1  G(l1, l2=const, l3) * U1[i, l1]
##   l3=7 では |G| が 147, 110, 108 と拮抗しており、一本に切ると署名の大半を捨てる。
##
##   そもそも入力は代謝物の変化だけなので、遺伝子側に出て代謝物側に出ないことは
##   原理的にありえない。出ないなら検定が壊れている。
##
## 二通りで見る:
##   A. 分解ベース。コア重みつきの署名 sig_l3 で subsystem の濃縮(AUC)を取り、
##      遺伝子側で最良だった subsystem が代謝物側でも上位かを見る。
##   B. 分解を通さない直接。subsystem の遺伝子を欠損させた株のプロファイルを
##      平均して、実際にどの代謝物が動くかを見る。データそのものの事実なので
##      分解の良し悪しに依らない。
##
## 出力: metabolite_direct.csv
## メモリ: tensor_all.rds 870MB + 株平均 228MB
##
## Rscript metabolite_direct.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

LMAX <- 20L; MINN <- 5L; MINM <- 5L; BLK <- 500L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

auc_of <- function(x, ix) {            # 大きさに依らない効果量
  n <- length(x); m <- length(ix); r <- rank(x)
  (sum(r[ix]) - m*(m+1)/2) / (m*(n-m))
}

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds")
U1 <- H$U1; U3 <- H$U3; core <- H$core; kc <- H$k_const
strain <- H$meta$strain; NI <- nrow(U1); NS <- nrow(U3)

gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) {
  b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b
}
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
  v  <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + H$meta$n_pos))[row <= NI]
ion_univ <- sort(unique(KK$row)); kegg2ion <- split(KK$row, KK$id)
ipos <- setNames(seq_along(ion_univ), as.character(ion_univ))

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
guniv <- which(annot)
subs  <- sort(unique(unlist(g2s[strain2b[guniv]])))
gmemb <- lapply(subs, function(s)
           which(vapply(strain2b[guniv], function(b) s %in% g2s[[b]], TRUE)))
imemb <- lapply(subs, function(s) {
  if (is.null(s2m[[s]])) return(integer(0))
  cs <- unique(unlist(met2kegg[s2m[[s]]]))
  v  <- sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]])))
  unname(ipos[as.character(v)]) })
names(gmemb) <- names(imemb) <- subs
ok  <- which(lengths(gmemb) >= MINN & lengths(imemb) >= MINM)
sel <- ok[!(subs[ok] %in% NONPATH)]
cat(sprintf("両側扱える subsystem %d 種 / 経路のみ %d 種\n", length(ok), length(sel)))

###############################################################################
## A. 分解ベース: コア重みつきの署名
###############################################################################
cat("\n========== A. コア重みつきの代謝物署名 ==========\n")
cat(sprintf("%4s %-30s %8s %8s %6s %9s\n",
            "l3", "遺伝子側 AUC 最大", "AUC遺伝子", "AUCイオン", "順位", "単一l1順位"))
outA <- list()
for (j in 2:LMAX) {
  rg <- abs(U3[guniv, j])
  ag <- vapply(sel, function(k) auc_of(rg, gmemb[[k]]), 0)
  ia <- which.max(ag); k <- sel[ia]
  ## 正しい署名: コアで重みづけた和
  sig <- as.vector(U1 %*% core[, kc, j])
  ri  <- abs(sig[ion_univ])
  ai  <- vapply(sel, function(kk) auc_of(ri, imemb[[kk]]), 0)
  rk  <- sum(ai >= ai[ia])
  ## 比較: 単一 l1 だけの場合
  l1  <- which.max(abs(core[, kc, j]))
  ri1 <- abs(U1[ion_univ, l1])
  ai1 <- vapply(sel, function(kk) auc_of(ri1, imemb[[kk]]), 0)
  rk1 <- sum(ai1 >= ai1[ia])
  cat(sprintf("%4d %-30s %8.3f %8.3f %4d/%d %6d/%d\n", j, substr(subs[k],1,30),
              ag[ia], ai[ia], rk, length(sel), rk1, length(sel)))
  outA[[length(outA)+1L]] <- data.table(mode="core", l3=j, subsystem=subs[k],
                                        auc_gene=ag[ia], auc_ion=ai[ia],
                                        rank_ion=rk, rank_single=rk1, n=length(sel))
}
A <- rbindlist(outA)
cat(sprintf("\n1 位 %d / %d   順位の中央値 %.0f (無関係なら %.0f)   符号検定 p = %s\n",
            sum(A$rank_ion==1), nrow(A), median(A$rank_ion), length(sel)/2,
            format.pval(binom.test(sum(A$rank_ion <= length(sel)/2), nrow(A),
                                   alternative="greater")$p.value)))

###############################################################################
## B. 分解を通さない直接の確認  ★
##    subsystem の遺伝子を欠損させた株のプロファイルを平均して、
##    実際に動くのがその subsystem の代謝物かを見る
###############################################################################
cat("\n========== B. 直接: 欠損株のプロファイル平均 ==========\n")
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)                       # 反復平均(コンスタント方向に相当)
for (s in seq(1L, NI, by = BLK)) {
  e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
}
rm(TT); invisible(gc())
MM <- MM - rowMeans(MM)                       # 全株平均からのずれ
cat(sprintf("  %d イオン x %d 株\n", NI, NS))

cat(sprintf("\n%-34s %5s %8s %6s %8s\n",
            "subsystem", "n遺伝子", "AUC自前", "順位", "p(符号)"))
outB <- list()
for (k in sel) {
  g <- guniv[gmemb[[k]]]                      # その subsystem の株
  prof <- rowMeans(MM[, g, drop = FALSE])     # 欠損株の平均プロファイル
  ri   <- abs(prof[ion_univ])
  ai   <- vapply(sel, function(kk) auc_of(ri, imemb[[kk]]), 0)
  own  <- which(sel == k); rk <- sum(ai >= ai[own])
  cat(sprintf("%-34s %5d %8.3f %4d/%d\n", substr(subs[k],1,34),
              length(g), ai[own], rk, length(sel)))
  outB[[length(outB)+1L]] <- data.table(mode="direct", subsystem=subs[k],
                                        n_gene=length(g), auc_own=ai[own],
                                        rank_own=rk, n=length(sel))
}
B <- rbindlist(outB)
cat(sprintf("\n自分が1位 %d / %d   順位の中央値 %.0f (無関係なら %.0f)\n",
            sum(B$rank_own==1), nrow(B), median(B$rank_own), length(sel)/2))
cat(sprintf("符号検定(順位が中央値より上): p = %s\n",
            format.pval(binom.test(sum(B$rank_own <= length(sel)/2), nrow(B),
                                   alternative="greater")$p.value)))
cat(sprintf("AUC自前の中央値 %.3f (無効果なら 0.5)   t検定 p = %s\n",
            median(B$auc_own),
            format.pval(t.test(B$auc_own, mu = 0.5, alternative="greater")$p.value)))

fwrite(rbind(A[, .(mode, key=as.character(l3), subsystem, auc_gene,
                   auc_ion, rank_ion, n)],
             B[, .(mode, key=subsystem, subsystem, auc_gene=NA_real_,
                   auc_ion=auc_own, rank_ion=rank_own, n)]),
       "metabolite_direct.csv")
cat("\nmetabolite_direct.csv を書きました。\n")
cat("\nB で自分の代謝物が上位に来ないなら、欠損の効果はその経路の代謝物には\n")
cat("出ていない。遺伝子側のまとまりは非特異的な軸によるものということになる。\n")
