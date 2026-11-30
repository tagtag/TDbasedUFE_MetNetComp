###############################################################################
## 経路の遺伝子を欠損させたとき、実際に何が動くのか
##
## 背景:
##   遺伝子側の特異性(欠損株どうしが似ている)と、代謝物側の特異性(動くのが
##   その経路の代謝物)は別の主張である。前者は後者を含まない。
##   実際、Pentose Phosphate は遺伝子側 AUC 0.758(34種中最大)なのに
##   自分の代謝物は 27/28 位。純粋な非対称の例である。
##   一方 Citric Acid Cycle は遺伝子側 0.766 / 代謝物側 3/28 で両方効く。
##
## やること:
##   対象の経路について、その遺伝子を欠損させた株の平均プロファイルを作り、
##     (1) |変化| の大きいイオンを KEGG 候補と名前つきで並べる
##     (2) どの経路の代謝物が動いているかを AUC の順に並べる
##   分解を通さない。データそのものの事実。
##
## 出力: what_moves.csv
##
## Rscript what_moves.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

TARGETS <- c("Pentose Phosphate Pathway",          # 遺伝子だけ効く
             "Citric Acid Cycle",                   # 両方効く
             "Alanine and Aspartate Metabolism",    # 代謝物側 1 位
             "Cysteine Metabolism")                 # 代謝物側 28 位
TOPN <- 25L; MINN <- 5L; MINM <- 5L; BLK <- 500L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
auc_of <- function(x, ix) { n <- length(x); m <- length(ix); r <- rank(x)
  (sum(r[ix]) - m*(m+1)/2) / (m*(n-m)) }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- nrow(H$U3); NPOS <- H$meta$n_pos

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
  names(y) <- make.names(h, unique=TRUE)
  y$ion <- as.integer(y$ion); y$score <- suppressWarnings(as.numeric(y$score))
  as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
nmcol <- if ("name" %in% names(kp)) "name" else names(kp)[2]
KK <- rbind(data.table(id=kp$id, nm=kp[[nmcol]], score=kp$score, row=kp$ion),
            data.table(id=kn$id, nm=kn[[nmcol]], score=kn$score, row=kn$ion + NPOS))
KK <- KK[row <= NI]
ion_univ <- sort(unique(KK$row)); ipos <- setNames(seq_along(ion_univ), as.character(ion_univ))
kegg2ion <- split(KK$row, KK$id)
## イオンごとの候補(score 降順で先頭 3 つ)
setorder(KK, row, -score)
ion_lab <- KK[, .(lab = paste(head(sprintf("%s %s", id, substr(nm,1,22)), 3),
                              collapse = " | "), ncand = .N), by = row]
setkey(ion_lab, row)
mz <- c(suppressWarnings(as.numeric(D$mz_p[[1]])), suppressWarnings(as.numeric(D$mz_n[[1]])))
if (length(mz) != NI) mz <- rep(NA_real_, NI)

annot <- !is.na(strain2b) & (strain2b %in% names(g2s)); guniv <- which(annot)
subs <- sort(unique(unlist(g2s[strain2b[guniv]])))
gmemb <- lapply(subs, function(s)
           which(vapply(strain2b[guniv], function(b) s %in% g2s[[b]], TRUE)))
imemb <- lapply(subs, function(s) { if (is.null(s2m[[s]])) return(integer(0))
  cs <- unique(unlist(met2kegg[s2m[[s]]]))
  v <- sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]])))
  unname(ipos[as.character(v)]) })
names(gmemb) <- names(imemb) <- subs
ok  <- which(lengths(gmemb) >= MINN & lengths(imemb) >= MINM)
sel <- ok[!(subs[ok] %in% NONPATH)]

###############################################################################
## 1. 株平均プロファイル
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)

###############################################################################
## 2. 対象の経路ごとに読み出す
###############################################################################
out <- list()
for (tg in TARGETS) {
  k <- which(subs == tg)
  if (!length(k) || !(k %in% sel)) { cat(sprintf("\n[%s] 対象外\n", tg)); next }
  g <- guniv[gmemb[[k]]]
  prof <- rowMeans(MM[, g, drop = FALSE])
  ri <- abs(prof[ion_univ])
  own <- imemb[[k]]

  cat(sprintf("\n================ %s ================\n", tg))
  cat(sprintf("欠損株 %d (%s%s)\n", length(g),
              paste(head(strain[g], 12), collapse=" "),
              if (length(g) > 12) " ..." else ""))
  cat(sprintf("自分の代謝物の AUC %.3f (全経路中 %d/%d 位)\n",
              auc_of(ri, own),
              sum(vapply(sel, function(kk) auc_of(ri, imemb[[kk]]), 0) >= auc_of(ri, own)),
              length(sel)))

  ## (2) どの経路の代謝物が動いているか
  a <- vapply(sel, function(kk) auc_of(ri, imemb[[kk]]), 0)
  o <- order(a, decreasing = TRUE)[1:8]
  cat("\n-- 動いている代謝物の経路 (AUC 上位8) --\n")
  for (i in o) cat(sprintf("   %.3f  %s%s\n", a[i], substr(subs[sel[i]], 1, 44),
                           if (sel[i] == k) "   ← 自分" else ""))

  ## (1) 大きく動いたイオン
  oi <- order(abs(prof), decreasing = TRUE)[1:TOPN]
  cat(sprintf("\n-- |変化| 上位%d イオン --\n", TOPN))
  cat(sprintf("%6s %5s %9s %7s %6s %4s  %s\n",
              "ion", "mode", "m/z", "変化", "自前", "候補", "KEGG 候補(score上位3)"))
  for (i in oi) {
    lab <- if (as.character(i) %in% as.character(ion_lab$row))
             ion_lab[J(i)] else NULL
    inown <- (as.character(i) %in% as.character(ion_univ[own]))
    cat(sprintf("%6d %5s %9.4f %+7.3f %6s %4s  %s\n", i,
                if (i <= NPOS) "pos" else "neg", mz[i], prof[i],
                if (inown) "○" else "",
                if (!is.null(lab)) as.character(lab$ncand) else "-",
                if (!is.null(lab)) lab$lab else "(KEGG 候補なし)"))
    out[[length(out)+1L]] <- data.table(subsystem=tg, ion=i,
      mode=if (i <= NPOS) "pos" else "neg", mz=mz[i], change=prof[i],
      in_own=inown, ncand=if (!is.null(lab)) lab$ncand else NA_integer_,
      kegg=if (!is.null(lab)) lab$lab else NA_character_)
  }
}
fwrite(rbindlist(out), "what_moves.csv")
cat("\nwhat_moves.csv を書きました。\n")
cat("\n○ は、そのイオンが自分の経路の代謝物の候補を含むことを示す。\n")
