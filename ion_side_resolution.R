###############################################################################
## イオン側の集合は、そもそも subsystem を区別できるのか
##
## 前の結果:
##   遺伝子側で有意だった subsystem の順位が、対応するイオン成分で中央値 23/40。
##   無関係なら 20 なので、対応が取れていない。
##
## ただし結論の前に潰すべきもの:
##   KEGG 候補のあるイオンは 7,534 中 3,130 のみ。KEGG -> イオンは精密質量での
##   対応づけなので多対多(異性体の問題)。40 個の subsystem の代謝物集合が、
##   イオンに落とした段階でほとんど同じになっていたら、順位は最初から意味を
##   持たない。検定が負けたのではなく成立していなかったことになる。
##
## 確かめること:
##   (1) イオン集合の大きさと、対どうしの重なり(Jaccard)
##   (2) 成分ごとに 40 個の p を並べたときの散らばり。
##       いつも同じ subsystem が勝つなら分解能がない
##   (3) イオン側だけの陽性対照:
##       代謝物 -> イオンの対応をシャッフルしたときと比べて、実測の p が
##       小さくなっているか。なっていなければ、イオン側は何も見ていない
##
## Rscript ion_side_resolution.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

MINM <- 5L; NPERM <- 200L; LION <- 12L   # 見るイオン成分 l1 = 2..LION

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

H <- readRDS("hosvd.rds"); U1 <- H$U1; NI <- nrow(U1)
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
s2m <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; if (is.null(sub) || !nzchar(sub)) next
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
KK <- rbind(data.table(id = kp$id, row = kp$ion),
            data.table(id = kn$id, row = kn$ion + H$meta$n_pos))[row <= NI]
ion_univ <- sort(unique(KK$row)); NU <- length(ion_univ)
kegg2ion <- split(KK$row, KK$id)
cat(sprintf("KEGG 候補のあるイオン: %d / %d\n", NU, NI))
cat(sprintf("1 KEGG 化合物あたりのイオン数: 中央値 %.0f / 最大 %d\n",
            median(lengths(kegg2ion)), max(lengths(kegg2ion))))
cat(sprintf("1 イオンあたりの KEGG 候補数 : 中央値 %.0f / 最大 %d\n",
            median(table(KK$row)), max(table(KK$row))))

si <- lapply(names(s2m), function(s) {
  cs <- unique(unlist(met2kegg[s2m[[s]]]))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) })
names(si) <- names(s2m)
si <- si[lengths(si) >= MINM]
NSUB <- length(si)
cat(sprintf("イオンに落とせた subsystem: %d 種\n", NSUB))

###############################################################################
## 1. 集合の大きさと重なり
###############################################################################
cat("\n========== 1. イオン集合の大きさと重なり ==========\n")
cat("大きさ: "); print(summary(lengths(si)))
cat(sprintf("母集団 %d に対する割合: 中央値 %.1f%% / 最大 %.1f%%\n",
            NU, 100*median(lengths(si))/NU, 100*max(lengths(si))/NU))

B <- matrix(0L, NSUB, NU)
pos <- setNames(seq_len(NU), as.character(ion_univ))
for (i in seq_len(NSUB)) B[i, pos[as.character(si[[i]])]] <- 1L
inter <- tcrossprod(B); uni <- outer(lengths(si), lengths(si), "+") - inter
J <- inter/uni; diag(J) <- NA
cat(sprintf("対どうしの Jaccard: 中央値 %.3f / 75%% %.3f / 最大 %.3f\n",
            median(J, na.rm=TRUE), quantile(J, .75, na.rm=TRUE), max(J, na.rm=TRUE)))
## 包含率: 小さい方の何割が大きい方に含まれるか
ovl <- inter / outer(lengths(si), lengths(si), pmin); diag(ovl) <- NA
cat(sprintf("包含率(小さい方基準): 中央値 %.3f / 75%% %.3f\n",
            median(ovl, na.rm=TRUE), quantile(ovl, .75, na.rm=TRUE)))
cat("Jaccard が 0.5 を超えるようなら、集合は実質同じものになっている。\n")

###############################################################################
## 2. 成分ごとの p の散らばりと、勝つ subsystem
###############################################################################
cat("\n========== 2. 成分ごとの 40 個の p ==========\n")
wil <- function(r, ix) suppressWarnings(
  wilcox.test(r[ix], r[-ix], alternative = "greater")$p.value)
ixs <- lapply(si, function(v) pos[as.character(v)])

cat(sprintf("%4s %10s %10s %8s  %s\n", "l1", "最小p", "中央p", "p<0.05", "最小の subsystem"))
Pm <- matrix(NA_real_, LION - 1L, NSUB)
for (j in 2:LION) {
  r <- rank(abs(U1[ion_univ, j]))
  p <- vapply(ixs, function(ix) wil(r, ix), 0)
  Pm[j - 1L, ] <- p
  cat(sprintf("%4d %10.2g %10.2g %8d  %s\n", j, min(p), median(p), sum(p < .05),
              substr(names(si)[which.min(p)], 1, 44)))
}
tb <- table(names(si)[apply(Pm, 1, which.min)])
cat("\n最小 p を取った回数:\n"); print(sort(tb, decreasing = TRUE))
cat("いつも同じ subsystem が勝つなら、分解能がない。\n")

###############################################################################
## 3. イオン側だけの陽性対照(対応をシャッフルする)
###############################################################################
cat(sprintf("\n========== 3. 代謝物→イオンの対応をシャッフル (%d 回) ==========\n", NPERM))
cat("実測の p と、集合の大きさを保ったまま無作為にイオンを選んだときの p を比べる。\n")
cat(sprintf("%4s %12s %12s %10s\n", "l1", "実測の最小p", "シャッフル中央", "分位"))
for (j in 2:LION) {
  r <- rank(abs(U1[ion_univ, j]))
  obs <- min(vapply(ixs, function(ix) wil(r, ix), 0))
  nul <- numeric(NPERM)
  for (b in seq_len(NPERM)) {
    pp <- vapply(lengths(si), function(n) wil(r, sample.int(NU, n)), 0)
    nul[b] <- min(pp)
  }
  cat(sprintf("%4d %12.2g %12.2g %9.3f\n", j, obs, median(nul), mean(nul <= obs)))
}
cat("\n分位が小さい(0 に近い)なら、実測の方が強い = イオン側は何か見ている。\n")
cat("0.5 前後なら、実測はシャッフルと区別がつかない = イオン側は何も見ていない。\n")
