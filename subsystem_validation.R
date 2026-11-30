###############################################################################
## subsystem の濃縮は、その subsystem の実体と対応しているか
##
## これまで分かっていること:
##   株モードの成分で subsystem の遺伝子が |u| 上位に偏る(上位10% に 31〜57%)。
##   ただしそれは「遺伝子が上位にいる」だけで、成分の意味とは別の話かもしれない。
##
## ここで確かめること:
##   (1) 上位の精度と再現率。上位 K 個のうち何割がその subsystem か(精度)、
##       subsystem の何割が上位に入るか(再現率)。基準線は subsystem の大きさ/1338。
##   (2) 一遺伝子で持っているだけではないか。|u| 最大のメンバーを 1 個、3 個と
##       抜いて Wilcoxon をやり直す。p が崩れるなら外れ値 1 個の話だった。
##   (3) ★ イオン側との対応。コア |G(l1, l2=const, l3)| で最も強く絡む
##       イオン成分 l1 を取り、そこで |u| が大きいイオンが、その subsystem の
##       代謝物かどうかを見る。
##       遺伝子が経路 X、代謝物も経路 X なら、その成分は経路 X の軸である。
##       代謝物が無関係なら、遺伝子側の濃縮は成分の意味と無関係だったことになる。
##   (4) (3) の対照。同じ l1 に対して、他の subsystem の代謝物でも同じくらい
##       出るなら意味がない。全 subsystem について順位を出して、本命が何位かを見る。
##
## 必要: hosvd.rds, fuhrer_cache.rds, aux/iML1515.json, aux/gene_info.csv
##
## Rscript subsystem_validation.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

LMAX <- 20L; MINN <- 5L; MINM <- 5L
TOPK <- c(25L, 50L, 134L)        # 134 = 注釈つき 1,338 株の上位10%

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 分解、遺伝子 -> subsystem、subsystem -> 代謝物 -> KEGG -> イオン
###############################################################################
H <- readRDS("hosvd.rds")
U1 <- H$U1; U3 <- H$U3; core <- H$core; kc <- H$k_const
strain <- H$meta$strain; NS <- nrow(U3)
imode <- H$meta$ion_mode; iidx <- H$meta$ion_index; NI <- nrow(U1)
cat(sprintf("イオン %d (pos %d + neg %d) / 株 %d / コンスタント l2=%d\n",
            NI, H$meta$n_pos, H$meta$n_neg, NS, kc))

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
  if (!is.null(rx$metabolites))
    s2m[[sub]] <- unique(c(s2m[[sub]], names(rx$metabolites)))
}
met2kegg <- list()
for (mt in mod$metabolites) {
  v  <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}

## KEGG -> イオン(連結後の行番号)
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(cbind(kp[, .(id, ion)], row = kp$ion),
            cbind(kn[, .(id, ion)], row = kn$ion + H$meta$n_pos))
KK <- KK[row <= NI]
ion_univ <- sort(unique(KK$row))
cat(sprintf("KEGG 候補のあるイオン: %d / %d\n", length(ion_univ), NI))
kegg2ion <- split(KK$row, KK$id)

sub_ions <- lapply(names(s2m), function(s) {
  cs <- unique(unlist(met2kegg[s2m[[s]]]))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) })
names(sub_ions) <- names(s2m)

###############################################################################
## 1. 株モード側: 所属と、上位の精度・再現率
###############################################################################
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ  <- which(annot); NU <- length(univ)
subs  <- sort(unique(unlist(g2s[strain2b[univ]])))
memb  <- lapply(subs, function(s)
           which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(memb) <- subs
keep <- which(lengths(memb) >= MINN)
cat(sprintf("注釈つき株 %d / subsystem %d 種\n", NU, length(keep)))

wil <- function(r, ix) suppressWarnings(
  wilcox.test(r[ix], r[-ix], alternative = "greater")$p.value)

cat("\n========== 1. 上位の精度と再現率 ==========\n")
cat(sprintf("%4s %-34s %5s %8s %s\n", "l3", "subsystem", "n", "p",
            paste(sprintf("%16s", paste0("上位", TOPK, " 精度/再現")), collapse="")))
best <- list()
for (j in 2:LMAX) {
  r <- rank(abs(U3[univ, j]))
  p <- vapply(keep, function(k) wil(r, memb[[k]]), 0)
  k <- keep[which.min(p)]; ix <- memb[[k]]; sname <- subs[k]
  o <- order(abs(U3[univ, j]), decreasing = TRUE)
  cells <- vapply(TOPK, function(K) {
    hit <- sum(o[1:K] %in% ix)
    sprintf("%5.0f%%/%4.0f%%", 100*hit/K, 100*hit/length(ix)) }, "")
  cat(sprintf("%4d %-34s %5d %8.2g %s\n", j, substr(sname, 1, 34),
              length(ix), min(p), paste(sprintf("%16s", cells), collapse="")))
  best[[as.character(j)]] <- list(k = k, name = sname, ix = ix, p = min(p))
}
cat(sprintf("基準線の精度 = subsystem の大きさ / %d。TCA(21遺伝子)なら 1.6%%。\n", NU))

###############################################################################
## 2. 一遺伝子で持っていないか
###############################################################################
cat("\n========== 2. 上位メンバーを抜いたときの p ==========\n")
cat(sprintf("%4s %-34s %9s %9s %9s\n", "l3", "subsystem", "そのまま", "-1個", "-3個"))
for (j in 2:LMAX) {
  b <- best[[as.character(j)]]; r <- rank(abs(U3[univ, j]))
  ord <- b$ix[order(abs(U3[univ, j])[b$ix], decreasing = TRUE)]
  p1 <- if (length(ord) > 1) wil(r, setdiff(b$ix, ord[1])) else NA
  p3 <- if (length(ord) > 3) wil(r, setdiff(b$ix, ord[1:3])) else NA
  cat(sprintf("%4d %-34s %9.2g %9.2g %9.2g\n", j, substr(b$name,1,34), b$p, p1, p3))
}
cat("抜いて p が桁で崩れるなら、少数の外れ値が持っていただけ。\n")

###############################################################################
## 3. イオン側との対応  ★ ここが本題
###############################################################################
cat("\n========== 3. 絡むイオン成分に、その subsystem の代謝物が来るか ==========\n")
sub_ok <- names(sub_ions)[lengths(sub_ions) >= MINM]
cat(sprintf("代謝物をイオンに落とせた subsystem: %d 種\n", length(sub_ok)))

cat(sprintf("\n%4s %-30s %4s %9s %9s %6s %6s\n",
            "l3", "subsystem", "l1*", "|G|", "p(イオン)", "順位", "/全体"))
res <- list()
for (j in 2:LMAX) {
  b <- best[[as.character(j)]]
  if (!(b$name %in% sub_ok)) { cat(sprintf("%4d %-30s  --  代謝物をイオンに落とせず\n",
                                           j, substr(b$name,1,30))); next }
  g <- abs(core[, kc, j]); l1 <- which.max(g)
  ri <- rank(abs(U1[ion_univ, l1]))
  pos_of <- function(s) { ii <- match(sub_ions[[s]], ion_univ); ii[!is.na(ii)] }
  pall <- vapply(sub_ok, function(s) { ii <- pos_of(s)
    if (length(ii) < MINM) NA_real_ else wil(ri, ii) }, 0)
  pme  <- pall[b$name]
  rk   <- sum(pall <= pme, na.rm = TRUE)
  cat(sprintf("%4d %-30s %4d %9.3g %9.2g %6d %6d\n", j, substr(b$name,1,30),
              l1, g[l1], pme, rk, sum(!is.na(pall))))
  res[[length(res)+1L]] <- data.table(l3=j, subsystem=b$name, p_gene=b$p,
                                      l1=l1, G=g[l1], p_ion=pme, rank_ion=rk)
}
cat("\n順位は、その l1 で全 subsystem の代謝物を試したときの本命の順位。\n")
cat("1 位か上位なら、遺伝子側と代謝物側が同じ経路を指している。\n")
cat("順位が真ん中あたりなら、遺伝子側の濃縮は成分の意味とは無関係だった。\n")

R <- rbindlist(res)
cat(sprintf("\n本命が 1 位: %d / %d   上位3位以内: %d\n",
            sum(R$rank_ion == 1), nrow(R), sum(R$rank_ion <= 3)))
cat(sprintf("イオン側 p<0.05 : %d / %d\n", sum(R$p_ion < .05, na.rm=TRUE), nrow(R)))
cat(sprintf("順位の中央値 %.0f (無関係なら %.0f あたり)\n",
            median(R$rank_ion), length(sub_ok)/2))

fwrite(R, "subsystem_validation.csv")
cat("\nsubsystem_validation.csv を書きました。\n")
