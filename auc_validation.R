###############################################################################
## 効果量(AUC)でやり直す
##
## 直す誤り:
##   subsystem どうしを p 値で比べていた。p は効果の大きさではなく検出力を含むので、
##   同じ効果でも集合が大きいほど p は小さくなる。実際、イオン側で勝つのは
##   11 成分中 7 本で Extracellular exchange(975 イオン = 母集団の 31%、最大)、
##   遺伝子側で勝つのは Cofactor and Prosthetic Group Biosynthesis
##   (135 遺伝子 = 34 種中最大)だった。size の artifact である。
##
## 置き換え:
##   順位和 W から AUC を出す。
##     AUC = (W - m(m+1)/2) / (m(n-m))
##   集合のメンバーが非メンバーより上位に来る確率そのもので、大きさに依らない。
##   0.5 が無効果。p は参考として併記するが、順位付けには使わない。
##
## 問い(前と同じ):
##   遺伝子側で効果量が最大の subsystem は、コア |G| で対応づくイオン成分でも
##   効果量が上位に来るか。来れば成分はその経路の軸。来なければ無関係。
##
## 出力: auc_validation.csv
##
## Rscript auc_validation.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

LMAX <- 20L; MINN <- 5L; MINM <- 5L
## 経路ではない大括り。除いた場合も併せて見る。
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

## 順位和から AUC と z を出す(tie 補正つき、wilcox.test は呼ばない)
auc_z <- function(x, ix) {            # x: 値, ix: 集合の添字
  n <- length(x); m <- length(ix)
  r <- rank(x); W <- sum(r[ix])
  a <- (W - m*(m+1)/2) / (m*(n-m))
  tt <- table(r); tie <- sum(tt^3 - tt)
  v  <- m*(n-m)/12 * ((n+1) - tie/(n*(n-1)))
  z  <- (W - m*(n+1)/2) / sqrt(v)
  c(auc = a, z = z, p = pnorm(z, lower.tail = FALSE))
}

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds")
U1 <- H$U1; U3 <- H$U3; core <- H$core; kc <- H$k_const
strain <- H$meta$strain; NI <- nrow(U1)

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

## 遺伝子側の母集団と所属
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
guniv <- which(annot)
subs  <- sort(unique(unlist(g2s[strain2b[guniv]])))
gmemb <- lapply(subs, function(s)
           which(vapply(strain2b[guniv], function(b) s %in% g2s[[b]], TRUE)))
names(gmemb) <- subs
## イオン側の所属
ipos <- setNames(seq_along(ion_univ), as.character(ion_univ))
imemb <- lapply(subs, function(s) {
  if (is.null(s2m[[s]])) return(integer(0))
  cs <- unique(unlist(met2kegg[s2m[[s]]]))
  v  <- sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]])))
  unname(ipos[as.character(v)]) })
names(imemb) <- subs

ok <- which(lengths(gmemb) >= MINN & lengths(imemb) >= MINM)
cat(sprintf("両側とも扱える subsystem: %d 種\n", length(ok)))
cat(sprintf("遺伝子側の母集団 %d / イオン側 %d\n", length(guniv), length(ion_univ)))

###############################################################################
## 1. size の artifact を確認する
###############################################################################
cat("\n========== 1. 集合の大きさと p / AUC の関係 ==========\n")
rg <- abs(U3[guniv, 4]); ri <- abs(U1[ion_univ, 2])
tg <- t(vapply(ok, function(k) auc_z(rg, gmemb[[k]]), c(0,0,0)))
ti <- t(vapply(ok, function(k) auc_z(ri, imemb[[k]]), c(0,0,0)))
cat(sprintf("遺伝子側(l3=4): 大きさと log p の相関 %.3f / 大きさと AUC の相関 %.3f\n",
            cor(log(lengths(gmemb)[ok]), log(tg[, "p"] + 1e-300)),
            cor(log(lengths(gmemb)[ok]), tg[, "auc"])))
cat(sprintf("イオン側(l1=2) : 大きさと log p の相関 %.3f / 大きさと AUC の相関 %.3f\n",
            cor(log(lengths(imemb)[ok]), log(ti[, "p"] + 1e-300)),
            cor(log(lengths(imemb)[ok]), ti[, "auc"])))
cat("log p が大きさと強く相関し、AUC がしなければ、p で比べたのが誤りだったことになる。\n")

###############################################################################
## 2. 遺伝子側: 効果量で選び直す
###############################################################################
cat("\n========== 2. 遺伝子側 (AUC で順位付け) ==========\n")
cat(sprintf("%4s %-38s %5s %7s %9s  %s\n", "l3", "AUC 最大の subsystem", "n", "AUC",
            "p(参考)", "p 最小だったもの"))
gbest <- list()
for (j in 2:LMAX) {
  r <- abs(U3[guniv, j])
  T <- t(vapply(ok, function(k) auc_z(r, gmemb[[k]]), c(0,0,0)))
  ia <- which.max(T[, "auc"]); ip <- which.min(T[, "p"])
  cat(sprintf("%4d %-38s %5d %7.3f %9.2g  %s\n", j,
              substr(subs[ok][ia], 1, 38), length(gmemb[[ok[ia]]]),
              T[ia, "auc"], T[ia, "p"], substr(subs[ok][ip], 1, 30)))
  gbest[[as.character(j)]] <- list(k = ok[ia], name = subs[ok][ia],
                                   auc = T[ia, "auc"], p = T[ia, "p"], T = T)
}

###############################################################################
## 3. 対応: その subsystem は、絡むイオン成分でも効果量上位か
###############################################################################
run_corr <- function(sel, label) {
  cat(sprintf("\n========== 3. 対応 (%s, subsystem %d 種) ==========\n",
              label, length(sel)))
  cat(sprintf("%4s %-32s %4s %9s %8s %8s %6s\n",
              "l3", "subsystem", "l1*", "|G|", "AUC遺伝子", "AUCイオン", "順位"))
  out <- list()
  for (j in 2:LMAX) {
    r <- abs(U3[guniv, j])
    Tg <- vapply(sel, function(k) auc_z(r, gmemb[[k]])["auc"], 0)
    ia <- which.max(Tg); k <- sel[ia]
    g <- abs(core[, kc, j]); l1 <- which.max(g)
    ri <- abs(U1[ion_univ, l1])
    Ti <- vapply(sel, function(kk) auc_z(ri, imemb[[kk]])["auc"], 0)
    rk <- sum(Ti >= Ti[ia])
    cat(sprintf("%4d %-32s %4d %9.3g %8.3f %8.3f %4d/%d\n", j,
                substr(subs[k], 1, 32), l1, g[l1], Tg[ia], Ti[ia], rk, length(sel)))
    out[[length(out)+1L]] <- data.table(l3=j, subsystem=subs[k], l1=l1, G=g[l1],
                                        auc_gene=Tg[ia], auc_ion=Ti[ia],
                                        rank_ion=rk, n_sub=length(sel))
  }
  R <- rbindlist(out)
  cat(sprintf("\n1 位: %d / %d   上位3位: %d   順位の中央値 %.0f (無関係なら %.0f)\n",
              sum(R$rank_ion == 1), nrow(R), sum(R$rank_ion <= 3),
              median(R$rank_ion), length(sel)/2))
  cat(sprintf("符号検定(順位が中央値より上): p = %s\n",
              format.pval(binom.test(sum(R$rank_ion <= length(sel)/2), nrow(R),
                                     alternative = "greater")$p.value)))
  R
}

R_all <- run_corr(ok, "全 subsystem")
sel2  <- ok[!(subs[ok] %in% NONPATH)]
R_path <- run_corr(sel2, "経路のみ、大括りを除く")

fwrite(rbind(cbind(R_all, set = "all"), cbind(R_path, set = "pathway")),
       "auc_validation.csv")
cat("\nauc_validation.csv を書きました。\n")
