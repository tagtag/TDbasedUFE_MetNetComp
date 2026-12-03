###############################################################################
## 低次元表現の中で、標的はどこにいるか
##
## 幾何:
##   イオンモード成分 2,3 の張る平面で
##     戦略 S の位置  a_S = (a2, a3)、角度 theta_S
##     標的 T の位置  w_T = (mean_i u2[i]/sd[i], mean_i u3[i]/sd[i])、角度 phi_T
##   これまで計算していた score は内積 = |a||w| cos(theta - phi) で、|w| が
##   掛かっているためイオン負荷量の大きい標的が誰に対しても高く出ていた。
##   「標的の主効果」の正体はこれである。角度で測れば |a| も |w| も落ちる。
##
## やること（いずれも未実施）:
##   A 記述   戦略の角度と標的の角度を同じ円の上に並べる。平均方向と集中度。
##   B 集団   戦略が狙う標的は、イオンに対応づく代謝物全体に比べて、戦略の
##            共通方向に偏っているか。個別の特異性を要求しない問い。
##            帰無は「標的でない代謝物」。
##   C 個別   戦略の角度と自分の標的の角度の円周相関。両者の平均方向を外した
##            残差で測る（主効果を構造的に落とすため）。
##            内積版の交互作用は否定済みだが、角度版は未実施。
##
## 出力: angles.csv
##
## Rscript angles.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(16)

BLK <- 500L; MINN <- 5L; NPERM <- 5000L; NSECT <- 12L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
deg  <- function(y, x) { a <- atan2(y, x)*180/pi; ifelse(a < 0, a + 360, a) }
cmean <- function(th) deg(mean(sin(th*pi/180)), mean(cos(th*pi/180)))   # 円周平均
cR    <- function(th) sqrt(mean(cos(th*pi/180))^2 + mean(sin(th*pi/180))^2)
adiff <- function(a, b) { d <- abs((a - b) %% 360); pmin(d, 360 - d) }  # 角度差[0,180]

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

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]; ns <- lengths(strat); NSTR <- length(strat)

###############################################################################
## 1. 平面の座標
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A   <- crossprod(H$U1, P)
sdi <- apply(P, 1, sd); sdi[sdi <= 0] <- NA_real_
rm(P); invisible(gc())
u2 <- H$U1[,2]/sdi; u3 <- H$U1[,3]/sdi      # イオンの位置（尺度をそろえて）

## 戦略の角度
sa2 <- vapply(strat, function(ix) mean(A[2, ix]), 0)
sa3 <- vapply(strat, function(ix) mean(A[3, ix]), 0)
th  <- deg(sa3, sa2)

## 代謝物の点と標的（定義は met_points.R。controllability_angle.R・biplot_core.R と共通）
source("met_points.R")
PT <- build_points(met2kegg, kegg2ion, u2, u3,
                   used_targets = unique(U$target_id),
                   db_targets   = unique(S0$target_id[grepl("_c$", S0$target_id)]))
## 共通方向は、標的が点を持つ戦略だけから求める
inP <- match_strategies(U$target_id, PT)
cat(sprintf("戦略 %d 件のうち、標的が点を持つもの %d 件（共通方向に使う）\n",
            NSTR, sum(inP)))
thm <- th[inP]

###############################################################################
## A. 同じ円の上に並べる
###############################################################################
cat("\n========== A. 戦略と標的の角度分布 ==========\n")
tg_ph <- PT[status == "target", angle]; ot_ph <- PT[status == "nontarget", angle]
cat(sprintf("戦略     n=%4d  円周平均 %5.0f度  集中度 R = %.3f\n", length(thm), cmean(thm), cR(thm)))
cat(sprintf("標的     n=%4d  円周平均 %5.0f度  集中度 R = %.3f\n",
            length(tg_ph), cmean(tg_ph), cR(tg_ph)))
cat(sprintf("標的でない代謝物 n=%4d  円周平均 %5.0f度  集中度 R = %.3f\n",
            length(ot_ph), cmean(ot_ph), cR(ot_ph)))
br <- seq(0, 360, length.out = NSECT+1L)
sect <- function(x) cut(x, br, include.lowest=TRUE, labels=FALSE)
cs <- table(factor(sect(thm),   levels=seq_len(NSECT)))
ct <- table(factor(sect(tg_ph), levels=seq_len(NSECT)))
co <- table(factor(sect(ot_ph), levels=seq_len(NSECT)))
cat(sprintf("\n%12s %8s %8s %8s   %s\n", "角度", "戦略%", "標的%", "他%", ""))
for (k in seq_len(NSECT)) {
  bar <- strrep("#", round(20*cs[k]/max(cs)))
  cat(sprintf("%4.0f-%4.0f   %7.1f %8.1f %8.1f   %s\n", br[k], br[k+1],
              100*cs[k]/sum(cs), 100*ct[k]/sum(ct), 100*co[k]/sum(co), bar)) }

###############################################################################
## B. 標的は戦略の方向に偏っているか（集団）
###############################################################################
cat("\n========== B. 集団としての一致 ==========\n")
mu <- cmean(thm)
dt <- adiff(tg_ph, mu); do <- adiff(ot_ph, mu)
cat(sprintf("戦略の共通方向 %.0f 度からの角度差（小さいほど一致）\n", mu))
cat(sprintf("  標的           中央値 %5.1f度  （90度未満 %.0f%%）\n", median(dt), 100*mean(dt<90)))
cat(sprintf("  標的でない代謝物 中央値 %5.1f度  （90度未満 %.0f%%）\n", median(do), 100*mean(do<90)))
cat(sprintf("  Wilcoxon（標的の方が近い）p = %s\n",
            format.pval(wilcox.test(dt, do, alternative="less")$p.value, digits=3)))
## 強度で重みづけない版も（|w| の大きい代謝物に引っ張られていないか）
PTc <- PT[status != "dropped"]
hi  <- PTc$r > median(PTc$r); istg <- PTc$status == "target"
cat(sprintf("  |w| 上位半分に限る: 標的 %5.1f / 他 %5.1f  p = %s\n",
            median(adiff(PTc$angle[istg & hi], mu)), median(adiff(PTc$angle[!istg & hi], mu)),
            format.pval(wilcox.test(adiff(PTc$angle[istg & hi], mu),
                                    adiff(PTc$angle[!istg & hi], mu),
                                    alternative="less")$p.value, digits=3)))

###############################################################################
## C. 個別の特異性（角度版）
###############################################################################
cat("\n========== C. 個別の特異性（角度版）==========\n")
own <- point_angle(U$target_id, PT)
ok  <- !is.na(own)
cat(sprintf("自分の標的が平面に置ける戦略 %d 件\n", sum(ok)))
## 両者の平均方向を外した残差で測る
dth <- ((th[ok]  - cmean(th[ok]))  %% 360)
dph <- ((own[ok] - cmean(own[ok])) %% 360)
obs <- mean(cos((dth - dph)*pi/180))
nul <- replicate(NPERM, mean(cos((dth - sample(dph))*pi/180)))
cat(sprintf("  残差の円周一致 cos 平均 %+.4f  帰無 %+.4f  片側 p = %.4f\n",
            obs, median(nul), (1 + sum(nul >= obs))/(NPERM+1)))
## 生の（平均方向を外さない）版も参考に
obs0 <- mean(cos((th[ok] - own[ok])*pi/180))
nul0 <- replicate(NPERM, mean(cos((th[ok] - sample(own[ok]))*pi/180)))
cat(sprintf("  平均方向を外さない版 %+.4f  帰無 %+.4f  片側 p = %.4f\n",
            obs0, median(nul0), (1 + sum(nul0 >= obs0))/(NPERM+1)))

## strategy は共通方向に使った戦略だけ。代謝物は点ごと（除外した点は書かない）。
fwrite(rbind(
  data.table(kind="strategy", id=U$target_id[inP], angle=thm,
             r=sqrt(sa2^2+sa3^2)[inP], n=as.double(ns[inP])),
  data.table(kind=ifelse(PTc$status == "target", "target", "metabolite"), id=PTc$met,
             angle=PTc$angle, r=PTc$r, n=PTc$n_ion)), "angles.csv")
cat("\nangles.csv を書きました。\n")
cat("\nB が有意なら、戦略が狙う標的は代謝物全体に比べて戦略の共通方向に偏る。\n")
cat("個別の特異性を要求しない集団の主張で、C の否定とは両立する。\n")
