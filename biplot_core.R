###############################################################################
## 中核 13 遺伝子の「位置」— 成分 2-3 平面のバイプロット
##
## 田村先生の依頼。同じ円の上に次を重ねる。
##   灰の点   戦略の方向（円周上）
##   黒の矢印 戦略の平均方向（原点 -> 円周）
##   赤の矢印 中核の 7 単位の方向（原点 -> 円周）、名前つき
##            細い赤線は群の中の個々の遺伝子（アイソザイム群の広がりを見るため）
##   青の点   標的化合物の方向（円周上）
##   青の矢印 標的化合物の平均方向
##   緑の点   標的でない化合物の方向（円周上）
##   緑の矢印 標的でない化合物の平均方向
##
## 座標の約束（angles.R と同じ）:
##   A   = U1' P            成分 x 株。戦略の位置は所属遺伝子の平均
##   u2  = U1[,2]/sd_i      イオンの位置。尺度をそろえるため行 SD で割る
##   代謝物の位置は対応づくイオンの平均
##   矢印はすべて単位長（方向だけを見る図なので）。集中度 R は凡例に数値で出す。
##
## 設計:
##   戦略・標的・非標的は設計 (d)（_c のみ x 標的ごと重複排除）。
##     報告書の「標的について言えること」の数値（310 度 / 232 度 / 217 度）と
##     同じものが再現するはず。ログで確認できるよう印字する。
##   中核 13 遺伝子は設計 (b)（_c のみ x 大域重複排除）で定義したもの。
##     遺伝子の向き自体は設計に依存しない。どの 13 個かだけが (b) 由来。
##
## アイソザイム:
##   13 遺伝子のうち 9 個は 3 つのアイソザイム群に属し、独立な単位は 7 である
##   （core_isozymes.R）。アイソザイムは同じ反応を止めるために揃って消されるので、
##   13 本の矢印を描くと同じ口を何度も数えることになる。
##   単位の方向は所属遺伝子の射影係数の平均（戦略の方向と同じ作り方）。
##
## 文字:
##   クラスタに日本語フォントがあるとは限らないので図中は ASCII のみ。
##
## 出力: biplot_core.pdf, biplot_core.png, biplot_core.csv
##
## Rscript biplot_core.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

BLK <- 500L; MINN <- 5L; THCORE <- 0.50
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
deg   <- function(y, x) { a <- atan2(y, x)*180/pi; ifelse(a < 0, a + 360, a) }
cmean <- function(th) deg(mean(sin(th*pi/180)), mean(cos(th*pi/180)))
cR    <- function(th) sqrt(mean(cos(th*pi/180))^2 + mean(sin(th*pi/180))^2)
rad   <- function(d) d*pi/180

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NPOS <- H$meta$n_pos
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- b2name[b]; ifelse(is.na(v) | !nzchar(v), b, v) }

## GPR の構文解析と DNF 展開（アイソザイム群を作るため）
tokz <- function(s) { s <- gsub("\\(", " ( ", s); s <- gsub("\\)", " ) ", s)
  t <- strsplit(trimws(s), "[[:space:]]+")[[1]]; t[nzchar(t)] }
parse_gpr <- function(s) {
  tk <- tokz(s); i <- 1L
  peek <- function() if (i <= length(tk)) tk[i] else NA_character_
  eat  <- function() { v <- tk[i]; i <<- i + 1L; v }
  p_atom <- function() {
    if (!is.na(peek()) && peek() == "(") { eat(); v <- p_expr()
      if (!is.na(peek()) && peek() == ")") eat(); v } else eat() }
  p_term <- function() { k <- list(p_atom())
    while (!is.na(peek()) && tolower(peek()) == "and") { eat(); k <- c(k, list(p_atom())) }
    if (length(k) == 1L) k[[1]] else list(op="and", kids=k) }
  p_expr <- function() { k <- list(p_term())
    while (!is.na(peek()) && tolower(peek()) == "or") { eat(); k <- c(k, list(p_term())) }
    if (length(k) == 1L) k[[1]] else list(op="or", kids=k) }
  if (!length(tk)) NULL else p_expr() }
to_dnf <- function(nd) {
  if (is.null(nd)) return(NULL)
  if (is.character(nd)) return(list(nd))
  if (nd$op == "or") return(unlist(lapply(nd$kids, to_dnf), recursive = FALSE))
  out <- list(character(0))
  for (p in lapply(nd$kids, to_dnf)) {
    nw <- vector("list", length(out)*length(p)); z <- 0L
    for (a in out) for (b in p) { z <- z + 1L; nw[[z]] <- unique(c(a, b)) }
    out <- nw; if (length(out) > 20000L) return(NULL) }
  out }
minimize <- function(cl) { cl <- unique(lapply(cl, sort))
  keep <- rep(TRUE, length(cl))
  for (i in seq_along(cl)) if (keep[i]) for (j in seq_along(cl))
    if (i != j && keep[j] && all(cl[[i]] %in% cl[[j]])) keep[j] <- FALSE
  cl[keep] }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); met2kegg <- list(); CLS <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(trimws(rule))) next
  if (!is.null(sub) && nzchar(sub))
    for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
      g2s[[b]] <- unique(c(g2s[[b]], sub))
  cl <- to_dnf(parse_gpr(rule))
  if (!is.null(cl)) { cl <- minimize(cl); if (length(cl) >= 2L) CLS[[rx$id]] <- cl } }
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs }

D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + NPOS))[row <= NI]
kegg2ion <- split(KK$row, KK$id)

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]

## 設計 (d): 標的側
Ud <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
sd_ <- lapply(strsplit(Ud$gkey, " "), function(g) unname(loc[g]))
kd  <- vapply(sd_, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
sd_ <- sd_[kd]; Ud <- Ud[kd]; NSTR <- length(sd_)

## 設計 (b): 中核遺伝子の定義
Ub <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sbb <- lapply(strsplit(Ub$genes_b, " "), unique)
kb  <- vapply(sbb, function(v) all(v %in% names(b2strain)) &&
                length(unique(b2strain[v])) >= MINN, TRUE)
sbb <- sbb[kb]; NB <- length(sbb)
cnt <- table(unlist(sbb)); frq <- as.integer(cnt)/NB; names(frq) <- names(cnt)
CORE <- names(sort(frq[frq >= THCORE], decreasing = TRUE))
cat(sprintf("設計(d) 戦略 %d / 標的 %d  |  設計(b) 戦略 %d / 中核 %d 遺伝子\n",
            NSTR, uniqueN(Ud$target_id), NB, length(CORE)))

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
u2 <- H$U1[,2]/sdi; u3 <- H$U1[,3]/sdi

## 戦略
sa2 <- vapply(sd_, function(ix) mean(A[2, ix]), 0)
sa3 <- vapply(sd_, function(ix) mean(A[3, ix]), 0)
th  <- deg(sa3, sa2)

## 中核遺伝子（単独の遺伝子の向き）
gix <- unname(loc[unname(b2strain[CORE])])
gth <- deg(A[3, gix], A[2, gix]); names(gth) <- nm_of(CORE)
gnr <- sqrt(A[2, gix]^2 + A[3, gix]^2)

## アイソザイム群 -> 7 単位（異なる節に属する中核遺伝子どうしを結ぶ）
prnt <- setNames(CORE, CORE)
root <- function(x) { while (prnt[[x]] != x) x <- prnt[[x]]; x }
for (cl in CLS) {
  w <- lapply(cl, function(c) intersect(c, CORE))
  ok <- which(lengths(w) > 0L); if (length(ok) < 2L) next
  reps <- vapply(ok, function(k) w[[k]][1], "")
  for (a in seq_along(reps)) for (b in seq_along(reps)) if (a < b) {
    ra <- root(reps[a]); rb <- root(reps[b]); if (ra != rb) prnt[[ra]] <- rb } }
UNIT <- split(CORE, vapply(CORE, root, ""))
UNIT <- UNIT[order(-vapply(UNIT, function(g) max(frq[g]), 0))]
## 単位の方向 = 所属遺伝子の射影係数の平均（戦略の方向と同じ作り方）
u2v <- vapply(UNIT, function(g) mean(A[2, unname(loc[unname(b2strain[g])])]), 0)
u3v <- vapply(UNIT, function(g) mean(A[3, unname(loc[unname(b2strain[g])])]), 0)
uth <- deg(u3v, u2v)
ulab <- vapply(UNIT, function(g) { n <- nm_of(g)
  if (length(n) <= 2L) paste(n, collapse="/") else sprintf("%s+%d", n[1], length(n)-1L) }, "")
ufrq <- vapply(UNIT, function(g) max(frq[g]), 0)
cat(sprintf("\n中核 %d 遺伝子 -> %d 単位\n", length(CORE), length(UNIT)))
for (k in seq_along(UNIT))
  cat(sprintf("  単位%-2d %5.0f 度  出現率 %3.0f%%  %s\n", k, uth[k], 100*ufrq[k],
              paste(nm_of(UNIT[[k]]), collapse = " ")))
cat("\n群の中の遺伝子ごとの方向（広がり）:\n")
for (k in seq_along(UNIT)) if (length(UNIT[[k]]) > 1L) {
  a <- gth[nm_of(UNIT[[k]])]
  cat(sprintf("  %-24s %s （最大の開き %.0f 度）\n", ulab[k],
              paste(sprintf("%s %.0f", names(a), a), collapse = " / "),
              max(outer(a, a, function(x,y) { d <- abs((x-y)%%360); pmin(d,360-d) })))) }

## 代謝物の点と標的（定義は met_points.R。angles.R・controllability_angle.R と共通）
source("met_points.R")
PT <- build_points(met2kegg, kegg2ion, u2, u3,
                   used_targets = unique(Ud$target_id),
                   db_targets   = unique(S0$target_id[grepl("_c$", S0$target_id)]))
## 戦略は、標的が点を持つものだけを描き、共通方向もそれから求める
inP <- match_strategies(Ud$target_id, PT)
th  <- th[inP]; sa2 <- sa2[inP]; sa3 <- sa3[inP]; Udp <- Ud[inP]
tg <- PT[status == "target", angle]; ot <- PT[status == "nontarget", angle]
PTc <- PT[status != "dropped"]

MU_S <- cmean(th); MU_T <- cmean(tg); MU_O <- cmean(ot)
cat(sprintf("\n戦略       n=%4d  平均方向 %5.0f 度  R = %.3f\n", length(th), MU_S, cR(th)))
cat(sprintf("標的       n=%4d  平均方向 %5.0f 度  R = %.3f\n", length(tg), MU_T, cR(tg)))
cat(sprintf("非標的     n=%4d  平均方向 %5.0f 度  R = %.3f\n", length(ot), MU_O, cR(ot)))
cat("\n中核遺伝子の方向:\n")
for (i in order(gth)) cat(sprintf("  %-6s %5.0f 度   |a| = %5.2f   出現率 %3.0f%%\n",
                                  names(gth)[i], gth[i], gnr[i], 100*frq[CORE[i]]))

fwrite(rbind(
  data.table(kind="strategy", id=Udp$target_id, angle=th, r=sqrt(sa2^2+sa3^2)),
  data.table(kind="core_unit", id=ulab, angle=uth, r=sqrt(u2v^2+u3v^2)),
  data.table(kind="core_gene", id=names(gth), angle=gth, r=gnr),
  data.table(kind=ifelse(PTc$status == "target","target","nontarget"), id=PTc$met,
             angle=PTc$angle, r=PTc$r)), "biplot_core.csv")

###############################################################################
## 2. 作図
###############################################################################
onc <- function(d, r = 1) cbind(r*cos(rad(d)), r*sin(rad(d)))
arrow_to <- function(d, col, lwd = 2.6, r = 1)
  arrows(0, 0, r*cos(rad(d)), r*sin(rad(d)), length = 0.13, lwd = lwd, col = col)

## 円周densityのための巻き込み
cdens <- function(x, bw = 12) { z <- c(x-360, x, x+360)
  d <- density(z, bw = bw, n = 2048, from = -30, to = 390)
  k <- d$x >= 0 & d$x <= 360; list(x = d$x[k], y = 3*d$y[k]) }

## ラベルが近すぎるときは半径を交互にずらす
lab_radius <- function(ang, r1 = 1.34, r2 = 1.47, gap = 15) {
  o <- order(ang); r <- rep(r1, length(ang)); prev <- -999; alt <- FALSE
  for (i in o) { d <- (ang[i] - prev) %% 360
    if (d < gap) { alt <- !alt } else alt <- FALSE
    r[i] <- if (alt) r2 else r1; prev <- ang[i] }
  r }

draw <- function() {
  layout(matrix(c(1,2), 1, 2), widths = c(1.08, 1))
  ## --- 左: 円 ---
  par(mar = c(0.5,0.5,2.2,0.5))
  LIM <- 1.66
  plot(NA, xlim=c(-LIM,LIM), ylim=c(-LIM,LIM), asp=1, axes=FALSE, xlab="", ylab="",
       main="Core units on the component 2-3 plane", cex.main = 0.95)
  tt <- seq(0, 360, length.out = 721)
  lines(onc(tt), col = "grey60", lwd = 1)
  abline(h = 0, v = 0, col = "grey90", lty = 3)
  for (a in seq(0, 330, by = 30))
    segments(0.975*cos(rad(a)), 0.975*sin(rad(a)),
             1.025*cos(rad(a)), 1.025*sin(rad(a)), col = "grey72")
  ## 角度の数字は円の内側に置く（外側は点の環とラベルで埋まるため）
  for (a in seq(0, 330, by = 60))
    text(0.90*cos(rad(a)), 0.90*sin(rad(a)), sprintf("%d", a),
         cex = 0.55, col = "grey62")

  ## 点（分類ごとに別の環。重ねると緑が青に隠れるため）
  points(onc(th, 1.07), pch = 16, cex = 0.42, col = adjustcolor("grey25",      0.38))
  points(onc(tg, 1.15), pch = 16, cex = 0.62, col = adjustcolor("royalblue3",  0.70))
  points(onc(ot, 1.23), pch = 16, cex = 0.34, col = adjustcolor("forestgreen", 0.30))

  ## アイソザイム群の中の個々の遺伝子（細い線）
  for (k in seq_along(UNIT)) if (length(UNIT[[k]]) > 1L)
    for (a in gth[nm_of(UNIT[[k]])])
      segments(0, 0, cos(rad(a)), sin(rad(a)),
               col = adjustcolor("red3", 0.30), lwd = 0.9)

  ## focA と focB は本文が名指しで 134 度離れていると述べるので、
  ## どの細い線がどちらかを読めるように名札を付ける。円の内側に置くのは
  ## 外側が点の環と単位の名札で埋まっているため。
  for (g in c("focA", "focB")) if (!is.na(gth[g])) { a <- unname(gth[g])
    text(0.78*cos(rad(a)), 0.78*sin(rad(a)), g, cex = 0.55, col = "red3",
         adj = c(if (cos(rad(a)) < -0.3) 1 else if (cos(rad(a)) > 0.3) 0 else 0.5,
                 0.5)) }

  ## 中核の 7 単位 + 平均方向
  for (i in seq_along(uth)) arrow_to(uth[i], adjustcolor("red3", 0.9), 2.0)
  arrow_to(MU_O, "forestgreen", 2.6)
  arrow_to(MU_T, "royalblue3",  2.6)
  arrow_to(MU_S, "black",       3.2)

  ## ラベル（重なりを避ける）
  lr <- lab_radius(uth)
  for (i in seq_along(uth)) { a <- uth[i]
    segments(1.02*cos(rad(a)), 1.02*sin(rad(a)),
             (lr[i]-0.06)*cos(rad(a)), (lr[i]-0.06)*sin(rad(a)),
             col = adjustcolor("red3", 0.35), lwd = 0.7)
    text(lr[i]*cos(rad(a)), lr[i]*sin(rad(a)), ulab[i], cex = 0.60, col = "red3",
         adj = c(if (cos(rad(a)) < -0.3) 1 else if (cos(rad(a)) > 0.3) 0 else 0.5, 0.5)) }

  legend(-LIM, LIM, bty = "n", cex = 0.56, y.intersp = 1.15, xjust = 0, yjust = 1,
    legend = c(sprintf("strategies   n=%d  mean %.0f deg  R=%.2f", length(th), MU_S, cR(th)),
               sprintf("targets      n=%d  mean %.0f deg  R=%.2f", length(tg), MU_T, cR(tg)),
               sprintf("non-targets  n=%d  mean %.0f deg  R=%.2f", length(ot), MU_O, cR(ot)),
               sprintf("core units   n=%d (from %d genes)", length(uth), length(gth)),
               "thin red: genes within an isozyme group"),
    col = c("grey25","royalblue3","forestgreen","red3",adjustcolor("red3",.4)),
    pch = c(16,16,16,NA,NA), lwd = c(NA,NA,NA,2,0.9), seg.len = 1.1)

  ## --- 右: 角度密度 ---
  par(mar = c(4,4.2,2.2,1))
  ds <- cdens(th); dt <- cdens(tg); do <- cdens(ot)
  ym <- max(ds$y, dt$y, do$y)*1.30          # 凡例の場所をあける
  plot(NA, xlim=c(0,360), ylim=c(0,ym), xaxt="n", yaxt="n",
       xlab="angle (deg)", ylab="density", main="Angular distribution", cex.main = 0.95)
  axis(1, at = seq(0,360,60), cex.axis = 0.75); axis(2, cex.axis = 0.75)
  polygon(c(do$x, rev(do$x)), c(do$y, rep(0,length(do$y))),
          col = adjustcolor("forestgreen", 0.15), border = NA)
  lines(do, col = "forestgreen", lwd = 2)
  lines(dt, col = "royalblue3",  lwd = 2)
  lines(ds, col = "grey25",      lwd = 2.4)
  for (z in list(c(MU_S,"grey25"), c(MU_T,"royalblue3"), c(MU_O,"forestgreen")))
    abline(v = as.numeric(z[1]), col = z[2], lty = 2)
  rug(gth, col = adjustcolor("red3", 0.35), lwd = 1.5, ticksize = 0.030)
  rug(uth, col = "red3", lwd = 2.4, ticksize = 0.055)
  legend("topleft", bty="n", cex=0.6, horiz = FALSE, y.intersp = 1.1,
         legend = c("strategies","targets","non-targets","core units","core genes"),
         col = c("grey25","royalblue3","forestgreen","red3",adjustcolor("red3",.35)),
         lwd = c(2.4,2,2,2.4,1.5))
}

## IEEE の 2 段組では figure* でも横幅は \textwidth = 7.16 インチまで。
## 縦横比は 11:5.6 のまま 7.16 インチに縮め、pointsize を 12 から 8 に下げて
## 文字と図の大きさの比を保つ（12/11 = 1.09 に対し 8/7.16 = 1.12）。
W <- 7.16; H <- W * 5.6 / 11        # = 3.645
pdf("biplot_core.pdf", width = W, height = H, pointsize = 8); draw(); dev.off()
png("biplot_core.png", width = round(W*300), height = round(H*300), res = 300,
    pointsize = 8); draw(); dev.off()
cat("\nbiplot_core.pdf / biplot_core.png / biplot_core.csv を書きました。\n")
cat("図中の文字は ASCII のみ（クラスタの日本語フォントに依存しないため）。\n")
