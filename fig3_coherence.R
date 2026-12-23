###############################################################################
## 図 3: まとまりの分位の分布と 5 つの対照
##
## 上段 A: 戦略の分位の累積分布（成分 2-3）。対角線が無作為の帰無分布。
##         分位は大きさを合わせた無作為集合に対する順位なので、帰無なら一様分布
##         になり、累積分布は対角線に一致する。
## 下段 B: 水準ごとの分位の中央値と 95% ブートストラップ区間。
##
## 表現をそろえること:
##   すべての行が成分 2-3 の値でなければならない。pool_control.csv は打ち切りを
##   しておらず全階数の値なので使わない（経路 0.840 は全階数の値であり、
##   成分 2-3 の 0.792 とは別物である）。成分 2-3 の値があるのは
##     connectivity_control.csv   space == "c23"   戦略 / 連結性対照 / プール対照
##     norm_matched.csv           space == "c23"   ノルム対照（pct_norm_set。
##                                                   pct_norm は帰無が違うので
##                                                   この図には入れない）
##     pathway_collapsed_sets.csv rank  == "c23"   戦略 / 経路
##   戦略と経路は同じ帰無抽出で比べたいので、両方を
##   pathway_collapsed_sets.csv から取る。
##
## 出力: fig3_coherence.pdf / .png / fig3_coherence.csv
## 図中の文字は ASCII のみ（クラスタの日本語フォントに依存しないため）。
##
## Rscript fig3_coherence.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(7)

NBOOT <- 2000L
SP    <- "c23"

## Round as make_numbers.R does, so that the figure and numbers.tex agree.
fmt3 <- function(x) formatC(round(x, 3), format = "f", digits = 3)

grab <- function(f, cols) {
  if (!file.exists(f)) stop(sprintf("%s がありません。", f))
  D <- fread(f)
  miss <- setdiff(cols, names(D))
  if (length(miss))
    stop(sprintf("%s に列がありません: %s\n  ある列: %s",
                 f, paste(miss, collapse=", "), paste(names(D), collapse=", ")))
  D }

CC <- grab("connectivity_control.csv",
           c("space","n","pct_strategy","pct_connected","pct_pool"))[space == SP]
NM <- grab("norm_matched.csv", c("space","n","pct_size","pct_norm_set"))[space == SP]
PS <- grab("pathway_collapsed_sets.csv",
           c("rank","kind","n","pctile"))[rank == SP]
GR <- grab("confound_growth_sets.csv", c("space","pctile"))[space == SP]

if (!nrow(CC)) stop(sprintf("connectivity_control.csv に space == %s がありません。", SP))
if (!nrow(NM)) stop(sprintf("norm_matched.csv に space == %s がありません。", SP))
if (!nrow(PS)) stop(sprintf("pathway_collapsed_sets.csv に rank == %s がありません。\n  pathway_collapsed.R を走らせ直してください。", SP))
if (!nrow(GR)) stop(sprintf("confound_growth_sets.csv に space == %s がありません。\n  confound_controls.R を走らせ直してください。", SP))

STR <- PS[kind == "strategy", pctile]
PTH <- PS[kind == "pathway",  pctile]
if (!length(STR) || !length(PTH))
  stop("pathway_collapsed_sets.csv に strategy と pathway の両方が必要です。")

cat(sprintf("成分 2-3 の値のみ使用\n  connectivity_control %d 行 / norm_matched %d 行 / pathway_collapsed_sets 戦略 %d・経路 %d\n",
            nrow(CC), nrow(NM), length(STR), length(PTH)))

## 二つの出どころの戦略の中央値を照合する。帰無の抽出が別なので完全一致はしない。
cat(sprintf("戦略の中央値 照合: pathway_collapsed %.4f / connectivity_control %.4f（差 %+.4f）\n",
            median(STR), median(CC$pct_strategy), median(STR) - median(CC$pct_strategy)))

###############################################################################
## 中央値とブートストラップ区間
###############################################################################
bmed <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(NA_real_, NA_real_, NA_real_))
  b <- replicate(NBOOT, median(sample(x, length(x), TRUE)))
  c(median(x), quantile(b, 0.025), quantile(b, 0.975)) }

ROWS <- list(
  list(lab = "deletion strategies",  v = STR,                   src = "pathway_collapsed_sets"),
  list(lab = "size-matched random",  v = rep(0.5, length(STR)), src = "構成上 0.5"),
  list(lab = "pool-matched random",  v = CC$pct_pool,           src = "connectivity_control"),
  list(lab = "adjacency-matched",    v = CC$pct_connected,      src = "connectivity_control"),
  list(lab = "magnitude-matched",    v = NM$pct_norm_set,       src = "norm_matched"),
  list(lab = "growth-matched",       v = GR$pctile,             src = "confound_growth_sets"),
  list(lab = "annotated pathways",   v = PTH,                   src = "pathway_collapsed_sets"))

M <- rbindlist(lapply(ROWS, function(r) {
  s <- bmed(r$v)
  data.table(label = r$lab, source = r$src, n = sum(is.finite(r$v)),
             med = s[1], lo = s[2], hi = s[3]) }))

cat("\n水準ごとの分位の中央値（95% ブートストラップ区間）:\n")
for (i in seq_len(nrow(M)))
  cat(sprintf("  %-22s n=%5d  %s [%s, %s]   %s\n",
              M$label[i], M$n[i], fmt3(M$med[i]), fmt3(M$lo[i]), fmt3(M$hi[i]),
              M$source[i]))

fwrite(M, "fig3_coherence.csv")

###############################################################################
## 作図
###############################################################################
ES  <- sort(STR[is.finite(STR)])
COL <- c("#1b1b1b", "#9a9a9a", "#9a9a9a", "#2b6cb0", "#2b6cb0", "#2b6cb0",
         "#2f855a")

## パネル記号は図の枠の左端に置く。mtext(adj=0) だと作図領域の左端になり、
## 左余白の広いパネルでは中央寄りに見えるため、図領域の座標から位置を取る。
plab <- function(s) mtext(s, side = 3, line = 0.4, adj = 0, font = 2, cex = 1.0,
                          at = grconvertX(0.02, "nfc", "user"), xpd = NA)

draw <- function() {
  layout(matrix(c(1,2), 2, 1), heights = c(1, 1.12))

  ## --- A: 累積分布 ---
  par(mar = c(3.4, 3.6, 1.8, 0.8), mgp = c(2.1, 0.7, 0), tcl = -0.3)
  plot(NA, xlim = c(0,1), ylim = c(0,1), xlab = "percentile against random sets",
       ylab = "cumulative fraction", main = "", las = 1)
  abline(0, 1, col = "#b0b0b0", lty = 2)
  lines(ES, seq_along(ES)/length(ES), lwd = 2, col = COL[1])
  abline(v = median(ES), col = COL[1], lty = 3)
  legend("topleft", bty = "n", lwd = c(2,1), lty = c(1,2),
         col = c(COL[1], "#b0b0b0"), cex = 0.8,
         legend = c(sprintf("deletion gene sets (n = %d)", length(ES)),
                    "uniform null"))
  text(median(ES), 0.06, paste("median", fmt3(median(ES))),
       pos = 2, cex = 0.8, col = COL[1])
  plab("A")

  ## --- B: 水準ごとの中央値 ---
  par(mar = c(3.4, 9.2, 1.8, 0.8), mgp = c(2.1, 0.7, 0), tcl = -0.3)
  k <- nrow(M); y <- rev(seq_len(k))
  plot(NA, xlim = c(0.35, 1), ylim = c(0.5, k + 0.5),
       xlab = "median percentile", ylab = "", yaxt = "n", main = "", las = 1)
  abline(v = 0.5, col = "#b0b0b0", lty = 2)
  segments(M$lo, y, M$hi, y, lwd = 2, col = COL)
  points(M$med, y, pch = 19, cex = 1.1, col = COL)
  axis(2, at = y, labels = M$label, las = 1, cex.axis = 0.85, tick = FALSE)
  ## 値は区間の左に置く。右に置くと、戦略の 0.965 が枠からはみ出す。
  text(M$lo, y, paste0(fmt3(M$med), " "), pos = 2, cex = 0.72, col = COL, xpd = NA)
  plab("B")
}

W <- 3.5; H <- 4.6
pdf("fig3_coherence.pdf", width = W, height = H, pointsize = 8); draw(); dev.off()
png("fig3_coherence.png", width = round(W*300), height = round(H*300), res = 300,
    pointsize = 8); draw(); dev.off()

cat("\nfig3_coherence.pdf / .png / .csv を書きました。\n")
