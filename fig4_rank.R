###############################################################################
## 図 4: イオンモードの打ち切りと、打ち切りの差の差
##
## 上段 A: 使う成分を変えたときの戦略と対照の分位の中央値（rank_sweep.csv）。
##         打ち切りが何をしているかを一目で見せる。
## 下段 B: 打ち切りの差の差（truncation_interaction.csv）。
##         差の差 = [戦略(c23) - 戦略(full)] - [経路(c23) - 経路(full)]。
##         raw はそのまま、local はアイソザイムを畳んだ場合、random は同数を
##         無作為に落とした場合。3 つとも正なら、打ち切りが戦略を持ち上げる
##         効果はアイソザイムの重複では説明できない。
##
## 入力: rank_sweep.csv（rank, med_strategy, med_control, diff, frac_above, ...）
##       truncation_interaction.csv（kind, med_s, med_p, diff, diff_lo, diff_hi,
##         p_med, frac_sig05, frac_sig01）
## 出力: fig4_rank.pdf / .png
##
## 図中の文字は ASCII のみ。
##
## Rscript fig4_rank.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

grab <- function(f, cols) {
  if (!file.exists(f)) stop(sprintf("%s がありません。", f))
  D <- fread(f)
  miss <- setdiff(cols, names(D))
  if (length(miss))
    stop(sprintf("%s に列がありません: %s\n  ある列: %s",
                 f, paste(miss, collapse=", "), paste(names(D), collapse=", ")))
  D }

RS <- grab("rank_sweep.csv", c("rank","med_strategy","med_control","diff","frac_above"))
TI <- grab("truncation_interaction.csv", c("kind","diff","diff_lo","diff_hi","p_med"))

cat("階数の掃引:\n")
for (i in seq_len(nrow(RS)))
  cat(sprintf("  %-14s 戦略 %.3f  対照 %.3f  差 %+.3f  0.5超 %.0f%%\n",
              RS$rank[i], RS$med_strategy[i], RS$med_control[i],
              RS$diff[i], 100*RS$frac_above[i]))

cat("\n打ち切りの差の差:\n")
for (i in seq_len(nrow(TI)))
  cat(sprintf("  %-28s %+.3f [%s, %s]  p %s\n", TI$kind[i], TI$diff[i],
              ifelse(is.na(TI$diff_lo[i]), "--", sprintf("%+.3f", TI$diff_lo[i])),
              ifelse(is.na(TI$diff_hi[i]), "--", sprintf("%+.3f", TI$diff_hi[i])),
              format.pval(TI$p_med[i], digits = 2)))

## 凡例に出す短い名前。kind は日本語の注釈つきなので先頭語だけ取る。
TI[, short := sub("[（(].*$", "", kind)]
TI[, short := trimws(short)]

###############################################################################
## 作図
###############################################################################
## パネル記号は図の枠の左端に置く。mtext(adj=0) だと作図領域の左端になり、
## 左余白の広いパネルでは中央寄りに見えるため、図領域の座標から位置を取る。
plab <- function(s) mtext(s, side = 3, line = 0.4, adj = 0, font = 2, cex = 1.0,
                          at = grconvertX(0.02, "nfc", "user"), xpd = NA)

draw <- function() {
  layout(matrix(c(1,2), 2, 1), heights = c(1.15, 1))

  ## --- A: 階数の掃引 ---
  par(mar = c(4.4, 3.6, 1.8, 0.8), mgp = c(2.1, 0.7, 0), tcl = -0.3)
  k <- nrow(RS); x <- seq_len(k)
  yl <- range(c(RS$med_strategy, RS$med_control, 0.5))
  yl <- yl + c(-1, 1) * 0.06 * diff(yl)
  plot(NA, xlim = c(0.7, k + 0.3), ylim = yl, xaxt = "n",
       xlab = "", ylab = "median percentile", main = "", las = 1)
  abline(h = 0.5, col = "#b0b0b0", lty = 2)
  lines(x, RS$med_strategy, type = "b", pch = 19, lwd = 2, col = "#1b1b1b")
  lines(x, RS$med_control,  type = "b", pch = 1,  lwd = 1.4, col = "#9a9a9a")
  axis(1, at = x, labels = RS$rank, las = 2, cex.axis = 0.8)
  mtext("ion-mode components used", side = 1, line = 3.3, cex = 0.85)
  legend("bottomright", bty = "n", cex = 0.8, lwd = c(2, 1.4), pch = c(19, 1),
         col = c("#1b1b1b", "#9a9a9a"),
         legend = c("deletion gene sets", "pool-matched random"))
  plab("A")

  ## --- B: 差の差 ---
  par(mar = c(3.4, 7.6, 1.8, 1.6), mgp = c(2.1, 0.7, 0), tcl = -0.3)
  m <- nrow(TI); y <- rev(seq_len(m))
  xr <- range(c(TI$diff, TI$diff_lo, TI$diff_hi, 0), na.rm = TRUE)
  xr <- xr + c(-1, 1) * 0.18 * diff(xr)
  plot(NA, xlim = xr, ylim = c(0.5, m + 0.5), yaxt = "n",
       xlab = "difference in differences", ylab = "", main = "", las = 1)
  abline(v = 0, col = "#b0b0b0", lty = 2)
  ok <- !is.na(TI$diff_lo)
  segments(TI$diff_lo[ok], y[ok], TI$diff_hi[ok], y[ok], lwd = 2, col = "#2b6cb0")
  points(TI$diff, y, pch = 19, cex = 1.1, col = "#2b6cb0")
  axis(2, at = y, labels = TI$short, las = 1, cex.axis = 0.85, tick = FALSE)
  text(TI$diff, y, sprintf("%+.3f", TI$diff), pos = 3, cex = 0.72, col = "#2b6cb0")
  plab("B")
}

W <- 3.5; H <- 4.8
pdf("fig4_rank.pdf", width = W, height = H, pointsize = 8); draw(); dev.off()
png("fig4_rank.png", width = round(W*300), height = round(H*300), res = 300,
    pointsize = 8); draw(); dev.off()

cat("\nfig4_rank.pdf / .png を書きました。\n")
