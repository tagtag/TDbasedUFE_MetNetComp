###############################################################################
## 図 2：第一段階の結果（IEEE TCBB の単段幅）
##
## 示すこと:
##   加法部分に「予測された結果の再現」を求めると届かない、という事実。
##
##   A  標的レベルの p の分布。一様（＝帰無）からほとんど外れていない。
##      166 標的のうち p<0.05 は 14 件、偶然の期待値は 8.3 件。
##   B  補正後。標的レベルの q は 1 件も 0.1 を下回らない（最小 0.302）。
##      クラスタレベルでのみ succ_c 単独クラスタが q = 0.082 に達する。
##
## 入力: FINAL_target_level.csv   列 target_id, kegg_id, n_strategies, stat, p, q
##       FINAL_cluster_level.csv  列 grp, size, best, row_cor, stat_med,
##                                   p_med, min_p, p_min, q_med, q_min
##       いずれも analysis_final.R が書く。
##
## 依存パッケージ: data.table のみ（作図は base R）
##
## 出力: fig2_stage1.pdf, fig2_stage1.png
## Rscript fig2_stage1.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

W <- 3.5; H <- 3.6          # インチ。TCBB の単段幅
GREY <- "#5a5a5a"; LGREY <- "#c4c4c4"; RED <- "#c0392b"; BLUE <- "#2c5fa8"
INK  <- "#1a1a1a"

for (f in c("FINAL_target_level.csv", "FINAL_cluster_level.csv"))
  if (!file.exists(f)) stop(sprintf("%s がありません。analysis_final.R を先に。", f))

TG <- fread("FINAL_target_level.csv")
CL <- fread("FINAL_cluster_level.csv")

NT   <- nrow(TG)
n05  <- sum(TG$p < 0.05, na.rm = TRUE)
exp05 <- NT * 0.05
qmin_t <- min(TG$q, na.rm = TRUE)
qmin_c <- min(CL$q_min, na.rm = TRUE)
nc01 <- sum(CL$q_min < 0.1, na.rm = TRUE)
best <- CL$best[which.min(CL$q_min)]
cat(sprintf("標的 %d / p<0.05 %d（期待 %.1f）/ 標的レベル最小 q %.3f\n",
            NT, n05, exp05, qmin_t))
cat(sprintf("クラスタ %d / q_min<0.1 %d / 最小 %.4f（%s）\n",
            nrow(CL), nc01, qmin_c, best))

draw <- function() {
  par(mfrow = c(2, 1), mar = c(3.4, 3.6, 1.6, 0.8), mgp = c(2.1, 0.6, 0),
      tcl = -0.25, cex.axis = 0.75, cex.lab = 0.82, cex.main = 0.9)

  ## ---------------------------------------------------------------- A
  br <- seq(0, 1, by = 0.05)
  h  <- hist(TG$p, breaks = br, plot = FALSE)
  plot(h, col = "#e7ecf3", border = GREY, lwd = 0.6,
       xlab = "target-level p", ylab = "number of targets",
       main = "", ylim = c(0, max(h$counts, exp05) * 1.35))
  abline(h = exp05, col = RED, lty = 2, lwd = 1.2)
  text(0.97, exp05, sprintf("uniform (%.1f)", exp05), col = RED,
       adj = c(1, -0.45), cex = 0.68)
  text(0.03, max(h$counts, exp05) * 1.30,
       sprintf("A   %d of %d targets below 0.05", n05, NT),
       adj = c(0, 1), cex = 0.78, font = 2, col = INK)

  ## ---------------------------------------------------------------- B
  qt <- sort(TG$q);      rt <- seq_along(qt)
  qc <- sort(CL$q_min);  rc <- seq_along(qc)
  NX <- max(length(qt), length(qc))
  ## 上に余白を取る。取らないと見出しに点が重なる。
  plot(NA, xlim = c(1, NX), ylim = c(0.05, 2.6),
       log = "y", xlab = "rank", ylab = "q value", main = "", yaxt = "n")
  axis(2, at = c(0.05, 0.1, 0.2, 0.5, 1), labels = c("0.05","0.1","0.2","0.5","1"),
       cex.axis = 0.75)
  abline(h = 0.1, col = RED, lty = 2, lwd = 1.2)
  points(rt, qt, pch = 16, cex = 0.40, col = adjustcolor(GREY, 0.70))
  points(rc, qc, pch = 17, cex = 0.50, col = adjustcolor(BLUE, 0.85))
  ## 唯一 0.1 を下回るクラスタに印を付ける
  i <- which.min(qc)
  points(rc[i], qc[i], pch = 17, cex = 0.85, col = RED)
  text(rc[i] + NX*0.03, qc[i], sprintf("%s   q = %.3f", best, qmin_c),
       adj = c(0, 0.45), cex = 0.68, col = RED)
  text(NX * 0.99, 0.1, "q = 0.1", col = RED, adj = c(1, -0.45), cex = 0.68)
  ## 凡例は右上へ。右下に置くと赤い破線と "q = 0.1" に重なる。
  legend("topright", bty = "n", cex = 0.68, inset = c(0, 0.02),
         legend = c(sprintf("targets (n = %d)", NT),
                    sprintf("clusters (n = %d)", nrow(CL))),
         pch = c(16, 17), pt.cex = c(0.40, 0.50), col = c(GREY, BLUE))
  text(1, 2.45, "B   nothing survives at the target level",
       adj = c(0, 1), cex = 0.78, font = 2, col = INK)
}

pdf("fig2_stage1.pdf", width = W, height = H, pointsize = 9); draw(); dev.off()
png("fig2_stage1.png", width = W*400, height = H*400, res = 400, pointsize = 9)
draw(); dev.off()
cat(sprintf("\nfig2_stage1.pdf / fig2_stage1.png を書きました（%.1f x %.1f インチ）\n", W, H))
