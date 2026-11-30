###############################################################################
## 図 1：解析の流れ（IEEE TCBB の二段ぶち抜き figure*）
##
## 四つのパネルを左から右へ並べる。
##   A  生強度のテンソル。イオン x 反復 x 株。反復はモードとして保持し、畳まない
##   B  HOSVD がイオンモードの特異ベクトルを与える。第1成分を捨て、第2・3成分を残す
##   C  プロファイル P を成分 2-3 に射影する。単一欠損株ごとに 1 点
##   D  欠損遺伝子集合が合成ベクトルになる。まとまりを大きさ整合の無作為集合と比べ、
##      分位を得る
##
## 図は模式図である。図中の数値はすべてデータセットの定数であり、
## 計算結果ではない。
##   イオン 7,534 本 = 正 4,365 + 負 3,169
##   3,784 株が 4 反復
##   母集団 1,338 株
##
## 座標系：
##   par(mar = 0) かつ xaxs/yaxs = "i" で、ユーザ座標 1 単位 = 1 インチにしてある。
##   角度が歪まないので、パネル D の矢印の向きがそのまま見た目の向きになる。
##
## 依存パッケージなし（base R のみ）。
##
## 出力: fig1_overview.pdf, fig1_overview.png
## Rscript fig1_overview.R
###############################################################################

W <- 7.16; H <- 2.78          # インチ。TCBB の二段ぶち抜き幅

GREY  <- "#5a5a5a"; LGREY <- "#b8b8b8"
RED   <- "#c0392b"; BLUE  <- "#2c5fa8"; INK <- "#1a1a1a"

## パネルの x 範囲（インチ）
PA <- c(0.10, 1.66); PB <- c(1.92, 3.33); PC <- c(3.59, 5.23); PD <- c(5.49, 7.06)
G1 <- c(1.66, 1.92); G2 <- c(3.33, 3.59); G3 <- c(5.23, 5.49)
YT <- 2.60                     # パネル名の高さ

###############################################################################
## 部品
###############################################################################
ptitle <- function(xr, s)
  text(xr[1], YT, s, adj = c(0, 0), cex = 0.71, font = 2, col = INK)

flow <- function(gr, lab) {
  y <- 1.42
  arrows(gr[1] + 0.04, y, gr[2] - 0.04, y, length = 0.045, angle = 22,
         lwd = 1.0, col = GREY)
  text(mean(gr), y + 0.10, lab, adj = c(0.5, 0), cex = 0.62, col = GREY)
}

## 見た目の角度どおりに矢印を引く（座標は 1 単位 = 1 インチなので変換不要）
vec <- function(x0, y0, deg, len, col, lwd, len_head = 0.035)
  arrows(x0, y0, x0 + len * cos(deg * pi/180), y0 + len * sin(deg * pi/180),
         length = len_head, angle = 20, lwd = lwd, col = col)

###############################################################################
## 作図
###############################################################################
draw <- function() {
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  plot(NA, xlim = c(0, W), ylim = c(0, H), axes = FALSE, ann = FALSE)

  ## ---------------------------------------------------------------- A
  ptitle(PA, "A  Data")
  ox <- 0.30; oy <- 0.98; w <- 0.85; h <- 0.92; dx <- 0.30; dy <- 0.26
  polygon(c(ox, ox + w, ox + w + dx, ox + dx),                       # 上面
          c(oy + h, oy + h, oy + h + dy, oy + h + dy),
          col = "#eef2f7", border = GREY, lwd = 0.8)
  polygon(c(ox + w, ox + w + dx, ox + w + dx, ox + w),               # 側面
          c(oy, oy + dy, oy + h + dy, oy + h),
          col = "#dde4ee", border = GREY, lwd = 0.8)
  rect(ox, oy, ox + w, oy + h, col = "#f7f9fc", border = GREY, lwd = 0.8)
  for (f in c(0.25, 0.5, 0.75))
    segments(ox, oy + f * h, ox + w, oy + f * h, col = LGREY, lwd = 0.4)
  text(ox - 0.13, oy + h/2, "ions  7,534", srt = 90, adj = c(0.5, 0.5), cex = 0.64)
  text(ox + w/2, oy - 0.14, "strains  3,784", adj = c(0.5, 1), cex = 0.64)
  text(ox + dx + w/2, oy + h + dy + 0.10, "replicates  4",
       adj = c(0.5, 0), cex = 0.64, col = RED)
  text(mean(PA), 0.62, "replicates kept as a mode,", adj = c(0.5, 1),
       cex = 0.62, col = RED, font = 3)
  text(mean(PA), 0.44, "not averaged away", adj = c(0.5, 1),
       cex = 0.62, col = RED, font = 3)

  flow(G1, "HOSVD")

  ## ---------------------------------------------------------------- B
  ptitle(PB, "B  Ion mode")
  bx <- 2.27; by <- 1.02; bw <- 0.78; bh <- 0.92
  for (k in 0:2) {
    x0 <- bx + k * bw/3; keep <- k > 0
    rect(x0, by, x0 + bw/3, by + bh,
         col = if (keep) "#fdecea" else "#f0f0f0",
         border = if (keep) RED else LGREY, lwd = if (keep) 0.9 else 0.6)
    text(x0 + bw/6, by + bh + 0.07, k + 1, adj = c(0.5, 0), cex = 0.65,
         col = if (keep) RED else LGREY)
  }
  text(bx + bw/2, by + bh + 0.27, "component", adj = c(0.5, 0), cex = 0.64)
  text(bx - 0.13, by + bh/2, "ions", srt = 90, adj = c(0.5, 0.5), cex = 0.64)
  text(mean(PB), 0.80, expression(italic(U)[1] * " : ion-mode singular vectors"),
       adj = c(0.5, 1), cex = 0.64)
  text(mean(PB), 0.56, "component 1 = overall intensity,", adj = c(0.5, 1),
       cex = 0.62, col = RED, font = 3)
  text(mean(PB), 0.38, "discarded", adj = c(0.5, 1), cex = 0.62, col = RED, font = 3)

  flow(G2, "project")

  ## ---------------------------------------------------------------- C
  ptitle(PC, "C  Gene coordinates")
  cx <- mean(PC); cy <- 1.62; r <- 0.50
  arrows(cx - r - 0.14, cy, cx + r + 0.14, cy, length = 0.04, angle = 20,
         lwd = 0.8, col = GREY)
  arrows(cx, cy - r - 0.16, cx, cy + r + 0.16, length = 0.04, angle = 20,
         lwd = 0.8, col = GREY)
  ## 軸ラベルは軸の内側に置く。外に出すと隣のパネルの矢印ラベルと並んで読める
  text(cx + r + 0.06, cy - 0.10, "2", adj = c(1, 1), cex = 0.64, col = GREY)
  text(cx - 0.08, cy + r + 0.12, "3", adj = c(1, 1), cex = 0.64, col = GREY)
  set.seed(4)
  a <- runif(110, 0, 2*pi); rr <- r * sqrt(runif(110, 0.04, 1))
  points(cx + rr*cos(a), cy + rr*sin(a), pch = 16, cex = 0.20, col = LGREY)
  text(cx, 0.86, expression(italic(A) == italic(U)[1]^"T" * italic(P)),
       adj = c(0.5, 1), cex = 0.68)
  text(cx, 0.64, "(components 2 and 3 only)", adj = c(0.5, 1), cex = 0.60, col = GREY)
  text(cx, 0.44, "one point per", adj = c(0.5, 1), cex = 0.62)
  text(cx, 0.28, "single-deletion strain  (1,338)", adj = c(0.5, 1), cex = 0.62)

  flow(G3, "gene set")

  ## ---------------------------------------------------------------- D
  ptitle(PD, "D  Coherence")
  gx <- 5.78; gy <- 1.95
  degs <- c(18, 44, 70, 33, 58); lens <- c(0.46, 0.36, 0.42, 0.29, 0.48)
  for (i in seq_along(degs)) vec(gx, gy, degs[i], lens[i], BLUE, 0.9, 0.028)
  sx <- sum(lens * cos(degs * pi/180)) / 2.6
  sy <- sum(lens * sin(degs * pi/180)) / 2.6
  arrows(gx, gy, gx + sx, gy + sy, length = 0.045, angle = 20, lwd = 1.8, col = RED)
  text(6.33, 2.33, "genes of one", adj = c(0, 1), cex = 0.62, col = BLUE)
  text(6.33, 2.18, "deletion set", adj = c(0, 1), cex = 0.62, col = BLUE)
  text(6.33, 1.86, "resultant", adj = c(0, 1), cex = 0.62, col = RED)

  text(mean(PD), 1.42,
       expression(coh == frac(bgroup("||", sum(italic(p)[italic(k)]), "||")^2,
                              italic(n) * sum(bgroup("||", italic(p)[italic(k)], "||")^2))),
       adj = c(0.5, 1), cex = 0.70)

  ## 帰無分布
  nx <- 5.72; nw <- 1.10; ny <- 0.30; nh <- 0.30
  t  <- seq(0, 1, length.out = 200); yy <- exp(-0.5 * ((t - 0.42)/0.155)^2)
  polygon(c(nx + t*nw, rev(nx + t*nw)), c(ny + yy*nh, rep(ny, length(t))),
          col = "#e3e8ef", border = GREY, lwd = 0.6)
  segments(nx + 0.86*nw, ny, nx + 0.86*nw, ny + nh*0.95, col = RED, lwd = 1.3)
  text(nx + 0.86*nw, ny + nh + 0.03, "observed", adj = c(0.5, 0), cex = 0.60, col = RED)
  text(nx - 0.03, ny + nh*0.60, "size-matched", adj = c(1, 0.5), cex = 0.60, col = GREY)
  text(nx - 0.03, ny + nh*0.30, "random sets", adj = c(1, 0.5), cex = 0.60, col = GREY)
  text(mean(PD), 0.14, "percentile of the observed value",
       adj = c(0.5, 1), cex = 0.62)
}

pdf("fig1_overview.pdf", width = W, height = H, pointsize = 10); draw(); dev.off()
png("fig1_overview.png", width = W*400, height = H*400, res = 400, pointsize = 10)
draw(); dev.off()
cat(sprintf("fig1_overview.pdf / fig1_overview.png を書きました（%.2f x %.2f インチ）\n", W, H))
