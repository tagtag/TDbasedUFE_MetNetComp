###############################################################################
## イオンごとの品質を全数で出す
##
## 生データは畳みません。fuhrer_raw_{pos,neg}.rds はそのまま。
## ここで作るのは「重みと品質フラグの表」だけで、解析側が使うかどうかは別の判断。
##
## 出すもの (イオン 1 本につき 1 行):
##   s2_within   反復内分散 (3,784株 x 3 自由度でプール, log2 scale)
##   s2_wt       wt 192 反復の分散 (純粋な技術ノイズ, 自由度 191)
##   s2_between  株平均の分散
##   snr         (s2_between - s2_within/4) / (s2_within/4)
##   reliability (s2_between - s2_within/4) / s2_between   ← 0〜1 に丸めた信頼性
##   n_le0       0 以下の値の個数 (バックグラウンド差し引きの破綻)
##   rep1..rep4  株内中心化後の反復番号ごとの平均
##   trend       単調トレンド対比 c(-3,-1,1,3)/sqrt(20) への射影
##
## 全イオンを行ブロックで処理するのでメモリは ~400MB。
##
## Rscript ion_quality.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

BLK <- 500L                       # 一度に処理するイオン数
CON <- c(-3, -1, 1, 3) / sqrt(20) # 単調トレンドの対比(直交・単位長)

idx <- readRDS("fuhrer_tensor_index.rds")
NS  <- length(idx$rect_strains); RC <- idx$rect_cols; WC <- idx$wt_cols
stopifnot(length(RC) == 4L * NS)
cat(sprintf("矩形: %d 株 x 4 反復 / wt: %d 反復\n", NS, length(WC)))

analyse <- function(tag) {
  M  <- readRDS(sprintf("fuhrer_raw_%s.rds", tag))
  NI <- nrow(M)
  cat(sprintf("\n===== %s : %d イオン =====\n", tag, NI))

  out <- vector("list", ceiling(NI/BLK)); bi <- 0L
  for (s in seq(1L, NI, by = BLK)) {
    e  <- min(s + BLK - 1L, NI); nb <- e - s + 1L
    R  <- M[s:e, , drop = FALSE]

    n_le0     <- rowSums(R <= 0)
    n_le0_rct <- rowSums(R[, RC, drop = FALSE] <= 0)

    L <- log2(pmax(R[, RC, drop = FALSE], 1)); dim(L) <- c(nb, 4L, NS)
    mu  <- (L[, 1, ] + L[, 2, ] + L[, 3, ] + L[, 4, ]) / 4        # nb x NS
    ssw <- matrix(0, nb, NS)
    rm4 <- matrix(0, nb, 4L)
    for (r in 1:4) { d <- L[, r, ] - mu; ssw <- ssw + d^2; rm4[, r] <- rowMeans(d) }
    s2w <- rowSums(ssw) / (NS * 3L)
    s2b <- rowSums((mu - rowMeans(mu))^2) / (NS - 1L)

    W   <- log2(pmax(R[, WC, drop = FALSE], 1))
    s2wt <- rowSums((W - rowMeans(W))^2) / (length(WC) - 1L)

    out[[bi <- bi + 1L]] <- data.table(
      ion = s:e, mean_log2 = rowMeans(mu),
      s2_within = s2w, s2_wt = s2wt, s2_between = s2b,
      n_le0 = n_le0, n_le0_rect = n_le0_rct,
      rep1 = rm4[,1], rep2 = rm4[,2], rep3 = rm4[,3], rep4 = rm4[,4],
      trend = as.vector(rm4 %*% CON))
    rm(R, L, mu, ssw, W); gc(verbose = FALSE)
  }
  rm(M); gc(verbose = FALSE)

  Q <- rbindlist(out)
  Q[, snr := (s2_between - s2_within/4) / (s2_within/4)]
  Q[, reliability := pmin(pmax((s2_between - s2_within/4) / s2_between, 0), 1)]
  Q[, weight := reliability]            # 解析側で使う素の重み

  ## ---- 1. 信頼性 ----------------------------------------------------------
  cat("信頼性 (株平均の分散のうち生物学的な割合):\n")
  print(round(quantile(Q$reliability, c(.05,.1,.25,.5,.75,.9,.95)), 3))
  cat(sprintf("信頼性 < 0.1 のイオン: %d / %d (%.1f%%)\n",
              sum(Q$reliability < .1), nrow(Q), 100*mean(Q$reliability < .1)))
  cat(sprintf("信頼性 > 0.5 のイオン: %d / %d (%.1f%%)\n",
              sum(Q$reliability > .5), nrow(Q), 100*mean(Q$reliability > .5)))

  ## ---- 2. 反復内分散は本当に技術ノイズか -----------------------------------
  ## wt 192 反復は生物学的変動を含まない。両者が一致すれば反復内=技術ノイズ。
  cat("\n反復内分散 vs wt 192 反復の分散:\n")
  cat(sprintf("  中央値 %.4f vs %.4f / 比の中央値 %.3f\n",
              median(Q$s2_within), median(Q$s2_wt),
              median(Q$s2_within / Q$s2_wt)))
  cat(sprintf("  log での相関 %.3f\n",
              cor(log(Q$s2_within + 1e-9), log(Q$s2_wt + 1e-9))))
  cat(if (abs(median(Q$s2_within/Q$s2_wt) - 1) < 0.2)
        "  → ほぼ一致。反復内分散は技術ノイズとみなせます。\n"
      else if (median(Q$s2_within/Q$s2_wt) > 1.2)
        "  → 反復内が大きい。株ごとのクローン差など、技術ノイズ以外を含みます。\n"
      else
        "  → wt の方が大きい。wt が多数回・長期間にわたり測られた影響の可能性。\n")

  ## ---- 3. 負値の集中 -------------------------------------------------------
  cat("\n0 以下の値:\n")
  cat(sprintf("  全体 %d 個 (%.4f%%)\n", sum(Q$n_le0), 100*sum(Q$n_le0)/(nrow(Q)*15540)))
  for (th in c(.01, .05, .10, .50))
    cat(sprintf("  矩形部分で %d%% 超が 0 以下のイオン: %d\n",
                as.integer(100*th), sum(Q$n_le0_rect > th*length(RC))))
  bad <- Q$n_le0_rect > 0.01*length(RC)
  if (any(bad))
    cat(sprintf("  そのイオンの信頼性 中央値 %.3f (他は %.3f)\n",
                median(Q$reliability[bad]), median(Q$reliability[!bad])))
  cat(sprintf("  強度との関係: 0以下率と mean_log2 の相関 %.3f\n",
              cor(Q$n_le0_rect/15540, Q$mean_log2)))

  ## ---- 4. 反復番号の系統効果 ----------------------------------------------
  cat("\n反復番号の効果 (株内中心化後):\n")
  cm <- c(median(Q$rep1), median(Q$rep2), median(Q$rep3), median(Q$rep4))
  cat(sprintf("  中央値 %s\n", paste(sprintf("rep%d %+.5f", 1:4, cm), collapse = "  ")))
  ## 単調トレンドが全イオン共通か
  se_tr <- sqrt(median(Q$s2_within) / NS)        # 交換可能なら trend ~ N(0, se^2)
  cat(sprintf("  トレンド対比: 中央値 %+.5f / 交換可能なら SD %.5f\n",
              median(Q$trend), se_tr))
  cat(sprintf("  trend > 0 のイオン: %.1f%% (交換可能なら 50%%)\n",
              100*mean(Q$trend > 0)))
  cat(sprintf("  |trend| / 期待SD の中央値: %.2f\n", median(abs(Q$trend))/se_tr))
  p_sign <- binom.test(sum(Q$trend > 0), nrow(Q))$p.value
  cat(sprintf("  符号検定 p = %s\n", format.pval(p_sign)))
  cat(if (p_sign < 1e-3)
        "  → 単調ドリフトは全イオン共通。反復は交換可能ではありません。\n"
      else
        "  → 共通のドリフトは検出されません。\n")

  f <- sprintf("ion_quality_%s.csv", tag); fwrite(Q, f)
  cat(sprintf("\n%s を書きました (%d 行)\n", f, nrow(Q)))
  invisible(Q)
}

Qp <- analyse("pos")
Qn <- analyse("neg")

cat("\n===== まとめ =====\n")
cat(sprintf("pos 信頼性中央値 %.3f / neg %.3f\n",
            median(Qp$reliability), median(Qn$reliability)))
cat("生データ (fuhrer_raw_*.rds) は手付かずです。\n")
cat("この表は重みの候補であって、適用するかどうかは解析側で決めてください。\n")
