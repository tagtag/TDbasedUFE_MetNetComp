###############################################################################
## 変換を実測で決める
##
## 反復があるので、ノイズの大きさが強度にどう依存するかを直接測れる。
##   生スケールで  log(反復内分散) = a + alpha * log(平均)
## の傾き alpha が分かれば、分散安定化変換は一意に決まる:
##   alpha = 0 -> 加法的ノイズ。生のままが正しい
##   alpha = 1 -> 計数ノイズ。 sqrt が正しい
##   alpha = 2 -> 乗法的ノイズ。log が正しい
##   一般には x^(1 - alpha/2)、alpha = 2 のときだけ log
##
## そのうえで候補変換それぞれについて、
##   (a) 変換後に平均-分散の依存が消えているか(傾きが 0 に近いか)
##   (b) イオンごとの信頼性の中央値
##   (c) 第1特異値がどれだけ全体を占めるか(生だと「強度の大きさ」が全部持っていく)
## を出す。
##
## 生データ (fuhrer_raw_*.rds) には手を触れません。
##
## Rscript choose_transform.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(1)

BLK    <- 500L
SVD_N  <- 1200L    # 特異値の比較に使うイオン数(tcrossprod が NxN になるので控えめに)
SVD_S  <- 1000L    # 同、株数

idx <- readRDS("fuhrer_tensor_index.rds")
NS  <- length(idx$rect_strains); RC <- idx$rect_cols

## 候補変換。負値を扱えるかも記録する。
make_tf <- function(c_asinh) list(
  raw    = list(f = function(x) x,                       neg_ok = TRUE),
  sqrt   = list(f = function(x) sqrt(pmax(x, 0)),        neg_ok = FALSE),
  log2   = list(f = function(x) log2(pmax(x, 1)),        neg_ok = FALSE),
  asinh  = list(f = function(x) asinh(x / c_asinh),      neg_ok = TRUE),
  cubert = list(f = function(x) sign(x) * abs(x)^(1/3),  neg_ok = TRUE)
)

analyse <- function(tag) {
  M  <- readRDS(sprintf("fuhrer_raw_%s.rds", tag))
  NI <- nrow(M)
  cat(sprintf("\n========== %s : %d イオン ==========\n", tag, NI))

  ## asinh のスケール定数は低強度側の典型値から取る
  samp <- M[sample.int(NI, min(400L, NI)), sample.int(ncol(M), 2000L)]
  c_as <- max(1, as.numeric(quantile(samp[samp > 0], 0.05)))
  cat(sprintf("asinh のスケール定数 c = %.0f (正値の5%%点)\n", c_as))
  TF <- make_tf(c_as); rm(samp)

  ## --- 各変換で、イオンごとの平均と反復内分散 -----------------------------
  acc <- setNames(vector("list", length(TF)), names(TF))
  for (s in seq(1L, NI, by = BLK)) {
    e <- min(s + BLK - 1L, NI); nb <- e - s + 1L
    R <- M[s:e, RC, drop = FALSE]
    for (nm in names(TF)) {
      Y <- TF[[nm]]$f(R); dim(Y) <- c(nb, 4L, NS)
      mu  <- (Y[,1,] + Y[,2,] + Y[,3,] + Y[,4,]) / 4
      ssw <- (Y[,1,]-mu)^2 + (Y[,2,]-mu)^2 + (Y[,3,]-mu)^2 + (Y[,4,]-mu)^2
      acc[[nm]][[length(acc[[nm]]) + 1L]] <- data.table(
        mean_v = rowMeans(mu),
        s2w    = rowSums(ssw) / (NS * 3L),
        s2b    = rowSums((mu - rowMeans(mu))^2) / (NS - 1L))
      rm(Y, mu, ssw)
    }
    rm(R); gc(verbose = FALSE)
  }
  Q <- lapply(acc, rbindlist); rm(acc); gc(verbose = FALSE)

  ## --- 1. 生スケールでの平均-分散関係 -> 正しい変換 ------------------------
  cat("\n----- 1. 生スケールの平均-分散関係 -----\n")
  r <- Q$raw[is.finite(log(mean_v)) & s2w > 0 & mean_v > 0]
  fit <- lm(log(s2w) ~ log(mean_v), data = r)
  alpha <- unname(coef(fit)[2])
  cat(sprintf("log(分散) = %.3f + %.3f * log(平均)   (n=%d, R2=%.3f)\n",
              coef(fit)[1], alpha, nrow(r), summary(fit)$r.squared))
  cat(sprintf("傾き alpha = %.3f\n", alpha))
  cat(sprintf("→ 分散安定化変換は %s\n",
      if (abs(alpha - 2) < 0.25) "log (alpha≈2, 乗法的ノイズ)"
      else if (abs(alpha - 1) < 0.25) "sqrt (alpha≈1, 計数ノイズ)"
      else if (abs(alpha) < 0.25) "なし。生のままが正しい (alpha≈0, 加法的ノイズ)"
      else sprintf("x^%.2f (alpha=%.2f)", 1 - alpha/2, alpha)))

  ## --- 2. 各変換で依存が消えているか ---------------------------------------
  cat("\n----- 2. 変換後の平均-分散の残存依存 (傾きが 0 に近いほど良い) -----\n")
  cat(sprintf("%-8s %10s %10s %10s %8s\n",
              "変換", "傾き", "|相関|", "信頼性中央", "負値OK"))
  ## 説明変数は全変換で共通にする: 生強度の順位 0→1
  keep <- Reduce(`&`, lapply(Q, function(d) is.finite(d$mean_v) &
                                            is.finite(d$s2w) & d$s2w > 0))
  rk <- rank(Q$raw$mean_v[keep]) / sum(keep)
  for (nm in names(TF)) {
    d  <- Q[[nm]][keep]
    sl <- unname(coef(lm(log(d$s2w) ~ rk))[2])
    cr <- abs(cor(log(d$s2w), rk))
    rel <- median(pmin(pmax((d$s2b - d$s2w/4)/d$s2b, 0), 1))
    cat(sprintf("%-8s %10.3f %10.3f %10.3f %8s\n", nm, sl, cr, rel,
                if (TF[[nm]]$neg_ok) "yes" else "no"))
  }
  cat("注: 傾きは「強度順位 0→1 に対する log 分散の変化量」。小さいほど均質。\n")

  ## --- 3. 第1特異値の占有率 ------------------------------------------------
  ## 標準化せずに特異値分解したとき、何が第1成分になるか
  cat("\n----- 3. 標準化なしでの第1特異値の占有率 -----\n")
  ri <- sort(sample.int(NI, min(SVD_N, NI)))
  si <- sort(sample.int(NS, min(SVD_S, NS)))
  cl <- as.vector(vapply(si, function(g) ((g-1L)*4L + 1L):((g-1L)*4L + 4L), integer(4)))
  R  <- M[ri, RC[cl], drop = FALSE]
  cat(sprintf("%-8s %12s %12s %12s\n", "変換", "第1/全体", "上位3/全体", "上位10/全体"))
  ## 特異値だけ要るので svd() は使わない。
  ## svd() は LAPACK の作業領域を大きく取り、ここで落ちることがある。
  ## Y Y' (イオン x イオン) の固有値 = 特異値の二乗。こちらは軽い。
  for (nm in names(TF)) {
    Y <- TF[[nm]]$f(R)
    Y <- Y - rowMeans(Y)                       # 行中心化のみ(標準化はしない)
    ev <- eigen(tcrossprod(Y), symmetric = TRUE, only.values = TRUE)$values
    ev <- pmax(ev, 0); v <- ev / sum(ev)
    cat(sprintf("%-8s %12.3f %12.3f %12.3f\n", nm, v[1], sum(v[1:3]), sum(v[1:10])))
    rm(Y, ev); gc(verbose = FALSE)
  }
  rm(R, M); gc(verbose = FALSE)
  cat("注: 第1成分の占有率が極端に高いと、それは「強度の大きさ」そのもの。\n")

  invisible(list(alpha = alpha, Q = Q))
}

Rp <- analyse("pos")
Rn <- analyse("neg")

cat("\n========== 判断 ==========\n")
cat(sprintf("平均-分散の傾き alpha: pos %.3f / neg %.3f\n", Rp$alpha, Rn$alpha))
cat("alpha が 2 に近ければ log、0 に近ければ生、その間なら x^(1-alpha/2)。\n")
cat("ただし「2. 残存依存」と「3. 占有率」も見て決めてください。\n")
cat("生データ (fuhrer_raw_*.rds) は手付かずです。\n")
