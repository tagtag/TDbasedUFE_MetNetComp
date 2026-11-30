###############################################################################
## テンソルを組む  [変換なし / 生強度のまま]
##
## 変換を入れない理由:
##   問題になるのは SVD の後であって前ではない。SVD を通せばどのみちガウスに
##   近くなるので、生のままで差が出ないことは過去の研究で確かめられている。
##   第1成分の寄与が大きいこと自体は問題ではない(使わなければよい)。
##   変換して第1成分の寄与が下がっても、それは意味のある改善ではない。
##   加えて、変換しないことで負値をそのまま扱える(クランプが要らない)。
##
## 手順:
##   1. 生強度のまま(負値も含めてそのまま)
##   2. サンプルごとの正規化(各サンプル列を、そのモードのイオン全体で平均0 分散1)
##      ※ イオンごとの正規化・中心化はしない
##   3. イオン x 反復 x 株 に並べ替え
##   4. 反復モードを、一様方向(反復に共通する分)とそれに直交する3方向(対比=
##      技術変動)に分けて、それぞれの寄与を見る。あわせて、先に見つけた単調
##      ドリフトが対比のどこに乗っているかを確認する
##
## 出力: tensor_pos.rds / tensor_neg.rds
##       list(T = イオン x 4 x 株, strain = 株名, samp_mean, samp_sd)
##       samp_mean / samp_sd は正規化で使った値。戻したいときのために残す。
##
## メモリ: pos で ~800MB (整数行列 259MB + テンソル 528MB)。
##         厳しければ MODES を片方ずつに。ネットワークは不要なので qsub 可。
##
## Rscript build_tensor.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

MODES <- c("pos", "neg")
BLK   <- 500L

idx <- readRDS("fuhrer_tensor_index.rds")
NS  <- length(idx$rect_strains); RC <- idx$rect_cols
stopifnot(length(RC) == 4L * NS)

build <- function(tag) {
  cat(sprintf("\n========== %s ==========\n", tag))
  M  <- readRDS(sprintf("fuhrer_raw_%s.rds", tag))
  NI <- nrow(M)
  cat(sprintf("生: %d イオン x %d サンプル / 0以下 %d 個 (%.4f%%)\n",
              NI, ncol(M), sum(M <= 0), 100*mean(M <= 0)))
  cat("負値はそのまま使います(クランプしません)。\n")

  ## ---- 1-2. 矩形部分を切り出し、サンプルごとに正規化 ---------------------
  cat("\n----- サンプルごとの正規化 -----\n")
  Tn <- matrix(NA_real_, NI, length(RC))
  for (s in seq(1L, NI, by = BLK)) {
    e <- min(s + BLK - 1L, NI)
    Tn[s:e, ] <- as.numeric(M[s:e, RC, drop = FALSE])
  }
  rm(M); gc(verbose = FALSE)

  cm <- colMeans(Tn)
  cs <- sqrt(colSums((Tn - rep(cm, each = NI))^2) / (NI - 1L))
  cat(sprintf("サンプルごとの平均: %.1f 〜 %.1f\n", min(cm), max(cm)))
  cat(sprintf("サンプルごとの SD  : %.1f 〜 %.1f (比 %.1f 倍)\n",
              min(cs), max(cs), max(cs)/min(cs)))
  if (any(!is.finite(cs)) || any(cs <= 0)) stop("SD が 0 か非有限のサンプルがあります。")
  Tn <- sweep(Tn, 2, cm, "-"); Tn <- sweep(Tn, 2, cs, "/")
  gc(verbose = FALSE)
  cat(sprintf("正規化後: 全体平均 %.2e / 分散 %.4f (各列で平均0 分散1)\n",
              mean(Tn), var(as.vector(Tn))))

  ## ---- 3. 並べ替え --------------------------------------------------------
  ## RC は株ごとに4本連続なので、この dim 付け替えで (ion, rep, strain) になる
  dim(Tn) <- c(NI, 4L, NS)
  cat(sprintf("\nテンソル: %d イオン x 4 反復 x %d 株 (%s)\n",
              NI, NS, format(object.size(Tn), units = "MB")))

  ## ---- 4. 反復モードの分解 -----------------------------------------------
  ## 反復は4本なので反復モードは R^4 を張る。これを二つに分けて見る:
  ##   一様方向 (1,1,1,1)/2   = 4本の反復に共通する分 = 再現性のある成分
  ##   それに直交する3方向     = 反復間の対比 = 技術変動
  ## さらに予測がある。先に符号検定で見つけた単調ドリフト(rep1 低 rep4 高)は
  ## 対比の一つなので、(-3,-1,1,3) 方向の寄与が対比3方向の平均より大きいはず。
  ## 外れ得る予測なので、これが確認になる。
  cat("\n----- 反復モードの分解 -----\n")
  G <- matrix(0, 4L, 4L)
  for (a in 1:4) for (b in a:4) {
    v <- sum(Tn[, a, ] * Tn[, b, ]); G[a, b] <- v; G[b, a] <- v
  }
  tot <- sum(diag(G))

  unif <- rep(0.5, 4L)                       # (1,1,1,1)/2, 単位長
  s_u  <- as.numeric(t(unif) %*% G %*% unif) / tot
  cat(sprintf("一様方向 (1,1,1,1)/2 の寄与 : %.4f   ← 反復に共通する分\n", s_u))
  cat(sprintf("直交する3方向(対比)の寄与   : %.4f   ← 技術変動\n", 1 - s_u))

  dcon <- c(-3, -1, 1, 3) / sqrt(20)         # 単調トレンド対比, 単位長
  s_d  <- as.numeric(t(dcon) %*% G %*% dcon) / tot
  cat(sprintf("\n単調ドリフト方向 (-3,-1,1,3)/sqrt(20) の寄与: %.4f\n", s_d))
  cat(sprintf("対比3方向を平均したときの寄与              : %.4f\n", (1 - s_u)/3))
  cat(sprintf("比 %.2f 倍  → %s\n", s_d / ((1 - s_u)/3),
              if (s_d > (1 - s_u)/3) "ドリフトの予測と整合" else
                                     "予測と合いません。ドリフトの解釈を見直す必要があります"))

  cat("\n参考: 反復モードの固有ベクトル\n")
  ev  <- eigen(G, symmetric = TRUE)
  shr <- ev$values / sum(ev$values)
  for (k in 1:4) {
    u <- ev$vectors[, k]; if (sum(u) < 0) u <- -u
    cat(sprintf("  第%d (寄与 %.4f): %s\n", k, shr[k],
                paste(sprintf("%+.3f", u), collapse = " ")))
  }

  out <- sprintf("tensor_%s.rds", tag)
  saveRDS(list(T = Tn, strain = idx$strain_name[match(idx$rect_strains,
                                                      idx$strain_name)],
               samp_mean = cm, samp_sd = cs), out)
  cat(sprintf("\n%s を書きました (%.0f MB)\n", out, file.size(out)/1024^2))
  rm(Tn); gc(verbose = FALSE)
}

for (tg in MODES) build(tg)

cat("\n========== 次 ==========\n")
cat("連結: 正規化はモード別に済んでいるので rbind で足ります。\n")
cat("  Tp <- readRDS('tensor_pos.rds')$T ; Tn <- readRDS('tensor_neg.rds')$T\n")
cat("  TT <- array(0, c(dim(Tp)[1]+dim(Tn)[1], 4, dim(Tp)[3]))\n")
cat("  TT[1:dim(Tp)[1],,] <- Tp ; TT[-(1:dim(Tp)[1]),,] <- Tn\n")
cat("  7,534 x 4 x 3,784 = 912 MB。イオンモードの Gram は 7534^2 = 454 MB。\n")
cat("  HOSVD はここが重いので qsub 推奨。\n")
