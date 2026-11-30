###############################################################################
## 反復 1,2 と 3,4 を分けているものは何か
##
## 2x2 構造は確定した(対内相関 vs 交差相関、株ごとの最頻分割 93% / 99%)。
## 残る問いは、その「対」が測定バッチなのか、独立した培養なのか。
##
## 判定:
##   株ごとの対比ベクトル d_k = (rep1+rep2)/2 - (rep3+rep4)/2 を 3,784 本並べる。
##   (1) 測定バッチ  -> イオン空間に共通の向きが一本。第1特異値が支配的で、
##                      各株の射影の符号も揃う。
##   (2) 独立な培養  -> 向きは株ごとにばらばら。スペクトルは平坦。
##   (3) wt の 192 反復(= 96 対)が同じ向きに乗るか。wt は実験全体に散らばって
##       いるはずなので、バッチ構造なら乗る。培養差なら乗らない。
##   (4) pos と neg で対比の大きさが株をまたいで相関するか。培養差なら、
##       培養が揃わなかった株は両モードで大きく出る。
##
## 読むだけです。生データにも tensor_*.rds にも書き込みません。
##
## Rscript pair_origin.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(1)

SUB <- 2000L       # 共通方向の推定に使うイオン数

idx <- readRDS("fuhrer_tensor_index.rds")
NSs <- length(idx$rect_strains)

analyse <- function(tag) {
  D0 <- readRDS(sprintf("tensor_%s.rds", tag))
  TT <- D0$T; NI <- dim(TT)[1]; NS <- dim(TT)[3]; rm(D0)
  cat(sprintf("\n========== %s : %d イオン x 4 x %d 株 ==========\n", tag, NI, NS))

  ## 株ごとの対比ベクトル (イオン x 株)
  D <- (TT[,1,] + TT[,2,])/2 - (TT[,3,] + TT[,4,])/2
  ## 対内の差(純粋なノイズの目安)。対比と同じ尺度で比べるため /2 は揃える
  W <- (TT[,1,] - TT[,2,])/2
  rm(TT); gc(verbose = FALSE)

  nrmD <- sqrt(colSums(D^2)); nrmW <- sqrt(colSums(W^2))
  cat(sprintf("対比の大きさ |d| : 中央値 %.2f\n", median(nrmD)))
  cat(sprintf("対内差の大きさ   : 中央値 %.2f   -> 比 %.2f 倍\n",
              median(nrmW), median(nrmD)/median(nrmW)))
  rm(W); gc(verbose = FALSE)

  ## ---- (1)(2) 共通方向があるか -------------------------------------------
  ri <- sort(sample.int(NI, min(SUB, NI)))
  Ds <- D[ri, , drop = FALSE]
  ev <- eigen(tcrossprod(Ds), symmetric = TRUE)
  sh <- pmax(ev$values, 0); sh <- sh / sum(sh)
  cat(sprintf("\n----- 対比ベクトルの特異値 (イオン %d 本) -----\n", length(ri)))
  cat(sprintf("  第1 %.3f / 上位3 %.3f / 上位10 %.3f\n",
              sh[1], sum(sh[1:3]), sum(sh[1:10])))
  cat(sprintf("  ばらばらなら第1はおよそ %.3f\n", 1/min(length(ri), NS)))

  v <- ev$vectors[, 1]                      # 共通方向の候補
  pr <- as.vector(t(v) %*% Ds)              # 各株の射影
  frac_sign <- max(mean(pr > 0), mean(pr < 0))
  cat(sprintf("  射影の符号が揃っている割合: %.1f%% (ばらばらなら 50%%)\n",
              100*frac_sign))
  cat(sprintf("  第1方向が対比のエネルギーに占める割合: %.3f\n",
              sum(pr^2)/sum(Ds^2)))
  cat(if (sh[1] > 0.3 && frac_sign > 0.9)
        "  → 共通方向が一本。測定バッチの signature と見てよい。\n"
      else if (sh[1] < 0.1)
        "  → 共通方向なし。株ごとに独立。培養差の可能性。\n"
      else
        "  → 中間。共通成分と株ごとの成分が混ざっています。\n")

  rm(Ds); gc(verbose = FALSE)

  ## ---- (3) wt の 96 対が同じ向きに乗るか ---------------------------------
  cat("\n----- wt 192 反復(96 対)の対比 -----\n")
  M  <- readRDS(sprintf("fuhrer_raw_%s.rds", tag))
  WC <- idx$wt_cols
  if (length(WC) < 4L) { cat("  wt の列が足りません。省略。\n")
  } else {
    X  <- as.numeric(M[, WC, drop = FALSE]); dim(X) <- c(NI, length(WC))
    rm(M); gc(verbose = FALSE)
    ## 本体と同じサンプルごとの正規化
    cm <- colMeans(X); cs <- sqrt(colSums((X - rep(cm, each = NI))^2)/(NI - 1L))
    X  <- sweep(sweep(X, 2, cm, "-"), 2, cs, "/")
    np <- floor(length(WC)/2L)
    ## 連続2本を1対と仮定(4反復株で 12|34 だったことに合わせる)
    Dw <- X[ri, seq(1, 2*np, by = 2), drop = FALSE] -
          X[ri, seq(2, 2*np, by = 2), drop = FALSE]
    prw <- as.vector(t(v) %*% Dw)
    cat(sprintf("  96 対のうち第1方向への射影の符号が揃う割合: %.1f%%\n",
                100*max(mean(prw > 0), mean(prw < 0))))
    cat(sprintf("  第1方向が wt 対比のエネルギーに占める割合: %.3f\n",
                sum(prw^2)/sum(Dw^2)))
    cat(sprintf("  (株側では %.3f でした)\n", sum(pr^2)/sum(D[ri,]^2)))
    cat("  注: wt の対は連続2本と仮定しています。4反復株が 12|34 だったことに合わせました。\n")
    rm(X, Dw); gc(verbose = FALSE)
  }

  res <- list(nrm = nrmD, proj = pr, share1 = sh[1], frac_sign = frac_sign, ri = ri)
  rm(D); gc(verbose = FALSE)
  res
}

Rp <- analyse("pos")
Rn <- analyse("neg")

## ---- (4) pos と neg で対比の大きさが相関するか ---------------------------
cat("\n========== pos と neg の対応 ==========\n")
cat(sprintf("対比の大きさ |d| の相関 (株 %d 本): Pearson %.3f / Spearman %.3f\n",
            NSs, cor(Rp$nrm, Rn$nrm), cor(Rp$nrm, Rn$nrm, method = "spearman")))
cat(sprintf("第1方向への射影の相関            : Pearson %.3f\n",
            cor(Rp$proj, Rn$proj)))
cat("培養差なら、培養が揃わなかった株は両モードで大きく出るので正の相関。\n")
cat("モードごとに独立な測定変動なら、相関は出ません。\n")

cat("\n========== まとめ ==========\n")
cat(sprintf("第1特異値の寄与   : pos %.3f / neg %.3f\n", Rp$share1, Rn$share1))
cat(sprintf("射影の符号の揃い  : pos %.1f%% / neg %.1f%%\n",
            100*Rp$frac_sign, 100*Rn$frac_sign))
