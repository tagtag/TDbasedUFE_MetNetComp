###############################################################################
## イオンごとの分散成分 (株 / 対 / 対内)
##
## 2x2 構造が確定したので、入れ子の分散分析がそのまま当てはまる:
##   x[i, w, p, k]   i=イオン, w=対内 1-2, p=対 1-2, k=株
##   sigma2_w  対内(同じ測定機会での繰り返し)
##   sigma2_p  対間(測定機会のあいだ) ← 技術的と判明した成分
##   sigma2_s  株間 ← 欲しいもの
##
## 先に出した「pos で株レベル 3%」は全イオンをまとめた分散加重の値で、
## 対比のエネルギーが上位10方向に 90% 集中していることから、少数のイオンに
## 支配されている疑いがある。ここではイオンごとに分けて分布を見る。
##
## あわせて、対比を支配している方向が高強度イオンなのかを確かめる。
##
## 読むだけです。
##
## Rscript variance_components.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(1)

BLK <- 500L

analyse <- function(tag) {
  D0 <- readRDS(sprintf("tensor_%s.rds", tag))
  TT <- D0$T; NI <- dim(TT)[1]; NS <- dim(TT)[3]; rm(D0); gc(verbose = FALSE)
  cat(sprintf("\n========== %s : %d イオン x 4 x %d 株 ==========\n", tag, NI, NS))

  ss_w <- ss_p <- ss_s <- row_mu <- numeric(NI)
  for (s in seq(1L, NI, by = BLK)) {
    e <- min(s + BLK - 1L, NI); ix <- s:e
    a1 <- TT[ix,1,]; a2 <- TT[ix,2,]; a3 <- TT[ix,3,]; a4 <- TT[ix,4,]
    m1 <- (a1 + a2)/2; m2 <- (a3 + a4)/2       # 対ごとの平均
    MK <- (m1 + m2)/2                          # 株平均
    ss_w[ix] <- rowSums((a1-m1)^2 + (a2-m1)^2 + (a3-m2)^2 + (a4-m2)^2)
    ss_p[ix] <- rowSums(2*(m1-MK)^2 + 2*(m2-MK)^2)
    ss_s[ix] <- rowSums(4*(MK - rowMeans(MK))^2)
    row_mu[ix] <- rowMeans(MK)
    rm(a1,a2,a3,a4,m1,m2,MK); gc(verbose = FALSE)
  }
  rm(TT); gc(verbose = FALSE)

  ## 平均平方 -> 分散成分
  ms_w <- ss_w / (2*NS)          # 対ごとに自由度1、対は 2*NS 個
  ms_p <- ss_p / NS              # 株ごとに自由度1
  ms_s <- ss_s / (NS - 1)
  s2w <- ms_w
  s2p <- (ms_p - ms_w) / 2
  s2s <- (ms_s - ms_p) / 4

  Q <- data.table(ion = seq_len(NI), row_mu = row_mu,
                  s2_within = s2w, s2_pair = s2p, s2_strain = s2s)
  Q[, tot := pmax(s2_within, 0) + pmax(s2_pair, 0) + pmax(s2_strain, 0)]
  Q[, `:=`(f_within = pmax(s2_within,0)/tot,
           f_pair   = pmax(s2_pair,0)/tot,
           f_strain = pmax(s2_strain,0)/tot)]

  cat("\n----- イオンごとの分散成分の割合 -----\n")
  for (nm in c("f_strain", "f_pair", "f_within")) {
    q <- quantile(Q[[nm]], c(.1,.25,.5,.75,.9), na.rm = TRUE)
    cat(sprintf("  %-9s 10/25/50/75/90%%: %s\n", nm,
                paste(sprintf("%.3f", q), collapse = " / ")))
  }
  cat(sprintf("\n  株成分が負(= 検出されない)のイオン: %d / %d (%.1f%%)\n",
              sum(Q$s2_strain <= 0), NI, 100*mean(Q$s2_strain <= 0)))
  cat(sprintf("  f_strain > 0.5 のイオン: %d (%.1f%%)\n",
              sum(Q$f_strain > .5), 100*mean(Q$f_strain > .5)))
  cat(sprintf("  f_strain > 0.2 のイオン: %d (%.1f%%)\n",
              sum(Q$f_strain > .2), 100*mean(Q$f_strain > .2)))

  ## 分散加重(= 全イオンまとめ)の値と比べる
  cat(sprintf("\n  分散加重の全体値: 株 %.3f / 対 %.3f / 対内 %.3f\n",
              sum(pmax(Q$s2_strain,0))/sum(Q$tot),
              sum(pmax(Q$s2_pair,0))/sum(Q$tot),
              sum(pmax(Q$s2_within,0))/sum(Q$tot)))
  cat(sprintf("  イオン中央値    : 株 %.3f / 対 %.3f / 対内 %.3f\n",
              median(Q$f_strain), median(Q$f_pair), median(Q$f_within)))
  cat("  この二つが大きく違うなら、全体値は少数のイオンに支配されています。\n")

  ## ---- 対比を支配しているのは高強度イオンか ------------------------------
  cat("\n----- 強度との関係 -----\n")
  f <- sprintf("ion_quality_%s.csv", tag)
  if (file.exists(f)) {
    IQ <- fread(f)
    Q[, mean_log2 := IQ$mean_log2[match(ion, IQ$ion)]]
    cat(sprintf("  対成分 s2_pair と強度 mean_log2 の相関 (log): %.3f\n",
                cor(log(pmax(Q$s2_pair, 1e-12)), Q$mean_log2, use="complete.obs")))
    cat(sprintf("  株成分 s2_strain と強度の相関 (log)        : %.3f\n",
                cor(log(pmax(Q$s2_strain, 1e-12)), Q$mean_log2, use="complete.obs")))
    cat(sprintf("  f_strain と強度の相関                      : %.3f\n",
                cor(Q$f_strain, Q$mean_log2, use="complete.obs")))
    ## 全対比エネルギーに占める上位イオンの割合
    o <- order(Q$s2_pair, decreasing = TRUE)
    cat(sprintf("\n  対成分の総和に占める割合: 上位10 イオン %.3f / 上位100 %.3f\n",
                sum(Q$s2_pair[o[1:10]])/sum(pmax(Q$s2_pair,0)),
                sum(Q$s2_pair[o[1:100]])/sum(pmax(Q$s2_pair,0))))
    cat(sprintf("  その上位10イオンの強度(mean_log2): %s\n",
                paste(sprintf("%.1f", Q$mean_log2[o[1:10]]), collapse=" ")))
    cat(sprintf("  全イオンの強度中央値            : %.1f\n", median(Q$mean_log2, na.rm=TRUE)))
  } else {
    cat(sprintf("  %s が無いので省略します。\n", f))
  }

  out <- sprintf("varcomp_%s.csv", tag); fwrite(Q, out)
  cat(sprintf("\n%s を書きました (%d 行)\n", out, nrow(Q)))
  invisible(Q)
}

Qp <- analyse("pos")
Qn <- analyse("neg")

cat("\n========== まとめ ==========\n")
cat(sprintf("f_strain の中央値: pos %.3f / neg %.3f\n",
            median(Qp$f_strain), median(Qn$f_strain)))
cat(sprintf("f_strain > 0.2 のイオン数: pos %d / neg %d\n",
            sum(Qp$f_strain > .2), sum(Qn$f_strain > .2)))
cat("\nこれが、株の違いを見るために使えるイオンの数です。\n")
