###############################################################################
## 4 本の反復は対等か、それとも 2x2 か
##
## 反復モードの対比部分空間が (1,1,-1,-1)/2 にほぼ集中していた
## (pos で対比の 78%、neg で 86%)。これが「反復 1,2 と 3,4 が対になっている」
## ことを意味するのかを、対ごとの相関で直接確かめる。
##
## 重要: 株内残差は 4 本で和が 0 になるので、反復が完全に対等なら
##       どの対の相関も -1/3 になる。比較の基準は 0 ではなく -1/3。
##       対構造があるなら  cor(1,2) と cor(3,4) が -1/3 より高く、
##       交差する 4 つの対が -1/3 より低くなる。
##
## 生データにも tensor_*.rds にも手を触れません。読むだけです。
##
## Rscript replicate_structure.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(1)

SUB <- 2000L      # 相関の推定に使うイオン数(全部は要らない)

pairs6 <- list(c(1,2), c(3,4), c(1,3), c(1,4), c(2,3), c(2,4))

## 本文（方法節）が引用する量を CSV にも残す。ログに出すだけだと、
## 転記が正しいかを機械で照合できない（norm_summary.R と同じ理由）。
OUT <- list()

analyse <- function(tag) {
  D  <- readRDS(sprintf("tensor_%s.rds", tag))
  TT <- D$T; NI <- dim(TT)[1]; NS <- dim(TT)[3]
  ri <- sort(sample.int(NI, min(SUB, NI)))
  TT <- TT[ri, , , drop = FALSE]; rm(D); gc(verbose = FALSE)
  nb <- length(ri)
  cat(sprintf("\n========== %s : イオン %d 本 x 4 反復 x %d 株 ==========\n",
              tag, nb, NS))

  ## --- (a) イオン平均プロファイルだけ抜いた段階 ---------------------------
  prof <- apply(TT, 1, mean)                       # イオンごとの全体平均
  A <- sweep(TT, 1, prof, "-")
  cat("\n----- (a) イオン平均プロファイルを抜いた残差の対相関 -----\n")
  cat("   (株間の違いを含む。対等なら全対がほぼ同じ値になるはず)\n")
  ca <- numeric(length(pairs6))
  for (k in seq_along(pairs6)) {
    p <- pairs6[[k]]
    ca[k] <- cor(as.vector(A[, p[1], ]), as.vector(A[, p[2], ]))
    cat(sprintf("  cor(rep%d, rep%d) = %+.4f\n", p[1], p[2], ca[k])) }
  rm(A); gc(verbose = FALSE)

  ## --- (b) 株内残差 = 反復構造だけを見る ----------------------------------
  mu <- (TT[,1,] + TT[,2,] + TT[,3,] + TT[,4,]) / 4
  R  <- array(0, dim(TT))
  for (r in 1:4) R[, r, ] <- TT[, r, ] - mu
  rm(TT, mu); gc(verbose = FALSE)

  cat("\n----- (b) 株内残差の対相関 (対等なら全対が -1/3 = -0.3333) -----\n")
  cc <- numeric(length(pairs6))
  for (k in seq_along(pairs6)) {
    p <- pairs6[[k]]
    cc[k] <- cor(as.vector(R[, p[1], ]), as.vector(R[, p[2], ]))
    cat(sprintf("  cor(rep%d, rep%d) = %+.4f   (%+.4f)\n",
                p[1], p[2], cc[k], cc[k] - (-1/3)))
  }
  within_pair <- mean(cc[1:2]); cross <- mean(cc[3:6])
  cat(sprintf("\n  対内 (1-2, 3-4) の平均 : %+.4f\n", within_pair))
  cat(sprintf("  交差 4 対の平均        : %+.4f\n", cross))
  cat(sprintf("  差                     : %+.4f\n", within_pair - cross))
  cat(if (within_pair - cross > 0.05)
        "  → 1,2 と 3,4 が対になっています。4 本は対等ではなく 2x2 構造です。\n"
      else if (cross - within_pair > 0.05)
        "  → 別の組み合わせが対になっています。下の全分割を見てください。\n"
      else
        "  → 対構造は見えません。(1,1,-1,-1) の集中は別の理由によります。\n")

  ## --- 念のため、3 通りの分割すべてを比べる -------------------------------
  cat("\n----- 3 通りの 2:2 分割 -----\n")
  splits <- list("12|34" = c(1,1,-1,-1), "13|24" = c(1,-1,1,-1),
                 "14|23" = c(1,-1,-1,1))
  G <- matrix(0, 4, 4)
  for (a in 1:4) for (b in a:4) { v <- sum(R[,a,]*R[,b,]); G[a,b] <- v; G[b,a] <- v }
  for (nm in names(splits)) {
    u <- splits[[nm]]/2
    cat(sprintf("  %s : 寄与 %.4f\n", nm,
                as.numeric(t(u) %*% G %*% u) / sum(diag(G))))
  }
  cat("  (対等なら 3 つともほぼ同じ値)\n")

  ## --- 株ごとに見ても一貫しているか ---------------------------------------
  ## 一貫した測定上の構造なら、ほとんどの株で同じ分割が最大になるはず
  cat("\n----- 株ごとの最大分割 -----\n")
  best <- integer(NS)
  for (k in seq_len(NS)) {
    x <- R[, , k]
    v <- vapply(splits, function(u) sum((x %*% (u/2))^2), 0)
    best[k] <- which.max(v)
  }
  tb <- table(factor(best, levels = 1:3, labels = names(splits)))
  print(tb)
  cat(sprintf("  最頻の分割が %.1f%% の株で最大 (対等なら 33%%)\n",
              100*max(tb)/NS))

  OUT[[length(OUT)+1L]] <<- data.frame(
    tag = tag, n_ions = nb, n_strains = NS,
    ## (a) イオン平均を抜いた残差。本文は対内の 1-2 と 3-4 の値を引く。
    cor_a_12 = ca[1], cor_a_34 = ca[2],
    cor_a_cross = mean(ca[3:6]),
    ## (b) 株内残差。対内と交差、およびその差。
    cor_b_within = within_pair, cor_b_cross = cross,
    cor_b_diff = within_pair - cross,
    ## 株ごとの最頻分割が最大になる割合。
    best_split = names(tb)[which.max(tb)], best_frac = max(tb)/NS,
    stringsAsFactors = FALSE)
  rm(R); gc(verbose = FALSE)
}

for (tg in c("pos", "neg")) analyse(tg)

RS <- do.call(rbind, OUT)
write.csv(RS, "replicate_structure.csv", row.names = FALSE)
cat("\nreplicate_structure.csv を書きました。\n")
print(RS)

cat("\n判定の目安:\n")
cat("  対内と交差の差 > 0.05、かつ株ごとの最頻分割が 50%% を超えるなら、\n")
cat("  測定上の 2x2 構造があると見てよい。\n")
