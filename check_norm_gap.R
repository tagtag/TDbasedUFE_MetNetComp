###############################################################################
## ノルム対照が戦略にどこまで迫るか
##
## 問題:
##   対照の中でノルム対照だけが 0.940 に達し、戦略の 0.965 に迫る。
##   0.500 から 0.965 への隔たりの 95% がノルムの分布で説明できることになる。
##   「効果の大きい遺伝子を集めた artifact ではない」と本文が書いている根拠が
##   中央値の差 0.025 しかない。対応のある検定で決着させる。
##
## 使うもの: norm_matched.csv
##   space      c23 / full
##   pct_size   戦略そのものの分位（大きさだけ合わせた帰無に対して）
##   pct_norm   ノルムの十分位を合わせた相手の分位（同じ帰無に対して）
##   同じ行の 2 列は同じ戦略に対応するので、対にできる。
##
## 出すもの:
##   1 中央値と、0.5 からの隔たりのうちノルムで説明される割合
##   2 対応のある Wilcoxon（戦略 > ノルム対照）
##   3 戦略が相手を上回る割合と、差の分布
##   4 集合の大きさ別の内訳（大きい集合ほど差が出るか）
##
## 出力: 標準出力と check_norm_gap.csv
##
## Rscript check_norm_gap.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

f <- "norm_matched.csv"
if (!file.exists(f)) stop(sprintf("%s がありません。", f))
D <- fread(f)
need <- c("space", "n", "pct_size", "pct_norm")
miss <- setdiff(need, names(D))
if (length(miss))
  stop(sprintf("列がありません: %s\n  ある列: %s",
               paste(miss, collapse=", "), paste(names(D), collapse=", ")))

OUT <- list()
for (sp in unique(D$space)) {
  E <- D[space == sp & is.finite(pct_size) & is.finite(pct_norm)]
  if (!nrow(E)) next
  ms <- median(E$pct_size); mn <- median(E$pct_norm)
  share <- (mn - 0.5) / (ms - 0.5)
  d  <- E$pct_size - E$pct_norm
  w  <- wilcox.test(E$pct_size, E$pct_norm, paired = TRUE,
                    alternative = "greater")$p.value
  sg <- binom.test(sum(d > 0), sum(d != 0), alternative = "greater")$p.value

  cat(sprintf("\n========== %s（n = %d） ==========\n", sp, nrow(E)))
  cat(sprintf("  戦略の分位        中央値 %.3f\n", ms))
  cat(sprintf("  ノルム対照        中央値 %.3f\n", mn))
  cat(sprintf("  0.5 からの隔たり  戦略 %+.3f / 対照 %+.3f\n", ms-0.5, mn-0.5))
  cat(sprintf("  ノルムで説明される割合  %.1f%%\n", 100*share))
  cat(sprintf("  対ごとの差        中央値 %+.4f  平均 %+.4f  四分位 %+.3f / %+.3f\n",
              median(d), mean(d), quantile(d, .25), quantile(d, .75)))
  cat(sprintf("  戦略が上回る割合  %.1f%%（%d / %d）\n",
              100*mean(d > 0), sum(d > 0), length(d)))
  cat(sprintf("  対応のある Wilcoxon（戦略 > 対照） p = %s\n",
              format.pval(w, digits = 3)))
  cat(sprintf("  符号検定                           p = %s\n",
              format.pval(sg, digits = 3)))

  cat("  集合の大きさ別:\n")
  br <- c(0, 10, 20, 30, 50, 1000); lb <- c("5-10","11-20","21-30","31-50","51+")
  bin <- cut(E$n, br, labels = lb)
  for (l in lb) { i <- which(bin == l); if (!length(i)) next
    cat(sprintf("    %-6s n=%4d  戦略 %.3f / 対照 %.3f / 差 %+.4f  上回る %.0f%%\n",
                l, length(i), median(E$pct_size[i]), median(E$pct_norm[i]),
                median(E$pct_size[i] - E$pct_norm[i]),
                100*mean(E$pct_size[i] > E$pct_norm[i]))) }

  OUT[[length(OUT)+1L]] <- data.table(space = sp, n_sets = nrow(E),
    med_strategy = ms, med_norm = mn, share_explained = share,
    med_diff = median(d), frac_above = mean(d > 0), p_wilcox = w, p_sign = sg)
}

R <- rbindlist(OUT)
fwrite(R, "check_norm_gap.csv")

cat("\n========== 読み方 ==========\n")
cat("ノルムで説明される割合が 9 割を超えるなら、まとまりの大半は\n")
cat("「欠損効果の大きい遺伝子を集めている」ことで説明がつく。\n")
cat("そのうえで対応のある検定が有意なら、残りは説明されない分であり、\n")
cat("本文はその残りについて述べるべきである。有意でないなら、\n")
cat("ノルム対照は効果を消していると認めるほかない。\n")
cat("\ncheck_norm_gap.csv を書きました。\n")
