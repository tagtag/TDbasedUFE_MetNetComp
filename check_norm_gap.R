###############################################################################
## ノルム対照の 2 つの形を並べる
##
## 経緯:
##   このスクリプトの初版は pct_size と pct_norm を対にして比べていた。
##   その 2 列は帰無が違うので、対にしてはいけない量だった（詳しくは
##   data_dictionary.md）。pct_norm が 0.940 なのを見て「ノルムが 94.6% を
##   説明する」と書いたのは、この取り違えによる誤りである。撤回した。
##
## ノルム対照には形が 2 つある。
##   形 A（他の対照と同じ形。観測側を置き換える）
##     観測側 ノルム十分位を合わせた集合   帰無側 母集団・大きさ一致
##     列は pct_norm_set。プール対照・隣接対照と同じ土俵に並ぶ。
##     問い「ノルムだけを揃えた集合は、どこまでまとまるか」
##   形 B（帰無を置き換える）
##     観測側 戦略そのもの   帰無側 ノルム十分位を合わせた 200 集合
##     列は pct_norm。
##     問い「帰無にノルムを持たせても、戦略はなお高いか」
##
##   2 つは別の問いであって、矛盾しない。どちらも「ノルムでは説明がつかない」
##   方向に出れば、結論は 1 つになる。
##
## 使うもの: norm_matched.csv
##   space  c23 / full
##   n      集合の大きさ
##   pct_size      戦略そのもの（帰無は母集団・大きさ一致）
##   pct_norm_set  ノルム一致集合（帰無は同上）    <- 形 A
##   pct_norm      戦略（帰無はノルム一致 200 集合）<- 形 B
##
## 出すもの:
##   1 形 A の中央値と、0.5 からの隔たりのうち再現される割合
##   2 形 A の対応のある検定（戦略 > ノルム一致集合）
##   3 形 B の中央値と、0.5 を超える割合
##   4 集合の大きさ別の内訳
##
## 出力: 標準出力と check_norm_gap.csv
##
## Rscript check_norm_gap.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

f <- "norm_matched.csv"
if (!file.exists(f)) stop(sprintf("%s がありません。", f))
D <- fread(f)
need <- c("space", "n", "pct_size", "pct_norm_set", "pct_norm")
miss <- setdiff(need, names(D))
if (length(miss))
  stop(sprintf(paste0("列がありません: %s\n  ある列: %s\n",
                      "  pct_norm_set は 2026-12-03 に追加した列です。",
                      "norm_matched.R を実行し直してください。"),
               paste(miss, collapse=", "), paste(names(D), collapse=", ")))

OUT <- list(); BND <- list()
for (sp in unique(D$space)) {
  E <- D[space == sp & is.finite(pct_size) &
         is.finite(pct_norm_set) & is.finite(pct_norm)]
  if (!nrow(E)) next

  ms <- median(E$pct_size); mn <- median(E$pct_norm_set)
  share <- (mn - 0.5) / (ms - 0.5)
  d  <- E$pct_size - E$pct_norm_set
  w  <- wilcox.test(E$pct_size, E$pct_norm_set, paired = TRUE,
                    alternative = "greater")$p.value
  sg <- binom.test(sum(d > 0), sum(d != 0), alternative = "greater")$p.value
  mb <- median(E$pct_norm)
  sb <- binom.test(sum(E$pct_norm > 0.5), nrow(E))$p.value

  cat(sprintf("\n========== %s（戦略 %d 個） ==========\n", sp, nrow(E)))
  cat("-- 形 A: ノルム一致集合を母集団の帰無で測る（他の対照と同じ形）--\n")
  cat(sprintf("  戦略の分位          中央値 %.4f\n", ms))
  cat(sprintf("  ノルム一致集合      中央値 %.4f\n", mn))
  cat(sprintf("  0.5 からの隔たり    戦略 %+.4f / ノルム一致集合 %+.4f\n",
              ms-0.5, mn-0.5))
  cat(sprintf("  再現される割合      %.1f%%\n", 100*share))
  cat(sprintf("  対ごとの差          中央値 %+.4f  四分位 %+.3f / %+.3f\n",
              median(d), quantile(d, .25), quantile(d, .75)))
  cat(sprintf("  戦略が上回る割合    %.1f%%（%d / %d）\n",
              100*mean(d > 0), sum(d > 0), length(d)))
  cat(sprintf("  対応のある Wilcoxon（戦略 > ノルム一致集合） p = %s\n",
              format.pval(w, digits = 3)))
  cat(sprintf("  符号検定                                     p = %s\n",
              format.pval(sg, digits = 3)))

  cat("-- 形 B: 戦略をノルム一致帰無で測る --\n")
  cat(sprintf("  戦略の分位          中央値 %.4f\n", mb))
  cat(sprintf("  0.5 を超える割合    %.1f%%（%d / %d）符号検定 p = %s\n",
              100*mean(E$pct_norm > 0.5), sum(E$pct_norm > 0.5), nrow(E),
              format.pval(sb, digits = 3)))

  cat("  集合の大きさ別（形 A）:\n")
  br <- c(0, 10, 20, 30, 50, 1000); lb <- c("5-10","11-20","21-30","31-50","51+")
  bin <- cut(E$n, br, labels = lb)
  for (l in lb) { i <- which(bin == l); if (!length(i)) next
    cat(sprintf("    %-6s 戦略 %4d 個  戦略 %.3f / ノルム一致集合 %.3f / 差 %+.4f  上回る %.0f%%\n",
                l, length(i), median(E$pct_size[i]), median(E$pct_norm_set[i]),
                median(E$pct_size[i] - E$pct_norm_set[i]),
                100*mean(E$pct_size[i] > E$pct_norm_set[i])))
    ## 本文（結果節）が大きさ別の中央値を引用するので CSV にも残す。
    BND[[length(BND)+1L]] <- data.table(space = sp, band = l, n_sets = length(i),
      med_strategy = median(E$pct_size[i]), med_norm_set = median(E$pct_norm_set[i]),
      med_diff = median(E$pct_size[i] - E$pct_norm_set[i]),
      frac_above = mean(E$pct_size[i] > E$pct_norm_set[i])) }

  OUT[[length(OUT)+1L]] <- data.table(space = sp, n_sets = nrow(E),
    med_strategy = ms, med_norm_set = mn, share_explained = share,
    med_diff = median(d), frac_above = mean(d > 0),
    p_wilcox = w, p_sign = sg,
    med_norm_null = mb, frac_norm_null_above = mean(E$pct_norm > 0.5))
}

R <- rbindlist(OUT)
fwrite(R, "check_norm_gap.csv")
fwrite(rbindlist(BND), "check_norm_gap_bysize.csv")

cat("\n========== 読み方 ==========\n")
cat("形 A の再現される割合が小さいなら、ノルムを揃えただけではまとまりは\n")
cat("できない。形 B の中央値が 0.5 より大きいなら、帰無にノルムを持たせても\n")
cat("戦略はなお高い。2 つがともにその向きに出れば、結論は 1 つで、\n")
cat("「効果の大きさではまとまりを説明できない」である。\n")
cat("形 A の割合が大きく出た場合にかぎり、「ノルムが原因だった」と読む。\n")
cat("\ncheck_norm_gap.csv と check_norm_gap_bysize.csv を書きました。\n")
