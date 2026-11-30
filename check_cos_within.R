###############################################################################
## 群内 cos の確認（既存の collapse_by_group.csv から）
##
## isozyme_alignment.R の診断 1 は G[i, j] と書いていたため部分行列になり、
## 値が誤っていた。collapse_by_group.R は 182 行目で G[cbind(...)] と
## 正しく書いており、群ごとの群内 cos を cos_within 列に残している。
## 再実行を待たずに、そちらから中央値を取る。
##
## 対象は「戦略に実際に現れる群」であって、母集団の 162 群全部ではない。
## 水増しの議論に効くのは戦略に入る群なので、むしろこちらが適切である。
##
## Rscript check_cos_within.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

f <- "collapse_by_group.csv"
if (!file.exists(f)) stop(sprintf("%s がありません。", f))
D <- fread(f)

for (lab in unique(D$rank)) {
  E <- D[rank == lab & !is.na(cos_within)]
  cat(sprintf("\n[%s] 戦略に現れる群 %d\n", lab, nrow(E)))
  cat(sprintf("  群内 cos  中央値 %+.3f  平均 %+.3f  四分位 %+.3f / %+.3f  範囲 %+.3f 〜 %+.3f\n",
              median(E$cos_within), mean(E$cos_within),
              quantile(E$cos_within, 0.25), quantile(E$cos_within, 0.75),
              min(E$cos_within), max(E$cos_within)))
  cat(sprintf("  正の群 %d（%.0f%%）/ 負の群 %d\n",
              sum(E$cos_within > 0), 100*mean(E$cos_within > 0),
              sum(E$cos_within < 0)))
  cat(sprintf("  符号検定（中央値 0 との差）p = %s\n",
              format.pval(binom.test(sum(E$cos_within > 0), nrow(E))$p.value, digits = 2)))
  cat(sprintf("  Wilcoxon 符号順位（中央値 0 との差）p = %s\n",
              format.pval(wilcox.test(E$cos_within)$p.value, digits = 2)))

  cat("  大きいほう 5 群:\n")
  for (i in head(order(-E$cos_within), 5))
    cat(sprintf("    %+.3f  %s\n", E$cos_within[i], E$genes[i]))
  cat("  小さいほう 5 群:\n")
  for (i in head(order(E$cos_within), 5))
    cat(sprintf("    %+.3f  %s\n", E$cos_within[i], E$genes[i]))
}

cat("\n読み方: 中央値が 0 の近くなら、本文の「群内は無作為と変わらない」は\n")
cat("対象を母集団全体から戦略に現れる群に替えて残せる。\n")
cat("中央値が明確に正なら、節は「畳んでも 0.843 で対照 0.52 を上回る」を\n")
cat("主たる論拠に組み直す必要がある。\n")
