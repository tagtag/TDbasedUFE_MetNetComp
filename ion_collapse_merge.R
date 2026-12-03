###############################################################################
## ion_collapse_*.csv を 1 本にまとめる
##
## ion_collapse.R を 8 本のジョブに分けて走らせたので、断片を結合する。
## 繰り返しの総数が揃っているかも確かめる。
##
## 出力: ion_collapse.csv
##
## Rscript ion_collapse_merge.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
fs <- sort(Sys.glob("ion_collapse_*.csv"))
fs <- fs[!grepl("ion_collapse_merge", fs)]
if (!length(fs)) stop("ion_collapse_*.csv がありません。先にジョブを走らせること。")
R <- rbindlist(lapply(fs, fread))
cat(sprintf("断片 %d 本 / 行 %d\n", length(fs), nrow(R)))
nrep <- uniqueN(R$rep)
cat(sprintf("繰り返し %d 回（shard %s）\n", nrep,
            paste(sort(unique(R$shard)), collapse = ",")))
if (anyDuplicated(R[, .(rep, thr, space)]))
  stop("同じ繰り返しが重複しています。断片を消してから走らせ直すこと。")

## net = 畳んだ場合の分位 - 同数を無作為に落とした場合の分位。
## 区間は繰り返し 96 回のばらつきであり、母数の信頼区間ではない。
OUT <- R[, .(n_rep = .N, n_ions = as.integer(median(n_ions)),
             med_collapsed = median(med_collapsed),
             med_random = median(med_random),
             net = median(net),
             net_lo = quantile(net, 0.025),
             net_hi = quantile(net, 0.975)),
         by = .(thr, space)][order(-thr, space)]
## 上の net_lo / net_hi は 96 回のばらつきの幅であって、中央値の信頼区間では
## ない。中央値が 0 と違うかは符号検定で、中央値そのものの不確かさは
## ブートストラップで出す。経路を畳んだときの区間と同じ注意である。
set.seed(7)
boot_med <- function(x, B = 20000L)
  quantile(replicate(B, median(sample(x, length(x), TRUE))), c(0.025, 0.975))
ST <- R[, { bb <- boot_med(net)
            .(n_rep = .N, net = median(net),
              boot_lo = unname(bb[1]), boot_hi = unname(bb[2]),
              n_neg = sum(net < 0),
              p_sign = binom.test(sum(net < 0), .N)$p.value) },
        by = .(thr, space)][order(-thr, space)]
OUT <- merge(OUT, ST[, .(thr, space, boot_lo, boot_hi, n_neg, p_sign)],
             by = c("thr", "space"))[order(-thr, space)]
fwrite(OUT, "ion_collapse.csv")
print(OUT)
cat("\nion_collapse.csv を書きました。\n")
cat("畳まない場合の分位は c23 0.965 / full 0.906。\n")
cat("net（畳んだ場合 - 同数を無作為に落とした場合）の読み方:\n")
cat("  boot_lo / boot_hi が 0 を含む -> 低下は本数が減ったためであり、\n")
cat("    イオンの重複はまとまりを作っていない。\n")
cat("  0 を含まない -> 重複がまとまりに寄与している。寄与の大きさは\n")
cat("    net を 0.500 からの隔たり（c23 で 0.465）で割った割合で見る。\n")
cat("  net_lo / net_hi は 96 回のばらつきの幅であって信頼区間ではない。\n")

