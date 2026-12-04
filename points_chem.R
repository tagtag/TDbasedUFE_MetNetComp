###############################################################################
## 標的の点と非標的の点は、イオンの性質で違うか（2026-12-04）
##
## 考察の限界「標的と非標的は化学的に違う」の出どころ。以前は controllability_angle.R
## が、点にまとめる前の代謝物ごとの表で比べていた。その表では、イオンの組が同じ
## 代謝物（質量が同じ異性体など）が別々の行になり、同じ測定の写しが何度も数えられる
## （21 化合物が一つのイオンの組を共有する例がある）。写しは Wilcoxon 検定に独立な
## 観測として入り、p 値を小さくする。ここでは図 5 と検定と同じ点の表を使い、
## 一つの測定を一回だけ数える。
##
## 入力: controllability_angle_dedup.csv（controllability_angle.R が書く点の表。
##       除外した点は含まない）
## 出力: points_chem.csv
## 使い方: Rscript points_chem.R > logs/points_chem_$(date +%Y%m%d_%H%M%S).log 2>&1
###############################################################################
suppressPackageStartupMessages(library(data.table))
f <- "controllability_angle_dedup.csv"
if (!file.exists(f)) stop(sprintf("%s がありません。controllability_angle.R を先に走らせてください。", f))
MD <- fread(f)
MD[, is_target := as.logical(is_target)]
cat(sprintf("点 %d（標的 %d / 非標的 %d）\n", nrow(MD), sum(MD$is_target), sum(!MD$is_target)))

V <- c(n_ion = "イオンの数", n_cand = "イオンが当てはまりうる KEGG 化合物の数（中央値）",
       r = "負荷量の大きさ sqrt(w2^2 + w3^2)")
R <- rbindlist(lapply(names(V), function(v) {
  x <- MD[[v]][MD$is_target]; y <- MD[[v]][!MD$is_target]
  data.table(var = v, label = V[[v]], med_target = median(x, na.rm = TRUE),
             med_nontarget = median(y, na.rm = TRUE),
             p_wilcox = wilcox.test(x, y)$p.value) }))

cat("\n========== 標的の点 対 非標的の点（両側 Wilcoxon 順位和検定）==========\n")
for (i in seq_len(nrow(R)))
  cat(sprintf("%-7s 標的 %8.3f / 非標的 %8.3f  p = %s   %s\n", R$var[i], R$med_target[i],
              R$med_nontarget[i], format.pval(R$p_wilcox[i], digits = 2), R$label[i]))
fwrite(R, "points_chem.csv")
cat("\npoints_chem.csv を書きました。\n")
