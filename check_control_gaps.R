###############################################################################
## 対照が隔たりのどこまでを説明するか（ノルム対照以外）
##
## 経緯:
##   対照ごとに中央値を並べただけでは、どれがどれだけまとまりを再現するかが
##   読み取りにくい。0.5 からの隔たりを分母にした割合に直して並べる。
##   ノルム対照は pct_norm_set（ノルム一致集合を母集団の帰無で測る）を使う。
##   pct_norm は帰無が違う別の量なので、ここに混ぜてはいけない
##   （詳しくは data_dictionary.md）。
##
## 量の定義:
##   share = (対照の中央値 - 0.5) / (戦略の中央値 - 0.5)
##   1 に近いほど、その対照だけでまとまりが再現できることを意味する。
##
## 対応のある検定ができるもの:
##   プール対照と連結性対照は connectivity_control.csv の同じ行に
##   戦略の分位（pct_strategy）と並んで入っているので、戦略ごとに対にできる。
##   経路対照は集合そのものが別なので対にできない。割合だけを出す。
##
## 出力: 標準出力と check_control_gaps.csv
##
## Rscript check_control_gaps.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

grab <- function(f, cols) {
  if (!file.exists(f)) stop(sprintf("%s がありません。", f))
  D <- fread(f)
  miss <- setdiff(cols, names(D))
  if (length(miss))
    stop(sprintf("%s に列がありません: %s\n  ある列: %s",
                 f, paste(miss, collapse=", "), paste(names(D), collapse=", ")))
  D }

CC <- grab("connectivity_control.csv",
           c("space", "n", "pct_strategy", "pct_connected", "pct_pool"))
NM <- grab("norm_matched.csv", c("space", "n", "pct_size", "pct_norm_set"))
PC <- grab("pathway_collapsed.csv", c("rank", "strat_base", "path_base"))

OUT <- list()

paired <- function(sp, lab, obs, ctl) {
  ok <- is.finite(obs) & is.finite(ctl)
  obs <- obs[ok]; ctl <- ctl[ok]
  ms <- median(obs); mc <- median(ctl)
  share <- (mc - 0.5) / (ms - 0.5)
  d <- obs - ctl
  w <- wilcox.test(obs, ctl, paired = TRUE, alternative = "greater")$p.value
  cat(sprintf("  %-14s 戦略 %.3f / 対照 %.3f  説明 %5.1f%%  差 %+.4f  上回る %4.1f%%  p = %s\n",
              lab, ms, mc, 100*share, median(d), 100*mean(d > 0),
              format.pval(w, digits = 2)))
  OUT[[length(OUT)+1L]] <<- data.table(space = sp, control = lab, paired = TRUE,
    n_sets = length(obs), med_strategy = ms, med_control = mc,
    share_explained = share, med_diff = median(d), frac_above = mean(d > 0),
    p_wilcox = w)
}

unpaired <- function(sp, lab, ms, mc, n_ctl) {
  share <- (mc - 0.5) / (ms - 0.5)
  cat(sprintf("  %-14s 戦略 %.3f / 対照 %.3f  説明 %5.1f%%  （対にできない。集合が別）\n",
              lab, ms, mc, 100*share))
  OUT[[length(OUT)+1L]] <<- data.table(space = sp, control = lab, paired = FALSE,
    n_sets = n_ctl, med_strategy = ms, med_control = mc,
    share_explained = share, med_diff = NA_real_, frac_above = NA_real_,
    p_wilcox = NA_real_)
}

for (sp in c("c23", "full")) {
  cat(sprintf("\n========== %s ==========\n", sp))
  A <- CC[space == sp]; B <- NM[space == sp]
  if (!nrow(A)) { cat("  connectivity_control.csv に該当なし\n"); next }

  cat("  大きさのみ合わせた無作為は 0.500（構成上）。説明 0%。\n")
  paired(sp, "プール",   A$pct_strategy, A$pct_pool)
  paired(sp, "連結性",   A$pct_strategy, A$pct_connected)
  if (nrow(B)) paired(sp, "ノルム", B$pct_size, B$pct_norm_set)

  r <- PC[rank == sp]
  if (nrow(r)) unpaired(sp, "経路", r$strat_base, r$path_base, 28L)
}

R <- rbindlist(OUT)
fwrite(R, "check_control_gaps.csv")

cat("\n========== 読み方 ==========\n")
cat("説明の割合が小さい対照は、その性質ではまとまりを作れないことを示す。\n")
cat("大きい対照は、その性質でまとまりの大半が作れることを示す。後者は\n")
cat("「対照が失敗した」のではなく「原因が分かった」と読むべきものである。\n")
cat("経路は戦略と別の集合なので対にできず、割合だけを出している。\n")
cat("\ncheck_control_gaps.csv を書きました。\n")
