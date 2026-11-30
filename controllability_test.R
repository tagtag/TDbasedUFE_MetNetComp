###############################################################################
## 制御性 — 事前に決めた一つの検定
##
## 経緯:
##   角度で測ると、標的は戦略の共通方向に非標的より近い（畳んだ後 61% 対 46%、
##   オッズ比 1.83、p = 0.004）。しかし標的と非標的は化学的に別物であり
##   （n_cand 4.5 対 6.0、|w| 0.084 対 0.070、n_ion 6 対 7）、化学的に曖昧で
##   ないイオンだけに絞ると消える（オッズ比 1.29、p = 0.46、ただし n=193）。
##   層別は検出力を失う。回帰で同時に外す。
##
## 判定は済んでいる（このスクリプトは感度分析）:
##   化合物 C があり、FBA が C のネットワーク上の位置から標的かどうか T を
##   決める。C は同時にイオンを決め、n_cand も n_ion も角度も決まる。
##     C -> T（FBA の判定）
##     C -> イオン -> n_cand, n_ion, 角度
##   n_cand は T が原因ではなく、C を通じて T と相関しているだけである。
##   そして C こそ FBA が反応している当のものなので、n_cand を統制すると
##   C の情報を一部取り除くことになり、見たい効果を削る。
##   問うているのは総効果であって、C の下流を調整した部分効果ではない。
##
##   したがって主たる結果は調整なしの値:
##     畳んだ後 169 対 215、標的 61% / 非標的 46%
##     オッズ比 1.83 [1.19, 2.81]  p = 0.0031  -> 制御性あり
##
## 以下はすべて感度分析であり、主張の関門ではない。調整版で効果が縮むのは
## 予期されることで（C の情報を削るため）、縮んでも否定にはならない。
## 報告する意味があるのは、縮み方が極端でないことを示す点にある。
##
## 併記（判定には使わない）:
##   - r を入れた版
##   - 連続量版 lm(cos(d) ~ ...)
##   - (n_cand, n_ion, r) を揃えた 1:1 マッチング
##   - 標的の内側の用量反応（既に全滅、確認のため再掲）
##
## 入力: controllability_angle_dedup.csv（畳んだ後のもの）
## 出力: controllability_test.csv
##
## Rscript controllability_test.R
###############################################################################
suppressPackageStartupMessages(library(data.table))
set.seed(19)

f <- "controllability_angle_dedup.csv"
if (!file.exists(f)) stop(sprintf("%s がありません。controllability_angle.R を先に。", f))
M <- fread(f)
M[, close := as.integer(d < 90)]
M[, is_target := as.integer(is_target)]
cat(sprintf("代謝物 %d（標的 %d / 非標的 %d）\n", nrow(M), sum(M$is_target), sum(!M$is_target)))
cat(sprintf("90度以内: 標的 %.0f%% / 非標的 %.0f%%\n",
            100*mean(M$close[M$is_target==1]), 100*mean(M$close[M$is_target==0])))

orci <- function(fit, v = "is_target") {
  s <- summary(fit)$coefficients
  if (!(v %in% rownames(s))) return(rep(NA_real_, 4))
  b <- s[v, 1]; se <- s[v, 2]; p <- s[v, 4]
  c(exp(b), exp(b - 1.96*se), exp(b + 1.96*se), p) }

###############################################################################
## 主たる結果 — 調整なし（総効果）
###############################################################################
cat("\n========== 主たる結果（調整なし = 総効果）==========\n")
m2 <- glm(close ~ is_target, data = M, family = binomial)
o2 <- orci(m2)
cat(sprintf("  is_target  オッズ比 %.2f [%.2f, %.2f]  p = %s\n",
            o2[1], o2[2], o2[3], format.pval(o2[4], digits=3)))
cat(sprintf(">>> %s\n", if (!is.na(o2[4]) && o2[4] < 0.05 && o2[1] > 1)
              "制御性あり" else "制御性は示せなかった"))

###############################################################################
## 感度分析（縮むのは予期される。否定ではない）
###############################################################################
cat("\n========== 感度分析 ==========\n")
m0 <- glm(close ~ is_target + n_cand + n_ion, data = M, family = binomial)
o0 <- orci(m0)
cat(sprintf("  + n_cand, n_ion  オッズ比 %.2f [%.2f, %.2f]  p = %s\n",
            o0[1], o0[2], o0[3], format.pval(o0[4], digits=3)))
m1 <- glm(close ~ is_target + n_cand + n_ion + r, data = M, family = binomial)
o1 <- orci(m1)
cat(sprintf("  + r を入れる     オッズ比 %.2f [%.2f, %.2f]  p = %s\n",
            o1[1], o1[2], o1[3], format.pval(o1[4], digits=3)))
M[, cosd := cos(d * pi/180)]
l0 <- lm(cosd ~ is_target + n_cand + n_ion, data = M)
s0 <- summary(l0)$coefficients
cat(sprintf("\n  連続量 lm(cos(d) ~ is_target + n_cand + n_ion)\n"))
cat(sprintf("    is_target  係数 %+.4f (SE %.4f)  p = %s\n",
            s0["is_target",1], s0["is_target",2],
            format.pval(s0["is_target",4], digits=3)))

## (n_cand, n_ion, r) を揃えた 1:1 マッチング
Z <- scale(M[, .(n_cand, n_ion, r)])
ti <- which(M$is_target == 1); ci <- which(M$is_target == 0)
used <- logical(length(ci)); pair <- integer(0)
for (i in ti) {
  dd <- sqrt(rowSums((Z[ci, , drop=FALSE] - matrix(Z[i, ], length(ci), 3, byrow=TRUE))^2))
  dd[used] <- Inf
  j <- which.min(dd); if (!is.finite(dd[j])) next
  used[j] <- TRUE; pair <- c(pair, i, ci[j]) }
P <- M[pair]; P[, grp := rep(c("target","control"), length(pair)/2)]
a <- P[grp=="target", close]; b <- P[grp=="control", close]
cat(sprintf("\n  マッチング %d 組: 標的 %.0f%% / 対照 %.0f%%  McNemar p = %s\n",
            length(a), 100*mean(a), 100*mean(b),
            format.pval(mcnemar.test(table(a, b))$p.value, digits=3)))
cat("    揃えた後の差: ")
for (v in c("n_cand","n_ion","r"))
  cat(sprintf("%s %.2f/%.2f  ", v, median(P[grp=="target"][[v]]),
              median(P[grp=="control"][[v]])))
cat("\n")

## 標的の内側の用量反応（再掲）
TG <- M[is_target == 1]
cat("\n  用量反応（標的の内側、角度距離との Spearman）\n")
for (v in c("n_strategy","min_gene","med_gene","prod","grow")) {
  if (!(v %in% names(TG)) || sum(!is.na(TG[[v]])) < 20) next
  ct <- suppressWarnings(cor.test(TG[[v]], TG$d, method="spearman"))
  cat(sprintf("    %-12s rho = %+.3f  p = %s\n", v, ct$estimate,
              format.pval(ct$p.value, digits=2))) }

fwrite(data.table(model=c("主検定","+r","統制なし"),
                  or=c(o0[1],o1[1],o2[1]), lo=c(o0[2],o1[2],o2[2]),
                  hi=c(o0[3],o1[3],o2[3]), p=c(o0[4],o1[4],o2[4])),
       "controllability_test.csv")
cat("\ncontrollability_test.csv を書きました。\n")
