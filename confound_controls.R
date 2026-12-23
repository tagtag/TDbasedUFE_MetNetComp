###############################################################################
## まとまりを作りうる交絡のうち、まだ潰していない 3 つを調べる
##
## 経緯:
##   対照は会話で出た疑問に応じて 1 本ずつ足してきたので、網羅していない。
##   「0.965 を説明しうる原因」を列挙したところ(threats.md)、次の 3 つが
##   手つかずだった。どれも「一緒に欠損させる遺伝子どうしが似た株を作る」
##   という形をしている。
##
##     9  測定バッチ   同じ時期に測った株は同じ器械の癖を持つ
##     10 遺伝子座     染色体上で近い遺伝子は Keio のプレート上でも近い
##     11 生育量       生育の悪い株どうしは似た代謝プロファイルになる
##
## 材料(追加のデータは要らない):
##     9  サンプルの並び順。質量分析のデータは取得順に格納される。
##        fuhrer_tensor_index.rds の sample_strain の位置を取得順の代理とする。
##     10 b 番号。大腸菌の b 番号は染色体の位置順に振られている。
##     11 成分 1 の係数 a_1k。スペクトル全体の強度であり、器械に届いた
##        物質量、つまり生育量を反映する。
##
## 手順(2 段階。第 1 段で閉じれば第 2 段は要らない):
##   第 0 段 そもそも近い株どうしは似ているか（これが決定的）
##   第 1 段 戦略はその性質で固まっているか
##     戦略の株が取得順・染色体上でどれだけ近いかを測り、大きさを合わせた
##     無作為集合と比べる。固まっていなければ交絡しようがないので閉じる。
##   第 2 段 固まっていた場合だけ、その性質だけを持つ集合を作って測る
##     表 3 と同じ形。観測側を置き換え、帰無は母集団・大きさ一致のまま。
##     得られる分位が 0.5 付近なら、その性質ではまとまりを作れない。
##
## 出力: confound_controls.csv
##
## Rscript confound_controls.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(29)

R1 <- 2000L; BLK <- 500L; MINN <- 5L; NQ <- 10L; RCLUST <- 2000L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料(norm_matched.R と同じ選択)
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; NI <- nrow(H$U1)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    if (!is.null(sub) && nzchar(sub)) g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
ub <- strain2b[univ]

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; ns <- lengths(strat); NSTR <- length(strat)
sizes <- sort(unique(ns))
cat(sprintf("母集団 %d / 戦略 %d 件\n", NU, NSTR))

###############################################################################
## 1. 三つの性質を母集団の各株について用意する
###############################################################################
## 9 取得順。sample_strain はファイル順に並んでいる。株ごとの最初の出現位置を
##   その株の取得順とする。並びが取得順でなければこの代理は無効になるので、
##   同じ株の 4 反復が連続しているかを確かめて記録する。
IDXF <- "fuhrer_tensor_index.rds"
if (!file.exists(IDXF)) stop(sprintf("%s がありません。", IDXF))
idx <- readRDS(IDXF)
sname <- idx$sample_strain
run_first <- tapply(seq_along(sname), sname, min)
blocky <- tapply(seq_along(sname), sname, function(v) max(v) - min(v) + 1L == length(v))
cat(sprintf("反復が連続している株: %d / %d\n", sum(blocky), length(blocky)))
run <- unname(run_first[strain[univ]])
if (anyNA(run)) stop("取得順が取れない株があります。")

## 10 染色体上の位置。b 番号の数値部分。
pos <- as.integer(sub("^b", "", ub))
if (anyNA(pos)) stop("b 番号が解釈できない株があります。")

## 11 生育量の代理。成分 1 の係数。
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)
grow <- A[1, ]

###############################################################################
## 1b. 第 0 段。そもそも近い株どうしは似ているか
###############################################################################
## これが決定的である。染色体上で近い株、あるいは取得順で近い株が、
## 似たプロファイルを持たないのなら、戦略がその性質で固まっていようが
## いまいが交絡しようがない。再抽出が要らないので先に見る。
##
## 測り方: 母集団から対を無作為に多数取り、距離と cos の関係を見る。
##   近い対（距離が下位 1%）の cos の中央値を、遠い対の中央値と比べる。
##   あわせて距離と cos の Spearman 相関を出す。
## isozyme_alignment.R と同じく G[cbind(i,j)] で対ごとに取る。
## G[i,j] と書くと部分行列になり値が壊れる（2026-11-30 の誤り）。
NPAIR <- 200000L
near_far <- function(Y, x, lab) {
  Yc <- Y - rowMeans(Y)
  G  <- crossprod(Yc); sdg <- sqrt(diag(G))
  i <- sample.int(NU, NPAIR, TRUE); j <- sample.int(NU, NPAIR, TRUE)
  k <- i != j; i <- i[k]; j <- j[k]
  cs <- G[cbind(i, j)] / (sdg[i]*sdg[j])
  d  <- abs(x[i] - x[j])
  qlo <- quantile(d, 0.01)
  near <- cs[d <= qlo]; far <- cs[d > qlo]
  ct <- suppressWarnings(cor.test(d, cs, method = "spearman"))
  cat(sprintf("\n-- 第 0 段: %s --\n", lab))
  cat(sprintf("  近い対（距離が下位 1%%、%d 対）の cos 中央値 %+.4f\n",
              length(near), median(near)))
  cat(sprintf("  残りの対（%d 対）の cos 中央値            %+.4f\n",
              length(far), median(far)))
  cat(sprintf("  差 %+.4f   Wilcoxon p = %s\n", median(near)-median(far),
      format.pval(wilcox.test(near, far, alternative="greater")$p.value, digits=3)))
  cat(sprintf("  距離と cos の Spearman rho = %+.4f  p = %s\n",
              unname(ct$estimate), format.pval(ct$p.value, digits=3)))
  cat(sprintf("  判定: %s\n", if (median(near)-median(far) < 0.01)
      "近い株どうしは似ていない。この性質では交絡しえない。"
      else "近い株どうしが似ている。先へ進む。"))
  ## 本文は近い対と残りの対の比較（Wilcoxon）を引用する。ログに出すだけでなく
  ## CSV にも残す。rho の p とは別物なので列を分ける。
  data.table(stage = 0L, property = lab, med_near = median(near),
             med_far = median(far),
             p_near = wilcox.test(near, far, alternative = "greater")$p.value,
             rho = unname(ct$estimate), p_rho = ct$p.value)
}

ZERO <- list()
## 図 3B は水準ごとに中央値とブートストラップ区間を描く。中央値だけでは
## 区間が引けないので、生育量を揃えた集合の分位を集合ごとに残す（2026-12-23）。
SETS <- list()

for (sp in c("c23", "full")) {
  Y <- if (sp == "c23") A[2:3, , drop=FALSE] else P
  for (nm in c("run", "pos")) {
    x   <- if (nm == "run") run else pos
    lab <- sprintf("%s（%s）", if (nm == "run") "取得順" else "染色体上の位置", sp)
    r <- near_far(Y, x, lab); r[, space := sp]
    ZERO[[length(ZERO)+1L]] <- r } }

###############################################################################
## 2. 第 1 段。戦略はその性質で固まっているか
###############################################################################
## 固まり具合は「集合内の対の距離の中央値」で測る。小さいほど固まっている。
spread <- function(x, ix) { if (length(ix) < 2L) return(NA_real_)
  median(dist(x[ix])) }

OUT <- list()
clustered <- c()
for (nm in c("run", "pos")) {
  x <- if (nm == "run") run else pos
  obs <- vapply(strat, function(ix) spread(x, ix), 0)
  ## 大きさごとに帰無を作る
  nul <- list()
  for (n in sizes) { v <- numeric(RCLUST)
    for (r in seq_len(RCLUST)) v[r] <- spread(x, sample.int(NU, n))
    nul[[as.character(n)]] <- v }
  pct <- vapply(seq_len(NSTR), function(i)
    mean(nul[[as.character(ns[i])]] < obs[i]), 0)
  med <- median(pct); frac <- mean(pct < 0.5)
  p <- binom.test(sum(pct < 0.5), NSTR, alternative = "greater")$p.value
  lab <- if (nm == "run") "取得順" else "染色体上の位置"
  cat(sprintf("\n-- 第 1 段: %s --\n", lab))
  cat(sprintf("  集合内の対の距離の分位 中央値 %.3f（小さいほど固まっている）\n", med))
  cat(sprintf("  無作為より固まっている戦略の割合 %.1f%%  片側検定 p = %s\n",
              100*frac, format.pval(p, digits = 3)))
  ## 判定。中央値が 0.5 付近なら固まっていない。
  cl <- (med < 0.45)
  clustered[nm] <- cl
  cat(sprintf("  判定: %s\n", if (cl) "固まっている。第 2 段へ進む。"
                              else "固まっていない。この性質では交絡しえない。"))
  OUT[[length(OUT)+1L]] <- data.table(stage = 1L, property = lab,
    med_pctile = med, frac_tighter = frac, p = p, clustered = cl,
    space = NA_character_, med_control = NA_real_)
}

###############################################################################
## 3. 第 2 段。性質だけを持つ集合を作って表 3 と同じ形で測る
###############################################################################
## 生育量は分布を揃える形(ノルム対照と同じ十分位層別)。
## 取得順と染色体位置は固まり具合を揃える形(戦略と同じ幅の窓から引く)。
draw_decile <- function(ix, q, byq) {
  qq <- q[ix]
  unlist(lapply(split(qq, qq), function(v) sample(byq[[as.character(v[1])]], length(v)))) }
draw_window <- function(ix, x, ord) {
  n <- length(ix); w <- diff(range(x[ix]))
  for (try in seq_len(200L)) {
    st <- runif(1, min(x), max(x) - w)
    cand <- ord[x[ord] >= st & x[ord] <= st + w]
    if (length(cand) >= n) return(sample(cand, n)) }
  sample.int(NU, n) }           # 窓に足りなければ無制約に落とす

for (sp in c("c23", "full")) {
  Y <- if (sp == "c23") A[2:3, , drop=FALSE] else P
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  ncl <- list()
  for (n in sizes) { v <- numeric(R1)
    for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n)); ncl[[as.character(n)]] <- v }
  pctile <- function(ix) mean(ncl[[as.character(length(ix))]] < coh(ix))

  cat(sprintf("\n========== 第 2 段 %s ==========\n", sp))
  cat(sprintf("  戦略そのもの            中央値 %.3f\n",
              median(vapply(strat, pctile, 0))))

  ## 11 生育量(第 1 段を持たない。分布の偏りは必ずあるので直接作る)
  qg  <- cut(rank(grow, ties.method="first"), breaks = NQ, labels = FALSE)
  byg <- split(seq_len(NU), qg)
  pg  <- vapply(strat, function(ix) pctile(draw_decile(ix, qg, byg)), 0)
  cat(sprintf("  生育量を揃えた集合      中央値 %.3f\n", median(pg)))
  OUT[[length(OUT)+1L]] <- data.table(stage = 2L, property = "生育量",
    med_pctile = NA_real_, frac_tighter = NA_real_, p = NA_real_, clustered = NA,
    space = sp, med_control = median(pg))
  SETS[[length(SETS)+1L]] <- data.table(space = sp, pctile = pg)

  for (nm in c("run", "pos")) {
    lab <- if (nm == "run") "取得順" else "染色体上の位置"
    if (!clustered[nm]) {
      cat(sprintf("  %-22s 第 1 段で閉じたので作らない\n", lab)); next }
    x <- if (nm == "run") run else pos; ord <- order(x)
    pv <- vapply(strat, function(ix) pctile(draw_window(ix, x, ord)), 0)
    cat(sprintf("  %-22s 中央値 %.3f\n", paste(lab, "を揃えた集合"), median(pv)))
    OUT[[length(OUT)+1L]] <- data.table(stage = 2L, property = lab,
      med_pctile = NA_real_, frac_tighter = NA_real_, p = NA_real_, clustered = TRUE,
      space = sp, med_control = median(pv)) }
}

fwrite(rbindlist(OUT, fill = TRUE), "confound_controls.csv")
fwrite(rbindlist(ZERO), "confound_pairs.csv")
fwrite(rbindlist(SETS), "confound_growth_sets.csv")
cat("\nconfound_controls.csv / confound_pairs.csv / confound_growth_sets.csv を書きました。\n")
cat("confound_pairs.csv を書きました。\n")
cat("読み方: 第 0 段で「近い株どうしは似ていない」なら、そこで閉じる。\n")
cat("第 1 段で「固まっていない」なら、その性質は交絡しえない。\n")
cat("第 2 段の中央値が 0.5 付近なら、その性質だけではまとまりを作れない。\n")
cat("0.9 付近なら、その性質がまとまりの正体である。\n")
