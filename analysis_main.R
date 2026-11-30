###############################################################################
## MetNetComp 予測 × Fuhrer 2017 単一欠損メタボローム
##   適格戦略の再構築 → 代表イオンの決め方 → 戦略規模の検定
##
## 単独実行可: Rscript analysis_main.R
## 前提: fuhrer_cache.rds と metnetcomp/iML1515_all_minimal_strategies.csv
## 必要パッケージ: data.table, jsonlite   (curl は不要にしてあります)
##
## kegg テーブルの読み方(0節の出力から判明):
##   rank  = そのイオンに対する候補化合物の順位。rank==1 なら最有力候補。
##   score = 当てはまりの良さ(0-100)。素のイオン([M-H](+)等)が高い。
##   mod   = アダクト。 -H(+) が素、.H/Na-H(+) は Na 置換、[+1] は同位体ピーク。
##   1イオンあたり候補は中央値2個(最大39)、1化合物あたりイオンは中央値3個。
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

CACHE <- "fuhrer_cache.rds"
STRAT <- "metnetcomp/iML1515_all_minimal_strategies.csv"
AUX   <- "aux"; dir.create(AUX, showWarnings = FALSE)
options(timeout = max(1200, getOption("timeout")))
stopifnot(file.exists(CACHE), file.exists(STRAT))

## https を fread/fromJSON に直接渡すと curl パッケージを要求されるので、
## 一度 download.file でローカルに落としてから読む。
grab <- function(url, fname) {
  p <- file.path(AUX, fname)
  if (!file.exists(p) || file.size(p) == 0) {
    message("downloading: ", fname)
    download.file(url, p, mode = "wb", quiet = TRUE)
  }
  p
}

D <- readRDS(CACHE)
Zp <- D$Zp; Zn <- D$Zn
strain_names <- as.character(D$samp[[1]])
strategies <- fread(STRAT)

tidy_kegg <- function(x) {
  hdr <- as.character(unlist(x[1, ])); y <- x[-1, , drop = FALSE]
  names(y) <- make.names(hdr, unique = TRUE)
  y$ion <- as.integer(y$ion); y$score <- as.numeric(y$score)
  y$rank <- as.integer(y$rank); y$mzDelta <- as.numeric(y$mzDelta)
  y$average.int <- suppressWarnings(as.numeric(y$average.int))
  as.data.table(y)
}
kp <- tidy_kegg(D$kegg_p); kn <- tidy_kegg(D$kegg_n)
KK <- rbind(cbind(kp[, .(id, ion, score, rank, average.int)], md = "pos"),
            cbind(kn[, .(id, ion, score, rank, average.int)], md = "neg"))

###############################################################################
## 1. 化合物 × 株 行列を3通りつくる
##    結論がイオンの選び方に依存しないかを確かめるため、並走させる。
##      A) 全イオンの中央値        … 恣意性なし、ただしノイズも混ざる
##      B) rank==1 のイオンの中央値 … そのイオンの最有力候補である場合に限る
##      C) score 最大の単一イオン   … 最も素性の良い1本だけ(同点は平均強度で)
###############################################################################
col_median <- function(m) apply(m, 2, median, na.rm = TRUE)

rows_for <- function(sub) {
  rbind(if (any(sub$md == "pos")) Zp[unique(sub$ion[sub$md == "pos"]), , drop = FALSE],
        if (any(sub$md == "neg")) Zn[unique(sub$ion[sub$md == "neg"]), , drop = FALSE])
}
build_M <- function(kk) {
  ids <- sort(unique(kk$id))
  M <- matrix(NA_real_, length(ids), ncol(Zp), dimnames = list(ids, strain_names))
  for (cid in ids) {
    r <- rows_for(kk[id == cid])
    M[cid, ] <- if (nrow(r) == 1) as.numeric(r) else col_median(r)
  }
  M
}
M_all   <- build_M(KK)
M_rank1 <- build_M(KK[rank == 1])
best    <- KK[order(id, -score, -average.int)][, .SD[1], by = id]
M_best  <- build_M(best)

cat("===== 1. 化合物 x 株 行列 =====\n")
cat(sprintf("A 全イオン中央値 : %d 化合物\n", nrow(M_all)))
cat(sprintf("B rank==1 中央値 : %d 化合物\n", nrow(M_rank1)))
cat(sprintf("C score最大の1本 : %d 化合物\n", nrow(M_best)))
cat("\nC で PAP に選ばれたイオン:\n"); print(best[id == "C00054"])

###############################################################################
## 2. 適格戦略を R 側で作り直す
###############################################################################
cat("\n===== 2. 適格戦略 =====\n")
gi <- fread(grab("https://raw.githubusercontent.com/SBRG/precise1k/master/data/annotation/gene_info.csv",
                 "gene_info.csv"))
b2name <- setNames(gi$gene_name, gi$locus_tag)

mod <- fromJSON(grab("https://bigg.ucsd.edu/api/v2/models/iML1515/download",
                     "iML1515.json"), simplifyVector = FALSE)
met2kegg <- list()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names = FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}
cat(sprintf("BiGG 代謝物で KEGG ID を持つもの: %d / %d\n",
            length(met2kegg), length(mod$metabolites)))

S <- copy(strategies)
gl_b <- strsplit(S$genes_b, " ")
S[, genes_nm := vapply(gl_b, function(v) paste(b2name[v], collapse = " "), "")]
S[, all_meas := vapply(gl_b, function(v) {
      n <- b2name[v]; all(!is.na(n) & n %in% strain_names) }, TRUE)]
S[, is_cyto  := grepl("_c$", target_id)]
pick_kegg <- function(t, rn) {
  cs <- met2kegg[[t]]; if (is.null(cs)) return(NA_character_)
  h <- cs[cs %in% rn]; if (length(h)) h[1] else NA_character_
}
S[, kegg_id := vapply(target_id, pick_kegg, "", rn = rownames(M_all))]

E <- S[is_cyto & !is.na(kegg_id) & all_meas]
cat(sprintf("全戦略 %d / 適格 %d 戦略 %d 標的\n",
            nrow(S), nrow(E), uniqueN(E$target_id)))
cat("(前回ブラウザ版: 1,171 戦略 / 169 標的)\n")
fwrite(E[, .(target_id, strategy_id, kegg_id, deletion_size,
             max_growth_rate, min_production_rate, genes_b, genes_nm)],
       "eligible_strategies_R.csv")

cat("\n'a' で始まる代謝物の戦略数(私のブラウザ実測 合計 2067):\n")
print(S[grepl("^a", target_id), .N, by = target_id][order(-N)][1:8])
cat(sprintf("'a' 合計: %d\n", S[grepl("^a", target_id), .N]))

###############################################################################
## 3. 検定
##   予測: G(s) を全部消すと標的代謝物が増える。
##   使えるのは単一欠損のみ。G(s) の遺伝子の単一欠損 z の平均をスコアとし、
##   同サイズのランダム遺伝子集合と比較する(加法モデルを仮定した下限の検定)。
###############################################################################
cat("\n===== 3. 検定 =====\n")
gl <- strsplit(E$genes_nm, " ")

run_test <- function(MM, label, B = 2000) {
  ok  <- E$kegg_id %in% rownames(MM)
  obs <- rep(NA_real_, nrow(E)); pv <- obs; nm <- obs
  for (i in which(ok)) {
    g <- gl[[i]][gl[[i]] %in% colnames(MM)]
    if (!length(g)) next
    row <- MM[E$kegg_id[i], ]
    obs[i] <- mean(row[g], na.rm = TRUE)
    nulls  <- replicate(B, mean(sample(row, length(g)), na.rm = TRUE))
    pv[i]  <- (sum(nulls >= obs[i]) + 1) / (B + 1)
    nm[i]  <- mean(nulls)
  }
  n <- sum(!is.na(obs))
  cat(sprintf("\n--- %s ---\n", label))
  cat(sprintf("評価できた戦略 : %d\n", n))
  cat(sprintf("スコア中央値   : %+.4f  (帰無 %+.4f)\n",
              median(obs, na.rm=TRUE), median(nm, na.rm=TRUE)))
  cat(sprintf("片側Wilcoxon   : p = %s\n",
              format.pval(wilcox.test(obs, mu=0, alternative="greater")$p.value)))
  cat(sprintf("p<0.05 の戦略  : %d / %d  (期待 %.0f)\n",
              sum(pv < 0.05, na.rm=TRUE), n, 0.05*n))
  cat(sprintf("予測生産速度との順位相関 : %+.4f\n",
              cor(obs, E$min_production_rate, method="spearman", use="complete.obs")))
  cat(sprintf("欠損サイズとの順位相関   : %+.4f\n",
              cor(obs, E$deletion_size, method="spearman", use="complete.obs")))
  data.table(target_id=E$target_id, strategy_id=E$strategy_id, kegg_id=E$kegg_id,
             deletion_size=E$deletion_size, min_production_rate=E$min_production_rate,
             score=obs, null_mean=nm, p=pv)
}

rA <- run_test(M_all,   "A 全イオン中央値")
rB <- run_test(M_rank1, "B rank==1 中央値")
rC <- run_test(M_best,  "C score最大の1本")

fwrite(rA, "scores_A_median_all.csv")
fwrite(rB, "scores_B_rank1.csv")
fwrite(rC, "scores_C_bestion.csv")

cat("\n--- A の上位20戦略 ---\n")
print(head(rA[order(p, -score)], 20))

cat("\n完了。eligible_strategies_R.csv と scores_*.csv を書きました。\n")
