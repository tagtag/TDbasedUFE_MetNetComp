###############################################################################
## 第一段: MetNetComp の戦略の遺伝子集合が、株特異ベクトルに揃って乗っているか
##
## 問い:
##   戦略 S の遺伝子群が共通の代謝応答を持つなら、どれかの株成分 l3 で
##   S に属する株の負荷 u_{l3 k} が揃って大きく(または小さく)なるはず。
##   これは「集合がまとまっているか」を問うので、単一欠損の線形和では
##   定義上入らなかったエピスタシスの問題を回避できる。
##
## 統計量:
##   集合 S (大きさ n) について、成分 l3 ごとに
##     z_{l3} = (mean(u_{l3,S}) - mean(u_{l3})) / sqrt( (var/n)*(N-n)/(N-1) )
##   非復元抽出の平均の厳密な期待値と分散を使う。
##   集合の統計量は  stat = max_{l3>=2} |z_{l3}|
##
## 帰無:
##   同じ大きさ n の無作為な株集合について、同じ max を取る。
##   max を取ること自体を帰無に含めるので、成分を選んだ後の検定にならない。
##   l3=1 は平均方向なので除く。
##
## 二段階のモンテカルロ:
##   まず R1 回で全集合を評価し、上位だけ R2 回で p を精密化する。
##   統計量と帰無の定義は変えないので、これは選択ではなく精度の問題。
##
## 出力: strategy_enrichment.csv
##
## Rscript strategy_enrichment.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

R1 <- 2000L        # 一次のモンテカルロ回数
R2 <- 50000L       # 上位の精密化
P_REFINE <- 0.02   # ここ以下を精密化する
BLK <- 2000L       # 乱数ブロック(メモリ対策)

AUX   <- "aux"
STRAT <- "metnetcomp/iML1515_all_minimal_strategies.csv"

grab <- function(url, f) {
  p <- file.path(AUX, f)
  if (!file.exists(p)) {
    dir.create(AUX, showWarnings = FALSE)
    ok <- tryCatch({ download.file(url, p, mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (!ok || !file.exists(p))
      stop(sprintf("%s がありません。計算ノードは外に出られないので、\nログインノードで次を実行してから投げ直してください:\n  wget -O %s %s", p, p, url))
  }
  p
}

###############################################################################
## 0. 分解の結果と、株の並び
###############################################################################
H  <- readRDS("hosvd.rds")
U3 <- H$U3; strain <- H$meta$strain
NS <- nrow(U3); L3 <- ncol(U3)
cat(sprintf("株 %d / 株モードのランク %d\n", NS, L3))
stopifnot(length(strain) == NS)

###############################################################################
## 1. 適格な戦略(全遺伝子がこのテンソルの株として測られているもの)
###############################################################################
gi <- fread(grab("https://raw.githubusercontent.com/SBRG/precise1k/master/data/annotation/gene_info.csv",
                 "gene_info.csv"))
name2b <- c()
for (i in seq_len(nrow(gi))) {
  b  <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i],
          if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]
  name2b[nm] <- b
}
strain2b   <- name2b[strain]
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain   <- setNames(strain[!is.na(strain2b)], strain2b[!is.na(strain2b)])
cat(sprintf("b番号に対応づいた株: %d / %d\n", sum(!is.na(strain2b)), NS))

S <- fread(STRAT)
gb <- strsplit(S$genes_b, " ")
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, genes_st := vapply(gb, function(v) paste(b2strain[v], collapse = " "), "")]
S[, gkey     := vapply(strsplit(genes_st, " "),
                       function(v) paste(sort(unique(v)), collapse = " "), "")]
E <- S[all_meas == TRUE]
cat(sprintf("全戦略 %d / 全遺伝子が測られているもの %d\n", nrow(S), nrow(E)))

## 標的代謝物が細胞内のものかどうかは第二段で使う。ここでは情報として持つだけ。
mod <- fromJSON(grab("https://bigg.ucsd.edu/api/v2/models/iML1515/download",
                     "iML1515.json"), simplifyVector = FALSE)
met2kegg <- list()
for (mt in mod$metabolites) {
  v  <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names = FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}
E[, kegg_id := vapply(target_id, function(t) {
     cs <- met2kegg[[t]]; if (is.null(cs)) NA_character_ else cs[1] }, "")]

## 同一の遺伝子集合は 1 件に畳む(複数の標的に同じ集合が出る)
U <- E[grepl("_c$", target_id)][!duplicated(gkey)]
U[, n_gene := vapply(strsplit(gkey, " "), length, 0L)]
cat(sprintf("異なる遺伝子集合: %d 件\n", nrow(U)))
cat("集合の大きさ: "); print(summary(U$n_gene))

sets <- lapply(strsplit(U$gkey, " "), function(g) match(g, strain))
stopifnot(!any(vapply(sets, function(s) anyNA(s), TRUE)))

###############################################################################
## 2. 統計量
###############################################################################
V   <- U3[, 2:L3, drop = FALSE]        # l3=1 は平均方向なので外す
NL  <- ncol(V)
cmu <- colMeans(V)
cvr <- apply(V, 2, var)

zrow <- function(idx) {                 # 集合 -> 成分ごとの z
  n <- length(idx)
  m <- colMeans(V[idx, , drop = FALSE])
  (m - cmu) / sqrt((cvr/n) * (NS - n)/(NS - 1))
}

obs  <- lapply(sets, zrow)
stat <- vapply(obs, function(z) max(abs(z)), 0)
best <- vapply(obs, function(z) which.max(abs(z)) + 1L, 0L)   # l3 の番号に戻す
sgn  <- vapply(seq_along(obs), function(i) sign(obs[[i]][best[i] - 1L]), 0)

cat(sprintf("\n観測 max|z| : 中央値 %.2f / 最大 %.2f\n", median(stat), max(stat)))

###############################################################################
## 3. 帰無(同じ大きさの無作為集合で、同じ max を取る)
###############################################################################
null_max <- function(n, R) {            # 大きさ n の無作為集合 R 個の max|z|
  se  <- sqrt((cvr/n) * (NS - n)/(NS - 1))
  out <- numeric(R)
  done <- 0L
  while (done < R) {
    r   <- min(BLK, R - done)
    idx <- matrix(0L, n, r)
    for (j in seq_len(r)) idx[, j] <- sample.int(NS, n)
    ## (n*r) x NL を取り出して r 個の平均に畳む
    M <- V[as.vector(idx), , drop = FALSE]
    dim(M) <- c(n, r, NL)
    mm <- colSums(M)/n                          # r x NL (第1次元で和)
    Z  <- abs(sweep(sweep(mm, 2, cmu, "-"), 2, se, "/"))
    mx <- Z[, 1]; for (l in 2:NL) mx <- pmax(mx, Z[, l])   # apply より速い
    out[(done + 1L):(done + r)] <- mx
    rm(M, mm, Z); done <- done + r
  }
  out
}

sizes <- sort(unique(lengths(sets)))
cat(sprintf("\n異なる集合の大きさ: %d 種 (%d 〜 %d)\n",
            length(sizes), min(sizes), max(sizes)))

cat(sprintf("一次 (R=%d)...\n", R1))
t0 <- Sys.time()
nullcache <- list()
for (n in sizes) nullcache[[as.character(n)]] <- null_max(n, R1)
cat(sprintf("  %.0f 秒\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

pval <- vapply(seq_along(sets), function(i) {
  nl <- nullcache[[as.character(length(sets[[i]]))]]
  (sum(nl >= stat[i]) + 1)/(length(nl) + 1) }, 0)

ref <- which(pval <= P_REFINE)
cat(sprintf("精密化の対象: %d 件 (R=%d)\n", length(ref), R2))
if (length(ref)) {
  t0 <- Sys.time()
  for (n in sort(unique(lengths(sets[ref]))))
    nullcache[[as.character(n)]] <- null_max(n, R2)
  cat(sprintf("  %.0f 秒\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  for (i in ref) {
    nl <- nullcache[[as.character(length(sets[[i]]))]]
    pval[i] <- (sum(nl >= stat[i]) + 1)/(length(nl) + 1)
  }
}

###############################################################################
## 4. 結果
###############################################################################
res <- data.table(gkey = U$gkey, n_gene = U$n_gene,
                  target_id = U$target_id, kegg_id = U$kegg_id,
                  strategy_id = if ("strategy_id" %in% names(U)) U$strategy_id else NA,
                  l3 = best, sign = sgn, max_abs_z = stat, p = pval)
res[, q := p.adjust(p, "BH")]
setorder(res, p, -max_abs_z)

cat(sprintf("\np<0.05 : %d / %d (期待 %.1f)\n", sum(res$p < .05), nrow(res), .05*nrow(res)))
cat(sprintf("BH 最小 q = %.4f   q<0.1 : %d   q<0.2 : %d\n",
            min(res$q), sum(res$q < .1), sum(res$q < .2)))

cat("\n--- 上位20 ---\n")
print(head(res[, .(target_id, n_gene, l3, sign, max_abs_z = round(max_abs_z, 2),
                   p = signif(p, 3), q = signif(q, 3))], 20))

cat("\n--- 選ばれた成分 l3 の内訳(p<0.05 のもの) ---\n")
print(res[p < .05, .N, by = l3][order(-N)])

fwrite(res, "strategy_enrichment.csv")
cat("\nstrategy_enrichment.csv を書きました。\n")
cat("次の段: ここで出た l3 について、core を参照して対応する l1 を取り、\n")
cat("        その U1 に σ の最適化を当ててイオンを選ぶ。\n")
