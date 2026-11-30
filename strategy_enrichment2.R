###############################################################################
## 第一段(修正版): 帰無の母集団を直す
##
## 前版の誤り:
##   帰無を全 3,784 株から引いていた。しかし MetNetComp の戦略に現れ得るのは
##   iML1515 の代謝遺伝子だけ。株モードの後ろの成分は裾が重く、極端な負荷を
##   持つ少数の株が集合平均を支配する。その株が代謝遺伝子でなければ、
##   無作為集合には入るが実際の戦略には決して入らない。
##   結果、帰無が観測より系統的に大きくなり、p<0.05 が 4/1132 (期待 56.6) という
##   保守側に壊れた検定になっていた。
##
## 修正:
##   交換可能性の集合を「いずれかの適格戦略に現れる株」のプールに限る。
##   標準化の平均・分散・有限母集団補正の N も、同じプールで取る。
##
## 診断も出す:
##   観測の max|z| と帰無の max|z| の中央値を並べる。両者が近ければ較正は
##   取れている。離れていれば、まだ交換可能性の置き方が合っていない。
##   比較のため、前版(全株プール)の結果も並べて出す。
##
## 出力: strategy_enrichment2.csv
##
## Rscript strategy_enrichment2.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

R1 <- 2000L
R2 <- 50000L
P_REFINE <- 0.02
BLK <- 2000L

AUX   <- "aux"
STRAT <- "metnetcomp/iML1515_all_minimal_strategies.csv"

grab <- function(url, f) {
  p <- file.path(AUX, f)
  if (!file.exists(p)) stop(sprintf("%s がありません。ログインノードで取得してください。", p))
  p
}

###############################################################################
## 0-1. 分解の結果と適格な戦略(前版と同じ)
###############################################################################
H  <- readRDS("hosvd.rds")
U3 <- H$U3; strain <- H$meta$strain
NS_all <- nrow(U3); L3 <- ncol(U3)

gi <- fread(grab("x", "gene_info.csv"))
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

S  <- fread(STRAT); gb <- strsplit(S$genes_b, " ")
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, genes_st := vapply(gb, function(v) paste(b2strain[v], collapse = " "), "")]
S[, gkey     := vapply(strsplit(genes_st, " "),
                       function(v) paste(sort(unique(v)), collapse = " "), "")]
E <- S[all_meas == TRUE]

mod <- fromJSON(grab("x", "iML1515.json"), simplifyVector = FALSE)
met2kegg <- list()
for (mt in mod$metabolites) {
  v  <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names = FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}
E[, kegg_id := vapply(target_id, function(t) {
     cs <- met2kegg[[t]]; if (is.null(cs)) NA_character_ else cs[1] }, "")]

U <- E[grepl("_c$", target_id)][!duplicated(gkey)]
U[, n_gene := vapply(strsplit(gkey, " "), length, 0L)]
sets_name <- strsplit(U$gkey, " ")
cat(sprintf("異なる遺伝子集合: %d 件 / 大きさ 中央値 %d\n",
            nrow(U), median(U$n_gene)))

###############################################################################
## 2. 交換可能性のプール
###############################################################################
pool_name <- sort(unique(unlist(sets_name)))
pool <- match(pool_name, strain)
stopifnot(!anyNA(pool))
cat(sprintf("\n戦略に現れる株(プール): %d / 全株 %d\n", length(pool), NS_all))

Vall <- U3[, 2:L3, drop = FALSE]        # l3=1 は平均方向なので外す
NL   <- ncol(Vall)

## プール内と外で、株モードの負荷の裾がどう違うか
cat("\n----- 裾の比較 (|u| の分位点, l3>=2 をまとめて) -----\n")
inp <- rep(FALSE, NS_all); inp[pool] <- TRUE
qa  <- quantile(abs(Vall[inp, ]),  c(.5, .9, .99, .999, 1))
qb  <- quantile(abs(Vall[!inp, ]), c(.5, .9, .99, .999, 1))
cat(sprintf("  プール内 50/90/99/99.9/最大%%: %s\n", paste(sprintf("%.4f", qa), collapse = " / ")))
cat(sprintf("  プール外 50/90/99/99.9/最大%%: %s\n", paste(sprintf("%.4f", qb), collapse = " / ")))
cat("  プール外の裾が重ければ、全株から引いた前版の帰無が大きく出た説明になります。\n")

###############################################################################
## 3. 検定(プールを母集団にする)。比較のため全株版も計算する。
###############################################################################
run_test <- function(idx_pool, label) {
  V   <- Vall[idx_pool, , drop = FALSE]
  N   <- nrow(V)
  cmu <- colMeans(V); cvr <- apply(V, 2, var)
  ## 集合の添字を、この母集団の中での位置に直す
  loc <- match(seq_len(NS_all), idx_pool)
  sets <- lapply(sets_name, function(g) loc[match(g, strain)])
  stopifnot(!any(vapply(sets, anyNA, TRUE)))

  zrow <- function(ix) {
    n <- length(ix)
    (colMeans(V[ix, , drop = FALSE]) - cmu) / sqrt((cvr/n) * (N - n)/(N - 1))
  }
  obs  <- lapply(sets, zrow)
  stat <- vapply(obs, function(z) max(abs(z)), 0)
  best <- vapply(obs, function(z) which.max(abs(z)) + 1L, 0L)
  sgn  <- vapply(seq_along(obs), function(i) sign(obs[[i]][best[i] - 1L]), 0)

  null_max <- function(n, R) {
    se <- sqrt((cvr/n) * (N - n)/(N - 1))
    out <- numeric(R); done <- 0L
    while (done < R) {
      r <- min(BLK, R - done)
      ix <- matrix(0L, n, r)
      for (j in seq_len(r)) ix[, j] <- sample.int(N, n)
      M <- V[as.vector(ix), , drop = FALSE]; dim(M) <- c(n, r, NL)
      mm <- colSums(M)/n
      Z  <- abs(sweep(sweep(mm, 2, cmu, "-"), 2, se, "/"))
      mx <- Z[, 1]; for (l in 2:NL) mx <- pmax(mx, Z[, l])
      out[(done + 1L):(done + r)] <- mx
      rm(M, mm, Z); done <- done + r
    }
    out
  }

  sizes <- sort(unique(lengths(sets)))
  nc <- list()
  for (n in sizes) nc[[as.character(n)]] <- null_max(n, R1)
  p <- vapply(seq_along(sets), function(i) {
         nl <- nc[[as.character(length(sets[[i]]))]]
         (sum(nl >= stat[i]) + 1)/(length(nl) + 1) }, 0)

  ## 較正の診断: 観測と帰無の中央値を、集合の大きさを揃えて比べる
  nmed <- vapply(lengths(sets), function(n) median(nc[[as.character(n)]]), 0)
  cat(sprintf("\n----- %s -----\n", label))
  cat(sprintf("  母集団 %d 株\n", N))
  cat(sprintf("  max|z| 中央値: 観測 %.3f / 帰無 %.3f  (比 %.2f)\n",
              median(stat), median(nmed), median(stat)/median(nmed)))
  cat(sprintf("  観測 > 自分の帰無中央値: %.1f%% (較正が取れていれば 50%%)\n",
              100*mean(stat > nmed)))

  ref <- which(p <= P_REFINE)
  if (length(ref)) {
    for (n in sort(unique(lengths(sets[ref])))) nc[[as.character(n)]] <- null_max(n, R2)
    for (i in ref) {
      nl <- nc[[as.character(length(sets[[i]]))]]
      p[i] <- (sum(nl >= stat[i]) + 1)/(length(nl) + 1)
    }
  }
  q <- p.adjust(p, "BH")
  cat(sprintf("  p<0.05 : %d / %d (期待 %.1f)   BH 最小 q = %.4f   q<0.1 : %d\n",
              sum(p < .05), length(p), .05*length(p), min(q), sum(q < .1)))
  data.table(l3 = best, sign = sgn, max_abs_z = stat, null_med = nmed, p = p, q = q)
}

A <- run_test(pool, "プールを母集団にした版 (修正)")
B <- run_test(seq_len(NS_all), "全株を母集団にした版 (前版、比較用)")

###############################################################################
## 4. 結果
###############################################################################
res <- data.table(target_id = U$target_id, kegg_id = U$kegg_id,
                  n_gene = U$n_gene, gkey = U$gkey,
                  l3 = A$l3, sign = A$sign, max_abs_z = A$max_abs_z,
                  null_med = A$null_med, p = A$p, q = A$q,
                  p_allstrain = B$p)
setorder(res, p, -max_abs_z)

cat("\n--- 上位25 (修正版) ---\n")
print(head(res[, .(target_id, n_gene, l3, sign,
                   z = round(max_abs_z, 2), nullmed = round(null_med, 2),
                   p = signif(p, 3), q = signif(q, 3),
                   p_old = signif(p_allstrain, 3))], 25))

cat("\n--- 成分 l3 の内訳 (p<0.05) ---\n")
tb <- res[p < .05, .N, by = l3][order(-N)]
print(head(tb, 15))
if (nrow(tb)) {
  cat("\n--- 上位の成分に乗っている標的 ---\n")
  for (g in head(tb$l3, 5))
    cat(sprintf("  l3=%3d (%d件): %s\n", g, sum(res$l3 == g & res$p < .05),
                paste(head(unique(res$target_id[res$l3 == g & res$p < .05]), 12),
                      collapse = ", ")))
}

fwrite(res, "strategy_enrichment2.csv")
cat("\nstrategy_enrichment2.csv を書きました。\n")
