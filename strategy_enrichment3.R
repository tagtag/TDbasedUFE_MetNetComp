###############################################################################
## 第一段(確定版): 株モードのランクを上位 20 に絞り、入れ子の集合を畳む
##
## 前版からの変更:
##   (1) 株モードを l3 = 2..20 に限る。
##       前版は L3=200 まで見ていて、当たった成分が 103/116/138/139/167/175/176
##       と全部裾だった。モード3の寄与は第2成分 0.0022、第10成分 0.0004 で、
##       l3=139 あたりは第2成分の 100 分の 1 程度しかない。
##       下位成分はノイズと区別がつかないので見ない、という方針に揃える。
##       max を取る成分数が 199 -> 19 に減るので、上位に本物があれば検出力も上がる。
##   (2) 多重度の分母を直す。プールは 268 遺伝子しかなく、1,132 集合が
##       中央値 24 個ずつ取るので各遺伝子が平均 100 集合に現れる。入れ子だらけで
##       1,132 回の独立な検定ではない。Jaccard でまとめ、クラスタごとに
##       代表を 1 件だけ取って BH にかける。
##       代表は「集合が最小のもの、同点なら名前順」。データに依らない規則なので
##       選択後の検定にならない。
##
## 帰無は前版と同じく、プール 268 株から同じ大きさの集合を引いて同じ max を取る。
##
## 出力: strategy_enrichment3.csv
##
## Rscript strategy_enrichment3.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

LMAX <- 20L        # 株モードをここまで見る(l3 = 2..LMAX)
R1 <- 2000L; R2 <- 50000L; P_REFINE <- 0.02; BLK <- 2000L
JACC <- 0.5        # Jaccard > この値を同一クラスタ
SENS <- c(10L, 20L, 30L, 50L, 100L, 200L)   # 感度の確認用(推論には使わない)

grab <- function(f) {
  p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。ログインノードで取得してください。", p))
  p
}

###############################################################################
## 0-1. 分解の結果と適格な戦略
###############################################################################
H <- readRDS("hosvd.rds"); U3 <- H$U3; strain <- H$meta$strain
NS_all <- nrow(U3)

gi <- fread(grab("gene_info.csv"))
name2b <- c()
for (i in seq_len(nrow(gi))) {
  b  <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i],
          if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b
}
strain2b   <- name2b[strain]
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain   <- setNames(strain[!is.na(strain2b)], strain2b[!is.na(strain2b)])

S  <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, genes_st := vapply(gb, function(v) paste(b2strain[v], collapse = " "), "")]
S[, gkey     := vapply(strsplit(genes_st, " "),
                       function(v) paste(sort(unique(v)), collapse = " "), "")]
E <- S[all_meas == TRUE]

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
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
NSET <- nrow(U)

pool_name <- sort(unique(unlist(sets_name)))
pool <- match(pool_name, strain); NP <- length(pool)
cat(sprintf("異なる遺伝子集合 %d 件 / プール %d 遺伝子 / 大きさ中央値 %d\n",
            NSET, NP, median(U$n_gene)))

loc  <- setNames(seq_len(NP), pool_name)
sets <- lapply(sets_name, function(g) unname(loc[g]))
stopifnot(!any(vapply(sets, anyNA, TRUE)))
ns <- lengths(sets)

###############################################################################
## 2. 統計量と帰無(成分数 nl を引数にする)
###############################################################################
make_engine <- function(lmax) {
  V   <- U3[pool, 2:lmax, drop = FALSE]
  NL  <- ncol(V); cmu <- colMeans(V); cvr <- apply(V, 2, var)
  stat_of <- function(ix) {
    n <- length(ix)
    z <- (colMeans(V[ix, , drop = FALSE]) - cmu) / sqrt((cvr/n) * (NP - n)/(NP - 1))
    z
  }
  null_max <- function(n, R) {
    se <- sqrt((cvr/n) * (NP - n)/(NP - 1))
    out <- numeric(R); done <- 0L
    while (done < R) {
      r <- min(BLK, R - done)
      ix <- matrix(0L, n, r)
      for (j in seq_len(r)) ix[, j] <- sample.int(NP, n)
      M <- V[as.vector(ix), , drop = FALSE]; dim(M) <- c(n, r, NL)
      Z <- abs(sweep(sweep(colSums(M)/n, 2, cmu, "-"), 2, se, "/"))
      mx <- Z[, 1]; if (NL > 1) for (l in 2:NL) mx <- pmax(mx, Z[, l])
      out[(done + 1L):(done + r)] <- mx
      rm(M, Z); done <- done + r
    }
    out
  }
  list(stat_of = stat_of, null_max = null_max, NL = NL)
}

###############################################################################
## 3. 本番 (l3 = 2..LMAX)
###############################################################################
cat(sprintf("\n========== 株モード l3 = 2..%d (%d 成分) ==========\n", LMAX, LMAX - 1L))
eng <- make_engine(LMAX)
obs  <- lapply(sets, eng$stat_of)
stat <- vapply(obs, function(z) max(abs(z)), 0)
best <- vapply(obs, function(z) which.max(abs(z)) + 1L, 0L)
sgn  <- vapply(seq_along(obs), function(i) sign(obs[[i]][best[i] - 1L]), 0)

sizes <- sort(unique(ns)); nc <- list()
for (n in sizes) nc[[as.character(n)]] <- eng$null_max(n, R1)
pval <- vapply(seq_along(sets),
               function(i) { nl <- nc[[as.character(ns[i])]]
                             (sum(nl >= stat[i]) + 1)/(length(nl) + 1) }, 0)
nmed <- vapply(ns, function(n) median(nc[[as.character(n)]]), 0)
cat(sprintf("較正: max|z| 中央値 観測 %.3f / 帰無 %.3f (比 %.2f)\n",
            median(stat), median(nmed), median(stat)/median(nmed)))
cat(sprintf("      観測 > 自分の帰無中央値: %.1f%% (50%% なら較正が取れている)\n",
            100*mean(stat > nmed)))

ref <- which(pval <= P_REFINE)
if (length(ref)) {
  for (n in sort(unique(ns[ref]))) nc[[as.character(n)]] <- eng$null_max(n, R2)
  for (i in ref) { nl <- nc[[as.character(ns[i])]]
                   pval[i] <- (sum(nl >= stat[i]) + 1)/(length(nl) + 1) }
}
cat(sprintf("p<0.05 : %d / %d (期待 %.1f)\n", sum(pval < .05), NSET, .05*NSET))

###############################################################################
## 4. 入れ子の集合を Jaccard で畳む
###############################################################################
cat("\n----- クラスタリング -----\n")
B <- matrix(0L, NSET, NP)
for (i in seq_len(NSET)) B[i, sets[[i]]] <- 1L
inter <- tcrossprod(B)
uni   <- outer(ns, ns, "+") - inter
J <- inter / uni; diag(J) <- 1
grp <- cutree(hclust(as.dist(1 - J), method = "average"), h = 1 - JACC)
NG <- max(grp)
cat(sprintf("%d 集合 -> %d クラスタ (Jaccard > %.1f)\n", NSET, NG, JACC))
cat("クラスタの大きさ: "); print(summary(as.integer(table(grp))))

## 代表は「集合が最小、同点なら名前順」。データに依らない規則。
repi <- vapply(seq_len(NG), function(g) {
  ix <- which(grp == g)
  ix[order(ns[ix], U$gkey[ix])][1] }, 0L)

res <- data.table(cluster = grp[repi], n_in_cluster = as.integer(table(grp)),
                  target_id = U$target_id[repi], kegg_id = U$kegg_id[repi],
                  n_gene = ns[repi], l3 = best[repi], sign = sgn[repi],
                  max_abs_z = stat[repi], null_med = nmed[repi], p = pval[repi])
res[, q := p.adjust(p, "BH")]
setorder(res, p, -max_abs_z)

cat(sprintf("\nクラスタ代表 %d 件で BH\n", NG))
cat(sprintf("p<0.05 : %d (期待 %.1f)   最小 q = %.4f   q<0.1 : %d   q<0.2 : %d\n",
            sum(res$p < .05), .05*NG, min(res$q), sum(res$q < .1), sum(res$q < .2)))
cat("\n--- 上位20 ---\n")
print(head(res[, .(cluster, n_in_cluster, target_id, n_gene, l3, sign,
                   z = round(max_abs_z, 2), p = signif(p, 3), q = signif(q, 3))], 20))

## クラスタの中身(上位5)
cat("\n--- 上位クラスタに入っている標的 ---\n")
for (g in head(res$cluster, 5))
  cat(sprintf("  cluster %d (%d件): %s\n", g, sum(grp == g),
              paste(head(unique(U$target_id[grp == g]), 10), collapse = ", ")))

fwrite(cbind(U[, .(target_id, kegg_id, n_gene, gkey)],
             data.table(cluster = grp, l3 = best, sign = sgn,
                        max_abs_z = stat, null_med = nmed, p = pval,
                        is_rep = seq_len(NSET) %in% repi)),
       "strategy_enrichment3.csv")

###############################################################################
## 5. 感度の確認(推論には使わない。ランクの切り方で結論が動くかを見るだけ)
###############################################################################
cat("\n----- 感度: ランクの切り方 (R=2000、推論には使いません) -----\n")
cat(sprintf("%6s %8s %10s %12s\n", "lmax", "成分数", "p<0.05", "較正(%>帰無中央)"))
for (lm in SENS) {
  if (lm > ncol(U3)) next
  e2 <- make_engine(lm)
  s2 <- vapply(sets, function(ix) max(abs(e2$stat_of(ix))), 0)
  n2 <- list(); for (n in sizes) n2[[as.character(n)]] <- e2$null_max(n, R1)
  p2 <- vapply(seq_along(sets),
               function(i) { nl <- n2[[as.character(ns[i])]]
                             (sum(nl >= s2[i]) + 1)/(length(nl) + 1) }, 0)
  m2 <- vapply(ns, function(n) median(n2[[as.character(n)]]), 0)
  cat(sprintf("%6d %8d %10d %12.1f\n", lm, lm - 1L, sum(p2 < .05), 100*mean(s2 > m2)))
}
cat("期待件数は 56.6。どの切り方でも同じ結論なら、ランクの選び方に依存していません。\n")
cat("\n完了。\n")
