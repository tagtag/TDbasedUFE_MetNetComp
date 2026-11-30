###############################################################################
## 代表の差し替えで下がるのは、どのサブユニットのせいか
##
## swap_representative.R の結果:
##   代表を差し替えると coherence の分位が下がる(c23 forced で -0.032、
##   full forced で -0.042)。4 条件すべてで 95% 区間の外、forced のほうが
##   random より下がり幅が大きい。偶然ではない。
##
## 問い:
##   MetNetComp は FBA だけで代表を選んでおり、代謝物データを見ていない。
##   にもかかわらず載っている代表のほうが揃っているのはなぜか。
##   考えられるのは、複合体のサブユニットが実際には等価でないこと。
##   Keio の欠損株には極性効果があり、オペロンの下流が巻き添えになる。
##   nuo オペロンは 13 サブユニットが一続きなので、ここが一番怪しい。
##
## やること:
##   モンテカルロは要らない。遺伝子 g を含む戦略それぞれについて、
##   g を群の各メンバー m に置き換えた分位を全通り計算する。
##   他の代表は載っているまま動かさない(一つずつの効果を切り分ける)。
##
## 出すもの:
##   1 遺伝子 x 差し替え先 ごとの分位の中央値と、載っている代表との差
##   2 下がり幅が nuoE だけで説明できるか(nuoE を除いた全体の差)
##   3 差し替え先の ||p|| との関係(表現型の大きさで説明できるか)
##
## 出力: swap_by_gene.csv
##
## Rscript swap_by_gene.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(13)

R1 <- 1500L; BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料(swap_representative.R と同じ)
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- b2name[b]; ifelse(is.na(v) | !nzchar(v), b, v) }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
measured_b <- unique(strain2b[univ])
b2strain <- setNames(strain[univ], strain2b[univ])

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sb <- lapply(strsplit(U$genes_b, " "), unique)
tostrain <- function(v) unname(loc[unique(unname(b2strain[v]))])
keep <- vapply(sb, function(v) all(v %in% names(b2strain)) &&
                 length(unique(b2strain[v])) >= MINN, TRUE)
sb <- sb[keep]; NSTR <- length(sb)
base_ix <- lapply(sb, tostrain)
cat(sprintf("母集団 %d / 戦略 %d\n", NU, NSTR))

AL <- fread("alternatives.csv")
grp <- unique(AL$members); g2grp <- list()
for (m in grp) for (b in strsplit(m, " ")[[1]]) g2grp[[b]] <- unique(c(g2grp[[b]], m))
altmap <- list()
for (b in names(g2grp)) {
  gs <- g2grp[[b]]
  sz <- vapply(gs, function(m) length(strsplit(m, " ")[[1]]), 0L)
  mm <- strsplit(gs[which.max(sz)], " ")[[1]]
  cand <- mm[mm %in% names(b2strain)]
  if (length(cand) >= 2L) altmap[[b]] <- cand }

## 実際に戦略に載っている代表だけを対象にする
listed <- names(altmap)[vapply(names(altmap),
            function(b) any(vapply(sb, function(v) b %in% v, TRUE)), TRUE)]
cat(sprintf("戦略に載っている差し替え可能な代表: %d\n", length(listed)))

###############################################################################
## 1. 射影係数
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)

###############################################################################
## 2. 一つのランク設定について、全通り計算する
###############################################################################
one_rank <- function(lab, Y) {
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  CACHE <- new.env(hash = TRUE)
  nulls <- function(n) { k <- as.character(n)
    if (!exists(k, CACHE, inherits = FALSE)) {
      v <- numeric(R1); for (r in seq_len(R1)) v[r] <- coh(sample.int(NU, n))
      assign(k, v, CACHE) }
    get(k, CACHE, inherits = FALSE) }
  pct <- function(ix) mean(nulls(length(ix)) < coh(ix))
  p0 <- vapply(base_ix, pct, 0)

  res <- list()
  for (b in listed) {
    hit <- which(vapply(sb, function(v) b %in% v, TRUE))
    for (m in altmap[[b]]) {
      pv <- vapply(hit, function(i) { v <- sb[[i]]; v[v == b] <- m
                                      pct(tostrain(unique(v))) }, 0)
      res[[length(res)+1L]] <- data.table(
        rank = lab, gene = nm_of(b), b = b, to = nm_of(m), to_b = m,
        is_listed = (m == b), n_strategy = length(hit),
        med = median(pv), med_base = median(p0[hit]),
        delta = median(pv) - median(p0[hit]),
        norm_to = sqrt(dg[loc[b2strain[m]]])) } }
  RB <- rbindlist(res)

  ## nuoE を除いたときの全体の下がり幅(forced 相当: 載っている代表以外の平均)
  agg <- function(dt) dt[is_listed == FALSE,
          .(d = weighted.mean(delta, n_strategy)), by = gene]
  d_all <- RB[is_listed == FALSE, weighted.mean(delta, n_strategy)]
  d_wo  <- RB[is_listed == FALSE & gene != "nuoE",
              weighted.mean(delta, n_strategy)]
  cat(sprintf("\n[%s] 基準 %.3f / 差し替え先の加重平均の差 %+.3f / nuoE を除くと %+.3f\n",
              lab, median(p0), d_all, d_wo))
  print(agg(RB)[order(d)])
  RB
}

cat("\n========== 差し替え先ごとの分位 ==========\n")
RES <- rbindlist(list(one_rank("c23", A[2:3, , drop = FALSE]),
                      one_rank("full", P)))
fwrite(RES, "swap_by_gene.csv")

###############################################################################
## 3. 読み出し
###############################################################################
for (lab in c("c23", "full")) {
  cat(sprintf("\n========== %s: 遺伝子ごとの内訳 ==========\n", lab))
  D <- RES[rank == lab][order(gene, -is_listed)]
  cat(sprintf("%-7s %-7s %5s %8s %8s %8s\n",
              "代表", "差し替え先", "戦略", "分位", "差", "||p||"))
  for (i in seq_len(nrow(D))) { r <- D[i]
    cat(sprintf("%-7s %-7s %5d %8.3f %8s %8.2f\n",
                if (r$is_listed) r$gene else "", r$to, r$n_strategy, r$med,
                if (r$is_listed) "(基準)" else sprintf("%+.3f", r$delta),
                r$norm_to)) } }

cat("\n========== 表現型の大きさで説明できるか ==========\n")
for (lab in c("c23", "full")) {
  D <- RES[rank == lab]
  ct <- cor.test(D$norm_to, D$med, method = "spearman")
  cat(sprintf("%-5s 差し替え先の ||p|| と分位の相関 rho = %+.3f (p = %s, n = %d)\n",
              lab, unname(ct$estimate), format.pval(ct$p.value, digits=2), nrow(D)))
  cat(sprintf("      載っている代表の ||p|| 中央値 %.2f / それ以外 %.2f\n",
              D[is_listed == TRUE, median(norm_to)],
              D[is_listed == FALSE, median(norm_to)])) }

cat("\n========== 読み方 ==========\n")
cat("nuoE を除いても下がるなら、複合体のサブユニットが実測では等価でないという\n")
cat("一般的な話になる。nuoE だけなら、nuo オペロンの極性効果の話で済む。\n")
cat("載っている代表の ||p|| が系統的に大きいなら、MetNetComp が(FBA だけで)\n")
cat("選んだ代表がたまたま表現型の大きいものだったことになる。\n")
cat("\nswap_by_gene.csv を書きました。\n")
