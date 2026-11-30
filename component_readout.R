###############################################################################
## 成分の読み出し、および符号付き／絶対値の不整合の修正
##
## 動機:
##   「単一欠損が多体効果を再現できないならモジュールが検出できているのも不思議」
##   という問いに答える。実際、二つの検定で統計量が違っていた:
##     陽性対照(subsystem) ... |u| の順位の Wilcoxon
##     戦略の集合          ... 符号付き平均を標準化した z
##   符号付き平均はメンバーが逆向きに乗ると打ち消し合う。MetNetComp の戦略は
##   フラックス結合で定義されるので複数の経路にまたがり、逆向きが混ざりやすい。
##   比べられるものを比べていなかった。
##
## やること:
##   A. 成分の読み出し。各 l3 について、コア |G(l1, l2=const, l3)| で最も強く
##      絡むイオン成分 l1 を選び、その l3 で |u| が大きい遺伝子を並べる。
##      それが実際に「有意になった subsystem の遺伝子」かを数える。
##   B. MetNetComp の戦略が何個の subsystem にまたがるかを数える。
##      subsystem の集合は定義上 1 個。戦略が多数にまたがるなら、符号付き平均が
##      消える説明になる。
##   C. 戦略の集合の検定を |u| ベースでやり直す。帰無の作り方(プール 268、
##      max を帰無に含める、ランク上位20)は確定版と同じ。
##
## 出力: component_readout.txt(ログ) / strategy_abs.csv
##
## Rscript component_readout.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

LMAX <- 20L; TOPG <- 30L
R1 <- 2000L; R2 <- 50000L; P_REFINE <- 0.02; BLK <- 2000L
MINN <- 5L

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 分解、遺伝子名、subsystem、MetNetComp の集合
###############################################################################
H <- readRDS("hosvd.rds")
U1 <- H$U1; U3 <- H$U3; core <- H$core; kc <- H$k_const
strain <- H$meta$strain; NS <- nrow(U3)
cat(sprintf("コンスタントな反復モード: l2=%d\n", kc))

gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) {
  b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b
}
strain2b <- name2b[strain]

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub))
}
sub_of <- function(i) { b <- strain2b[i]
  if (is.na(b) || is.null(g2s[[b]])) "-" else paste(g2s[[b]], collapse = ";") }

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain <- setNames(strain[!is.na(strain2b)], strain2b[!is.na(strain2b)])
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse = " "), "")]
E <- S[all_meas == TRUE]; U <- E[grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
sets_name <- strsplit(U$gkey, " ")
pool_name <- sort(unique(unlist(sets_name))); pool <- match(pool_name, strain)
NP <- length(pool)
cat(sprintf("異なる遺伝子集合 %d / プール %d\n", nrow(U), NP))

###############################################################################
## B. 戦略は何個の subsystem にまたがるか
###############################################################################
cat("\n========== B. 戦略がまたがる subsystem の数 ==========\n")
nsub_of_set <- vapply(sets_name, function(g) {
  bs <- strain2b[match(g, strain)]
  length(unique(unlist(g2s[bs[!is.na(bs)]]))) }, 0L)
cat("1 戦略あたりの subsystem 数:\n"); print(summary(nsub_of_set))
cat(sprintf("1 個だけの戦略: %d / %d (%.1f%%)\n",
            sum(nsub_of_set <= 1), length(nsub_of_set), 100*mean(nsub_of_set <= 1)))
cat("subsystem の集合は定義上 1 個。戦略が多数にまたがるなら、\n")
cat("符号付き平均が打ち消し合って消える説明になる。\n")

###############################################################################
## A. 成分の読み出し
###############################################################################
cat("\n========== A. 成分の読み出し ==========\n")
has <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(has)
subs <- sort(unique(unlist(g2s[strain2b[univ]])))
memb <- lapply(subs, function(s)
          which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(memb) <- subs
keep <- which(lengths(memb) >= MINN)

best_sub <- function(j) {               # その成分で最も効く subsystem
  r <- rank(abs(U3[univ, j]))
  p <- vapply(keep, function(k) { ix <- memb[[k]]
    suppressWarnings(wilcox.test(r[ix], r[-ix], alternative = "greater")$p.value) }, 0)
  k <- which.min(p); list(name = subs[keep][k], p = p[k], ix = memb[[keep[k]]])
}

inpool <- rep(FALSE, NS); inpool[pool] <- TRUE
for (j in 2:LMAX) {
  bs <- best_sub(j)
  g  <- abs(core[, kc, j]); l1 <- order(g, decreasing = TRUE)[1:3]
  o  <- order(abs(U3[, j]), decreasing = TRUE)[1:TOPG]
  inb <- strain[o] %in% strain[univ][bs$ix]
  cat(sprintf("\n--- l3=%2d  最良 subsystem: %s (p=%.2g)\n", j,
              substr(bs$name, 1, 46), bs$p))
  cat(sprintf("    絡むイオン成分 l1: %s  (|G| = %s)\n",
              paste(l1, collapse = ", "), paste(sprintf("%.3g", g[l1]), collapse = ", ")))
  cat(sprintf("    |u| 上位%d のうち その subsystem の遺伝子: %d (%.0f%%)\n",
              TOPG, sum(inb), 100*mean(inb)))
  cat(sprintf("    同じく MetNetComp のプールに入るもの: %d (%.0f%%、全体では %.0f%%)\n",
              sum(inpool[o]), 100*mean(inpool[o]), 100*mean(inpool)))
  cat(sprintf("    上位遺伝子: %s\n",
              paste(ifelse(inb, paste0("[", strain[o], "]"), strain[o]), collapse = " ")))
}
cat("\n[ ] は最良 subsystem に属する遺伝子。\n")

###############################################################################
## C. 戦略の集合の検定を |u| ベースでやり直す
###############################################################################
cat("\n========== C. |u| ベースの集合検定 ==========\n")
loc  <- setNames(seq_len(NP), pool_name)
sets <- lapply(sets_name, function(g) unname(loc[g])); ns <- lengths(sets)

run <- function(V, label) {
  NL <- ncol(V); cmu <- colMeans(V); cvr <- apply(V, 2, var)
  stat_of <- function(ix) { n <- length(ix)
    max(abs((colMeans(V[ix, , drop = FALSE]) - cmu) /
            sqrt((cvr/n)*(NP - n)/(NP - 1)))) }
  null_max <- function(n, R) {
    se <- sqrt((cvr/n)*(NP - n)/(NP - 1)); out <- numeric(R); done <- 0L
    while (done < R) {
      r <- min(BLK, R - done); ix <- matrix(0L, n, r)
      for (jj in seq_len(r)) ix[, jj] <- sample.int(NP, n)
      M <- V[as.vector(ix), , drop = FALSE]; dim(M) <- c(n, r, NL)
      Z <- abs(sweep(sweep(colSums(M)/n, 2, cmu, "-"), 2, se, "/"))
      mx <- Z[, 1]; if (NL > 1) for (l in 2:NL) mx <- pmax(mx, Z[, l])
      out[(done+1L):(done+r)] <- mx; rm(M, Z); done <- done + r }
    out }
  stat <- vapply(sets, stat_of, 0)
  nc <- list(); for (n in sort(unique(ns))) nc[[as.character(n)]] <- null_max(n, R1)
  p <- vapply(seq_along(sets), function(i) { nl <- nc[[as.character(ns[i])]]
         (sum(nl >= stat[i]) + 1)/(length(nl) + 1) }, 0)
  nmed <- vapply(ns, function(n) median(nc[[as.character(n)]]), 0)
  ref <- which(p <= P_REFINE)
  if (length(ref)) { for (n in sort(unique(ns[ref]))) nc[[as.character(n)]] <- null_max(n, R2)
    for (i in ref) { nl <- nc[[as.character(ns[i])]]
      p[i] <- (sum(nl >= stat[i]) + 1)/(length(nl) + 1) } }
  cat(sprintf("\n--- %s ---\n", label))
  cat(sprintf("  較正: 観測 > 自分の帰無中央値 %.1f%%\n", 100*mean(stat > nmed)))
  cat(sprintf("  p<0.05: %d / %d (期待 %.1f)\n", sum(p < .05), length(p), .05*length(p)))
  list(stat = stat, p = p)
}

Vs <- U3[pool, 2:LMAX, drop = FALSE]        # 符号付き(確定版と同じ)
Va <- abs(Vs)                                # 絶対値
A_sign <- run(Vs, "符号付き u (確定版)")
A_abs  <- run(Va, "|u| (今回)")

## クラスタ代表で BH
B <- matrix(0L, length(sets), NP)
for (i in seq_along(sets)) B[i, sets[[i]]] <- 1L
inter <- tcrossprod(B); uni <- outer(ns, ns, "+") - inter
J <- inter/uni; diag(J) <- 1
grp <- cutree(hclust(as.dist(1 - J), method = "average"), h = 0.5)
repi <- vapply(seq_len(max(grp)), function(g) {
  ix <- which(grp == g); ix[order(ns[ix], U$gkey[ix])][1] }, 0L)
cat(sprintf("\nクラスタ %d 件で BH\n", max(grp)))
for (nm in c("sign", "abs")) {
  pp <- if (nm == "sign") A_sign$p[repi] else A_abs$p[repi]
  qq <- p.adjust(pp, "BH")
  cat(sprintf("  %-5s : p<0.05 %d (期待 %.1f)  最小 q = %.4f  q<0.1 %d\n",
              nm, sum(pp < .05), .05*length(pp), min(qq), sum(qq < .1)))
}

res <- data.table(target_id = U$target_id, n_gene = ns, n_subsystem = nsub_of_set,
                  p_signed = A_sign$p, p_abs = A_abs$p,
                  is_rep = seq_along(sets) %in% repi, cluster = grp)
setorder(res, p_abs)
cat("\n--- |u| ベースの上位15 (クラスタ代表のみ) ---\n")
print(head(res[is_rep == TRUE, .(target_id, n_gene, n_subsystem,
                                 p_abs = signif(p_abs, 3),
                                 p_signed = signif(p_signed, 3))], 15))
fwrite(res, "strategy_abs.csv")
cat("\nstrategy_abs.csv を書きました。\n")
