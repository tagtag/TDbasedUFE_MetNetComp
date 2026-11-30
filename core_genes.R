###############################################################################
## 繰り返し使われる遺伝子レパートリーの特定
##
## core_vs_specific.R で分かったこと:
##   945 戦略は 245 遺伝子から組まれ、13 遺伝子が半分以上の戦略に現れる。
##   典型的な戦略 25 遺伝子のうち中核が 12。揃いはこのレパートリーに集中して
##   いる。中核を除くのは FBA の出力そのものを捨てることなので、主張を弱める
##   操作ではない。局在の記述である。
##
## ここで出すもの:
##   1 出現率の上位を、遺伝子名・b 番号・subsystem・出現率・標的数つきで並べる
##   2 そのレパートリー自体が揃っているか（プールと母集団の両方を帰無に）
##   3 subsystem の内訳。FBA が塞ごうとしている経路が見える
##   4 平面上の位置（角度と |p|）。共通方向との関係
##   5 中核を含む戦略の割合、中核だけで戦略の何割を占めるか
##
## 註: これらは「FBA が多くの標的で必要と判定した遺伝子」である。その欠損
##     プロファイルが互いに揃っていることは選択からは保証されていないので、
##     揃っていれば結果になる。
##
## 出力: core_genes.csv
##
## Rscript core_genes.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(21)

R1 <- 3000L; BLK <- 500L; MINN <- 5L; TOPN <- 40L; THCORE <- 0.50
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
deg <- function(y, x) { a <- atan2(y, x)*180/pi; ifelse(a < 0, a + 360, a) }

###############################################################################
## 0. 材料（設計 (b)）
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; NI <- nrow(H$U1)
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); g2r <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule))))) {
    g2r[[b]] <- unique(c(g2r[[b]], rx$id))
    if (!is.null(sub) && nzchar(sub)) g2s[[b]] <- unique(c(g2s[[b]], sub)) } }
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
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); ns <- lengths(strat); NSTR <- length(strat)
cat(sprintf("戦略 %d / プール %d / 母集団 %d\n", NSTR, length(POOL), NU))

cnt <- tabulate(unlist(strat), nbins = NU); frq <- cnt / NSTR
ntgt <- integer(NU)
for (g in POOL) ntgt[g] <- uniqueN(U$target_id[vapply(strat, function(ix) g %in% ix, TRUE)])
CORE <- which(frq >= THCORE)
cat(sprintf("出現率 %.0f%% 以上の遺伝子: %d\n", 100*THCORE, length(CORE)))

###############################################################################
## 1. 平面上の位置
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P)
G23 <- crossprod(A[2:3, , drop=FALSE]); Gfull <- crossprod(P)
nrm23 <- sqrt(diag(G23)); nrmf <- sqrt(diag(Gfull))
ang <- deg(A[3, ], A[2, ])
rm(P); invisible(gc())

## 戦略の共通方向
sa2 <- vapply(strat, function(ix) mean(A[2, ix]), 0)
sa3 <- vapply(strat, function(ix) mean(A[3, ix]), 0)
th  <- deg(sa3, sa2)
MUd <- deg(mean(sin(th*pi/180)), mean(cos(th*pi/180)))
adiff <- function(a, b) { d <- abs((a-b) %% 360); pmin(d, 360-d) }
cat(sprintf("戦略の共通方向 %.0f 度\n", MUd))

###############################################################################
## 2. 一覧
###############################################################################
D <- data.table(gene = strain[univ], b = ub, freq = frq, n_strategy = cnt,
                n_target = ntgt,
                subsystem = vapply(ub, function(x)
                   paste(substr(unlist(g2s[[x]]), 1, 30), collapse=" / "), ""),
                n_rxn = vapply(ub, function(x) length(g2r[[x]]), 0L),
                norm23 = nrm23, norm_full = nrmf,
                angle = ang, d_from_mu = adiff(ang, MUd))
setorder(D, -freq)
fwrite(D[cnt > 0], "core_genes.csv")

cat(sprintf("\n========== 出現率の上位 %d ==========\n", TOPN))
cat(sprintf("%-8s %6s %7s %7s %6s %7s %7s  %s\n",
            "遺伝子", "出現率", "戦略数", "標的数", "反応", "角度", "共通差", "subsystem"))
for (i in seq_len(min(TOPN, nrow(D)))) {
  r <- D[i]
  cat(sprintf("%-8s %5.0f%% %7d %7d %6d %6.0f° %6.0f°  %s\n",
              r$gene, 100*r$freq, r$n_strategy, r$n_target, r$n_rxn,
              r$angle, r$d_from_mu, substr(r$subsystem, 1, 46))) }

###############################################################################
## 3. レパートリー自体は揃っているか
###############################################################################
cat("\n========== レパートリーの揃い ==========\n")
for (sp in c("c23","full")) {
  G <- if (sp=="c23") G23 else Gfull; dg <- diag(G)
  coh <- function(ix) { n<-length(ix); sum(G[ix,ix])/(n*sum(dg[ix])) }
  n <- length(CORE)
  vu <- replicate(R1, coh(sample.int(NU, n)))
  vp <- replicate(R1, coh(sample(POOL, n)))
  cat(sprintf("  %-5s 中核 %d 遺伝子の coh = %.4f\n", sp, n, coh(CORE)))
  cat(sprintf("        母集団 %d からの無作為 中央値 %.4f -> 分位 %.3f\n",
              NU, median(vu), mean(vu < coh(CORE))))
  cat(sprintf("        プール %d からの無作為 中央値 %.4f -> 分位 %.3f\n",
              length(POOL), median(vp), mean(vp < coh(CORE))))
}

###############################################################################
## 4. subsystem の内訳と、戦略に占める割合
###############################################################################
cat("\n========== 中核の subsystem ==========\n")
tb <- sort(table(unlist(g2s[ub[CORE]])), decreasing = TRUE)
for (k in seq_along(tb)) cat(sprintf("  %2d  %s\n", tb[k], names(tb)[k]))

cat("\n========== 戦略に占める中核 ==========\n")
ncore <- vapply(strat, function(ix) sum(ix %in% CORE), 0L)
cat(sprintf("  中核を 1 つ以上含む戦略 %.0f%%\n", 100*mean(ncore > 0)))
cat(sprintf("  戦略あたりの中核の数 中央値 %.0f（全 %d 中）\n", median(ncore), length(CORE)))
cat(sprintf("  戦略に占める割合 中央値 %.0f%%\n", 100*median(ncore/ns)))
cat(sprintf("  中核を全部含む戦略 %.0f%%\n", 100*mean(ncore == length(CORE))))

cat("\n========== 中核の平面上の広がり ==========\n")
cat(sprintf("  共通方向からの角度差: 中央値 %.0f度（プール全体 %.0f度）\n",
            median(D[gene %in% strain[univ][CORE], d_from_mu]),
            median(D[gene %in% strain[univ][POOL], d_from_mu])))
cat(sprintf("  |p| (2:3): 中核 %.3g / プール %.3g / 母集団 %.3g\n",
            median(nrm23[CORE]), median(nrm23[POOL]), median(nrm23)))

cat("\ncore_genes.csv を書きました。\n")
cat("\nこれらは FBA が多くの標的で必要と判定した遺伝子である。その欠損\n")
cat("プロファイルが互いに揃っていることは選択からは保証されていない。\n")
