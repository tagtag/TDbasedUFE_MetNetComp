###############################################################################
## 第2・第3成分は何か
##
## rank_sweep.R の結果:
##   イオンモードを 2:3 に絞ると戦略のまとまりが最大になる(差 +0.448)。
##   つまり 7,534 イオンのうち、戦略を特徴づける方向は二本しかない。
##   その二本が代謝物として何なのかを読み出す。
##
## 2 次元なので幾何が効く:
##   各株 k の係数 a_k = (u2'p_k, u3'p_k)。rank 2:3 の coh(S) は
##   この平面での向きの揃い方そのものである。したがって
##     - u2, u3 に強く乗っているイオン = 二本の軸の化学的な中身
##     - 株の極座標 (r, theta) = その欠損がどの方向にどれだけ効いたか
##     - 戦略の平均角 = 戦略が狙っている方向
##     - 経路の平均角 = その方向が既知の代謝のどこか
##   を並べれば、「戦略がまとまっている方向」が名前で言える。
##
## 註: 特異ベクトルの符号は不定。向きの解釈は u2, u3 の両端を併記して行う。
##
## 出力: component_2_3_ions.csv / component_2_3_strains.csv / component_2_3_sets.csv
##
## Rscript component_2_3.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(6)

TOPI <- 20L; BLK <- 500L; MINN <- 5L; R1 <- 2000L; NSECT <- 12L
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
auc_of <- function(x, ix) { n <- length(x); m <- length(ix); r <- rank(x)
  (sum(r[ix]) - m*(m+1)/2) / (m*(n-m)) }
deg <- function(y, x) { a <- atan2(y, x) * 180/pi; ifelse(a < 0, a + 360, a) }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- length(strain); NPOS <- H$meta$n_pos
cat(sprintf("イオン %d (pos %d) / 株 %d / U1 の成分 %d\n", NI, NPOS, NS, ncol(H$U1)))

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
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

## イオンの KEGG ラベル
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE)
  y$ion <- as.integer(y$ion); y$score <- suppressWarnings(as.numeric(y$score))
  as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
nmcol <- if ("name" %in% names(kp)) "name" else names(kp)[2]
KK <- rbind(data.table(id=kp$id, nm=kp[[nmcol]], score=kp$score, row=kp$ion),
            data.table(id=kn$id, nm=kn[[nmcol]], score=kn$score, row=kn$ion + NPOS))[row <= NI]
setorder(KK, row, -score)
ion_lab <- KK[, .(lab = paste(head(sprintf("%s %s", id, substr(nm,1,20)), 3), collapse=" | "),
                  ncand = .N), by = row]
setkey(ion_lab, row)
mz <- c(suppressWarnings(as.numeric(D$mz_p[[1]])), suppressWarnings(as.numeric(D$mz_n[[1]])))
if (length(mz) != NI) mz <- rep(NA_real_, NI)

###############################################################################
## 1. A = U1' P (全株)
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
A <- matrix(0, ncol(H$U1), NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  blk <- blk - rowMeans(blk)
  A <- A + crossprod(H$U1[s:e, , drop=FALSE], blk) }
rm(TT); invisible(gc())

a2 <- A[2, ]; a3 <- A[3, ]
rr <- sqrt(a2^2 + a3^2); th <- deg(a3, a2)
cat(sprintf("成分2 の分散 %.3g / 成分3 %.3g (成分1 %.3g)\n",
            var(a2), var(a3), var(A[1,])))

###############################################################################
## 2. 二本の軸の中身
###############################################################################
show_axis <- function(j) {
  u <- H$U1[, j]
  cat(sprintf("\n================ イオンモード 第%d成分 ================\n", j))
  for (sgn in c(1, -1)) {
    o <- order(sgn * u, decreasing = TRUE)[1:TOPI]
    cat(sprintf("\n-- %s 側 上位%d --\n", if (sgn > 0) "正" else "負", TOPI))
    cat(sprintf("%6s %5s %9s %8s %4s  %s\n", "ion","mode","m/z","u","候補","KEGG 候補"))
    for (i in o) {
      lab <- if (as.character(i) %in% as.character(ion_lab$row)) ion_lab[J(i)] else NULL
      cat(sprintf("%6d %5s %9.4f %+8.4f %4s  %s\n", i,
                  if (i <= NPOS) "pos" else "neg", mz[i], u[i],
                  if (!is.null(lab)) as.character(lab$ncand) else "-",
                  if (!is.null(lab)) lab$lab else "(候補なし)"))
    }
  }
  data.table(comp = j, ion = seq_len(NI), mode = ifelse(seq_len(NI) <= NPOS,"pos","neg"),
             mz = mz, u = u)
}
IO <- rbindlist(list(show_axis(2L), show_axis(3L)))
fwrite(IO[abs(u) > quantile(abs(u), .99)], "component_2_3_ions.csv")

###############################################################################
## 3. 経路はこの平面のどこにいるか
###############################################################################
subs <- sort(unique(unlist(g2s[strain2b[univ]])))
pways <- lapply(subs, function(s)
           which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(pways) <- subs
pways <- pways[lengths(pways) >= MINN & !(names(pways) %in% NONPATH)]
ru <- rr[univ]; a2u <- a2[univ]; a3u <- a3[univ]
mean_ang <- function(ix) deg(mean(a3u[ix]), mean(a2u[ix]))
conc <- function(ix) sqrt(mean(a2u[ix])^2 + mean(a3u[ix])^2) / mean(sqrt(a2u[ix]^2+a3u[ix]^2))

PW <- data.table(name = names(pways), n = lengths(pways),
                 auc_r = vapply(pways, function(ix) auc_of(ru, ix), 0),
                 angle = vapply(pways, mean_ang, 0),
                 conc  = vapply(pways, conc, 0))
setorder(PW, -auc_r)
cat("\n================ 経路の位置 ================\n")
cat("auc_r: この平面で原点から遠いか(0.5 が無作為)。angle: 平均の向き。conc: 向きの揃い方\n\n")
print(PW[, .(name = substr(name,1,34), n, auc_r = round(auc_r,3),
             angle = round(angle), conc = round(conc,3))])

###############################################################################
## 4. 戦略はどの向きを狙っているか
###############################################################################
S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
POOL <- sort(unique(unlist(strat))); ns <- lengths(strat)
cat(sprintf("\n戦略 %d 件 / プール %d\n", length(strat), length(POOL)))

ST <- data.table(target = U$target_id, n = ns,
                 angle = vapply(strat, mean_ang, 0),
                 conc  = vapply(strat, conc, 0),
                 auc_r = vapply(strat, function(ix) auc_of(ru, ix), 0))
fwrite(ST, "component_2_3_sets.csv")

cat("\n================ 戦略の向きの分布 ================\n")
br <- seq(0, 360, length.out = NSECT + 1L)
sect <- function(x) cut(x, br, include.lowest = TRUE, labels = FALSE)
cs <- table(factor(sect(ST$angle), levels = seq_len(NSECT)))
## 比較: プールと母集団から同じ大きさで引く
cb <- table(factor(sect(vapply(ns, function(n) mean_ang(sample(POOL, n)), 0)),
                   levels = seq_len(NSECT)))
cu <- table(factor(sect(vapply(ns, function(n) mean_ang(sample.int(NU, n)), 0)), levels=seq_len(NSECT)))
cat(sprintf("%12s %8s %8s %8s   %s\n", "角度", "戦略", "プール", "母集団", "その扇形に多い経路"))
for (k in seq_len(NSECT)) {
  near <- PW[angle >= br[k] & angle < br[k+1]][order(-auc_r)]
  cat(sprintf("%4.0f-%4.0f   %8d %8d %8d   %s\n", br[k], br[k+1],
              cs[k], cb[k], cu[k],
              if (nrow(near)) paste(head(substr(near$name,1,26),2), collapse=" / ") else ""))
}
cat(sprintf("\n戦略の角度分布の一様性 chi2 p = %s\n",
            format.pval(chisq.test(cs)$p.value)))
cat(sprintf("戦略 vs 母集団無作為の分布差 chi2 p = %s\n",
            format.pval(suppressWarnings(chisq.test(rbind(cs, cu)))$p.value)))

###############################################################################
## 5. 戦略の主方向に何があるか
###############################################################################
kmax <- which.max(cs)
cat(sprintf("\n================ 戦略が最も集まる扇形 %.0f-%.0f 度 ================\n",
            br[kmax], br[kmax+1]))
inx <- which(sect(ST$angle) == kmax)
cat(sprintf("戦略 %d 件。標的の内訳:\n", length(inx)))
print(head(ST[inx][, .N, by=target][order(-N)], 10))
gi2 <- which(sect(deg(a3u, a2u)) == kmax)
cat(sprintf("\nこの扇形にいる注釈遺伝子 %d。所属経路の上位:\n", length(gi2)))
tb <- sort(table(unlist(g2s[strain2b[univ][gi2]])), decreasing = TRUE)
tb <- tb[!(names(tb) %in% NONPATH)]
print(head(data.table(subsystem = names(tb), n = as.integer(tb)), 12))
cat("\nこの扇形で原点から遠い遺伝子(上位20):\n")
o <- gi2[order(ru[gi2], decreasing = TRUE)][1:min(20, length(gi2))]
cat(sprintf("  %s\n", paste(strain[univ][o], collapse = " ")))

fwrite(data.table(strain = strain, b = strain2b, a2 = a2, a3 = a3, r = rr,
                  angle = th, annotated = seq_len(NS) %in% univ),
       "component_2_3_strains.csv")
cat("\ncomponent_2_3_{ions,strains,sets}.csv を書きました。\n")
