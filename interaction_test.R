###############################################################################
## 戦略に、標的ごとの情報はあるか（交互作用の検定）
##
## 撤回した二つ:
##   1. consume 仮説 — 当たり 16 件のうち 14 件が touch = 0.00。標的に触れて
##      いない。deoD などを「分解酵素」と読んだのは遺伝子名からの作話だった。
##   2. 候補リスト — 打ち切りなしで残るのは 0/16。打ち切りなし単独の 39 件とも
##      重複ゼロ。表現を変えると別の答えが出る。
##
## 診断:
##   pA_23 が標的ごとに一定だった（dpcoa_c の 6 戦略すべて 0.964、
##   ditp_c の 4 戦略すべて 1.000）。2 成分では score ≈ a2*u2bar + a3*u3bar で、
##   戦略はほぼ全部同じ角度を向いているので、(A') は「この標的は共通方向と
##   揃っているか」を聞いているだけだった。戦略についての問いではない。
##
## 正しい検定:
##   スコア行列 S[i,t] = score(戦略 i のプロファイル, 標的 t のイオン) を
##   681 x 105 で作る。加法モデル（戦略の効き + 標的の乗りやすさ）を外し、
##   残差が自分の標的のセルで正に偏るかを見る。
##     偏る   -> 戦略は自分の標的についての情報を持つ
##     偏らない -> 共通方向と標的の向きだけで全部説明がつく
##
##   帰無は「戦略 -> 標的」の割り当てを入れ替える。入れ子の戦略が効果を
##   膨らませるので、標的単位に畳んだ版も出す。
##
## 出力: interaction_test.csv
##
## Rscript interaction_test.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(10)

NPERM <- 5000L; BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
NI <- nrow(H$U1); NS <- length(strain); NPOS <- H$meta$n_pos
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
met2kegg <- list(); met_name <- c()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
  if (!is.null(mt$name)) met_name[mt$id] <- mt$name }
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(h, unique=TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n)
KK <- rbind(data.table(id=kp$id, row=kp$ion),
            data.table(id=kn$id, row=kn$ion + NPOS))[row <= NI]
kegg2ion <- split(KK$row, KK$id)
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]
ion_of <- function(t) { cs <- met2kegg[[t]]
  if (is.null(cs)) { base <- sub("_[a-z]$", "", t)
    hit <- names(met2kegg)[sub("_[a-z]$", "", names(met2kegg)) == base]
    cs <- unique(unlist(met2kegg[hit])) }
  if (is.null(cs) || !length(cs)) return(integer(0))
  sort(unique(unlist(kegg2ion[cs[cs %in% names(kegg2ion)]]))) }
tgt_ion <- lapply(U$target_id, ion_of)
ok <- lengths(tgt_ion) >= 1L
strat <- strat[ok]; U <- U[ok]
ns <- lengths(strat); NSTR <- length(strat)
TGT <- sort(unique(U$target_id)); NT <- length(TGT)
TI  <- lapply(TGT, ion_of); names(TI) <- TGT
ti  <- match(U$target_id, TGT)
cat(sprintf("戦略 %d / 標的 %d\n", NSTR, NT))

###############################################################################
## 1. プロファイルとスコア行列
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
MM <- matrix(0, NI, NS)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  MM[s:e, ] <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4 }
rm(TT); invisible(gc()); MM <- MM - rowMeans(MM)
MU <- MM[, univ, drop=FALSE]; rm(MM); invisible(gc())
A <- crossprod(H$U1, MU)
sdi <- apply(MU, 1, sd); sdi[sdi <= 0] <- NA_real_
U23 <- H$U1[, 2:3, drop=FALSE]

run <- function(sp) {
  pf <- if (sp == "full") function(ix) rowMeans(MU[, ix, drop=FALSE])
        else              function(ix) as.vector(U23 %*% rowMeans(A[2:3, ix, drop=FALSE]))
  P <- vapply(strat, pf, numeric(NI))                 # NI x NSTR
  ## W: NT x NI の重み行列（標的ごとにイオンを平均）
  SM <- matrix(0, NSTR, NT)
  for (t in seq_len(NT)) { ii <- TI[[t]]
    SM[, t] <- colMeans(P[ii, , drop=FALSE] / sdi[ii], na.rm = TRUE) }

  ## まず、分位が戦略ごとに動いているかを直接見る
  wv <- vapply(seq_len(NT), function(t) { k <- which(ti == t)
    if (length(k) < 2) return(NA_real_); sd(SM[k, t]) }, 0)
  av <- apply(SM, 2, sd)
  cat(sprintf("\n[%s] 自分の標的のスコア: 同一標的の戦略間の SD 中央値 %.4g\n", sp,
              median(wv, na.rm=TRUE)))
  cat(sprintf("        全戦略にわたる SD 中央値 %.4g  （比 %.3f）\n",
              median(av), median(wv, na.rm=TRUE)/median(av)))

  ## 加法モデル（中央値磨き）を外す
  mp <- medpolish(SM, eps = 1e-6, maxiter = 30, trace.iter = FALSE)
  R <- mp$residuals
  own <- R[cbind(seq_len(NSTR), ti)]
  stat <- median(own)
  ## 帰無: 戦略 -> 標的 の割り当てを入れ替え
  nullv <- replicate(NPERM, median(R[cbind(seq_len(NSTR), sample(ti))]))
  p1 <- (1 + sum(nullv >= stat)) / (NPERM + 1)
  ## 標的単位（入れ子の戦略を畳む）
  ot <- vapply(seq_len(NT), function(t) { k <- which(ti == t)
    if (!length(k)) NA_real_ else mean(R[cbind(k, rep(t, length(k)))]) }, 0)
  st2 <- median(ot, na.rm = TRUE)
  nullt <- replicate(NPERM, { pm <- sample(ti)
    median(vapply(seq_len(NT), function(t) { k <- which(pm == t)
      if (!length(k)) NA_real_ else mean(R[cbind(k, rep(t, length(k)))]) }, 0), na.rm=TRUE) })
  p2 <- (1 + sum(nullt >= st2)) / (NPERM + 1)

  cat(sprintf("        残差（自分の標的）中央値 %+.4g   帰無 %+.4g   p = %.4f\n",
              stat, median(nullv), p1))
  cat(sprintf("        標的単位            中央値 %+.4g   帰無 %+.4g   p = %.4f\n",
              st2, median(nullt), p2))
  cat(sprintf("        正の残差の割合 %.1f%%（帰無 %.1f%%）\n",
              100*mean(own > 0), 100*mean(nullv > 0)))
  data.table(space=sp, target=TGT[ti], n_gene=ns, own_resid=own,
             target_effect=mp$col[ti], strategy_effect=mp$row)
}

RES <- rbindlist(lapply(c("full","c23"), run))
fwrite(RES, "interaction_test.csv")

cat("\n========== 標的の効き（加法モデルの列効果）上位・下位 ==========\n")
for (sp in unique(RES$space)) {
  R <- unique(RES[space==sp, .(target, target_effect)])[order(-target_effect)]
  R[, name := substr(ifelse(target %in% names(met_name), met_name[target], target), 1, 26)]
  cat(sprintf("\n-- %s 上位8 --\n", sp)); print(head(R[, .(target, name, eff=round(target_effect,4))], 8))
  cat("-- 下位5 --\n"); print(tail(R[, .(target, name, eff=round(target_effect,4))], 5))
}

cat("\ninteraction_test.csv を書きました。\n")
cat("\n読み方:\n")
cat("  同一標的の戦略間 SD が全体 SD に比べて極端に小さいなら、スコアは\n")
cat("  標的だけで決まっており、戦略に情報はない。\n")
cat("  残差の検定が有意でないなら、共通方向 + 標的の向き で全部説明がつく。\n")
cat("  その場合、個別の戦略を名指しすることはこのデータではできない。\n")
