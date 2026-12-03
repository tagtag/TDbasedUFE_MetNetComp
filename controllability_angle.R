###############################################################################
## 制御性を角度で測り直す
##
## angles.R で出たこと:
##   戦略の共通方向 314 度。標的 105 はそこから中央値 77.5 度、非標的 814 は
##   99.7 度（Wilcoxon p = 5.4e-5）。90 度以内に入る割合は 63% 対 45%、
##   オッズ比 2.08。FBA がモデルの中で選んだ標的が、実測の欠損応答が到達する
##   向きに偏っている。これは制御性の主張である。
##
## 先の controllability.R は eff(t) = 内積で測っていた。内積は |w_T| に汚染
##   されており（イオン負荷量の大きい標的が誰に対しても高く出る）、それが
##   「標的の主効果」の正体だった。角度では一度も見ていない。やり直す。
##
## 二つ固める:
##   1 用量反応  制御しやすい標的ほど角度が近いか。n_strategy / min_gene /
##               min_production_rate / max_growth_rate と角度距離の相関。
##               二値（標的か否か）を超えて連続量になる。
##   2 交絡      MetNetComp が標的に選べるのは分泌・過剰生産が成り立つ代謝物。
##               区画（_c / _e / _p）を揃えても 20 度のずれが残るか。
##               あわせてイオン数と |w| でも層別する。
##
## 出力: controllability_angle.csv
##
## Rscript controllability_angle.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(17)

BLK <- 500L; MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
deg   <- function(y, x) { a <- atan2(y, x)*180/pi; ifelse(a < 0, a + 360, a) }
cmean <- function(th) deg(mean(sin(th*pi/180)), mean(cos(th*pi/180)))
adiff <- function(a, b) { d <- abs((a - b) %% 360); pmin(d, 360 - d) }
orr   <- function(x, y) {            # x: 論理(標的), y: 論理(90度以内)
  a <- sum(x & y); b <- sum(x & !y); c <- sum(!x & y); d <- sum(!x & !y)
  ft <- fisher.test(matrix(c(a,b,c,d), 2))
  c(ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value) }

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
kegg2ion <- split(KK$row, KK$id); ion2kegg <- split(KK$id, KK$row)
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
S0[, ngene_all := vapply(strsplit(genes_b, " "), length, 0L)]
CTL <- S0[, .(n_strategy = as.double(.N),
              min_gene = as.double(min(ngene_all)),
              med_gene = as.double(median(ngene_all)),
              prod = as.double(median(min_production_rate)),
              grow = as.double(median(max_growth_rate))), by = target_id]
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; U <- U[keepS]

###############################################################################
## 1. 平面
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())
A <- crossprod(H$U1, P); sdi <- apply(P, 1, sd); sdi[sdi <= 0] <- NA_real_
rm(P); invisible(gc())
u2 <- H$U1[,2]/sdi; u3 <- H$U1[,3]/sdi
th <- deg(vapply(strat, function(ix) mean(A[3, ix]), 0),
          vapply(strat, function(ix) mean(A[2, ix]), 0))

## 代謝物の点と標的（定義は met_points.R。angles.R・biplot_core.R と共通、2026-12-04）
## 以前は区画を問わず代謝物を並べ、標的を「MetNetComp がどこかの区画で標的に
## 挙げるもの」としていた。また merge() で行を並べ替えた後にイオンの組を付けて
## いたので、行とイオンの組がずれるおそれがあった。どちらも直した。
source("met_points.R")
PT <- build_points(met2kegg, kegg2ion, u2, u3,
                   used_targets = unique(U$target_id),
                   db_targets   = unique(S0$target_id[grepl("_c$", S0$target_id)]),
                   ion2kegg     = ion2kegg)
inP <- match_strategies(U$target_id, PT)
MU <- cmean(th[inP])
cat(sprintf("戦略の共通方向 %.1f 度（標的が点を持つ戦略 %d 件 / 全 %d 件）\n",
            MU, sum(inP), length(strat)))

nm_of <- function(m) substr(ifelse(m %in% names(met_name), met_name[m], m), 1, 24)
## 畳む前: _c の代謝物ごと（除外した点に属するものは入れない）
M <- copy(attr(PT, "per_met"))[status != "dropped"]
M <- M[, .(met, name = nm_of(met), comp = "c", n_ion, w2, w3, n_cand, angle, r,
           d = adiff(angle, MU), is_target = status == "target", dup_key = ion_key)]
M <- merge(M, CTL, by.x = "met", by.y = "target_id", all.x = TRUE)
fwrite(M, "controllability_angle.csv")
cat(sprintf("_c の代謝物 %d（標的 %d）\n", nrow(M), sum(M$is_target)))

## 畳んだ後: 点ごと（同じイオンの組は 1 つ）
MD <- PT[status != "dropped",
         .(met, name = nm_of(met), comp = "c", n_ion, w2, w3, n_cand, angle, r,
           d = adiff(angle, MU), is_target = status == "target", dup_key = ion_key, mets)]
MD <- merge(MD, CTL, by.x = "met", by.y = "target_id", all.x = TRUE)
cat(sprintf("点 %d（標的 %d / 非標的 %d）\n", nrow(MD), sum(MD$is_target), sum(!MD$is_target)))
fwrite(MD, "controllability_angle_dedup.csv")

###############################################################################
## 2. 標的か否か（交絡を一つずつ揃える）
###############################################################################
for (tag in c("畳む前", "畳んだ後")) {
  W <- if (tag == "畳む前") M else MD
  cat(sprintf("\n========== 標的 vs 非標的（90度以内に入るか）／%s ==========\n", tag))
  cat(sprintf("%-26s %6s %6s %7s %7s %18s %s\n",
              "部分集合","標的","非標的","標的%","非標的%","オッズ比[95%CI]","p"))
  rows <- list(
    list("全体",            W[, rep(TRUE, .N)]),
    list("細胞質 _c のみ",  W$comp == "c"),
    list("|w| 上位半分",    W$r > median(W$r)),
    list("|w| 下位半分",    W$r <= median(W$r)),
    list("イオン数 >= 5",   W$n_ion >= 5),
    list("候補数 <= 5",     W$n_cand <= 5))
  for (z in rows) {
    s <- which(z[[2]]); if (length(s) < 30) next
    x <- W$is_target[s]; y <- W$d[s] < 90
    if (sum(x) < 5 || sum(!x) < 5) next
    o <- orr(x, y)
    cat(sprintf("%-26s %6d %6d %6.0f%% %6.0f%% %7.2f [%.2f, %.2f] %s\n",
                z[[1]], sum(x), sum(!x), 100*mean(y[x]), 100*mean(y[!x]),
                o[1], o[2], o[3], format.pval(o[4], digits=2))) }
  cat("-- 角度距離の中央値 --\n")
  for (z in rows) {
    s <- which(z[[2]]); if (length(s) < 30) next
    x <- W$is_target[s]; if (sum(x) < 5 || sum(!x) < 5) next
    cat(sprintf("%-26s 標的 %5.1f度  非標的 %5.1f度  Wilcoxon p = %s\n", z[[1]],
                median(W$d[s][x]), median(W$d[s][!x]),
                format.pval(wilcox.test(W$d[s][x], W$d[s][!x],
                                        alternative="less")$p.value, digits=2))) }
}

cat("\n-- 標的と非標的は化学的に違うか（交絡の有無）--\n")
for (v in c("n_ion","n_cand","r")) {
  cat(sprintf("  %-8s 標的 %8.3f / 非標的 %8.3f  Wilcoxon p = %s\n", v,
              median(M[[v]][M$is_target]), median(M[[v]][!M$is_target]),
              format.pval(wilcox.test(M[[v]][M$is_target], M[[v]][!M$is_target])$p.value,
                          digits=2))) }
cat("  区画の内訳:\n"); print(dcast(M[, .N, by=.(comp, is_target)], comp ~ is_target, value.var="N"))

###############################################################################
## 3. 用量反応（標的の内側で、制御性が角度を予測するか）
###############################################################################
cat("\n========== 用量反応（標的 105 の内側）==========\n")
TGT <- MD[is_target == TRUE]
cat(sprintf("%-16s %22s %22s\n", "", "単純 Spearman", "n_ion と |w| を統制"))
for (v in c("n_strategy","min_gene","med_gene","prod","grow")) {
  x <- TGT[[v]]; y <- TGT$d
  if (sum(!is.na(x)) < 20) next
  r0 <- suppressWarnings(cor.test(x, y, method="spearman"))
  okk <- stats::complete.cases(x, y, TGT$n_ion, TGT$r)
  rx <- resid(lm(rank(x[okk]) ~ rank(TGT$n_ion[okk]) + rank(TGT$r[okk])))
  ry <- resid(lm(rank(y[okk]) ~ rank(TGT$n_ion[okk]) + rank(TGT$r[okk])))
  r1 <- suppressWarnings(cor.test(rx, ry))
  cat(sprintf("  %-14s rho = %+.3f (p = %-8s)  偏 rho = %+.3f (p = %s)\n", v,
              r0$estimate, format.pval(r0$p.value, digits=2),
              r1$estimate, format.pval(r1$p.value, digits=2))) }
cat("\n  負の rho = 制御しやすい標的ほど角度が近い（距離が小さい）。\n")
cat("  n_strategy と min_gene は向きが逆の指標なので、符号の整合も見ること。\n")

cat("\n-- 角度が近い標的／遠い標的 --\n")
print(head(TGT[order(d), .(met, name, d=round(d), n_ion, n_strategy, min_gene,
                           prod=round(prod,2), grow=round(grow,2))], 12))
print(tail(TGT[order(d), .(met, name, d=round(d), n_ion, n_strategy, min_gene,
                           prod=round(prod,2), grow=round(grow,2))], 8))

cat("\ncontrollability_angle.csv を書きました。\n")
cat("\n区画を揃えても差が残り、かつ用量反応があれば、制御性の主張は固まる。\n")
cat("区画で消えるなら、20度のずれは「どういう分子が標的になりうるか」の反映。\n")
