###############################################################################
## イオンの重複がまとまりを作っていないか（threats.md の #12）
##
## 交絡:
##   1 つの化合物は複数のイオンとして現れる。同位体、付加物、フラグメント。
##   重複したイオンは同じ方向を重複して数えるので、まとまり coh を上げる
##   向きに働く。考察に「2,472 化合物のうち 1,070（43.3%）が同じイオン組を
##   共有する」と書いたのはこの話で、対照は作っていなかった。
##
## なぜ注釈を使わないか:
##   KEGG の注釈で「同じ化合物のイオン」を定義しようとすると、1 つのイオンが
##   複数の化合物に対応する曖昧さに引っかかる。43.3% という数字自体が
##   その曖昧さの大きさである。注釈に頼らず、イオンどうしの相関で冗長性を
##   定義する。
##
## 対照:
##   相関の高いイオン群から 1 本ずつ代表を選び、残りを捨てて同じ計算をする。
##   アイソザイム群を代表 1 個に畳んだ collapse_isozymes.R と同じ論法。
##   代表の選び方で結果が変わるので、選び方を変えて繰り返す。
##     畳んでも分位が下がらない -> 重複はまとまりを作っていない
##     大きく下がる             -> まとまりの一部はイオンの重複
##
##   ただし、イオンを捨てれば重複と関係なく情報が減るので分位は下がる。
##   下がったのが「重複を取り除いたから」か「本数が減ったから」かを
##   切り分けるため、同数のイオンを無作為に落とす対照を並べて置く。
##   アイソザイムのときに collapse_controls.R で置いたのと同じ対照である。
##     畳んだ場合の低下 > 無作為に落とした場合の低下 -> 重複が効いている
##     二つが同じ                                     -> 本数が減っただけ
##
## 並列:
##   京大化研の SMALL キューは 1 ジョブ最大 12 コア、ユーザ合計 96 コア
##   （https://www.scl.kyoto-u.ac.jp/Attention/batch_sys.html）。
##   繰り返しを 8 本のジョブに分け、各ジョブで 12 並列にして 96 並列にする。
##   ジョブは環境変数 SHARD（1..NSHARD）で自分の担当を知る。
##
## 出力: ion_collapse_<shard>.csv
##   あとで ion_collapse_merge.R が 1 本にまとめる。
##
## 環境変数:
##   SHARD   このジョブの番号（1 から NSHARD）
##   NSHARD  ジョブの本数（既定 8）
##   NREP    繰り返しの総数（既定 96）
##   NCORE   1 ジョブあたりの並列数（既定 12）
##
## Rscript ion_collapse.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)
                                library(parallel)})

SHARD  <- as.integer(Sys.getenv("SHARD",  "1"))
NSHARD <- as.integer(Sys.getenv("NSHARD", "8"))
NREP   <- as.integer(Sys.getenv("NREP",   "96"))
NCORE  <- as.integer(Sys.getenv("NCORE",  "12"))
if (is.na(SHARD) || SHARD < 1 || SHARD > NSHARD) stop("SHARD が不正です。")
set.seed(1000 + SHARD)

R1 <- 1000L; BLK <- 500L; MINN <- 5L
THRS <- as.numeric(strsplit(Sys.getenv("THRS", "0.9,0.7"), ",")[[1]])
cat(sprintf("shard %d / %d, 繰り返し総数 %d, 並列 %d, しきい値 %s\n",
            SHARD, NSHARD, NREP, NCORE, paste(THRS, collapse = ", ")))
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. 材料（norm_matched.R と同じ選択）
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; NI <- nrow(H$U1)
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
  if (is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    if (!is.null(sub) && nzchar(sub)) g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot); NU <- length(univ); loc <- setNames(seq_len(NU), strain[univ])
ub <- strain2b[univ]

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gbl <- strsplit(S0$genes_b, " ")
measured_b <- unique(ub); b2strain <- setNames(strain[univ], ub)
S0[, okk := vapply(gbl, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gbl, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
keepS <- vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)
strat <- strat[keepS]; ns <- lengths(strat); sizes <- sort(unique(ns))
cat(sprintf("母集団 %d / 戦略 %d 件 / イオン %d 本\n", NU, length(strat), NI))

###############################################################################
## 1. プロファイルとイオンどうしの相関
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
Td <- readRDS("tensor_all.rds"); TT <- Td$T; rm(Td); invisible(gc())
P <- matrix(0, NI, NU)
for (s in seq(1L, NI, by = BLK)) { e <- min(s + BLK - 1L, NI)
  blk <- (TT[s:e,1,] + TT[s:e,2,] + TT[s:e,3,] + TT[s:e,4,]) / 4
  P[s:e, ] <- blk[, univ, drop=FALSE] - rowMeans(blk) }
rm(TT); invisible(gc())

cat("イオン間の相関を計算中...\n")
Pz <- P - rowMeans(P)
sdv <- sqrt(rowSums(Pz^2)); sdv[sdv == 0] <- 1
Pz <- Pz / sdv
CORR <- tcrossprod(Pz)        # NI x NI。対角は 1
rm(Pz); invisible(gc())
cat(sprintf("相関行列 %d x %d (%.1f GB)\n", nrow(CORR), ncol(CORR),
            as.numeric(object.size(CORR))/2^30))

###############################################################################
## 2. 代表の選び方を 1 つ作る
###############################################################################
## 無作為な順にイオンを見て、まだどの代表にも吸収されていないものを代表に
## 立て、相関が THR 以上のイオンをその代表に吸収させる。順を変えると
## 代表の顔ぶれが変わるので、繰り返しのたびに引き直す。
pick_reps <- function(thr) {
  taken <- logical(NI); keep <- integer(0)
  for (i in sample.int(NI)) {
    if (taken[i]) next
    keep <- c(keep, i)
    taken[abs(CORR[i, ]) >= thr] <- TRUE }
  keep }

###############################################################################
## 3. 1 回ぶんの計算
###############################################################################
## イオンの部分集合 sel について、戦略の分位の中央値を出す。
score <- function(sel, sp) {
  Y <- if (sp == "c23") crossprod(H$U1[sel, 2:3, drop=FALSE], P[sel, , drop=FALSE])
       else P[sel, , drop=FALSE]
  G <- crossprod(Y); dg <- diag(G)
  coh <- function(ix) { n <- length(ix); sum(G[ix,ix]) / (n * sum(dg[ix])) }
  ncl <- list()
  for (n in sizes) { v <- numeric(R1)
    for (k in seq_len(R1)) v[k] <- coh(sample.int(NU, n))
    ncl[[as.character(n)]] <- v }
  pct <- vapply(strat, function(ix)
    mean(ncl[[as.character(length(ix))]] < coh(ix)), 0)
  c(med = median(pct), frac = mean(pct > 0.5)) }

one_rep <- function(r) {
  out <- list()
  for (thr in THRS) {
    sel <- pick_reps(thr)
    ## 同数を無作為に落とした対照。畳んだ場合と本数を揃える。
    rnd <- sample.int(NI, length(sel))
    for (sp in c("c23", "full")) {
      a <- score(sel, sp); b <- score(rnd, sp)
      out[[length(out)+1L]] <- data.table(shard = SHARD, rep = r, thr = thr,
        space = sp, n_ions = length(sel),
        med_collapsed = unname(a["med"]), med_random = unname(b["med"]),
        net = unname(a["med"] - b["med"]),
        frac_collapsed = unname(a["frac"]), frac_random = unname(b["frac"])) } }
  rbindlist(out) }

mine <- seq.int(SHARD, NREP, by = NSHARD)
cat(sprintf("このジョブが担当する繰り返し: %s\n", paste(mine, collapse = ", ")))
res <- mclapply(mine, one_rep, mc.cores = NCORE, mc.preschedule = FALSE)
bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), TRUE)
if (any(bad)) stop(sprintf("繰り返し %s が失敗しました。",
                           paste(mine[bad], collapse = ", ")))
R <- rbindlist(res)
f <- sprintf("ion_collapse_%d.csv", SHARD)
fwrite(R, f)

for (thr in THRS) {
  cat(sprintf("\n== しきい値 %.2f ==\n", thr))
  cat(sprintf("  残したイオン: 中央値 %d / %d 本（%.1f%%）\n",
              as.integer(median(R[thr == get("thr"), n_ions])), NI,
              100*median(R[thr == get("thr"), n_ions])/NI))
  for (sp in c("c23", "full")) {
    E <- R[thr == get("thr") & space == sp]
    cat(sprintf("  %-5s 畳んだ場合 %.3f / 同数を無作為に落とした場合 %.3f / 差 %+.3f\n",
                sp, median(E$med_collapsed), median(E$med_random),
                median(E$net))) } }
cat(sprintf("\n%s を書きました。\n", f))
cat("畳まない場合の分位は c23 0.965 / full 0.906。\n")
cat("差（畳んだ場合 - 無作為）が 0 付近なら、低下は本数が減ったためであり、\n")
cat("イオンの重複はまとまりを作っていない。\n")
