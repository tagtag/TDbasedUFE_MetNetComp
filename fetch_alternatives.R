###############################################################################
## MetNetComp の「等価な遺伝子」を取得し、戦略の展開倍率を確定する
##
## 分かったこと:
##   代替遺伝子の情報は戦略ページ本体ではなく専用ファイルにある。
##     https://metnetcomp.github.io/database1/alternativeGenes/
##       alternative_genes&iML1515&<標的>&<ID>&minimal.html
##   ID を変えても内容は同じなので、実質は標的ごと（443 件）。
##
##   書式は「戦略に載っている遺伝子 : その置き換え候補」:
##     b2868: b2867 b2866
##     b0114: b0115
##
##   中身はアイソザイム（OR 群）ではなく複合体のサブユニット（AND 群）である。
##     b0114/b0115 = aceE/aceF（ピルビン酸デヒドロゲナーゼ E1/E2）
##     b2866/b2867/b2868 = xdhA/xdhB/xdhC（キサンチンデヒドロゲナーゼ）
##   複合体はどれか一つ消せば反応が止まるので、欠損の効果として等価になる。
##   アイソザイムは全部消さないと止まらないので、戦略の遺伝子リストに全員載る。
##
##   したがって展開に効くのは AND 群であり、変種数は
##     prod_{群 g} |g|
##   となる（各群からちょうど一つ選ぶ）。
##
## 出力:
##   metnetcomp/alt/*.html            取得した生ファイル
##   alternatives.csv                 標的 x 群 の一覧
##   expansion.csv                    戦略ごとの変種数
##
## Rscript fetch_alternatives.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

SLEEP <- 0.3          # GitHub Pages への礼儀
MINN  <- 5L
BASE  <- "https://metnetcomp.github.io/database1/alternativeGenes/alternative_genes&iML1515&%s&1&minimal.html"
ALTDIR <- file.path("metnetcomp", "alt")
dir.create(ALTDIR, showWarnings = FALSE, recursive = TRUE)
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 1. 取得
###############################################################################
S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
TGT <- sort(unique(S0$target_id))
cat(sprintf("標的 %d 件\n", length(TGT)))

ok <- fail <- 0L
for (t in TGT) {
  dest <- file.path(ALTDIR, sprintf("%s.html", gsub("[^A-Za-z0-9_]", "-", t)))
  if (file.exists(dest) && file.info(dest)$size > 200) { ok <- ok + 1L; next }
  st <- tryCatch({ download.file(sprintf(BASE, t), dest, quiet = TRUE, mode = "wb"); 0L },
                 error = function(e) 1L, warning = function(w) 1L)
  if (st == 0L && file.exists(dest) && file.info(dest)$size > 200) ok <- ok + 1L
  else { fail <- fail + 1L; cat(sprintf("  取得できず: %s\n", t)) }
  Sys.sleep(SLEEP)
}
cat(sprintf("取得 %d / 失敗 %d\n", ok, fail))

###############################################################################
## 2. 解析
###############################################################################
parse_alt <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- gsub("<[^>]*>", "", x)                       # タグを落とす
  x <- trimws(gsub("&nbsp;?", " ", x))
  x <- x[grepl("^b[0-9]{4}\\s*:", x)]
  if (!length(x)) return(NULL)
  lapply(x, function(ln) {
    p <- strsplit(ln, ":")[[1]]
    key <- trimws(p[1])
    alts <- unlist(regmatches(p[2], gregexpr("b[0-9]{4}", p[2])))
    unique(c(key, alts)) }) }

GRP <- list(); nline <- 0L
for (t in TGT) {
  dest <- file.path(ALTDIR, sprintf("%s.html", gsub("[^A-Za-z0-9_]", "-", t)))
  if (!file.exists(dest)) next
  g <- parse_alt(dest); if (is.null(g)) next
  ## 註: data.table() の 'key=' は予約引数（キー設定）なので列名に使えない
  for (v in g) { nline <- nline + 1L
    GRP[[length(GRP)+1L]] <- data.table(target_id = t, key_gene = v[1],
                                        members = paste(v, collapse = " "),
                                        size = length(v)) } }
AL <- rbindlist(GRP)
fwrite(AL, "alternatives.csv")
cat(sprintf("\n等価群を持つ標的 %d / %d、群の総数 %d\n",
            uniqueN(AL$target_id), length(TGT), nrow(AL)))
cat("群の大きさの分布:\n"); print(AL[, .N, by = size][order(size)])
cat("\n最も頻出する群（上位10）:\n")
print(head(AL[, .N, by = members][order(-N)], 10))

###############################################################################
## 3. 展開倍率
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]; measured_b <- unique(strain2b[!is.na(strain2b)])

grp_of <- split(lapply(seq_len(nrow(AL)), function(i) strsplit(AL$members[i], " ")[[1]]),
                AL$target_id)

expand_one <- function(genes, t) {
  gs <- grp_of[[t]]
  if (is.null(gs)) return(c(1, 1, 0, 0))
  f <- fm <- 1; nused <- nbad <- 0
  for (g in gs) {
    hit <- intersect(g, genes)
    if (!length(hit)) next
    if (length(hit) > 1) { nbad <- nbad + 1; next }     # 同一群から二つ：想定外
    nused <- nused + 1
    f  <- f  * length(g)
    fm <- fm * max(1L, sum(g %in% measured_b)) }
  c(f, fm, nused, nbad) }

S0[, gl := strsplit(genes_b, " ")]
EX <- S0[, {
  r <- mapply(function(gg, tt) expand_one(gg, tt), gl, target_id)
  .(target_id = target_id, strategy_id = strategy_id,
    deletion_size = deletion_size,
    variants = r[1,], variants_measured = r[2,],
    n_group_used = r[3,], n_conflict = r[4,]) }]
fwrite(EX, "expansion.csv")

cat("\n========== 全 26,792 戦略の展開 ==========\n")
cat(sprintf("変種を持つ戦略（倍率 > 1）: %d (%.1f%%)\n",
            EX[variants > 1, .N], 100*mean(EX$variants > 1)))
cat(sprintf("倍率の分布: 中央値 %.0f / 平均 %.1f / 最大 %.0f\n",
            median(EX$variants), mean(EX$variants), max(EX$variants)))
print(EX[, .N, by = variants][order(variants)][1:min(12, .N)])
cat(sprintf("\n全戦略の合計変種数: %s（元の %s から %.2f 倍）\n",
            format(sum(EX$variants), big.mark = ","),
            format(nrow(EX), big.mark = ","), sum(EX$variants)/nrow(EX)))
if (EX[n_conflict > 0, .N] > 0)
  cat(sprintf("※ 同一群から二つ以上を含む戦略が %d 件あった（要確認）\n",
              EX[n_conflict > 0, .N]))

###############################################################################
## 4. 解析対象（_c 標的、全遺伝子測定済み、重複排除）での展開
###############################################################################
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
b2strain <- setNames(strain[annot], strain2b[annot])
S0[, okk := vapply(gl, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gl, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
U <- U[deletion_size >= MINN]
cat(sprintf("\n========== 解析対象（_c・測定済み・重複排除）==========\n"))
ukey <- paste(U$target_id, U$strategy_id)
EUU <- EX[paste(target_id, strategy_id) %in% ukey]
cat(sprintf("戦略 %d 件\n", nrow(EUU)))
cat(sprintf("変種を持つもの: %d (%.0f%%)\n", EUU[variants > 1, .N],
            100*mean(EUU$variants > 1)))
cat(sprintf("倍率: 中央値 %.0f / 最大 %.0f / 合計 %s\n",
            median(EUU$variants), max(EUU$variants),
            format(sum(EUU$variants), big.mark = ",")))
cat(sprintf("測定済みの代替に限った倍率: 中央値 %.0f / 合計 %s\n",
            median(EUU$variants_measured),
            format(sum(EUU$variants_measured), big.mark = ",")))

###############################################################################
## 5. 代表の選ばれ方（aceE / aceF の確認）
###############################################################################
cat("\n========== 代表の選ばれ方 ==========\n")
POOL_b <- unique(unlist(U$gl))
cat(sprintf("プール %d 遺伝子\n", length(POOL_b)))
chk <- unique(AL$members)
cnt <- data.table(members = chk,
                  n_in_pool = vapply(chk, function(m)
                    sum(strsplit(m, " ")[[1]] %in% POOL_b), 0L),
                  size = vapply(chk, function(m) length(strsplit(m," ")[[1]]), 0L))
cat("群のメンバーのうちプールに入っている数の分布:\n")
print(cnt[, .N, by = .(size, n_in_pool)][order(size, n_in_pool)])
cat("\nプールに 2 つ以上入っている群（代表が一つという読みへの反例）:\n")
print(head(cnt[n_in_pool >= 2], 10))
cat(sprintf("\naceE (b0114) はプールに %s / aceF (b0115) は %s\n",
            ifelse("b0114" %in% POOL_b, "ある", "ない"),
            ifelse("b0115" %in% POOL_b, "ある", "ない")))

cat("\nalternatives.csv / expansion.csv を書きました。\n")
