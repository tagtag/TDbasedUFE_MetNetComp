###############################################################################
## iML1515 のアイソザイム構成と、戦略の展開倍率の上界
##
## 背景:
##   MetNetComp の戦略ファイルは (A or B) and (C or D) の形を持ち、意味は
##     (¬A ∨ ¬B) ∧ (¬C ∨ ¬D)
##   すなわち「各 OR 群から最低一つ消す」である。最小集合は各群からちょうど
##   一つ選んだものなので、変種の数は群の大きさの積になる。
##
##   手元の iML1515_all_minimal_strategies.csv の genes_b は平坦なリストで、
##   各群から一つ選んだ代表が一件だけ載っていると考えられる。
##
## このスクリプトで確定すること（モデルのみ。MetNetComp 不要）:
##   A. iML1515 の GPR の形の内訳と、OR 群の大きさの分布
##   B. 遺伝子ごとの代替数（アイソザイムが何個あるか）
##   C. 測定済み遺伝子・戦略プール 245・母集団 1,338 での代替の有無
##
## 近似にとどまること（戦略ファイルが要る）:
##   D. 戦略ごとの展開倍率。一つの遺伝子は複数の反応に現れるため、
##      「その戦略がどの反応を止めるためにその遺伝子を入れたか」はモデル側から
##      一意に決まらない。ここで出すのは上界である。
##      上界: 各遺伝子 g について、g が属する OR 群の最大の大きさ a(g) を取り、
##            戦略の変種数 <= prod_g a(g) とする。
##      あわせて、代替が Keio で測定済みのものに限った版も出す（実効的な増加分）。
##
## 出力: isozyme_census_reactions.csv / isozyme_census_genes.csv /
##       isozyme_census_strategies.csv
##
## Rscript isozyme_census.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 0. GPR の構文解析（再帰下降）
##    expr := term ('or' term)* ;  term := factor ('and' factor)* ;
##    factor := gene | '(' expr ')'
###############################################################################
tokenize <- function(s) {
  s <- gsub("\\(", " ( ", s); s <- gsub("\\)", " ) ", s)
  t <- strsplit(trimws(s), "\\s+")[[1]]
  t[nzchar(t)] }

parse_gpr <- function(tok) {
  i <- 1L
  peek <- function() if (i <= length(tok)) tok[i] else NA_character_
  eat  <- function() { x <- tok[i]; i <<- i + 1L; x }
  p_expr <- function() {
    kids <- list(p_term())
    while (!is.na(peek()) && tolower(peek()) == "or") { eat(); kids <- c(kids, list(p_term())) }
    if (length(kids) == 1L) kids[[1]] else list(op = "or", kids = kids) }
  p_term <- function() {
    kids <- list(p_factor())
    while (!is.na(peek()) && tolower(peek()) == "and") { eat(); kids <- c(kids, list(p_factor())) }
    if (length(kids) == 1L) kids[[1]] else list(op = "and", kids = kids) }
  p_factor <- function() {
    x <- peek()
    if (is.na(x)) return(list(op = "leaf", gene = NA_character_))
    if (x == "(") { eat(); e <- p_expr()
      if (!is.na(peek()) && peek() == ")") eat()
      return(e) }
    list(op = "leaf", gene = eat()) }
  tryCatch(p_expr(), error = function(e) NULL) }

is_leaf     <- function(n) !is.null(n) && n$op == "leaf"
leaves_of   <- function(n) if (is_leaf(n)) n$gene else unlist(lapply(n$kids, leaves_of))
all_leaves  <- function(n) !is.null(n$kids) && all(vapply(n$kids, is_leaf, TRUE))

## 反応の GPR を「形」と「OR 群のリスト」に落とす
analyze <- function(n) {
  if (is.null(n)) return(list(shape = "parse_error", groups = list()))
  if (is_leaf(n)) return(list(shape = "single", groups = list(n$gene)))
  if (n$op == "or") {
    if (all_leaves(n)) return(list(shape = "or_only", groups = list(leaves_of(n))))
    return(list(shape = "other", groups = list())) }
  ## n$op == "and"
  if (all_leaves(n))
    return(list(shape = "and_only", groups = lapply(n$kids, function(k) k$gene)))
  ok <- vapply(n$kids, function(k) is_leaf(k) || (k$op == "or" && all_leaves(k)), TRUE)
  if (all(ok)) {
    g <- lapply(n$kids, function(k) if (is_leaf(k)) k$gene else leaves_of(k))
    return(list(shape = "cnf", groups = g)) }
  list(shape = "other", groups = list()) }

###############################################################################
## 1. モデルを読む
###############################################################################
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
RX <- list()
for (rx in mod$reactions) {
  rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(trimws(rule))) next
  a <- analyze(parse_gpr(tokenize(rule)))
  RX[[length(RX)+1L]] <- list(id = rx$id, rule = rule, shape = a$shape,
                              groups = a$groups,
                              ngene = length(unique(unlist(a$groups))),
                              subsystem = if (is.null(rx$subsystem)) "" else rx$subsystem) }
cat(sprintf("GPR を持つ反応 %d\n", length(RX)))

RXT <- rbindlist(lapply(RX, function(r) data.table(
  id = r$id, shape = r$shape, n_gene = r$ngene, n_group = length(r$groups),
  max_group = if (length(r$groups)) max(lengths(r$groups)) else 0L,
  subsystem = r$subsystem, rule = r$rule)))
fwrite(RXT, "isozyme_census_reactions.csv")

cat("\n========== A. GPR の形の内訳 ==========\n")
sh <- RXT[, .N, by = shape][order(-N)]
for (i in seq_len(nrow(sh)))
  cat(sprintf("  %-12s %5d  (%.1f%%)\n", sh$shape[i], sh$N[i], 100*sh$N[i]/nrow(RXT)))
if (RXT[shape == "other", .N] > 0) {
  cat("\n  「other」の例（入れ子が深く、単純な AND-of-OR に落ちないもの）:\n")
  for (r in head(RXT[shape == "other", rule], 3)) cat(sprintf("    %s\n", substr(r, 1, 100))) }

cat("\n========== OR 群の大きさの分布 ==========\n")
GR <- unlist(lapply(RX, function(r) lengths(r$groups)))
tb <- table(GR)
for (k in names(tb)) cat(sprintf("  大きさ %-3s : %5d 群\n", k, tb[[k]]))
cat(sprintf("  OR 群の総数 %d、うち 2 個以上 %d (%.1f%%)\n",
            length(GR), sum(GR >= 2), 100*mean(GR >= 2)))

###############################################################################
## 2. 遺伝子ごとの代替数
###############################################################################
alt <- list()                                  # gene -> 代替候補の和集合
best <- c()                                    # gene -> 最大の群の大きさ
for (r in RX) for (g in r$groups) {
  for (x in g) {
    alt[[x]] <- unique(c(alt[[x]], g))
    best[x]  <- max(best[x], length(g), na.rm = TRUE) } }
GN <- data.table(gene = names(best), max_group = as.integer(best[names(best)]),
                 n_alt_total = vapply(names(best), function(x) length(alt[[x]]), 0L))
cat(sprintf("\n========== B. 遺伝子ごとの代替 ==========\n"))
cat(sprintf("GPR に現れる遺伝子 %d\n", nrow(GN)))
cat(sprintf("  代替なし（最大群が 1）        %5d (%.1f%%)\n",
            GN[max_group == 1, .N], 100*GN[max_group == 1, .N]/nrow(GN)))
cat(sprintf("  代替あり（最大群が 2 以上）  %5d (%.1f%%)\n",
            GN[max_group >= 2, .N], 100*GN[max_group >= 2, .N]/nrow(GN)))
cat("  最大群の大きさの分布:\n")
tb2 <- GN[, .N, by = max_group][order(max_group)]
for (i in seq_len(nrow(tb2))) cat(sprintf("    %2d : %5d\n", tb2$max_group[i], tb2$N[i]))

###############################################################################
## 3. 測定済み遺伝子・プール・母集団での代替
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
measured_b <- unique(strain2b[!is.na(strain2b)])
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ_b <- unique(strain2b[annot])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
b2strain <- setNames(strain[annot], strain2b[annot])
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sb <- lapply(strsplit(U$genes_b, " "), unique)
keep <- vapply(sb, function(v) length(v) >= MINN && all(v %in% univ_b), TRUE)
sb <- sb[keep]; U <- U[keep]
POOL_b <- unique(unlist(sb))
cat(sprintf("\n========== C. 測定とプール ==========\n"))
cat(sprintf("戦略 %d / プール %d 遺伝子 / 母集団 %d 遺伝子\n",
            length(sb), length(POOL_b), length(univ_b)))
for (z in list(list("測定済み", measured_b), list("母集団", univ_b), list("プール", POOL_b))) {
  v <- GN[gene %in% z[[2]]]
  cat(sprintf("  %-8s %5d 遺伝子中、代替あり %4d (%.1f%%)\n",
              z[[1]], nrow(v), v[max_group >= 2, .N], 100*v[max_group >= 2, .N]/nrow(v))) }

## 代替のうち測定済みのものだけ数える
alt_meas <- vapply(names(alt), function(x) sum(alt[[x]] %in% measured_b), 0L)
GN[, n_alt_measured := alt_meas[gene]]
fwrite(GN, "isozyme_census_genes.csv")
cat(sprintf("\n代替ありの遺伝子のうち、代替も測定済みなのは %d\n",
            GN[max_group >= 2 & n_alt_measured >= 2, .N]))

###############################################################################
## 4. D. 戦略ごとの展開倍率（上界）
###############################################################################
a_of  <- function(g) { v <- GN[gene == g, max_group]; if (length(v)) v[1] else 1L }
am_of <- function(g) { v <- GN[gene == g, n_alt_measured]; if (length(v)) max(1L, v[1]) else 1L }
amap  <- setNames(GN$max_group, GN$gene); amap[is.na(amap)] <- 1L
mmap  <- setNames(pmax(1L, GN$n_alt_measured), GN$gene)

EX <- data.table(
  target = U$target_id, n_gene = lengths(sb),
  n_with_alt = vapply(sb, function(v) sum(amap[v] >= 2, na.rm = TRUE), 0L),
  log10_upper = vapply(sb, function(v) sum(log10(pmax(1, amap[v])), na.rm = TRUE), 0),
  log10_upper_meas = vapply(sb, function(v) sum(log10(pmax(1, mmap[v])), na.rm = TRUE), 0))
fwrite(EX, "isozyme_census_strategies.csv")

cat("\n========== D. 戦略の展開倍率（上界。戦略ファイルで要確定）==========\n")
cat(sprintf("代替を持つ遺伝子の数（戦略あたり）: 中央値 %.0f / 最大 %d（遺伝子数の中央値 %.0f）\n",
            median(EX$n_with_alt), max(EX$n_with_alt), median(EX$n_gene)))
q <- quantile(EX$log10_upper, c(0, .25, .5, .75, 1))
cat("変種数の上界（log10）:\n")
cat(sprintf("  最小 %.1f / 下四分 %.1f / 中央 %.1f / 上四分 %.1f / 最大 %.1f\n",
            q[1], q[2], q[3], q[4], q[5]))
cat(sprintf("  中央値を実数に直すと約 10^%.1f = %s 通り\n", q[3],
            format(10^q[3], big.mark = ",", scientific = FALSE)))
qm <- quantile(EX$log10_upper_meas, c(.25, .5, .75))
cat("測定済みの代替だけに限った上界（log10）:\n")
cat(sprintf("  下四分 %.1f / 中央 %.1f / 上四分 %.1f（約 %s 通り）\n",
            qm[1], qm[2], qm[3], format(10^qm[2], big.mark = ",", scientific = FALSE)))
cat(sprintf("\n全戦略の合計（上界、log10）: %.1f\n", log10(sum(10^EX$log10_upper))))

cat("\n========== 註 ==========\n")
cat("D は上界である。一つの遺伝子は複数の反応に現れるため、その戦略がどの反応を\n")
cat("止めるためにその遺伝子を入れたかはモデル側から一意に決まらない。ここでは\n")
cat("各遺伝子が属する OR 群のうち最大のものを採っているので、実際の群がより\n")
cat("小さければ倍率は下がる。確定値は MetNetComp の戦略ファイルが要る。\n")
cat("\nisozyme_census_{reactions,genes,strategies}.csv を書きました。\n")
