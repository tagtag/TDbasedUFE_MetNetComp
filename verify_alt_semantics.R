###############################################################################
## MetNetComp の alternativeGenes は AND 群か OR 群か
##
## 田村先生のご指摘:
##   GPR ルールは「反応が止まる条件」ではなく「反応が起こる条件」を書いている。
##   したがって A or B はアイソザイムである。
##
## これはそのとおりで、本解析もその意味で使っている。争点は解釈ではなく、
## 欠損戦略に移るときの否定の一段にある。
##
##   A and B  (複合体)     止めるには not(A and B) = (not A) or (not B)
##                         -> どちらか一方を消せば止まる -> 入れ替え可能
##   A or B   (アイソザイム) 止めるには not(A or B)  = (not A) and (not B)
##                         -> 両方消さないと止まらない -> 必ず揃って載る
##
## よって alternativeGenes に出られるのは AND 群だけ、というのが私の主張。
## 議論ではなく GPR 文字列から直接確かめる。
##
## 判定法（仮定を置かない）:
##   GPR をブール式として構文解析し、遺伝子 g だけを FALSE にして評価する。
##     FALSE になる -> g 単独で反応が止まる -> その反応にとって g は必須(AND的)
##   群の全メンバーが単独で止めるなら AND 群(複合体)。
##   誰も単独では止めないが全員消すと止まるなら OR 群(アイソザイム)。
##
## 併せて、決定的な状況証拠も数える:
##   アイソザイムなら戦略に揃って載るはず。同一群から 2 つ以上を含む戦略が
##   何件あるかを数える。0 件なら入れ替え候補として扱われている。
##
## 出力: alt_semantics.csv
##
## Rscript verify_alt_semantics.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
if (!file.exists("alternatives.csv"))
  stop("alternatives.csv がありません。fetch_alternatives.R を先に。")

###############################################################################
## 1. GPR の構文解析と評価
###############################################################################
tokz <- function(s) { s <- gsub("\\(", " ( ", s); s <- gsub("\\)", " ) ", s)
  t <- strsplit(trimws(s), "[[:space:]]+")[[1]]; t[nzchar(t)] }

parse_gpr <- function(s) {
  tk <- tokz(s); i <- 1L
  peek <- function() if (i <= length(tk)) tk[i] else NA_character_
  eat  <- function() { v <- tk[i]; i <<- i + 1L; v }
  p_atom <- function() {
    if (!is.na(peek()) && peek() == "(") { eat(); v <- p_expr()
      if (!is.na(peek()) && peek() == ")") eat(); v }
    else eat() }
  p_term <- function() { kids <- list(p_atom())
    while (!is.na(peek()) && tolower(peek()) == "and") { eat(); kids <- c(kids, list(p_atom())) }
    if (length(kids) == 1L) kids[[1]] else list(op = "and", kids = kids) }
  p_expr <- function() { kids <- list(p_term())
    while (!is.na(peek()) && tolower(peek()) == "or") { eat(); kids <- c(kids, list(p_term())) }
    if (length(kids) == 1L) kids[[1]] else list(op = "or", kids = kids) }
  if (!length(tk)) return(NULL)
  p_expr() }

## 欠損集合 del のもとで反応が起こるか
ev <- function(nd, del) {
  if (is.null(nd)) return(NA)
  if (is.character(nd)) return(!(nd %in% del))
  v <- vapply(nd$kids, ev, TRUE, del = del)
  if (nd$op == "and") all(v) else any(v) }

###############################################################################
## 2. 材料
###############################################################################
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
RX <- list()
for (rx in mod$reactions) {
  ru <- rx$gene_reaction_rule
  if (is.null(ru) || !nzchar(trimws(ru))) next
  gs <- unique(unlist(regmatches(ru, gregexpr("b[0-9]{4}", ru))))
  RX[[length(RX)+1L]] <- list(id = rx$id, rule = ru, genes = gs,
                              ast = parse_gpr(ru)) }
cat(sprintf("GPR を持つ反応 %d\n", length(RX)))

gi <- fread(grab("gene_info.csv"))
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- b2name[b]; ifelse(is.na(v) | !nzchar(v), b, v) }

## 構文解析の健全性確認: 全遺伝子ありで TRUE、全遺伝子なしで FALSE になるか
chk <- vapply(RX, function(r) ev(r$ast, character(0)) &&
                              !ev(r$ast, r$genes), TRUE)
cat(sprintf("構文解析の健全性: %d / %d 件で整合\n", sum(chk), length(chk)))
if (any(!chk)) { cat("整合しない例:\n")
  for (r in RX[!chk][1:min(3, sum(!chk))]) cat(sprintf("  %s : %s\n", r$id, r$rule)) }

AL <- fread("alternatives.csv")
GRP <- unique(AL$members)
cat(sprintf("alternativeGenes の相異なる群 %d\n", length(GRP)))

###############################################################################
## 3. 群ごとの判定
###############################################################################
res <- list()
for (m in GRP) {
  mm <- strsplit(m, " ")[[1]]
  ## この群のメンバーを 2 つ以上含む反応
  hit <- Filter(function(r) sum(mm %in% r$genes) >= 2L, RX)
  if (!length(hit)) {
    res[[length(res)+1L]] <- data.table(members = m, size = length(mm),
      n_reaction = 0L, verdict = "no_reaction", detail = "")
    next }
  vv <- vapply(hit, function(r) {
    present <- mm[mm %in% r$genes]
    alone <- vapply(present, function(g) !ev(r$ast, g), TRUE)   # 単独で止まるか
    allg  <- !ev(r$ast, present)                                # 全員消すと止まるか
    if (all(alone)) "AND"                                       # 複合体
    else if (!any(alone) && allg) "OR"                          # アイソザイム
    else "mixed" }, "")
  tb <- table(vv)
  res[[length(res)+1L]] <- data.table(members = m, size = length(mm),
    n_reaction = length(hit),
    verdict = names(tb)[which.max(tb)],
    detail = paste(sprintf("%s:%d", names(tb), as.integer(tb)), collapse = " ")) }
R <- rbindlist(res)
R[, gene_names := vapply(members, function(m)
     paste(nm_of(strsplit(m, " ")[[1]]), collapse = " "), "")]
R[, n_target := AL[, uniqueN(target_id), by = members][match(R$members, members), V1]]
fwrite(R, "alt_semantics.csv")

cat("\n========== 群ごとの判定 ==========\n")
print(R[, .N, by = verdict][order(-N)])
cat("\n")
cat(sprintf("%-4s %-9s %5s %5s  %s\n", "判定", "反応数", "大きさ", "標的数", "遺伝子"))
for (i in order(R$verdict, -R$n_target)) { r <- R[i]
  cat(sprintf("%-4s %7d %6d %6d  %s\n", r$verdict, r$n_reaction, r$size,
              r$n_target, substr(r$gene_names, 1, 52))) }

###############################################################################
## 4. 状況証拠: 同一群から 2 つ以上を含む戦略はあるか
###############################################################################
cat("\n========== 同一群から 2 つ以上を含む戦略 ==========\n")
cat("アイソザイム(OR)なら全員を消さないと反応が止まらないので、\n")
cat("戦略には必ず揃って載るはずである。\n\n")
S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
S[, gl := strsplit(genes_b, " ")]
tot <- 0L
for (m in GRP) { mm <- strsplit(m, " ")[[1]]
  n2 <- sum(vapply(S$gl, function(v) sum(mm %in% v) >= 2L, TRUE))
  tot <- tot + n2
  if (n2 > 0L) cat(sprintf("  %s : %d 戦略\n",
                           paste(nm_of(mm), collapse=" "), n2)) }
cat(sprintf("合計 %d / 全 %s 戦略\n", tot, format(nrow(S), big.mark=",")))

###############################################################################
## 5. 対照: OR 群(アイソザイム)は戦略にどう載っているか
###############################################################################
cat("\n========== 対照: アイソザイム対は揃って載るか ==========\n")
cat("GPR が純粋な OR である反応を取り、その全遺伝子が揃って載る戦略を数える。\n\n")
oronly <- Filter(function(r) !is.null(r$ast) && is.list(r$ast) &&
                   r$ast$op == "or" &&
                   all(vapply(r$ast$kids, is.character, TRUE)) &&
                   length(r$genes) >= 2L, RX)
cat(sprintf("純粋な OR の反応 %d\n", length(oronly)))
if (length(oronly)) {
  smp <- oronly[seq_len(min(12L, length(oronly)))]
  cat(sprintf("%-10s %-28s %8s %8s\n", "反応", "遺伝子", "全員載る", "一部載る"))
  for (r in smp) {
    full <- sum(vapply(S$gl, function(v) all(r$genes %in% v), TRUE))
    part <- sum(vapply(S$gl, function(v) { k <- sum(r$genes %in% v)
                                           k >= 1L && k < length(r$genes) }, TRUE))
    cat(sprintf("%-10s %-28s %8d %8d\n", r$id,
                substr(paste(nm_of(r$genes), collapse=" "), 1, 28), full, part)) } }

cat("\n========== 読み方 ==========\n")
cat("判定が AND ばかりで、同一群から 2 つ以上を含む戦略が 0 件なら、\n")
cat("alternativeGenes は複合体のサブユニットであり、各群から一つを選ぶ、\n")
cat("という読みが正しい。OR が混じるなら私の読みが誤りなので、\n")
cat("展開倍率(11.03 倍)と代表差し替えの検証をやり直す必要がある。\n")
cat("\n対照の表で、アイソザイム対が『全員載る』側に偏っていれば、\n")
cat("アイソザイムは入れ替え候補ではなく共欠損として扱われていることになる。\n")
cat("\nalt_semantics.csv を書きました。\n")
