###############################################################################
## 中核 13 遺伝子にアイソザイムは混じっているか
##
## 田村先生の問い:
##   13 遺伝子の中にアイソザイムが入っていれば、同じ反応を止めるために必ず
##   両方が載る。だとすれば「13 遺伝子」は水増しであり、実際に塞いでいる
##   反応はもっと少ないはずである。
##
## 枠組み（GPR を選言標準形に展開する）:
##   GPR を DNF にすると C1 or C2 or ... となり、各 Ci は遺伝子の AND である。
##   反応を止めるには\textbf{すべての節を壊す}必要があるので、
##     - 同じ節に属する遺伝子 -> どちらか一方を消せばその節は壊れる（複合体）
##     - 異なる節に属する遺伝子 -> それぞれ消さないと止まらない（アイソザイム）
##   つまり最小欠損集合は節の最小横断集合である。
##
## 出すもの:
##   1 中核 13 が現れる反応の DNF 構造
##   2 「異なる節に属するため両方必要」な中核遺伝子の組 -> 連結成分
##   3 13 遺伝子が実際には何個の独立な反応ブロックに相当するか
##   4 戦略の中での共起（アイソザイムなら必ず揃うはず）
##
## 出力: core_isozymes.csv
##
## Rscript core_isozymes.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

MINN <- 5L; THCORE <- 0.50; MAXDNF <- 20000L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

###############################################################################
## 1. GPR の構文解析と DNF 展開
###############################################################################
tokz <- function(s) { s <- gsub("\\(", " ( ", s); s <- gsub("\\)", " ) ", s)
  t <- strsplit(trimws(s), "[[:space:]]+")[[1]]; t[nzchar(t)] }
parse_gpr <- function(s) {
  tk <- tokz(s); i <- 1L
  peek <- function() if (i <= length(tk)) tk[i] else NA_character_
  eat  <- function() { v <- tk[i]; i <<- i + 1L; v }
  p_atom <- function() {
    if (!is.na(peek()) && peek() == "(") { eat(); v <- p_expr()
      if (!is.na(peek()) && peek() == ")") eat(); v } else eat() }
  p_term <- function() { k <- list(p_atom())
    while (!is.na(peek()) && tolower(peek()) == "and") { eat(); k <- c(k, list(p_atom())) }
    if (length(k) == 1L) k[[1]] else list(op="and", kids=k) }
  p_expr <- function() { k <- list(p_term())
    while (!is.na(peek()) && tolower(peek()) == "or") { eat(); k <- c(k, list(p_term())) }
    if (length(k) == 1L) k[[1]] else list(op="or", kids=k) }
  if (!length(tk)) NULL else p_expr() }

to_dnf <- function(nd) {
  if (is.null(nd)) return(NULL)
  if (is.character(nd)) return(list(nd))
  if (nd$op == "or") return(unlist(lapply(nd$kids, to_dnf), recursive = FALSE))
  out <- list(character(0))
  for (p in lapply(nd$kids, to_dnf)) {
    nw <- vector("list", length(out)*length(p)); z <- 0L
    for (a in out) for (b in p) { z <- z + 1L; nw[[z]] <- unique(c(a, b)) }
    out <- nw
    if (length(out) > MAXDNF) return(NULL) }
  out }
## 包含される節を落とす（最小節だけ残す）
minimize <- function(cl) {
  cl <- unique(lapply(cl, sort))
  keep <- rep(TRUE, length(cl))
  for (i in seq_along(cl)) if (keep[i]) for (j in seq_along(cl))
    if (i != j && keep[j] && all(cl[[i]] %in% cl[[j]])) keep[j] <- FALSE
  cl[keep] }

###############################################################################
## 2. 材料
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- unname(b2name[b]); ifelse(is.na(v) | !nzchar(v), b, v) }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list(); RX <- list()
for (rx in mod$reactions) {
  ru <- rx$gene_reaction_rule; sub <- rx$subsystem
  if (is.null(ru) || !nzchar(trimws(ru))) next
  gs <- unique(unlist(regmatches(ru, gregexpr("b[0-9]{4}", ru))))
  if (!is.null(sub) && nzchar(sub)) for (b in gs) g2s[[b]] <- unique(c(g2s[[b]], sub))
  cl <- to_dnf(parse_gpr(ru))
  RX[[length(RX)+1L]] <- list(id = rx$id, rule = ru, genes = gs,
    sub = if (is.null(sub)) "" else sub,
    clauses = if (is.null(cl)) NULL else minimize(cl)) }
cat(sprintf("GPR を持つ反応 %d（DNF 展開できなかったもの %d）\n",
            length(RX), sum(vapply(RX, function(r) is.null(r$clauses), TRUE))))

annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(annot)
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sb <- lapply(strsplit(U$genes_b, " "), unique)
keep <- vapply(sb, function(v) all(v %in% names(b2strain)) &&
                 length(unique(b2strain[v])) >= MINN, TRUE)
sb <- sb[keep]; U <- U[keep]; NSTR <- length(sb)
cnt <- table(unlist(sb)); frq <- as.integer(cnt)/NSTR; names(frq) <- names(cnt)
CORE <- names(sort(frq[frq >= THCORE], decreasing = TRUE))
cat(sprintf("戦略 %d / 中核 %d 遺伝子: %s\n\n", NSTR, length(CORE),
            paste(nm_of(CORE), collapse = " ")))

###############################################################################
## 3. 中核遺伝子が現れる反応の節構造
###############################################################################
cat("========== 1. 中核遺伝子が現れる反応 ==========\n")
cat("節が 2 つ以上ある反応では、各節から一つずつ消さないと止まらない。\n")
cat("中核遺伝子が異なる節に分かれていれば、それらは互いにアイソザイム的である。\n\n")

PAIR <- list()   # 「異なる節にあるため両方必要」な組
rows <- list()
for (r in RX) {
  if (is.null(r$clauses)) next
  cg <- intersect(CORE, r$genes); if (!length(cg)) next
  ## 各中核遺伝子がどの節に属するか
  wc <- lapply(cg, function(g) which(vapply(r$clauses, function(c) g %in% c, TRUE)))
  names(wc) <- cg
  nclause <- length(r$clauses)
  ## 異なる節にしか属さない組 = 両方必要
  if (length(cg) >= 2L) for (a in seq_along(cg)) for (b_ in seq_along(cg)) if (a < b_) {
    if (!length(intersect(wc[[a]], wc[[b_]])))
      PAIR[[length(PAIR)+1L]] <- c(cg[a], cg[b_], r$id) }
  rows[[length(rows)+1L]] <- data.table(reaction = r$id, subsystem = r$sub,
    n_clause = nclause, core_genes = paste(nm_of(cg), collapse = " "),
    rule = r$rule)
  if (nclause >= 2L && length(cg) >= 2L) {
    cat(sprintf("%-10s [%s]\n", r$id, substr(r$sub, 1, 40)))
    for (k in seq_len(nclause)) {
      mk <- intersect(CORE, r$clauses[[k]])
      cat(sprintf("   節%d: %-34s %s\n", k,
                  paste(nm_of(r$clauses[[k]]), collapse = " "),
                  if (length(mk)) sprintf("<- 中核 %s", paste(nm_of(mk), collapse=" ")) else "")) }
    cat("\n") } }
RW <- rbindlist(rows)

###############################################################################
## 4. 連結成分 = 独立な反応ブロック
###############################################################################
cat("========== 2. 冗長な組（異なる節にあるため両方必要）==========\n")
if (!length(PAIR)) cat("  なし\n") else {
  PT <- unique(rbindlist(lapply(PAIR, function(p)
          data.table(g1 = p[1], g2 = p[2]))))
  for (i in seq_len(nrow(PT))) { p <- PT[i]
    rs <- unique(vapply(Filter(function(z) all(c(p$g1,p$g2) %in% z[1:2]), PAIR),
                        function(z) z[3], ""))
    cat(sprintf("  %-6s - %-6s   反応: %s\n", nm_of(p$g1), nm_of(p$g2),
                paste(rs, collapse = " "))) }
  ## 連結成分（註: par / find は base・graphics の関数と衝突するので使わない）
  prnt <- setNames(CORE, CORE)
  root <- function(x) { while (prnt[[x]] != x) x <- prnt[[x]]; x }
  for (i in seq_len(nrow(PT))) { a <- root(PT$g1[i]); b_ <- root(PT$g2[i])
    if (a != b_) prnt[[a]] <- b_ }
  comp <- split(CORE, vapply(CORE, root, ""))
  cat(sprintf("\n========== 3. 独立な単位 ==========\n"))
  cat(sprintf("中核 %d 遺伝子は、冗長をまとめると %d 単位になる。\n\n",
              length(CORE), length(comp)))
  for (k in seq_along(comp)) { g <- comp[[k]]
    cat(sprintf("  単位%-2d  %-28s  出現率 %3.0f%%  %s\n", k,
                paste(nm_of(g), collapse = " "), 100*max(frq[g]),
                if (length(g) > 1L) "(アイソザイム群)" else "")) } }

###############################################################################
## 5. 戦略の中での共起
###############################################################################
cat("\n========== 4. 戦略の中での共起 ==========\n")
cat("アイソザイムなら必ず揃って載るはずである。\n\n")
cat(sprintf("%-7s %-7s %7s %7s %7s\n", "遺伝子A", "遺伝子B", "A のみ", "B のみ", "両方"))
for (a in seq_along(CORE)) for (b_ in seq_along(CORE)) if (a < b_) {
  g1 <- CORE[a]; g2 <- CORE[b_]
  ha <- vapply(sb, function(v) g1 %in% v, TRUE); hb <- vapply(sb, function(v) g2 %in% v, TRUE)
  if (sum(ha & hb) == 0L) next
  if (sum(ha & !hb) + sum(!ha & hb) > 0.25*sum(ha|hb)) next   # 無関係な組は省く
  cat(sprintf("%-7s %-7s %7d %7d %7d\n", nm_of(g1), nm_of(g2),
              sum(ha & !hb), sum(!ha & hb), sum(ha & hb))) }

fwrite(RW, "core_isozymes.csv")
cat("\ncore_isozymes.csv を書きました。\n")
cat("\n判定: 独立な単位が 13 より明らかに少なければ、報告書の「13 遺伝子」は\n")
cat("反応の数としては水増しであり、単位の数に直して書くべきである。\n")
