###############################################################################
## 結果・考察で使っている手法が方法節に定義されているかを確かめる
##
## 経緯（2026-12-03）:
##   結果節が「odds ratio 1.83, 95% CI [1.19, 2.81]」と書いているのに、
##   方法節に Fisher の正確検定の記述がなかった。符号検定、Spearman、
##   対応のある Wilcoxon、中央値のブートストラップ、Benjamini--Hochberg も
##   同じ状態だった。
##
##   方法節への追加はこれまですべて、読んだ人の指摘がきっかけだった。
##   網羅的に探したことがなく、指摘されなければ残った。
##
##   check_numbers.R は「数値が計算と合うか」、check_coverage.R は
##   「照合のない数値が残っていないか」を見る。「その数値をどう計算したかが
##   書いてあるか」はどちらも見ていない。この穴を埋める。
##
## 仕組み:
##   glossary.md の ```methods ブロックに、結果・考察に出たら方法節にも
##   なければならない語を正規表現で並べる。結果・考察に現れ、方法節に
##   現れない語を挙げる。書式は 正規表現<TAB>説明。# で始まる行は注記。
##
##   行をまたぐ語を拾うため、隣り合う 2 行をつないだものも調べる。
##   LaTeX は 1 文が複数行に折り返されるためである。
##
## 使い方:
##   Rscript check_methods.R [tex のあるディレクトリ] [glossary.md のパス]
##   方法節にない語が残れば status 1 で終わる。
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
GLOS   <- if (length(args) >= 2) args[2] else file.path(TEXDIR, "glossary.md")
say    <- function(...) cat(sprintf(...))

if (!file.exists(GLOS)) stop(sprintf("%s がありません。", GLOS))
g <- readLines(GLOS, warn = FALSE)
b <- grep("^```methods\\s*$", g)
if (!length(b)) stop("glossary.md に ```methods ブロックがありません。")
e <- grep("^```\\s*$", g); e <- e[e > b[1]][1]
blk <- g[(b[1]+1):(e-1)]
blk <- blk[nzchar(trimws(blk)) & !grepl("^\\s*#", blk)]
if (!length(blk)) stop("```methods ブロックが空です。")
RULE <- do.call(rbind, lapply(blk, function(x) {
  f <- strsplit(x, "\t")[[1]]
  if (length(f) < 2) stop(sprintf("タブ区切りになっていません: %s", x))
  data.frame(pat = trimws(f[1]), note = trimws(f[2]), stringsAsFactors = FALSE) }))
say("方法節に定義が要る語 %d 件。\n", nrow(RULE))

## 行末のコメントを落とし、隣り合う 2 行をつないだものも作る
prep <- function(files) {
  L <- unlist(lapply(files, function(f) {
    p <- file.path(TEXDIR, f)
    if (!file.exists(p)) { say("%s がありません。飛ばします。\n", f); return(character(0)) }
    x <- readLines(p, warn = FALSE)
    x <- x[!grepl("^\\s*%", x)]
    sub("(?<!\\\\)%.*$", "", x, perl = TRUE) }))
  if (length(L) > 1) c(L, paste(L[-length(L)], L[-1])) else L }

BODY <- prep(c("results.tex", "discussion.tex"))
METH <- prep(c("methods.tex"))
if (!length(BODY) || !length(METH)) stop("tex が読めません。")

has <- function(L, pat) any(grepl(pat, L, perl = TRUE))

miss <- character(0); used <- 0L
for (k in seq_len(nrow(RULE))) {
  if (!has(BODY, RULE$pat[k])) next          # 本文で使っていなければ不要
  used <- used + 1L
  if (!has(METH, RULE$pat[k]))
    miss <- c(miss, sprintf("  %-34s %s", RULE$pat[k], RULE$note[k])) }

say("結果・考察で使っている語 %d 件。\n\n", used)
if (!length(miss)) {
  say("使っている手法はすべて方法節に定義があります。\n"); quit(status = 0) }
say("方法節に定義がない %d 件:\n", length(miss))
writeLines(miss)
say("\n方法節に書き足すか、本文からその手法を外すこと。\n")
quit(status = 1)
