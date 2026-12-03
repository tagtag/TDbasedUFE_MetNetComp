###############################################################################
## 本研究で導入した語が、初出で定義されているかを点検する（2026-12-04）
##
## 経緯:
##   用語集 §0 は「〔本研究〕の語は初出時に定義を置く」と決めているが、点検する
##   仕組みがなかった。そのため、定義のない "the core" や "norm-matched" が本文に
##   入り、図の注で定義より前に "universe" や "percentile" を使っていた。
##   check_terms.R が「使ってはいけない語」を点検するのに対し、こちらは
##   「使ってよいが、定義してから使う語」を点検する。
##
## 仕組み:
##   glossary.md の ```defs ブロックを読む。書式は
##     語の正規表現<TAB>定義の語句の正規表現<TAB>用語集の節
##   本文を読む順（intro → methods → results → discussion）につなぎ、改行を空白に
##   置き換えて照合する（行をまたぐ語も拾う）。% 以降の注釈は除く。
##   語ごとに、定義がない・定義が二度以上ある・定義より前で使っている、を報告する。
##   要旨（main.tex の abstract）は順序の点検から外し、使っている語だけを示す。
##   節の見出し（\\section、\\subsection）も順序の点検から外す。
##
## 使い方:
##   Rscript check_defs.R [tex のあるディレクトリ] [glossary.md のパス]
##   問題が一つでもあれば終了コード 1 で終わる。
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
GLOS   <- if (length(args) >= 2) args[2] else file.path(TEXDIR, "glossary.md")
say    <- function(...) cat(sprintf(...))
ORDER  <- c("intro.tex", "methods.tex", "results.tex", "discussion.tex")

## 1. 用語集の ```defs ブロック
if (!file.exists(GLOS)) stop(sprintf("%s がありません。", GLOS))
g <- readLines(GLOS, warn = FALSE)
b <- grep("^```defs\\s*$", g)
if (!length(b)) stop("glossary.md に ```defs ブロックがありません。")
e <- grep("^```\\s*$", g); e <- e[e > b[1]][1]
blk <- g[(b[1] + 1):(e - 1)]
blk <- blk[nzchar(trimws(blk)) & !grepl("^\\s*#", blk)]
DEF <- do.call(rbind, lapply(blk, function(x) {
  f <- strsplit(x, "\t")[[1]]
  if (length(f) < 3) stop(sprintf("タブ区切りの 3 欄になっていません: %s", x))
  data.frame(term = f[1], def = f[2], sec = f[3], stringsAsFactors = FALSE) }))
say("用語集から %d 語を読みました。\n", nrow(DEF))

## 2. 本文を読む順につなぐ。位置からファイルと行を引けるようにする
strip_comment <- function(x) sub("(?<!\\\\)%.*$", "", x, perl = TRUE)
FILE <- character(0); LINE <- integer(0); TXT <- character(0)
for (f in ORDER) {
  p <- file.path(TEXDIR, f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p))
  L <- strip_comment(readLines(p, warn = FALSE))
  ## 節の見出しは、次の段落で定義する語を含むのが普通なので対象から外す（位置は保つ）
  hd <- grepl("^\\s*\\\\(sub)*section\\*?\\{", L)
  L[hd] <- strrep(" ", nchar(L[hd]))
  ## 段落頭の太字の見出し（\textbf{Profiles and coefficients.}）も同じ扱い
  rh <- regexpr("^\\\\textbf\\{[^}]*\\.\\}", L, perl = TRUE)
  regmatches(L, rh) <- strrep(" ", attr(rh, "match.length")[rh > 0])
  ## 参照の名前（tab:universe など）は語ではないので消す（位置は保つ）
  rf <- gregexpr("\\\\(ref|eqref|label|cite|includegraphics)(\\[[^]]*\\])?\\{[^}]*\\}", L, perl = TRUE)
  regmatches(L, rf) <- lapply(regmatches(L, rf), function(v) strrep(" ", nchar(v)))
  FILE <- c(FILE, rep(f, length(L))); LINE <- c(LINE, seq_along(L)); TXT <- c(TXT, L) }
starts <- cumsum(c(1L, nchar(TXT[-length(TXT)]) + 1L))   # 各行の先頭の位置
BODY   <- paste(TXT, collapse = " ")
where  <- function(pos) { i <- findInterval(pos, starts); sprintf("%s:%d", FILE[i], LINE[i]) }
find   <- function(pat, x) { m <- gregexpr(pat, x, perl = TRUE, ignore.case = TRUE)[[1]]
  if (m[1] < 0) return(data.frame(s = integer(0), e = integer(0)))
  data.frame(s = as.integer(m), e = as.integer(m) + attr(m, "match.length") - 1L) }

## 要旨
mt  <- strip_comment(readLines(file.path(TEXDIR, "main.tex"), warn = FALSE))
ab  <- paste(mt[grep("begin\\{abstract\\}", mt):grep("end\\{abstract\\}", mt)], collapse = " ")

## 3. 語ごとの点検
bad <- 0L; abs_used <- character(0)
for (k in seq_len(nrow(DEF))) {
  d <- DEF[k, ]
  U <- find(d$term, BODY); D <- find(d$def, BODY)
  if (nrow(find(d$term, ab))) abs_used <- c(abs_used, d$term)
  lab <- sprintf("%-40s（用語集 %s）", d$term, d$sec)
  if (!nrow(U)) { say("  未使用 %s\n", lab); next }
  if (!nrow(D)) {
    bad <- bad + 1L
    say("  定義なし %s 使用 %d 回、初出 %s\n", lab, nrow(U), where(U$s[1])); next }
  if (nrow(D) > 1L) {
    bad <- bad + 1L
    say("  定義が %d 回 %s %s\n", nrow(D), lab, paste(where(D$s), collapse = ", ")) }
  ## 定義の語句の中に含まれる使用は、定義そのものなので除く
  inside <- vapply(seq_len(nrow(U)), function(i) any(U$s[i] >= D$s & U$e[i] <= D$e), TRUE)
  early  <- U$s < D$s[1] & !inside
  if (any(early)) {
    bad <- bad + 1L
    say("  定義より前 %s 定義 %s、それより前の使用 %d 回: %s\n", lab, where(D$s[1]),
        sum(early), paste(head(where(U$s[early]), 6), collapse = ", ")) }
}
if (length(abs_used))
  say("\n要旨で使っている〔本研究〕の語（順序の点検の対象外）: %s\n",
      paste(abs_used, collapse = "  "))
if (bad) { say("\n問題 %d 件。\n", bad); quit(status = 1) }
say("\n本研究の語はすべて、初出で定義されています。\n")
