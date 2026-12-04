###############################################################################
## 英語の辞書にない語を本文から洗い出す（2026-12-04）
##
## 経緯:
##   考察に "coupleable" という、英語の辞書にも用語集にもない語が入っていた。
##   check_terms.R（使ってはいけない語）と check_defs.R（定義してから使う語）は
##   用語集に載っている語しか見ないので、載っていない造語は素通りしていた。
##
## 仕組み:
##   本文（要旨、intro、methods、results、discussion）から数式、遺伝子名
##   （\gene{}）、コード（\texttt{}、\verb||）、参照、LaTeX の命令を除き、残った語を
##   hunspell の en_US 辞書で引く。辞書にない語のうち、glossary.md の ```words
##   ブロックに載っていないものを報告する。```words の書式は
##     語<TAB>認める理由
##   で、大文字小文字は区別しない。専門用語として標準の語、固有名、本研究の語
##   （用語集の節を書く）だけを載せる。造語を載せて通すのではなく、本文を直す。
##   全部が大文字の語（KEGG、HOSVD など）は略語として対象外にする。
##
## 使い方:
##   Rscript check_words.R [tex のあるディレクトリ] [glossary.md のパス]
##   辞書にも一覧にもない語が一つでもあれば終了コード 1 で終わる。
###############################################################################
suppressPackageStartupMessages(library(hunspell))
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
GLOS   <- if (length(args) >= 2) args[2] else file.path(TEXDIR, "glossary.md")
say    <- function(...) cat(sprintf(...))
FILES  <- c("main.tex", "intro.tex", "methods.tex", "results.tex", "discussion.tex")

## 1. 認める語の一覧
g <- readLines(GLOS, warn = FALSE)
b <- grep("^```words\\s*$", g)
if (!length(b)) stop("glossary.md に ```words ブロックがありません。")
e <- grep("^```\\s*$", g); e <- e[e > b[1]][1]
blk <- if (e > b[1] + 1) g[(b[1] + 1):(e - 1)] else character(0)
blk <- blk[nzchar(trimws(blk)) & !grepl("^\\s*#", blk)]
OK  <- tolower(trimws(vapply(strsplit(blk, "\t"), `[`, "", 1)))
say("用語集から認める語 %d 件を読みました。\n", length(OK))

## 2. 本文の語
clean <- function(x) {
  x <- sub("(?<!\\\\)%.*$", "", x, perl = TRUE)                        # 注釈
  x <- gsub("\\$[^$]*\\$(th|st|nd|rd)?", " ", x)                          # 行内の数式（$j$th の th も）
  x <- gsub("\\\\begin\\{tabular\\}\\{[^}]*\\}", " ", x)                    # 表の列指定
  x <- gsub("\\\\verb\\|[^|]*\\|", " ", x)
  x <- gsub("\\\\(gene|texttt|ref|eqref|label|cite|includegraphics|url|ionNeg|ionPos)(\\[[^]]*\\])?\\{[^}]*\\}", " ", x)
  x <- gsub("\\\\[A-Za-z]+\\*?", " ", x)                                 # 残りの命令名
  x <- gsub("[{}\\[\\]~]", " ", x)
  x }
MATH_ENV <- "equation|align|eqnarray|displaymath|center"
rows <- list()
for (f in FILES) {
  p <- file.path(TEXDIR, f); L <- readLines(p, warn = FALSE)
  if (f == "main.tex") {                                                  # 要旨だけ
    a <- grep("begin\\{abstract\\}", L); z <- grep("end\\{abstract\\}", L)
    keep <- seq_along(L) >= a & seq_along(L) <= z
  } else keep <- rep(TRUE, length(L))
  inmath <- FALSE
  for (i in seq_along(L)) {
    if (grepl(sprintf("\\\\begin\\{(%s)\\*?\\}", MATH_ENV), L[i])) inmath <- TRUE
    if (!inmath && keep[i]) {
      w <- regmatches(clean(L[i]), gregexpr("[A-Za-z0-9][A-Za-z0-9']*", clean(L[i])))[[1]]
      w <- w[!grepl("[0-9]", w)]                                         # iML1515 などは除く
      w <- sub("'s$", "", sub("'+$", "", w))                              # 引用符と所有格
      if (length(w)) rows[[length(rows) + 1L]] <- data.frame(file = f, line = i, word = w) }
    if (grepl(sprintf("\\\\end\\{(%s)\\*?\\}", MATH_ENV), L[i])) inmath <- FALSE } }
W <- do.call(rbind, rows)
W <- W[nchar(W$word) >= 2 & !grepl("^[A-Z]+s?$", W$word), ]              # 略語は除く

## 3. 辞書と一覧で引く
u   <- unique(W$word)
inD <- setNames(hunspell_check(u, dict = dictionary("en_US")), u)
bad <- W[!inD[W$word] & !(tolower(W$word) %in% OK), ]
if (!nrow(bad)) { say("\n辞書か用語集の一覧にない語はありません。\n"); quit(status = 0) }
agg <- aggregate(cbind(n = line) ~ word, data = transform(bad, word = tolower(word)), FUN = length)
agg <- agg[order(-agg$n, agg$word), ]
say("\n辞書にも用語集の一覧（```words）にもない語 %d 種:\n", nrow(agg))
for (k in seq_len(nrow(agg))) {
  h <- bad[tolower(bad$word) == agg$word[k], ][1, ]
  say("  %-24s %3d 回  初出 %s:%d\n", agg$word[k], agg$n[k], h$file, h$line) }
quit(status = 1)
