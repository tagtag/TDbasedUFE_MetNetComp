###############################################################################
## 考察と序論の段落のうち、数値があるのに出どころへの参照がないものを洗い出す（2026-12-04）
##
## 経緯:
##   考察に、結果節や方法節を参照せずに数値を述べる段落が五つあった。そのうち
##   一つ（イオンの信頼性）は、方法節にも結果節にも計算の仕方が書かれていない
##   数値だった。考察の数値は、どこかで定義・報告されたものの言い直しでなければ
##   ならないので、段落ごとに出どころへの参照（\ref、\cite）を求める。
##
## 仕組み:
##   空行で段落に分け（箇条書きは項目ごと）、注釈・節の見出し・図表の環境を除く。段落に数値
##   （数字、または numbers.tex で定義した数値の命令）があり、\ref も \cite も
##   なければ報告する。数字を数える前に、参照の名前（\ref{fig:...} など）と
##   遺伝子名（\gene{}）は消す。
##
## 使い方:
##   Rscript check_discref.R [tex のあるディレクトリ] [点検する .tex ...]
##   既定は intro.tex と discussion.tex。一つでもあれば終了コード 1 で終わる。
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
FILES  <- if (length(args) >= 2) args[-1] else c("intro.tex", "discussion.tex")
say    <- function(...) cat(sprintf(...))

## numbers.tex の数値の命令（\cohStrat など）
nt   <- readLines(file.path(TEXDIR, "numbers.tex"), warn = FALSE)
MACS <- regmatches(nt, regexpr("(?<=\\\\newcommand\\{\\\\)[A-Za-z]+(?=\\})", nt, perl = TRUE))
say("numbers.tex の数値の命令 %d 個を読みました。\n", length(MACS))

bad <- 0L
for (f in FILES) {
  L <- readLines(file.path(TEXDIR, f), warn = FALSE)
  L <- sub("(?<!\\\\)%.*$", "", L, perl = TRUE)
  ## 空行で段落に分ける。箇条書きは \\item ごとに一つの段落として扱う
  ## （箇条書き全体を一段落にすると、どこか一項目の参照で全項目が通ってしまう）
  blank  <- !nzchar(trimws(L))
  item   <- grepl("^\\s*\\\\item\\b", L)
  grp    <- cumsum(c(TRUE, blank[-length(blank)] & !blank[-1]) | item)
  for (g in unique(grp[!blank])) {
    ii <- which(grp == g & !blank); p <- paste(L[ii], collapse = " ")
    if (grepl("^\\s*\\\\(sub)*section|\\\\begin\\{(figure|table)", p)) next
    has_ref <- grepl("\\\\(ref|eqref|cite)\\{", p)
    q <- gsub("\\\\(ref|eqref|label|cite|gene)\\{[^}]*\\}", " ", p)
    q <- gsub("\\\\[A-Za-z]+\\{[0-9]+\\}", " ", q)                     # \hspace{1} などの引数
    has_num <- grepl("[0-9]", q) ||
               any(vapply(MACS, function(m) grepl(sprintf("\\\\%s(?![A-Za-z])", m), q, perl = TRUE), TRUE))
    if (has_num && !has_ref) {
      bad <- bad + 1L
      say("\n  %s:%d  数値があるのに参照がない段落:\n    %s ...\n", f, ii[1],
          substr(gsub("\\s+", " ", p), 1, 110)) } } }
if (bad) { say("\n%d 段落。出どころの節・図表・文献を参照すること。\n", bad); quit(status = 1) }
say("\n数値のある段落はすべて出どころを参照しています。\n")
