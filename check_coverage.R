###############################################################################
## 本文の数値のうち、照合のないものを列挙する
##
## なぜ作るか:
##   本文に数値を書く手順は「スクリプトが計算してログに出す → ログを読む →
##   本文に打ち込む → check_numbers.R に照合を足す」だった。最後の一歩を
##   忘れても誰も気づかないので、本文 150 件のうち照合済みが 40 件で
##   止まっていた。忘れたこと自体をエラーにする。
##
##   照合のない数値には 3 つの危険がある。
##     転記   ログから本文への打ち込みを誰も確かめていない
##     古さ   解析をやり直したあと本文を直し忘れても気づかない
##     意味   値は合っているが本文の言う意味と違う（data_dictionary.md 参照）
##   このスクリプトが捕まえるのは最初の 2 つである。3 つめは機械では
##   捕まらないので data_dictionary.md で確かめる。
##
## 仕組み:
##   .tex から数値らしき字句を抜き、check_numbers.R の claim() 第 2 引数
##   （論文に書いた値の文字列）と突き合わせる。どちらも桁区切りと % と
##   符号を落として比べる。許可一覧にあるものは数えない。
##
## 使い方:
##   Rscript check_coverage.R [tex のあるディレクトリ] [check_numbers.R のパス]
##   照合のない数値が残っていれば status 1 で終わる。
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
CHK    <- if (length(args) >= 2) args[2] else file.path(TEXDIR, "check_numbers.R")
say    <- function(...) cat(sprintf(...))

TEX <- c("main.tex", "intro.tex", "methods.tex", "results.tex", "discussion.tex")

## 数えない字句。
##   小さい整数と丸い数は、式・節番号・個数の言い回しに出るだけで
##   解析結果ではない。引き数（2000/1500/4000/200）も設定値であって結果ではない。
##   郵便番号と所属は著者情報。
SKIP <- c("0","1","2","3","4","5","6","7","8","9","10","11","12","13","14","15",
          "16","17","18","19","20","21","22","23","24","25","26","28","30","31",
          "32","34","44","46","50","60","65","74","87","90","91","95","100",
          ## 引き数・繰り返し数・標本数。設定値であって解析結果ではない。
          "200","500","1000","1500","2000","3000","4000","20000","20001","200000","96",
          ## 有意水準・分位点・帰無の中央値・しきい値。定義上の値。
          "0.01","0.05","0.1","0.45","0.5","0.500","2.5","97.5","0.7","0.9","0,1",
          ## 式の中の区間や指数の断片。
          ## [0,1] は桁区切りを外すと "01" になるので、その形で除く。
          "1","90","180","360","01",
          ## 文献から引いた値（計算結果ではない）。raffinose の分子量（Nikaido 2003）。
          "505",
          ## 著者情報の郵便番号。
          "611","0011","112","8551")

if (!file.exists(CHK)) stop(sprintf("%s がありません。", CHK))
src <- paste(readLines(CHK, warn = FALSE), collapse = "\n")
## claim("名前", "論文に書いた値", ...) の第 2 引数を取る
m <- gregexpr('claim\\(\\s*"[^"]*"\\s*,\\s*"([^"]*)"', src, perl = TRUE)
hit <- regmatches(src, m)[[1]]
stated <- sub('^claim\\(\\s*"[^"]*"\\s*,\\s*"', "", hit)
stated <- sub('"$', "", stated)
norm <- function(x) {
  x <- gsub(",", "", x); x <- gsub("%", "", x)
  x <- sub("^[+-]", "", x); sub("\\.$", "", x) }
## 照合側の文字列は "28 pathways" や "26,792 strategies" のように語を含む
## ことがある。文字列全体ではなく、含まれる数値の字句をすべて取り出す。
tok <- function(x) {
  x <- gsub(",", "", x)
  m <- gregexpr("[0-9][0-9]*(\\.[0-9]+)?", x)
  unlist(regmatches(x, m)) }
COV <- unique(c(norm(stated), unlist(lapply(stated, tok))))
say("check_numbers.R の照合 %d 件（相異なる値 %d 種）\n", length(stated), length(COV))

OUT <- list()
for (f in TEX) {
  p <- file.path(TEXDIR, f)
  if (!file.exists(p)) { say("%s がありません。飛ばします。\n", f); next }
  L <- readLines(p, warn = FALSE)
  for (i in seq_along(L)) {
    ln <- L[i]
    if (grepl("^\\s*%", ln)) next
    t <- gsub("\\{,\\}", "", ln)
    t <- gsub("\\\\(label|ref|eqref|cite|includegraphics|input)\\{[^}]*\\}", " ", t)
    t <- gsub("10\\^\\{-?[0-9]+\\}", " ", t)        # 指数部
    t <- gsub("[0-9]+\\.[0-9]{4}", " ", t)          # m/z のような 4 桁小数
    g <- gregexpr("(?<![A-Za-z0-9_.])[0-9][0-9,]*(\\.[0-9]+)?(?![0-9])", t, perl = TRUE)
    v <- regmatches(t, g)[[1]]
    for (x in v) {
      n <- norm(x)
      if (n %in% SKIP || n %in% COV) next
      if (nchar(gsub("\\.", "", n)) <= 1) next
      OUT[[length(OUT)+1L]] <- data.frame(file = f, line = i, value = x,
        text = trimws(substr(ln, 1, 76)), stringsAsFactors = FALSE) } } }

if (!length(OUT)) {
  say("\n本文の数値はすべて照合されています。\n"); quit(status = 0) }

R <- do.call(rbind, OUT)
say("\n照合のない数値 %d 種 / %d 箇所:\n\n", length(unique(R$value)), nrow(R))
for (i in seq_len(nrow(R)))
  say("  %-14s %4d  %-10s %s\n", R$file[i], R$line[i], R$value[i], R$text[i])
write.csv(R, "check_coverage.csv", row.names = FALSE)
say("\ncheck_coverage.csv を書きました。\n")
say("照合を check_numbers.R に足すか、数えない字句なら SKIP に加えること。\n")
quit(status = 1)
