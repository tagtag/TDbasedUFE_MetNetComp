###############################################################################
## 用語集に照らして本文を点検する
##
## 経緯:
##   用語集 §7A の対訳表は「同じ概念に二つの英語を当てない」ために作ったが、
##   表と本文を突き合わせる作業がなく、population、the model、resultant、
##   gene pool、truncated representation が本文に入り込んだ。仕様はあるのに
##   検証がない状態だった。数値について check_numbers.R がする仕事を、
##   用語について行う。
##
## 仕組み:
##   glossary.md の §7B にある ```terms ブロックだけを読む。対訳表そのものを
##   機械に解釈させると、deletion を禁じたときに正しい gene-deletion にも
##   当たるなど、偽陽性が大量に出る。照合したい語は正規表現で明示する。
##   書式は 正規表現<TAB>代わりに使う語。# で始まる行は注記。
##
## 使い方:
##   Rscript check_terms.R [tex のあるディレクトリ] [glossary.md のパス]
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
GLOS   <- if (length(args) >= 2) args[2] else file.path(TEXDIR, "glossary.md")
say    <- function(...) cat(sprintf(...))

if (!file.exists(GLOS)) stop(sprintf("%s がありません。", GLOS))
g <- readLines(GLOS, warn = FALSE)
b <- grep("^```terms\\s*$", g)
if (!length(b)) stop("glossary.md に ```terms ブロックがありません。")
e <- grep("^```\\s*$", g); e <- e[e > b[1]][1]
blk <- g[(b[1]+1):(e-1)]
blk <- blk[nzchar(trimws(blk)) & !grepl("^\\s*#", blk)]
if (!length(blk)) stop("```terms ブロックが空です。")

RULE <- do.call(rbind, lapply(blk, function(x) {
  f <- strsplit(x, "\t")[[1]]
  if (length(f) < 2) stop(sprintf("タブ区切りになっていません: %s", x))
  data.frame(pat = trimws(f[1]), use = trimws(f[2]), stringsAsFactors = FALSE) }))
say("用語集から %d 件の規則を読みました。\n", nrow(RULE))

tex <- list.files(TEXDIR, pattern = "\\.tex$", full.names = TRUE)
if (!length(tex)) stop(sprintf("%s に .tex がありません。", TEXDIR))
say("本文 %d ファイル: %s\n\n", length(tex), paste(basename(tex), collapse = ", "))

HIT <- list()
for (f in tex) {
  L <- readLines(f, warn = FALSE)
  keep <- !grepl("^\\s*%", L)
  body <- sub("(?<!\\\\)%.*$", "", L, perl = TRUE)
  ## 行をまたぐ語を拾うため、隣り合う 2 行をつないだものも調べる。
  ## 本文は 1 文が複数行に折り返されるので、行単位だけでは取りこぼす。
  pair <- if (length(body) > 1)
            paste(body[-length(body)], body[-1]) else character(0)
  pkeep <- if (length(keep) > 1) keep[-length(keep)] & keep[-1] else logical(0)
  for (k in seq_len(nrow(RULE))) {
    i <- which(keep & grepl(RULE$pat[k], body, perl = TRUE))
    if (length(i))
      HIT[[length(HIT)+1L]] <- data.frame(file = basename(f), line = i,
        pattern = RULE$pat[k], use_instead = RULE$use[k],
        text = trimws(substr(body[i], 1, 72)), stringsAsFactors = FALSE)
    if (length(pair)) {
      j <- which(pkeep & grepl(RULE$pat[k], pair, perl = TRUE))
      j <- setdiff(j, i)                      # 行内で既に拾ったものは除く
      j <- setdiff(j, i - 1L)
      if (length(j))
        HIT[[length(HIT)+1L]] <- data.frame(file = basename(f), line = j,
          pattern = RULE$pat[k], use_instead = RULE$use[k],
          text = paste("（行またぎ）", trimws(substr(pair[j], 1, 66))),
          stringsAsFactors = FALSE) } } }

if (!length(HIT)) {
  say("違反はありません。\n")
} else {
  H <- do.call(rbind, HIT); H <- H[order(H$file, H$line), ]
  say("違反 %d 件:\n\n", nrow(H))
  for (i in seq_len(nrow(H)))
    say("  %-16s %4d  %s -> %s\n                        %s\n",
        H$file[i], H$line[i], H$pattern[i], H$use_instead[i], H$text[i])
  write.csv(H, "check_terms.csv", row.names = FALSE)
  say("\ncheck_terms.csv を書きました。\n") }
