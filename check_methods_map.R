###############################################################################
## 方法節の各単位に、実装の対応が書いてあるかを確かめる
##
## 経緯（2026-12-03）:
##   方法節を、記憶・ログ・コメントから書き、実装を開かずにいた。そのため
##   記述と実装が 21 か所で食い違っていた（methods_audit.md）。
##   methods_map.md は方法節の単位ごとに、実装しているスクリプトを書く表である。
##   行が欠けている、実装の欄が空か「要確認」、名指ししたスクリプトが存在しない、
##   のどれかがあれば落とす。記述が正しいかまでは機械では判定できないが、
##   実装を開かずに書いた単位は、ここで見つかる。
##
## 方法節の単位:
##   \subsection{...} の見出しと、段落の頭の \textbf{...}（末尾の . を除く）。
##
## 使い方:
##   Rscript check_methods_map.R [methods.tex] [methods_map.md]
##   欠けがあれば status 1 で終わる。
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
TEX  <- if (length(args) >= 1) args[1] else "methods.tex"
MAP  <- if (length(args) >= 2) args[2] else "methods_map.md"
say  <- function(...) cat(sprintf(...))
for (f in c(TEX, MAP)) if (!file.exists(f)) stop(sprintf("%s がありません。", f))

x <- readLines(TEX, warn = FALSE)
x <- x[!grepl("^\\s*%", x)]
sub_h <- sub("^\\\\subsection\\{(.*)\\}.*$", "\\1",
             grep("^\\\\subsection\\{", x, value = TRUE))
bf <- regmatches(x, regexpr("^\\\\textbf\\{[^}]+\\}", x))
bf <- sub("\\.$", "", sub("^\\\\textbf\\{", "", sub("\\}$", "", bf)))
units <- unique(c(sub_h, bf))
units <- units[!grepl("^Only the observed set changes", units)]   # 強調で単位ではない
say("方法節の単位 %d 件。\n", length(units))

m <- readLines(MAP, warn = FALSE)
m <- grep("^\\|", m, value = TRUE)
m <- m[!grepl("^\\|\\s*(---|方法節の単位)", m)]
cell <- lapply(strsplit(m, "\\|"), function(v) trimws(v[-1]))
key  <- vapply(cell, `[`, "", 1)
impl <- vapply(cell, function(v) if (length(v) >= 2) v[2] else "", "")

bad <- character(0)
for (u in units) {
  i <- match(u, key)
  if (is.na(i)) { bad <- c(bad, sprintf("  行がない        %s", u)); next }
  if (!nzchar(impl[i]) || grepl("要確認", impl[i])) {
    bad <- c(bad, sprintf("  実装が空        %s", u)); next }
  sc <- unique(regmatches(impl[i], gregexpr("[A-Za-z0-9_]+\\.R", impl[i]))[[1]])
  if (!length(sc)) { bad <- c(bad, sprintf("  スクリプト名なし %s", u)); next }
  miss <- sc[!file.exists(sc)]
  if (length(miss))
    bad <- c(bad, sprintf("  存在しない      %s: %s", u, paste(miss, collapse = ", "))) }

if (!length(bad)) {
  say("すべての単位に実装の対応があります。\n"); quit(status = 0) }
say("欠け %d 件:\n", length(bad)); writeLines(bad)
say("\n実装を開いて、methods_map.md の行を埋めること。\n")
quit(status = 1)
