###############################################################################
## 図と表のパネルが本文から参照されているかを確かめる
##
## 経緯（2026-12-03）:
##   図 3B、図 4B、図 5 が本文から参照されていなかった。本文はその内容を
##   述べているのに、図を指していない。図を作る作業と本文を書く作業が別で、
##   本文を書くときに見ていたのが CSV とログだったためである。参照は書き手が
##   思い出したときだけ入り、思い出さなければ入らなかった。
##
##   3.9 は controllability_angle の表を見ながら書いたので、図 5 の存在が
##   視界になかった。図 5 の参照を 3.8 に入れたのは、あの図を中核単位の
##   説明のために作ったからである。
##
## 調べること:
##   1 \label{fig:...} / \label{tab:...} が本文のどこかから \ref されているか
##   2 説明文に (A) (B) ... と書いたパネルが、\ref{...}A の形で参照されているか
##   3 参照しているのに存在しないラベルがないか
##
##   パネルを持たない図（図 5 など）は 2 を飛ばす。パネルを一つも参照して
##   いない図は、図全体への参照があれば通す。panel を名指しする参照が一つでも
##   あれば、残りのパネルも名指しされているべきとみなす。
##
## 使い方:
##   Rscript check_figrefs.R [tex のあるディレクトリ]
##   参照されていないものが残れば status 1 で終わる。
###############################################################################
args   <- commandArgs(trailingOnly = TRUE)
TEXDIR <- if (length(args) >= 1) args[1] else "."
say    <- function(...) cat(sprintf(...))

TEX <- c("main.tex", "intro.tex", "methods.tex", "results.tex", "discussion.tex")
src <- character(0)
for (f in TEX) { p <- file.path(TEXDIR, f)
  if (file.exists(p)) src <- c(src, readLines(p, warn = FALSE))
  else say("%s がありません。飛ばします。\n", f) }
if (!length(src)) stop("tex が一つも読めません。")
body <- sub("(?<!\\\\)%.*$", "", src, perl = TRUE)   # 行末のコメントを落とす
body <- body[!grepl("^\\s*%", src)]
one  <- paste(body, collapse = "\n")

## --- 浮動体ごとに、ラベルと説明文中のパネル名を集める -----------------------
envs <- list(); cur <- NULL
for (ln in body) {
  if (grepl("\\\\begin\\{(figure|figure\\*|table|table\\*)\\}", ln))
    cur <- list(txt = character(0))
  if (!is.null(cur)) cur$txt <- c(cur$txt, ln)
  if (!is.null(cur) && grepl("\\\\end\\{(figure|figure\\*|table|table\\*)\\}", ln)) {
    t <- paste(cur$txt, collapse = " ")
    lab <- regmatches(t, regexpr("\\\\label\\{[^}]+\\}", t))
    if (length(lab)) {
      lab <- sub("^\\\\label\\{", "", sub("\\}$", "", lab))
      pn  <- unique(regmatches(t, gregexpr("\\([A-F]\\)", t))[[1]])
      pn  <- gsub("[()]", "", pn)
      envs[[lab]] <- pn }
    cur <- NULL } }
if (!length(envs)) stop("図表が見つかりません。")
say("図表 %d 件を読みました。\n\n", length(envs))

## --- 参照を集める -----------------------------------------------------------
refs <- regmatches(one, gregexpr("\\\\(ref|eqref)\\{[^}]+\\}[A-F]?", one))[[1]]
rlab <- sub("^\\\\(ref|eqref)\\{", "", sub("\\}[A-F]?$", "", refs))
rpan <- sub("^.*\\}", "", refs)          # 末尾の A-F。なければ空

bad <- 0L
for (lab in names(envs)) {
  i <- which(rlab == lab)
  if (!length(i)) {
    say("  参照なし        %s\n", lab); bad <- bad + 1L; next }
  pn <- envs[[lab]]
  if (!length(pn)) next                  # パネルのない図表
  seen <- unique(rpan[i]); seen <- seen[nzchar(seen)]
  if (!length(seen)) next                # 図全体だけを参照している
  miss <- setdiff(pn, seen)
  if (length(miss)) {
    say("  パネル未参照    %s の (%s)\n", lab, paste(miss, collapse = ") ("))
    bad <- bad + 1L } }

## --- 存在しないラベルへの参照 ------------------------------------------------
known <- c(names(envs),
           sub("^\\\\label\\{", "", sub("\\}$", "",
             regmatches(one, gregexpr("\\\\label\\{(eq|sec):[^}]+\\}", one))[[1]])))
dangling <- setdiff(unique(rlab), known)
for (d in dangling) { say("  ラベルがない    %s を参照している\n", d); bad <- bad + 1L }

if (bad == 0L) { say("すべての図表とパネルが本文から参照されています。\n"); quit(status = 0) }
say("\n未参照など %d 件。本文から参照を足すこと。\n", bad)
quit(status = 1)
