###############################################################################
## 論文の数値を出すスクリプトが、方法節どおりの戦略集合を使っているか
##
## 経緯（2026-12-03）:
##   方法節は「細胞質の標的に限る」「遺伝子側の検定では同じ遺伝子集合を
##   大域的に 1 回だけ数える」「標的側では標的ごとに 1 回数える」と書く。
##   実装を突き合わせたところ、手元の写しでは connectivity_control.R、
##   rank_sweep.R、interaction_test.R、caveat_1_revised.R、component_2_3.R、
##   angles.R、coherence_same_ground.R に細胞質の限定が見当たらなかった。
##   一方で coherence_same_ground.csv の戦略は 945 件で照合を通っている。
##   つまり手元の写しとリポジトリの最新版が食い違っている。
##
##   どちらが正しいかを記憶や推測で決めず、リポジトリの最新版そのものと、
##   その実行ログに残った戦略の件数で確かめる。
##
## 調べること（スクリプトごと）:
##   1 戦略を選ぶ行（U <- ...）が細胞質に限っているか
##   2 重複除去が大域（duplicated(gkey)）か標的ごと（paste(target_id, gkey)）か
##   3 最新ログに出た戦略の件数
##   遺伝子側は「細胞質・大域・945 件」、標的側は「細胞質・標的ごと」が正しい。
##
## 読むだけで何も書き換えない。tensor も読まないのでログインノードで走る。
##
## 使い方:
##   Rscript check_selection.R
##   食い違いがあれば status 1 で終わる。
###############################################################################
say <- function(...) cat(sprintf(...))

## 遺伝子側: 同じ遺伝子集合を大域的に 1 回。945 件になるはず。
GENE <- c("coherence_same_ground", "pathway_collapsed", "connectivity_control",
          "norm_matched", "norm_summary", "confound_controls", "ion_collapse",
          "rank_sweep", "caveat_1_revised", "component_2_3",
          "truncation_interaction", "isozyme_alignment", "collapse_by_group",
          "collapse_controls", "swap_representative", "swap_by_gene",
          "core_genes", "core_as_complex", "isozyme_census")
## 標的側: 標的ごとに 1 回。
TARGET <- c("controllability_angle", "angles", "interaction_test")
N_GENE <- 945L

newest_log <- function(s) {
  g <- sort(Sys.glob(sprintf("logs/%s_2*.log", s)))
  if (length(g)) g[length(g)] else NA_character_ }

## 戦略の件数をログから拾う。「戦略 945 件」「戦略 945 /」の形。
n_from_log <- function(s) {
  f <- newest_log(s); if (is.na(f)) return(c(NA, ""))
  L <- readLines(f, warn = FALSE)
  m <- regmatches(L, regexpr("戦略 [0-9,]+", L, useBytes = TRUE))
  m <- m[nzchar(m)]
  if (!length(m)) return(c(NA, basename(f)))
  c(as.integer(gsub("[^0-9]", "", m[1])), basename(f)) }

judge <- function(s, side) {
  f <- sprintf("%s.R", s)
  if (!file.exists(f)) return(data.frame(script = s, side = side, cyto = NA,
    dedup = "ファイルなし", n_log = NA, log = "", ok = FALSE, line = ""))
  x <- readLines(f, warn = FALSE)
  code <- sub("(^|[^\"'])#.*$", "\\1", x)            # 行末のコメントを落とす
  sel  <- grep("^\\s*U[a-z]?\\s*<-.*duplicated", code)
  if (!length(sel)) sel <- grep("^[^#]*;\\s*U\\s*<-.*duplicated", code)
  ln   <- if (length(sel)) paste(trimws(x[sel]), collapse = "  |  ") else ""
  cyto <- any(grepl('grepl("_c$", target_id)', code, fixed = TRUE)) ||
          any(grepl("grepl\\('_c\\$', target_id\\)", code))
  per  <- any(grepl("paste(target_id, gkey)", code[sel], fixed = TRUE))
  glob <- any(grepl("duplicated(gkey)", code[sel], fixed = TRUE))
  dd   <- if (per && glob) "両方" else if (per) "標的ごと" else if (glob) "大域" else "不明"
  ## 件数を照合するのは遺伝子側だけ。標的側のログには「戦略 696 件」のように
  ## 別の絞り込み（標的にイオンがある戦略）の件数が先に出るため、拾うと誤解を招く。
  nl   <- if (side == "遺伝子側") n_from_log(s) else c(NA, "")
  n    <- suppressWarnings(as.integer(nl[1]))
  ok   <- if (side == "遺伝子側") isTRUE(cyto) && dd == "大域" && identical(n, N_GENE)
          else isTRUE(cyto) && dd %in% c("標的ごと", "両方")
  data.frame(script = s, side = side, cyto = cyto, dedup = dd, n_log = n,
             log = nl[2], ok = ok, line = ln, stringsAsFactors = FALSE) }

R <- rbind(do.call(rbind, lapply(GENE,   judge, side = "遺伝子側")),
           do.call(rbind, lapply(TARGET, judge, side = "標的側")))

say("%-24s %-8s %-6s %-8s %6s  %s\n", "スクリプト", "側", "細胞質", "重複除去",
    "件数", "判定")
for (i in seq_len(nrow(R)))
  say("%-24s %-8s %-6s %-8s %6s  %s\n", R$script[i], R$side[i],
      ifelse(is.na(R$cyto[i]), "-", ifelse(R$cyto[i], "あり", "なし")),
      R$dedup[i], ifelse(is.na(R$n_log[i]), "-", R$n_log[i]),
      ifelse(R$ok[i], "OK", "食い違い"))

bad <- R[!R$ok, ]
if (!nrow(bad)) {
  say("\nすべて方法節どおりの集合です（遺伝子側は細胞質・大域・%d 件）。\n", N_GENE)
  quit(status = 0) }
say("\n食い違い %d 本。選択の行と、件数を拾ったログ:\n", nrow(bad))
for (i in seq_len(nrow(bad)))
  say("  %s\n    %s\n    ログ: %s\n", bad$script[i],
      if (nzchar(bad$line[i])) bad$line[i] else "(選択の行が見つかりません)",
      if (nzchar(bad$log[i])) bad$log[i] else "(ログなし)")
say("\n遺伝子側は「細胞質・大域・%d 件」、標的側は「細胞質・標的ごと」が方法節の設計。\n",
    N_GENE)
quit(status = 1)
