###############################################################################
## run_all.R — 解析を順に実行する
##
## 使い方:
##   Rscript run_all.R             取得から全部（数時間）
##   Rscript run_all.R analysis    hosvd.rds がある前提で解析だけ（1 時間程度）
##   Rscript run_all.R figures     既存の csv から図だけ（数分）
##   Rscript run_all.R list        実行されるスクリプトを並べるだけ（実行しない）
##
## 各スクリプトの出力は logs/<名前>_<時刻>.log に残る。
## 一つでも失敗したらそこで止まる。黙って先へ進まない。
##
## 注意:
##   取得（download）はネットワークの出る場所で実行すること。
##   計算ノードからは外に出られない。
##   テンソル構成と HOSVD はメモリを食う（32 GB を見込む）。
##
## 依存パッケージ: data.table, jsonlite, readxl
###############################################################################

STAGES <- list(
  download = c(
    "00_download.R"                 # Fuhrer 2017、MetNetComp、等価遺伝子、BiGG
  ),
  prepare = c(
    "build_raw_tensor.R",           # 生強度 -> fuhrer_raw_{pos,neg}.rds
    "build_tensor.R",               # サンプルごとの正規化
    "assemble_tensor.R",            # pos と neg を連結 -> tensor_all.rds
    "hosvd.R"                       # -> hosvd.rds
  ),
  quality = c(
    "replicate_structure.R",        # 2x2 構造
    "pair_origin.R",                # 対効果の出どころ
    "ion_quality.R",                # 反復間信頼性
    "choose_transform.R"            # 平均-分散関係
  ),
  stage1 = c(
    "analysis_final.R"              # 加法部分に予測結果の再現を求める
  ),
  coherence = c(
    "coherence_same_ground.R",      # まとまりの基本結果
    "pool_control.R",               # プール対照
    "connectivity_control.R",       # 連結性対照
    "norm_matched.R",               # ノルム整合対照
    "norm_summary.R",               # 戦略の遺伝子のノルム比（本文が引用）
    "rank_sweep.R",                 # 打ち切りの掃引
    "caveat_1_revised.R",           # 多重度、大きさ依存性、コリスミ酸族
    "recheck_cyto.R",               # 設計 (a)-(d) の確認
    "core_genes.R",                 # 中核遺伝子
    "core_vs_specific.R",           # 中核と固有部分
    "component_2_3.R"               # 成分の同定
  ),
  targets = c(
    "angles.R",                     # 角度分布、標的の位置
    "controllability_angle.R",      # 標的は戦略の向く方向に偏るか
    "interaction_test.R"            # 個別特異性
  ),
  isozyme = c(
    "isozyme_census.R",             # GPR の OR 群の数え上げ
    "fetch_alternatives.R",         # 等価遺伝子の解析と変種展開
    "verify_alt_semantics.R",       # 等価遺伝子が AND 群であることの検証
    "core_as_complex.R",            # 中核遺伝子と複合体
    "swap_representative.R",        # 代表の差し替え
    "swap_by_gene.R",               # 差し替え先ごとの内訳
    "core_isozymes.R",              # 中核 13 遺伝子 -> 7 単位
    "collapse_isozymes.R",          # 畳んだときのまとまり
    "collapse_controls.R",          # 低下の分解
    "collapse_by_group.R",          # 群ごとの寄与
    "isozyme_alignment.R",          # 群内の類似と戦略との揃い
    "pathway_collapsed.R",          # 畳んだうえでの戦略 vs 経路
    "truncation_interaction.R"      # 打ち切りの差の差
  ),
  figures = c(
    "fig1_overview.R",              # 図 1：解析の流れ（データ不要）
    "fig2_stage1.R",                # 図 2：第一段階の結果
    "fig3_coherence.R",             # 図 3：分位の分布と対照
    "fig4_rank.R",                  # 図 4：階数の掃引と差の差
    "biplot_core.R"                 # 図 5：成分 2-3 平面
  )
)

ORDER <- list(
  all      = c("download", "prepare", "quality", "stage1",
               "coherence", "targets", "isozyme", "figures"),
  analysis = c("quality", "stage1", "coherence", "targets", "isozyme", "figures"),
  figures  = c("figures")
)

###############################################################################
## 実行
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
what <- if (length(args)) args[1] else "all"
if (!(what %in% c(names(ORDER), "list", "from")))
  stop("使い方: Rscript run_all.R [all|analysis|figures|list|from <script.R>]")

if (what == "from") {
  ## 途中で止まった通し実行を、指定したスクリプトから再開する。
  ## 順序は all と同じで、指定したスクリプト自身も実行する。
  if (length(args) < 2L) stop("使い方: Rscript run_all.R from <script.R>")
  allsc <- unlist(STAGES[ORDER$all], use.names = FALSE)
  k <- match(args[2], allsc)
  if (is.na(k)) stop(sprintf("%s は実行順にありません。", args[2]))
  sel <- ORDER$all
  scripts <- allsc[k:length(allsc)]
} else {
  sel <- if (what == "list") ORDER$all else ORDER[[what]]
  scripts <- unlist(STAGES[sel], use.names = FALSE)
}

if (what == "list") {
  cat("段階と実行順:\n")
  for (s in sel) {
    cat(sprintf("\n[%s]\n", s))
    for (f in STAGES[[s]])
      cat(sprintf("  %-28s %s\n", f, if (file.exists(f)) "" else "← ありません")) }
  quit(save = "no") }

dir.create("logs", showWarnings = FALSE)
miss <- scripts[!file.exists(scripts)]
if (length(miss))
  stop(sprintf("次のスクリプトがありません:\n  %s", paste(miss, collapse = "\n  ")))

cat(sprintf("=== %s : %d 本を実行します ===\n\n", what, length(scripts)))
t0 <- Sys.time()
for (i in seq_along(scripts)) {
  f   <- scripts[i]
  stem <- sub("\\.R$", "", f)
  log <- file.path("logs", sprintf("%s_%s.log", stem, format(Sys.time(), "%Y%m%d_%H%M%S")))
  cat(sprintf("[%2d/%2d] %-28s -> %s\n", i, length(scripts), f, log))
  ## pbs/runR.sh は ln -sfn で <名前>_latest.log を張り替える。ここで同じ
  ## ことをしないと、PBS を通さず run_all.R で走らせたとき symlink が古い
  ## 実行を指したままになる。2026-12-03 に 41 本がその状態だった。
  link <- file.path("logs", sprintf("%s_latest.log", stem))
  if (file.exists(link) || nzchar(Sys.readlink(link))) unlink(link)
  if (!file.symlink(basename(log), link))
    cat(sprintf("        注意: %s を張り替えられませんでした。\n", link))
  ti <- Sys.time()
  st <- system2("Rscript", f, stdout = log, stderr = log)
  dt <- as.numeric(difftime(Sys.time(), ti, units = "mins"))
  if (st != 0L) {
    cat(sprintf("        失敗（終了コード %d、%.1f 分）。ログの末尾:\n", st, dt))
    writeLines(paste0("        ", tail(readLines(log, warn = FALSE), 15)))
    stop(sprintf("%s で止まりました。", f)) }
  cat(sprintf("        完了（%.1f 分）\n", dt))
}
cat(sprintf("\n=== 全 %d 本が完了しました（合計 %.1f 分）===\n", length(scripts),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat("\n--- 実行環境 ---\n"); print(sessionInfo())
writeLines(capture.output(sessionInfo()), file.path("logs", "sessionInfo.txt"))
cat("\nlogs/sessionInfo.txt を書きました。\n")
