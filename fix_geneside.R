###############################################################################
## 遺伝子側のスクリプトを設計 (b) に戻す
##
## patch_selection.R は全 19 本に「_c 限定 + 標的内除去」= 設計 (d) を入れた。
## (d) が正しいのは標的側だけである。遺伝子側（coherence）では同じ遺伝子集合を
## 標的の数だけ数えるのは疑似反復なので、大域除去が正しい = 設計 (b)。
##
##   (b) _c のみ x 大域除去   遺伝子側（coherence, 角度, 連結性, ノルム）
##   (d) _c のみ x 標的内除去 標的側（標的の予測, 制御性, 交互作用）
##
## 直す内容（_c 限定は残し、除去だけ戻す）:
##   [!duplicated(paste(target_id, gkey))] -> [!duplicated(gkey)]
##
## Rscript fix_geneside.R          # 差分を印字するだけ
## Rscript fix_geneside.R apply    # 実際に書き換える
###############################################################################
args  <- commandArgs(trailingOnly = TRUE)
APPLY <- length(args) >= 1 && args[1] == "apply"

## 遺伝子側 = 標的ラベルを使わない解析
GENESIDE <- c("coherence_same_ground.R", "pool_control.R", "rank_sweep.R",
              "caveat_1_revised.R", "caveats_1_2.R", "connectivity_control.R",
              "norm_matched.R", "component_2_3.R", "replicate_mode.R",
              "strategy_enrichment.R", "strategy_enrichment2.R",
              "strategy_enrichment3.R")
OLD <- "[!duplicated(paste(target_id, gkey))]"
NEW <- "[!duplicated(gkey)]"

ok <- skip <- character(0)
for (f in GENESIDE) {
  if (!file.exists(f)) { skip <- c(skip, paste0(f, "(無)")); next }
  x <- readLines(f, warn = FALSE)
  i <- grep(OLD, x, fixed = TRUE)
  if (!length(i)) { skip <- c(skip, paste0(f, "(該当なし)")); next }
  cat(sprintf("--- %s ---\n", f))
  for (k in i) {
    new <- sub(OLD, NEW, x[k], fixed = TRUE)
    cat(sprintf("  %4d - %s\n       + %s\n", k, trimws(x[k]), trimws(new)))
    x[k] <- new }
  if (APPLY) writeLines(x, f)
  ok <- c(ok, f)
}
cat(sprintf("\n========== %s ==========\n", if (APPLY) "書き換えた" else "差分のみ"))
cat(sprintf("戻した %2d 本: %s\n", length(ok), paste(ok, collapse=" ")))
if (length(skip)) cat(sprintf("対象外 %2d 本: %s\n", length(skip), paste(skip, collapse=" ")))
cat("\n標的側（interaction_test.R / angles.R / controllability.R /\n")
cat("target_direction.R / target_shortlist.R / consume_hypothesis.R /\n")
cat("component_readout*.R）は (d) のままで正しい。触らない。\n")
if (!APPLY) cat("\n実行するには: Rscript fix_geneside.R apply\n")
