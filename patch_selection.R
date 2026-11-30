###############################################################################
## 戦略選択ブロックを宣言どおりの設計に戻す
##
## 破れ: strategy_enrichment.R:86 で選択ブロックを新規に書き、第一期の
##       grepl("_c$", target_id) を引き継がなかった。同 102 行の重複除去も
##       標的をまたいで大域的だった。以降 18 本がこのブロックを複製している。
##
## 直す内容（各ファイル 1 行）:
##   U <- X[cond][!duplicated(gkey)]
##     -> U <- X[cond & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
##   U <- X[!duplicated(gkey)]
##     -> U <- X[grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
##
## 安全策:
##   - 元を .bak2 に保存（既にあれば上書きしない）
##   - 一致しなかったファイルは名指しで報告し、黙って通さない
##   - 既に直っているファイルは飛ばす（冪等）
##   - 第一期 analysis_*.R は元から _c 限定なので対象外
##   - recheck_cyto.R は四通りを意図的に作るので対象外
##
## Rscript patch_selection.R          # 差分を印字するだけ
## Rscript patch_selection.R apply    # 実際に書き換える
###############################################################################
args  <- commandArgs(trailingOnly = TRUE)
APPLY <- length(args) >= 1 && args[1] == "apply"

SKIP <- c("recheck_cyto.R", "patch_selection.R", "make_job.R", "setup_logging.R",
          "get_raw.R", "build_raw_tensor.R", "check_raw_labels.R", "ion_quality.R",
          "choose_transform.R", "build_tensor.R", "replicate_structure.R",
          "pair_origin.R", "variance_components.R", "assemble_tensor.R", "hosvd.R")
files <- setdiff(list.files(".", pattern = "\\.R$"), SKIP)
files <- files[!grepl("^analysis_", files)]          # 第一期は元から _c 限定
files <- files[vapply(files, function(f)
            any(grepl("minimal_strategies", readLines(f, warn=FALSE), fixed=TRUE)), TRUE)]
cat(sprintf("対象 %d 本\n\n", length(files)))

RE1 <- "^(\\s*)U\\s*<-\\s*([A-Za-z_][A-Za-z0-9_.]*)\\[([^]]*)\\]\\[!duplicated\\(gkey\\)\\]\\s*$"
RE2 <- "^(\\s*)U\\s*<-\\s*([A-Za-z_][A-Za-z0-9_.]*)\\[!duplicated\\(gkey\\)\\]\\s*$"
## 二文が 1 行に入っている形（component_readout.R:71）
RE3 <- "^(.*;)\\s*U\\s*<-\\s*([A-Za-z_][A-Za-z0-9_.]*)\\[!duplicated\\(gkey\\)\\]\\s*$"

ok <- miss <- done <- character(0)
for (f in files) {
  x <- readLines(f, warn = FALSE)
  if (any(grepl("paste(target_id, gkey)", x, fixed = TRUE))) { done <- c(done, f); next }
  i1 <- grep(RE1, x); i2 <- grep(RE2, x); i3 <- setdiff(grep(RE3, x), c(i1, i2))
  if (!length(i1) && !length(i2) && !length(i3)) { miss <- c(miss, f); next }
  cat(sprintf("--- %s ---\n", f))
  for (i in i3) {
    new <- sub(RE3, "\\1 U <- \\2[grepl(\"_c$\", target_id)][!duplicated(paste(target_id, gkey))]", x[i])
    cat(sprintf("  %4d - %s\n       + %s\n", i, trimws(x[i]), trimws(new))); x[i] <- new }
  for (i in i1) {
    new <- sub(RE1, "\\1U <- \\2[\\3 & grepl(\"_c$\", target_id)][!duplicated(paste(target_id, gkey))]", x[i])
    cat(sprintf("  %4d - %s\n       + %s\n", i, trimws(x[i]), trimws(new))); x[i] <- new }
  for (i in i2) {
    new <- sub(RE2, "\\1U <- \\2[grepl(\"_c$\", target_id)][!duplicated(paste(target_id, gkey))]", x[i])
    cat(sprintf("  %4d - %s\n       + %s\n", i, trimws(x[i]), trimws(new))); x[i] <- new }
  if (APPLY) {
    if (!file.exists(paste0(f, ".bak2"))) file.copy(f, paste0(f, ".bak2"))
    writeLines(x, f) }
  ok <- c(ok, f)
}

cat(sprintf("\n========== %s ==========\n", if (APPLY) "書き換えた" else "差分のみ（apply で実行）"))
cat(sprintf("直した   %2d 本: %s\n", length(ok),   paste(ok,   collapse=" ")))
cat(sprintf("既に済み %2d 本: %s\n", length(done), paste(done, collapse=" ")))
if (length(miss)) {
  cat(sprintf("\n*** 一致しなかった %d 本。手で確認してください ***\n", length(miss)))
  for (f in miss) {
    cat(sprintf("\n--- %s ---\n", f)); x <- readLines(f, warn=FALSE)
    for (i in grep("duplicated|all_meas|okk|target_id", x)) cat(sprintf("  %4d %s\n", i, x[i])) } }
if (!APPLY) cat("\n実行するには: Rscript patch_selection.R apply\n")
