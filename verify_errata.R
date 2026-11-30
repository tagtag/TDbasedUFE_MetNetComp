###############################################################################
## 報告書に書いた数値の出典確認 (report_errata.md 節 B)
##
## なぜ:
##   metnetcomp_report.tex の数値のうち、圧縮前の記録から書いたものがあり、
##   今日のログで直接確認していない。田村先生に送る前に確定させる。
##   とくに §3.2「補正後に生き残った標的は succ_c のみ」は第一段階の結論
##   そのものなので、CSV を直接読んで数える。
##
## ここで確認できるもの(ファイルから直接):
##   B-1 §3.2 第一段階の生き残り (FINAL_target_level.csv, FINAL_cluster_level.csv)
##   B-2 §2.3 iML1515 遺伝子の被覆率 0.921
##   B-3 §2.2 amp_c の 78 戦略(HTML 実体参照のバグ)
##   B-4 §8   化合物とイオンの対応の重複
##
## ここで確認できないもの(ログを grep する。末尾にコマンドを出す):
##   §2.1 反復構造、§3.3 反復間信頼性、§4.1 分散安定化
##
## 出力: verify_errata.txt(画面と同じもの)
##
## Rscript verify_errata.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
say <- function(...) cat(sprintf(...))
has <- function(f) if (file.exists(f)) TRUE else { say("  %s がありません\n", f); FALSE }

###############################################################################
## B-1. §3.2 第一段階で生き残った標的
###############################################################################
cat("========== B-1. §3.2 第一段階の生き残り ==========\n")
if (has("FINAL_target_level.csv")) {
  t1 <- fread("FINAL_target_level.csv")
  say("列: %s\n", paste(names(t1), collapse = ", "))
  pc <- intersect(c("p","pval","p_value","obs_p"), names(t1))[1]
  qc <- intersect(c("q","qval","q_value","fdr","BH"),  names(t1))[1]
  say("標的 %d 件\n", nrow(t1))
  if (!is.na(pc)) say("p < 0.05: %d / p < 0.01: %d / 最小 p %.4g\n",
                      sum(t1[[pc]] < 0.05, na.rm=TRUE),
                      sum(t1[[pc]] < 0.01, na.rm=TRUE), min(t1[[pc]], na.rm=TRUE))
  if (!is.na(qc)) {
    say("q < 0.1 : %d / q < 0.05: %d / 最小 q %.4g\n",
        sum(t1[[qc]] < 0.1, na.rm=TRUE), sum(t1[[qc]] < 0.05, na.rm=TRUE),
        min(t1[[qc]], na.rm=TRUE))
    cat("\nq の小さい順に 8 件:\n")
    print(head(t1[order(t1[[qc]])], 8)) }
}
if (has("FINAL_cluster_level.csv")) {
  c1 <- fread("FINAL_cluster_level.csv")
  say("\nクラスタ %d 件。列: %s\n", nrow(c1), paste(names(c1), collapse = ", "))
  for (cc in intersect(c("q_med","q_min","p_med","p_min"), names(c1)))
    say("  %s < 0.1: %d / 最小 %.4g\n", cc, sum(c1[[cc]] < 0.1, na.rm=TRUE),
        min(c1[[cc]], na.rm=TRUE))
  oc <- intersect(c("p_min","q_min","p_med","q_med"), names(c1))[1]
  if (!is.na(oc)) { cat("\n最も有意なクラスタ 8 件:\n"); print(head(c1[order(c1[[oc]])], 8)) }
}
cat("\n→ 報告書の記述「補正後に生き残った標的は succ_c の 1 件のみ」が\n")
cat("  上の数字と合っているかを確認する。合っていなければ本文を直す。\n")

###############################################################################
## B-2. §2.3 iML1515 遺伝子の被覆率
###############################################################################
cat("\n========== B-2. §2.3 遺伝子被覆率 ==========\n")
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]; measured_b <- unique(strain2b[!is.na(strain2b)])
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
mg <- unique(unlist(lapply(mod$genes, function(g) g$id)))
mg <- mg[grepl("^b[0-9]{4}$", mg)]
say("iML1515 の遺伝子 %d / Keio で測定済み %d / 被覆率 %.3f\n",
    length(mg), sum(mg %in% measured_b), mean(mg %in% measured_b))
say("(報告書の記述は 0.921)\n")

###############################################################################
## B-3. §2.2 amp_c の戦略数
###############################################################################
cat("\n========== B-3. §2.2 HTML 実体参照のバグ ==========\n")
S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
say("全戦略 %s / 標的 %d\n", format(nrow(S), big.mark=","), uniqueN(S$target_id))
say("内訳: _c %s / _p %s / _e %s\n",
    format(S[grepl("_c$", target_id), .N], big.mark=","),
    format(S[grepl("_p$", target_id), .N], big.mark=","),
    format(S[grepl("_e$", target_id), .N], big.mark=","))
say("amp_c の戦略数: %d (報告書の記述は 78)\n", S[target_id == "amp_c", .N])
amb <- grep("&", S$target_id, value = TRUE)
say("標的名に & を含むもの: %d\n", length(unique(amb)))

###############################################################################
## B-4. §8 化合物とイオンの対応
###############################################################################
cat("\n========== B-4. §8 化合物とイオンの重複 ==========\n")
f <- c("compound_ion_map.csv", "kegg_ion_map.csv", "aux/compound_ion_map.csv")
f <- f[file.exists(f)]
if (length(f)) { mp <- fread(f[1])
  say("%s: %d 行、列 %s\n", f[1], nrow(mp), paste(names(mp), collapse=", "))
  kc <- intersect(c("kegg_id","compound","cid"), names(mp))[1]
  ic <- intersect(c("ion","ion_id","ion_index"), names(mp))[1]
  if (!is.na(kc) && !is.na(ic)) {
    sig <- mp[, .(s = paste(sort(unique(get(ic))), collapse=" ")), by = kc]
    say("化合物 %d / 区別できるイオン集合 %d (%.1f%% が他と同一)\n",
        nrow(sig), uniqueN(sig$s), 100*(1 - uniqueN(sig$s)/nrow(sig))) }
} else cat("  対応表の CSV が見つかりません。analysis_final.R のログを見てください。\n")

###############################################################################
## 5. ログで確認するもの
###############################################################################
cat("\n========== ログで確認するもの ==========\n")
cat("以下を実行して、報告書の数値と突き合わせてください。\n\n")
cat("  # §2.1 反復構造 (+0.518/+0.757, -0.759/-0.878, 92.7%/98.6%, -0.012, 51.3%/50.9%)\n")
cat("  grep -hE '相関|分割|符号' logs/replicate_structure_*.log logs/pair_origin_*.log 2>/dev/null | head -30\n\n")
cat("  # §3.3 反復間信頼性 (中央値 0.233 / 0.388)\n")
cat("  grep -hE '信頼性|級内|ICC|中央値' logs/ion_quality_*.log 2>/dev/null | head -20\n\n")
cat("  # §4.1 分散安定化 (0.32/0.42、残存傾き -3.0/-3.7/+4.6)\n")
cat("  grep -hE '安定化|傾き|指数' logs/choose_transform_*.log 2>/dev/null | head -20\n\n")
cat("  # ログがない場合は pbs/*.log も見る\n")
cat("  ls -t logs/ pbs/*.log 2>/dev/null | head -40\n")
