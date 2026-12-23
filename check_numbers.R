###############################################################################
## 論文に書いた数を、一次資料と出力 CSV から機械的に出し直して突き合わせる
##
## 目的:
##   本文の記述どおりに絞り込んだとき同じ数になるかを確かめる。
##   これまでに、本文がスクリプトの絞り込みを正確に写していない例が 3 件
##   見つかっている（標的の絞り込みが戦略に掛かること、KEGG ID が測定済みで
##   ある条件、166 の導出）。同種の食い違いを残さないための点検である。
##
## 方針:
##   一つの項目が取れなくても止まらない。取得できなければ「取得失敗」と出す。
##   tensor_all.rds は読まない。ログインノードで走る。
##
## 出力: 標準出力と check_numbers.csv
##
## Rscript check_numbers.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

MINN <- 5L          # 遺伝子集合の下限。isozyme_alignment.R と同じ
AUX  <- "aux"
RES  <- list()

say <- function(...) cat(sprintf(...))

## 主張と再計算を 1 行ずつ記録する。f はエラーを投げてよい。
claim <- function(id, text, stated, f, digits = NA_integer_) {
  got <- tryCatch(f(), error = function(e) structure(NA_real_, msg = conditionMessage(e)))
  msg <- attr(got, "msg")
  if (!is.null(msg)) {
    verdict <- "取得失敗"; shown <- msg
  } else if (length(got) != 1L) {
    ## 列名や絞り込みが合わないと長さ 0 が返る。以前はここで if が
    ## 落ちて点検全体が止まっていた（2026-12-23）。
    verdict <- "取得失敗"
    shown <- sprintf("値が %d 個", length(got))
  } else if (is.na(got)) {
    verdict <- "取得失敗"; shown <- "NA"
  } else {
    a <- if (is.na(digits)) got else round(got, digits)
    b <- if (is.na(digits)) stated else round(stated, digits)
    verdict <- if (isTRUE(all.equal(a, b))) "一致" else "不一致"
    shown <- format(a)
  }
  RES[[length(RES) + 1L]] <<- data.table(id = id, text = text,
      stated = format(stated), recomputed = shown, verdict = verdict)
  say("  %-26s 論文 %-10s 再計算 %-10s %s\n", id, format(stated), shown, verdict)
  invisible(got) }

grab <- function(f) { p <- file.path(AUX, f)
  if (!file.exists(p)) stop(sprintf("%s がありません", p)); p }

###############################################################################
## 1. 材料
###############################################################################
say("材料を読み込み中...\n")
H <- readRDS("hosvd.rds"); strain <- H$meta$strain; rm(H); invisible(gc())

gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
s2b <- name2b[strain]

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
all_b <- unique(vapply(mod$genes, function(g) g$id, ""))
g2s <- list()
for (rx in mod$reactions) {
  ru <- rx$gene_reaction_rule; sub <- rx$subsystem
  if (is.null(ru) || !nzchar(trimws(ru))) next
  if (is.null(sub) || !nzchar(sub)) next
  for (b in unique(unlist(regmatches(ru, gregexpr("b[0-9]{4}", ru)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }

univ <- which(!is.na(s2b) & (s2b %in% names(g2s)))
measured_b <- unique(s2b[univ])
b2strain <- setNames(strain[univ], s2b[univ])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")

###############################################################################
## 2. データベースと解析対象
###############################################################################
say("\n===== データベースと解析対象 =====\n")
claim("戦略の総数", "26,792 minimal strategies", 26792, function() nrow(S0))
claim("標的の総数", "443 target metabolites", 443, function() uniqueN(S0$target_id))
claim("細胞質の戦略", "20,967 cytosolic", 20967,
      function() sum(grepl("_c$", S0$target_id)))
claim("ペリプラズムの戦略", "3,998 periplasmic", 3998,
      function() sum(grepl("_p$", S0$target_id)))
claim("細胞外の戦略", "1,827 extracellular", 1827,
      function() sum(grepl("_e$", S0$target_id)))

claim("iML1515 の遺伝子", "1,516 genes", 1516, function() length(all_b))
claim("部分系注釈つき", "1,515 annotated", 1515,
      function() length(intersect(names(g2s), all_b)))
claim("測定済み遺伝子", "1,333 measured", 1333,
      function() length(intersect(unique(s2b[!is.na(s2b)]), all_b)))
claim("測定割合", "0.879", 0.879,
      function() length(intersect(unique(s2b[!is.na(s2b)]), all_b)) / length(all_b), 3)
claim("母集団（株）", "1,338 strains", 1338, function() length(univ))
claim("母集団の異なる遺伝子", "1,333 distinct genes", 1333,
      function() length(unique(s2b[univ])))

## 細胞質戦略に現れる遺伝子
gc_all <- unique(unlist(gb[grepl("_c$", S0$target_id)]))
claim("細胞質戦略の遺伝子", "373 genes", 373, function() length(gc_all))
claim("うち測定済み", "344 measured", 344,
      function() length(intersect(gc_all, measured_b)))
claim("その割合", "0.922", 0.922,
      function() length(intersect(gc_all, measured_b)) / length(gc_all), 3)

###############################################################################
## 2b. 測定データ側の流れ（論文の表 2 用）
###############################################################################
say("\n===== 株の数（3 通りあるので別々に照合する） =====\n")
claim("テンソルの K", "3,784 strains in the tensor", 3784, function() length(strain))
claim("生データの株", "3,810 strains in the raw files", 3810, function() {
  if (!file.exists("fuhrer_tensor_index.rds"))
    stop("fuhrer_tensor_index.rds がありません")
  length(readRDS("fuhrer_tensor_index.rds")$strain_name) })
claim("生データのサンプル", "15,540 samples", 15540, function() {
  if (!file.exists("fuhrer_tensor_index.rds"))
    stop("fuhrer_tensor_index.rds がありません")
  sum(readRDS("fuhrer_tensor_index.rds")$strain_nrep) })
say("  z 値の N = 3,807 は fuhrer_cache.rds を読む必要があるため\n")
say("  check_strains.R で確かめる。\n")

say("\n===== 測定データ側の流れ =====\n")
n_strain  <- length(strain)
n_mapped  <- sum(!is.na(s2b))
n_in_mod  <- sum(!is.na(s2b) & (s2b %in% all_b))
n_annot   <- length(univ)
say("  Keio で測定された株                     %5d\n", n_strain)
say("  株名が b 番号に解決できる               %5d\n", n_mapped)
say("  その遺伝子が iML1515 に載っている        %5d\n", n_in_mod)
say("  その遺伝子に部分系の注釈がある（母集団） %5d\n", n_annot)
say("  母集団に現れる異なる遺伝子              %5d\n", length(unique(s2b[univ])))
RES[[length(RES) + 1L]] <- data.table(id = "測定側の流れ",
  text = sprintf("%d -> %d -> %d -> %d", n_strain, n_mapped, n_in_mod, n_annot),
  stated = "-", recomputed = "-", verdict = "参考")

###############################################################################
## 3. 遺伝子側の集合（isozyme_alignment.R と同じ手順）
###############################################################################
say("\n===== 遺伝子側の集合 =====\n")
okk  <- vapply(gb, function(v) all(v %in% measured_b), TRUE)
isc  <- grepl("_c$", S0$target_id)
gkey <- vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse = " "), "")

n_rows <- sum(okk & isc)
U      <- S0[okk & isc][!duplicated(gkey[okk & isc])]
sb     <- lapply(strsplit(U$genes_b, " "), unique)
n_ded  <- length(sb)
keep   <- vapply(sb, function(v) all(v %in% names(b2strain)) &&
                   length(unique(b2strain[v])) >= MINN, TRUE)
sb     <- sb[keep]

claim("細胞質かつ全測定の行", "1,217 strategies", 1217, function() n_rows)
claim("重複除去後", "965 distinct sets", 965, function() n_ded)
claim("5 遺伝子以上まで絞った後", "945 deletion gene sets", 945, function() length(sb))
claim("プール", "245 genes", 245,
      function() length(sort(unique(unlist(sb)))))

say("\n  重複除去後 %d、5 遺伝子未満を落として %d。差は %d 集合。\n",
    n_ded, length(sb), n_ded - length(sb))

###############################################################################
## 4. 等価遺伝子
###############################################################################
say("\n===== 等価遺伝子 =====\n")
if (file.exists("fetch_alternatives.csv")) {
  FA <- fread("fetch_alternatives.csv")
  say("  fetch_alternatives.csv の列: %s\n", paste(names(FA), collapse = ", "))
} else say("  fetch_alternatives.csv がありません。変種数の確認は飛ばす。\n")

if (file.exists("verify_alt_semantics.csv")) {
  VA <- fread("verify_alt_semantics.csv")
  say("  verify_alt_semantics.csv の列: %s / 行 %d\n",
      paste(names(VA), collapse = ", "), nrow(VA))
} else say("  verify_alt_semantics.csv がありません。\n")

###############################################################################
## 5. 経路（pathway_collapsed.R と同じ手順）
###############################################################################
say("\n===== 経路 =====\n")
## pathway_collapsed.R の NONPATH と一字一句そろえること。
NONPATH <- c("Extracellular exchange", "Biomass and maintenance functions",
             "Transport, Outer Membrane", "Transport, Outer Membrane Porin",
             "Transport, Inner Membrane", "Inorganic Ion Transport and Metabolism",
             "Murein Recycling", "Unassigned")
ub   <- unname(s2b[univ])
subs <- sort(unique(unlist(g2s[ub])))
pw   <- lapply(subs, function(s) which(vapply(ub, function(b) s %in% g2s[[b]], TRUE)))
names(pw) <- subs
pw_keep <- pw[lengths(pw) >= MINN & !(names(pw) %in% NONPATH)]
claim("部分系の総数", "（本文に記載なし）", length(subs), function() length(subs))
claim("5 遺伝子以上", "（本文に記載なし）", sum(lengths(pw) >= MINN),
      function() sum(lengths(pw) >= MINN))
claim("経路", "28 pathways", 28, function() length(pw_keep))

###############################################################################
## 6. 出力 CSV から読む結果
###############################################################################
say("\n===== 出力 CSV から読む結果 =====\n")
rd <- function(f, g) function() { if (!file.exists(f)) stop(sprintf("%s がありません", f))
  g(fread(f)) }

claim("まとまり（成分 2-3）", "0.965", 0.965,
      rd("fig3_coherence.csv", function(D) D[label == "deletion strategies", med]), 3)
claim("プール対照", "0.52", 0.526,
      rd("fig3_coherence.csv", function(D) D[label == "pool-matched random", med]), 3)
claim("連結性対照", "0.530", 0.530,
      rd("fig3_coherence.csv", function(D) D[label == "adjacency-matched", med]), 3)
claim("ノルム対照", "0.523", 0.523,
      rd("fig3_coherence.csv", function(D) D[label == "magnitude-matched", med]), 3)
## 図 3B の生育量の行は confound_growth_sets.csv から引いた集合ごとの分位の
## 中央値である。confound_controls.csv の med_control と一致するはずなので、
## 両方を照合しておく（2026-12-23）。
claim("生育量対照（図 3B）", "0.480", 0.480,
      rd("fig3_coherence.csv", function(D) D[label == "growth-matched", med]), 3)
claim("経路", "0.792", 0.792,
      rd("fig3_coherence.csv", function(D) D[label == "annotated pathways", med]), 3)
claim("ノルム対照（全階数）", "0.426", 0.426,
      rd("norm_matched.csv", function(D) median(D[space == "full", pct_norm_set])), 3)
## 形 B（帰無を取り替える形）は本文から削除した。冗長であり、形 A の
## 0.523 と対比較 789/945 で同じことが言えるため。pct_norm 列は記録として
## 残してあるが、本文が引用しないので照合の対象にしない。
claim("ノルム比 c23", "1.13", 1.13,
      rd("norm_summary.csv", function(D) D[space == "c23", ratio]), 2)
claim("ノルム比 full", "1.11", 1.11,
      rd("norm_summary.csv", function(D) D[space == "full", ratio]), 2)
claim("ノルム比の p c23", "0.010", 0.010,
      rd("norm_summary.csv", function(D) D[space == "c23", p_wilcox]), 3)
claim("ノルム比の p full", "0.0026", 0.0026,
      rd("norm_summary.csv", function(D) D[space == "full", p_wilcox]), 4)
claim("プール対照（全階数）", "0.534", 0.534,
      rd("connectivity_control.csv", function(D) median(D[space == "full", pct_pool])), 3)
claim("連結性対照（全階数）", "0.517", 0.517,
      rd("connectivity_control.csv", function(D) median(D[space == "full", pct_connected])), 3)
claim("戦略（全階数）", "0.906", 0.906,
      rd("pathway_collapsed.csv", function(D) D[rank == "full", strat_base]), 3)
claim("経路（全階数）", "0.843", 0.843,
      rd("pathway_collapsed.csv", function(D) D[rank == "full", path_base]), 3)

claim("畳んだ後の戦略", "0.843", 0.843,
      rd("pathway_collapsed.csv", function(D) D[rank == "c23", strat_collapsed]), 3)
claim("畳んだ後の経路", "0.757", 0.757,
      rd("pathway_collapsed.csv", function(D) D[rank == "c23", path_collapsed]), 3)
claim("畳んだ後の p", "0.15", 0.15,
      rd("pathway_collapsed.csv", function(D) D[rank == "c23", p_collapsed_med]), 2)

claim("差の差（畳む）", "+0.102", 0.102,
      rd("truncation_interaction.csv", function(D) D[grepl("^local", kind), diff]), 3)
claim("差の差（生）", "+0.074", 0.074,
      rd("truncation_interaction.csv", function(D) D[kind == "raw", diff]), 3)
claim("差の差（無作為）", "+0.064", 0.064,
      rd("truncation_interaction.csv", function(D) D[grepl("^random", kind), diff]), 3)

claim("成分 1 のみ", "-0.160", -0.160,
      rd("rank_sweep.csv", function(D) D[rank == "1:1", diff]), 3)
claim("成分 1 のみ 戦略の分位", "0.330", 0.330,
      rd("rank_sweep.csv", function(D) D[rank == "1:1", med_strategy]), 3)
claim("成分 2-3", "+0.444", 0.444,
      rd("rank_sweep.csv", function(D) D[rank == "2:3", diff]), 3)
claim("全階数", "+0.385", 0.385,
      rd("rank_sweep.csv", function(D) D[rank == "full", diff]), 3)

claim("群内の対 cos", "+0.032", 0.032,
      rd("isozyme_alignment.csv", function(D) D[rank == "c23", cos_in]), 3)
claim("無作為な対 cos", "+0.029", 0.029,
      rd("isozyme_alignment.csv", function(D) D[rank == "c23", cos_rand]), 3)
claim("LOO 群内", "+0.576", 0.576,
      rd("isozyme_alignment.csv", function(D) D[rank == "c23", lo_in]), 3)
claim("LOO 群外", "+0.394", 0.394,
      rd("isozyme_alignment.csv", function(D) D[rank == "c23", lo_out]), 3)

claim("群ごとの cos 中央値", "-0.104", -0.104,
      rd("collapse_by_group.csv", function(D)
         median(D[rank == "c23" & !is.na(cos_within), cos_within])), 3)
claim("戦略に現れる群", "26 groups", 26,
      rd("collapse_by_group.csv", function(D)
         nrow(D[rank == "c23" & !is.na(cos_within)])))

###############################################################################
## 6b. 対照の全階数の値（表 2 を 2 列にするため）
###############################################################################
say("\n===== 対照の値（成分 2-3 / 全階数） =====\n")
tryCatch({
  CC <- fread("connectivity_control.csv"); NM <- fread("norm_matched.csv")
  PC <- fread("pathway_collapsed.csv")
  for (sp in c("c23", "full")) {
    say("  [%s] 戦略 %.3f / プール %.3f / 連結性 %.3f / ノルム %.3f\n", sp,
        median(CC[space == sp, pct_strategy]), median(CC[space == sp, pct_pool]),
        median(CC[space == sp, pct_connected]), median(NM[space == sp, pct_norm_set])) }
  say("  経路 c23 %.3f / full %.3f\n", PC[rank == "c23", path_base],
      PC[rank == "full", path_base])
}, error = function(e) say("  取得失敗: %s\n", conditionMessage(e)))

###############################################################################
## 7. 第一段階と図 5
###############################################################################
claim("ノルムで再現される割合", "5.1%", 0.051,
      rd("check_norm_gap.csv", function(D) D[space == "c23", share_explained]), 3)
claim("ノルムで再現される割合（全階数）", "-18.3%", -0.183,
      rd("check_norm_gap.csv", function(D) D[space == "full", share_explained]), 3)
claim("戦略が上回る対 c23", "789", 789,
      rd("check_norm_gap.csv", function(D)
         round(D[space == "c23", frac_above * n_sets])))
claim("戦略が上回る対 full", "799", 799,
      rd("check_norm_gap.csv", function(D)
         round(D[space == "full", frac_above * n_sets])))

## 大きさ別の内訳（結果節。まとまりが大きさに一様でないこと）
bsz <- function(bd, col) rd("check_norm_gap_bysize.csv",
  function(D) D[space == "c23" & band == bd, get(col)])
for (z in list(c("5-10","61","0.416"), c("11-20","206","0.961"),
               c("21-30","495","0.975"), c("31-50","177","0.948"),
               c("51+","6","0.553"))) {
  claim(sprintf("大きさ %s の戦略数", z[1]), z[2], as.numeric(z[2]),
        bsz(z[1], "n_sets"))
  claim(sprintf("大きさ %s の分位", z[1]), z[3], as.numeric(z[3]),
        bsz(z[1], "med_strategy"), 3) }
claim("11-50 の戦略数の合計", "878", 878,
      rd("check_norm_gap_bysize.csv", function(D)
         sum(D[space == "c23" & band %in% c("11-20","21-30","31-50"), n_sets])))

gap <- function(sp, lab, v) rd("check_control_gaps.csv",
  function(D) D[space == sp & control == lab, share_explained])
claim("説明割合 プール c23", "5.7%", 0.057, gap("c23", "プール"), 3)
claim("説明割合 連結性 c23", "6.5%", 0.065, gap("c23", "連結性"), 3)
claim("説明割合 経路 c23", "62.8%", 0.628, gap("c23", "経路"), 3)
claim("説明割合 経路 full", "84.4%", 0.844, gap("full", "経路"), 3)
## 考察: 経路で説明できる割合が、成分 2–3 で全階数の値から何割減るか
claim("経路の説明割合の相対的な減少", "26%", 26, function()
  round(100 * (gap("full", "経路")() - gap("c23", "経路")()) / gap("full", "経路")()))
claim("説明割合 プール full", "8.4%", 0.084, gap("full", "プール"), 3)
claim("説明割合 連結性 full", "4.3%", 0.043, gap("full", "連結性"), 3)
claim("説明割合 ノルム c23", "5.1%", 0.051, gap("c23", "ノルム"), 3)
claim("説明割合 ノルム full", "-18.3%", -0.183, gap("full", "ノルム"), 3)

###############################################################################
## 7b. 交絡の対照（取得順・染色体上の位置・生育量）
##   threats.md の #9 #10 #11。2026-12-03 に追加した。
###############################################################################
say("\n===== 交絡の対照 =====\n")
cf <- function(stg, key, col, sp = NA_character_) rd("confound_controls.csv",
  function(D) if (is.na(sp)) D[stage == stg & grepl(key, property), get(col)]
              else D[stage == stg & grepl(key, property) & space == sp, get(col)])
zp <- function(key, col) rd("confound_pairs.csv",
  function(D) D[grepl(key, property) & space == "c23", get(col)])

claim("生育量対照", "0.480", 0.480, cf(2, "生育量", "med_control", "c23"), 3)
claim("生育量対照（全階数）", "0.466", 0.466, cf(2, "生育量", "med_control", "full"), 3)
claim("取得順 集合内距離の分位", "0.688", 0.688, cf(1, "取得順", "med_pctile"), 3)
claim("座位 集合内距離の分位", "0.642", 0.642, cf(1, "染色体", "med_pctile"), 3)
claim("取得順 固まっている割合", "28.4%", 0.284, cf(1, "取得順", "frac_tighter"), 3)
claim("座位 固まっている割合", "30.1%", 0.301, cf(1, "染色体", "frac_tighter"), 3)
claim("取得順 近い対の cos", "0.122", 0.122, zp("取得順", "med_near"), 3)
claim("取得順 残りの対の cos", "0.020", 0.020, zp("取得順", "med_far"), 3)
claim("取得順 近い対の p", "0.0006", 0.0006, zp("取得順", "p_near"), 4)
claim("座位 近い対の cos", "0.078", 0.078, zp("染色体", "med_near"), 3)
claim("座位 残りの対の cos", "0.018", 0.018, zp("染色体", "med_far"), 3)
claim("座位 近い対の p", "0.10", 0.10, zp("染色体", "p_near"), 2)
claim("取得順 rho", "0.001", 0.001, zp("取得順", "rho"), 3)
claim("座位 rho", "-0.007", -0.007, zp("染色体", "rho"), 3)
claim("取得順 rho の p", "0.62", 0.62, zp("取得順", "p_rho"), 2)
claim("座位 rho の p", "0.0012", 0.0012, zp("染色体", "p_rho"), 4)

###############################################################################
## 7c. CSV はあるが照合していなかった量
##   coherence_same_ground.csv（まとまりの一次出典）
##   ion_quality_pos/neg.csv（イオンの信頼性。序論）
##   angles.csv（平均方向と平均合成長。結果節）
###############################################################################
say("\n===== まとまりの一次出典（全階数）=====\n")
## coherence_same_ground.R は別の種で自分の帰無を引くので、
## pathway_collapsed.R が出す 0.906 とは引き直しのぶんだけずれる。
## 一致を求めるのではなく、ずれが小さいことを確かめる。
## 差そのものは引き直すたびに変わるので、特定の値を照合するのは脆い。
## 小数 2 桁に丸めて 0.00、つまり差が 0.005 未満であることを確かめる。
claim("独立計算どうしの差（全階数、2 桁）", "0.00", 0.00,
      function() abs(median(fread("coherence_same_ground.csv")[kind == "strategy", pctile]) -
                     fread("pathway_collapsed.csv")[rank == "full", strat_base]), 2)
claim("戦略の数（一次出典）", "945", 945,
      rd("coherence_same_ground.csv", function(D) nrow(D[kind == "strategy"])))
claim("経路の数（一次出典）", "28", 28,
      rd("coherence_same_ground.csv", function(D) nrow(D[kind == "pathway"])))

###############################################################################
## 7d. 既存の CSV から照合できる残りの量（2026-12-03 追加）
##   check_coverage.R が挙げた未照合の数値のうち、CSV に値があるもの。
##   行の選び方をここに残すことが目的である。手打ちの数値は、どの行から
##   取ったかの記録が残らない。
###############################################################################
say("\n===== 株と遺伝子の数え上げ =====\n")
## この節の数は 2b 節が n_mapped などとして計算し say() で表示していたが、
## claim() にしていなかったので照合の対象外だった。式はそのまま使う。
claim("b 番号に解決できる株", "3,755", 3755, function() sum(!is.na(s2b)))
claim("iML1515 に載っている株", "1,338", 1338,
      function() sum(!is.na(s2b) & (s2b %in% all_b)))
claim("戦略に現れない株", "1,093", 1093, function() length(univ) - 245L)

say("\n===== 代表の差し替え =====\n")
## mode は 2 通り。random は群から一様（元のままもありうる）、forced は元の
## 代表以外から選ぶ。本文が引用するのは forced（方法節の another member）。
sw <- function(col) rd("swap_representative.csv",
  function(D) D[rank == "c23" & mode == "forced", get(col)])
claim("差し替え前（対象のみ）", "0.956", 0.956, sw("base_swappable"), 3)
claim("差し替え後（対象のみ）", "0.924", 0.924, sw("swap_sw"), 3)
claim("0.5 超の割合（前）", "90.4%", 0.904, sw("frac_above_base"), 3)
claim("0.5 超の割合（後）", "89.5%", 0.895, sw("frac_above_swap"), 3)

swap_norm <- function(lab, listed) rd("swap_by_gene.csv",
  function(D) D[rank == lab & is_listed == listed, median(norm_to)])
claim("載っている代表のノルム c23", "3.74", 3.74, swap_norm("c23", TRUE), 2)
claim("それ以外のノルム c23", "4.69", 4.69, swap_norm("c23", FALSE), 2)
claim("載っている代表のノルム full", "5.64", 5.64, swap_norm("full", TRUE), 2)
claim("それ以外のノルム full", "7.56", 7.56, swap_norm("full", FALSE), 2)
## gene は差し替え元、to は差し替え先。is_listed == TRUE の行は元のまま
## （gene == to）で、delta は 0 になる。本文が引く値は先を指定した行にある。
sg <- function(g, t, col) rd("swap_by_gene.csv",
  function(D) D[rank == "c23" & gene == g & to == t, get(col)][1])
claim("nuoA に差し替えた分位", "0.694", 0.694, sg("nuoE", "nuoA", "med"), 3)
claim("sucB への変化", "-0.220", -0.220, sg("sucA", "sucB", "delta"), 3)
claim("ahpC への変化", "-0.145", -0.145, sg("ahpF", "ahpC", "delta"), 3)
nuo <- function(f) rd("swap_by_gene.csv", function(D)
  f(D[rank == "c23" & gene == "nuoE" & to != "nuoA" & to != "nuoE", med]))
claim("nuo 他サブユニットの最小", "0.88", 0.88, nuo(min), 2)
claim("nuo 他サブユニットの最大", "0.98", 0.98, nuo(max), 2)

say("\n===== 群ごとの畳み込み =====\n")
cg <- function(f) rd("collapse_by_group.csv",
  function(D) f(D[rank == "c23" & !is.na(cos_within)]))
claim("群内 cos の最小", "-0.97", -0.97, cg(function(D) min(D$cos_within)), 2)
claim("群内 cos の最大", "0.99", 0.99, cg(function(D) max(D$cos_within)), 2)
claim("群内 cos の符号検定 p", "0.076", 0.076,
      cg(function(D) binom.test(sum(D$cos_within < 0), nrow(D))$p.value), 3)
claim("群内 cos と低下量の rho", "-0.08", -0.08,
      cg(function(D) unname(suppressWarnings(
         cor(D$cos_within, D$net, method = "spearman")))), 2)

say("\n===== 連結成分とアイソザイム =====\n")
## 本文は中央値を引く（平均は 0.353）。
claim("最大連結成分の中央値", "0.345", 0.345,
      rd("connectivity_control.csv",
         function(D) median(D[space == "c23", lcc])), 3)
claim("群内 cos（全階数）", "0.026", 0.026,
      rd("isozyme_alignment.csv", function(D) D[rank == "full", cos_in]), 3)
claim("無作為な対 cos（全階数）", "0.008", 0.008,
      rd("isozyme_alignment.csv", function(D) D[rank == "full", cos_rand]), 3)

say("\n===== 打ち切りの内訳 =====\n")
ti <- function(col) rd("truncation_interaction.csv",
  function(D) D[grepl("^local", kind), get(col)])
claim("戦略の Delta", "0.090", 0.090, ti("med_s"), 3)
claim("経路の Delta", "-0.011", -0.011, ti("med_p"), 3)

say("\n===== クラスタ水準 =====\n")
claim("クラスタの数", "32", 32,
      rd("FINAL_cluster_level.csv", function(D) nrow(D)))
claim("最小の q（クラスタ）", "0.082", 0.082,
      rd("FINAL_cluster_level.csv", function(D) min(D$q_min, na.rm = TRUE)), 3)

say("\n===== 標的の向き =====\n")
## 本文は代謝物を一度ずつ数える。重複を含む版（919 行）ではなく
## controllability_angle_dedup.csv（384 行）が対応する。
ca <- function(tg) rd("controllability_angle_dedup.csv",
  function(D) median(D[is_target == tg, d], na.rm = TRUE))
claim("標的の角距離", "78.6", 78.6, ca(TRUE), 1)
claim("非標的の角距離", "97.1", 97.1, ca(FALSE), 1)
## オッズ比はログの表から読む（上の 7e 節）。ここでは再計算しない。

###############################################################################
## 7e. ログから読む量
##   CSV に出していないが、スクリプトが表示してログに残っている数値。
##   ログは出力の記録としてリポジトリに入れてあるので、再計算せずに
##   そこから読む。書式が変わればここが落ちるので、落ちたら書式に合わせる。
###############################################################################
## logs/<script>_latest.log は symlink だが、21 本が古い実行を指していた
## （最新は 11/30 なのに 10/19 を指すなど）。ファイル名に日時が入っているので
## 名前順の最後を最新として選ぶ。symlink は信用しない。
newest_log <- function(script) {
  g <- sort(Sys.glob(sprintf("logs/%s_2*.log", script)))
  if (!length(g)) stop(sprintf("logs/%s_*.log がありません", script))
  g[length(g)] }

logval <- function(script, pat, idx = 1L) function() {
  f <- newest_log(script)
  L <- readLines(f, warn = FALSE)
  m <- regmatches(L, regexpr(pat, L, perl = TRUE, useBytes = TRUE))
  m <- m[nzchar(m)]
  if (!length(m)) stop(sprintf("%s に %s が見つかりません", f, pat))
  ## 指数表記（9.1024e-06）を一つの数として拾う。桁だけを取ると -06 になる。
  v <- regmatches(m[idx],
         gregexpr("-?[0-9]+\\.?[0-9]*([eE][-+]?[0-9]+)?", m[idx], perl = TRUE))[[1]]
  as.numeric(v[length(v)]) }

say("\n===== ログから読む量 =====\n")
claim("群内の対の数", "1,095", 1095,
      logval("isozyme_alignment", "群内の対 n=[0-9]+"), NA)
claim("プール無作為の最大連結成分", "0.179", 0.179,
      logval("connectivity_control", "^プール無作為\\s+[0-9.]+"), 3)
claim("母集団無作為の最大連結成分", "0.129", 0.129,
      logval("connectivity_control", "^母集団無作為\\s+[0-9.]+"), 3)
claim("差し替え対象を含む戦略", "337", 337,
      logval("swap_representative", "差し替え対象を含む戦略: [0-9]+"), NA)

claim("2x2 対比の符号 pos", "51.3%", 51.3,
      logval("pair_origin", "射影の符号が揃っている割合: [0-9.]+", 1L), 1)
claim("2x2 対比の符号 neg", "50.9%", 50.9,
      logval("pair_origin", "射影の符号が揃っている割合: [0-9.]+", 2L), 1)
claim("pos と neg の射影の相関", "-0.012", -0.012,
      logval("pair_origin", "第1方向への射影の相関\\s+: Pearson -?[0-9.]+"), 3)
## interaction_test.R は run(c("full", "c23")) の順に回すので、ログの 1 番目が全階数、
## 2 番目が成分 2-3。以前はラベルが逆だった（2026-12-03 に訂正、値は同じ）。
claim("細胞水準の p（全階数）", "0.91", 0.91,
      logval("interaction_test", "残差（自分の標的）.*p = [0-9.]+", 1L), 2)
claim("細胞水準の p（c23）", "0.67", 0.67,
      logval("interaction_test", "残差（自分の標的）.*p = [0-9.]+", 2L), 2)
## 成分 2-3 の値は 0.1650 で、2 桁では丸めの向きが定まらない。3 桁で引く。
claim("標的水準の p（全階数）", "0.244", 0.244,
      logval("interaction_test", "標的単位.*p = [0-9.]+", 1L), 3)
claim("標的水準の p（c23）", "0.165", 0.165,
      logval("interaction_test", "標的単位.*p = [0-9.]+", 2L), 3)
claim("イオンに紐づく化合物", "2,472", 2472,
      logval("analysis_final", "全 [0-9]+ 化合物"), NA)
claim("区別可能なイオン組", "1,402", 1402,
      logval("analysis_final", "区別可能な行は [0-9]+ 種"), NA)

say("\n===== p 値（指数つき）=====\n")
tp <- function(k) rd("truncation_interaction.csv",
  function(D) D[grepl(k, kind), p_med])
## 本文は有効数字 2 桁で書く。claim は小数桁で丸めるので、ここで signif する。
sg2 <- function(f) function() signif(f(), 2)
claim("差の差の p（畳む）", "1.8e-8", 1.8e-8, sg2(tp("^local")), NA)
claim("差の差の p（生）", "2.4e-9", 2.4e-9, sg2(tp("^raw")), NA)
claim("差の差の p（無作為）", "5.9e-6", 5.9e-6, sg2(tp("^random")), NA)

claim("群内の対の p（c23）", "0.82", 0.82,
      logval("isozyme_alignment", "無作為な対.*Wilcoxon p = [0-9.]+$", 1L), 2)
claim("群内の対の p（全階数）", "0.0018", 0.0018,
      logval("isozyme_alignment", "無作為な対.*Wilcoxon p = [0-9.]+$", 2L), 4)
claim("複合体の代表の割合", "6.9%", 6.9,
      logval("core_as_complex", "複合体の代表 [0-9]+ \\([0-9.]+"), 1)
claim("複合体の代表の数", "17", 17,
      logval("core_as_complex", "複合体の代表 [0-9]+"), NA)
claim("eamA の出現割合", "78%", 78,
      logval("core_genes", "^eamA\\s+[0-9]+"), NA)
claim("群内 cos と低下量の rho（全階数）", "0.024", 0.024,
      logval("collapse_by_group", "^full\\s+rho = [+-][0-9.]+"), 3)
claim("コリスミ酸族 n<=10", "-0.441", -0.441,
      logval("caveat_1_revised", "n<=10 コリスミ酸族のみ.*-?[0-9.]+$"), 3)
claim("コリスミ酸族 n>10", "-0.440", -0.440,
      logval("caveat_1_revised", "n>10 コリスミ酸族のみ.*-?[0-9.]+$"), 3)
claim("z 値の株数", "3,807", 3807,
      logval("check_strains", "N = [0-9]+（"), NA)

claim("Jaccard クラスタ後の p", "9.1e-6", 9.1e-6,
      sg2(logval("caveat_1_revised", "Wilcoxon\\(戦略>対照\\) p = [0-9.e-]+")), NA)
claim("Jaccard クラスタの数", "56", 56,
      logval("caveat_1_revised", "Jaccard > 0.5 -> [0-9]+ クラスタ"), NA)

claim("アイソザイム群の数", "162", 162,
      logval("isozyme_alignment", "2 個以上 [0-9]+"), NA)

## ログの行は「3:  適格 1178 戦略 / 170 標的」。多バイト文字をまたぐ .* は
## この環境の正規表現で当たらないので、fixed=TRUE で行を選んでから
## 数値だけを取り出す。
## 三条件（細胞質・KEGG で突き合わせ可能・全遺伝子が測定済み）を満たす
## 標的は target_exact_results.csv の行そのものである。ログに頼らない。
claim("三条件を満たす標的", "170", 170,
      rd("target_exact_results.csv", function(D) nrow(D)))
## 0.5 を超える戦略の割合。本文は成分 2-3 と全階数の二つを書く。
fa <- function(sp) rd("norm_matched.csv",
  function(D) mean(D[space == sp, pct_size] > 0.5))
claim("0.5 超の割合（c23）", "90%", 0.90, fa("c23"), 2)
claim("0.5 超の割合（全階数）", "89%", 0.89, fa("full"), 2)

say("\n===== 代表の差し替えの向き =====\n")
## swap_genelevel.R は廃止されている。同じ量を swap_by_gene.csv から出す。
swd <- function(f) rd("swap_by_gene.csv", function(D) {
  E <- D[rank == "c23" & is_listed == FALSE, .(d = median(delta)), by = gene]
  f(E) })
claim("差し替え先のある遺伝子", "16", 16, swd(nrow))
claim("下がる遺伝子", "10", 10, swd(function(E) sum(E$d < 0)))
claim("上がる遺伝子", "6", 6, swd(function(E) sum(E$d > 0)))
claim("向きの符号検定", "0.45", 0.45,
      swd(function(E) binom.test(sum(E$d < 0), nrow(E))$p.value), 2)

say("\n===== 群ごとの代表例 =====\n")
cgg <- function(g, col) rd("collapse_by_group.csv",
  function(D) D[rank == "c23" & grepl(g, genes), get(col)][1])
claim("gpt-hpt の群内 cos", "0.99", 0.99, cgg("gpt", "cos_within"), 2)
claim("gpt-hpt を畳んだ変化", "0.220", 0.220, cgg("gpt", "net"), 3)
claim("focA-focB の群内 cos", "-0.70", -0.70, cgg("focA", "cos_within"), 2)
claim("focA-focB を畳んだ変化", "-0.001", -0.001, cgg("focA", "net"), 3)
## logval は一致部分の最後の数を取るので「192 反復 x 1 株」では 1 になる。
## 反復数だけを切り出す。
claim("野生株の反復数", "192", 192, function() {
  L <- readLines(newest_log("check_strains"), warn = FALSE)
  m <- regmatches(L, regexpr("[0-9]+(?= 反復 x +1 株)", L, perl = TRUE, useBytes = TRUE))
  m <- m[nzchar(m)]
  if (!length(m)) stop("反復数の行が見つかりません")
  as.numeric(m[1]) })

say("\n===== イオンの総数と曖昧さ =====\n")
claim("イオンの総数", "7,534", 7534,
      function() nrow(fread("ion_quality_pos.csv")) +
                 nrow(fread("ion_quality_neg.csv")))
claim("イオン組を共有する割合", "43.3%", 43.3, function() {
  L <- readLines(newest_log("analysis_final"), warn = FALSE)
  g <- function(pat) { m <- regmatches(L, regexpr(pat, L, perl = TRUE, useBytes = TRUE))
    m <- m[nzchar(m)]
    as.numeric(regmatches(m[1], gregexpr("[0-9]+", m[1]))[[1]][1]) }
  a <- g("全 [0-9]+ 化合物"); b <- g("区別可能な行は [0-9]+ 種")
  100 * (a - b) / a }, 1)

say("\n===== 標的の向き（ログの表から読む）=====\n")
## controllability_angle のログには表が二つある。前半が重複込み（919 行、
## 全体 2.06）、後半が重複を除いた版（384 行、全体 1.83）。本文は後半を引く。
## Fisher 検定で計算し直すと区間が 1.19-2.81 になりずれるので、スクリプトが
## 出した値をそのまま読む。
calog <- function(field) function() {
  L <- readLines(newest_log("controllability_angle"), warn = FALSE)
  h <- grep("オッズ比\\[95%CI\\]", L)
  if (length(h) < 2L) stop("表が二つ見つかりません")
  ln <- L[h[2] + 1L]                       # 後半の表の「全体」の行
  v <- regmatches(ln, gregexpr("[0-9]+\\.?[0-9]*(e-?[0-9]+)?", ln, perl = TRUE))[[1]]
  as.numeric(v[field]) }
## 並びは 標的 非標的 標的% 非標的% オッズ比 下限 上限 p
claim("標的で 90 度以内の割合", "62%", 62, calog(3L))
claim("非標的で 90 度以内の割合", "45%", 45, calog(4L))
claim("オッズ比（ログ）", "1.99", 1.99, calog(5L), 2)
claim("オッズ比の下限", "1.20", 1.20, calog(6L), 2)
claim("オッズ比の上限", "3.33", 3.33, calog(7L), 2)
claim("オッズ比の p", "0.0055", 0.0055, calog(8L), 4)

say("\n===== 中核遺伝子（ログの表から読む）=====\n")
## core_genes.csv には遺伝子名の行がないので、ログの表から読む。
## 行は「focA  91%  861  132  2  321°  8°  部分系」の形。
cgl <- function(g, nfield) logval("core_genes",
  sprintf("^%s\\s+[0-9]+%%%s", g,
          paste(rep("\\s+[0-9]+", nfield), collapse = "")))
claim("focA/focB を含む戦略", "861", 861, cgl("focA", 1L))
claim("L-セリンデアミナーゼを含む戦略", "820", 820, cgl("sdaA", 1L))
claim("七つの単位が要る標的", "132", 132, cgl("focA", 2L))
claim("focA の向き", "321", 321, cgl("focA", 4L))
claim("focB の向き", "187", 187, cgl("focB", 4L))
claim("focA と focB の隔たり", "134", 134,
      function() { a <- cgl("focA", 4L)(); b <- cgl("focB", 4L)()
                   d <- abs(a - b); min(d, 360 - d) })

say("\n===== 成分 3 の負荷量 =====\n")
## component_2_3_ions.csv は |u| 上位 1% のイオン。列は comp, ion, mode, mz, u。
ld <- function(mzv) rd("component_2_3_ions.csv",
  function(D) D[comp == 3 & abs(mz - mzv) < 5e-4, u][1])
claim("uracil の負荷量", "-0.656", -0.656, ld(111.0205), 3)
claim("orotate の負荷量", "-0.482", -0.482, ld(155.0098), 3)
claim("dihydroorotate の負荷量", "-0.166", -0.166, ld(157.0253), 3)
claim("aspartate の負荷量", "-0.120", -0.120, ld(132.0307), 3)
claim("carbamoyl-aspartate の負荷量", "-0.087", -0.087, ld(175.0366), 3)
claim("hexose-Na 付加物の負荷量", "-0.565", -0.565,
      rd("component_2_3_ions.csv",
         function(D) D[comp == 2 & abs(mz - 203.0529) < 5e-4, u][1]), 3)

say("\n===== 期待される有意件数 =====\n")
## 166 標的を水準 0.05 で検定したときの期待件数。導出値である。
claim("偶然に期待される件数", "8.3", 8.3,
      rd("FINAL_target_level.csv", function(D) nrow(D) * 0.05), 1)

say("\n===== 変種の展開 =====\n")
claim("イオン組を共有する化合物", "1,070", 1070,
      function() {
        f <- function(pat) {
          L <- readLines(newest_log("analysis_final"), warn = FALSE)
          m <- regmatches(L, regexpr(pat, L, perl = TRUE, useBytes = TRUE)); m <- m[nzchar(m)]
          as.numeric(regmatches(m[1], gregexpr("[0-9]+", m[1]))[[1]][1]) }
        f("全 [0-9]+ 化合物") - f("区別可能な行は [0-9]+ 種") })

claim("変種の総数", "295,438", 295438,
      rd("expansion.csv", function(D) sum(D$variants)))
claim("展開の倍率", "11.03", 11.03,
      rd("expansion.csv", function(D) sum(D$variants) / 26792), 2)

say("\n===== 複製の 2x2 構造 =====\n")
rpc <- function(tg, col) rd("replicate_structure.csv",
  function(D) D[tag == tg, get(col)])
claim("対内相関 pos", "0.518", 0.518, rpc("pos", "cor_b_within"), 3)
claim("対内相関 neg", "0.757", 0.757, rpc("neg", "cor_b_within"), 3)
claim("交差相関 pos", "-0.759", -0.759, rpc("pos", "cor_b_cross"), 3)
claim("交差相関 neg", "-0.878", -0.878, rpc("neg", "cor_b_cross"), 3)
claim("12|34 が最大の株の割合 pos", "92.7%", 0.927, rpc("pos", "best_frac"), 3)
claim("12|34 が最大の株の割合 neg", "98.6%", 0.986, rpc("neg", "best_frac"), 3)

say("\n===== イオンの信頼性 =====\n")
rel <- function(tag, f) rd(sprintf("ion_quality_%s.csv", tag),
  function(D) f(D$reliability[is.finite(D$reliability)]))
claim("pos 信頼性の中央値", "0.233", 0.233, rel("pos", median), 3)
claim("neg 信頼性の中央値", "0.388", 0.388, rel("neg", median), 3)
## 本文は中央 90% の範囲を引用する。最小・最大ではない（最小は 0）。
qrel <- function(tag, q) rd(sprintf("ion_quality_%s.csv", tag),
  function(D) { r <- D$reliability[is.finite(D$reliability)]
                unname(quantile(r, q)) })
claim("pos 信頼性の 5% 点", "0.06", 0.06, qrel("pos", 0.05), 2)
claim("pos 信頼性の 95% 点", "0.60", 0.60, qrel("pos", 0.95), 2)
claim("neg 信頼性の 5% 点", "0.07", 0.07, qrel("neg", 0.05), 2)
claim("neg 信頼性の 95% 点", "0.74", 0.74, qrel("neg", 0.95), 2)
claim("イオン数 pos", "4,365", 4365,
      rd("ion_quality_pos.csv", function(D) nrow(D)))
claim("イオン数 neg", "3,169", 3169,
      rd("ion_quality_neg.csv", function(D) nrow(D)))

say("\n===== 角度（平均方向と平均合成長）=====\n")
## 平均方向は角度の円周平均、R は平均合成長。度で扱う。
ang <- function(k, what) rd("angles.csv", function(D) {
  a <- D[kind == k, angle] * pi/180
  cx <- mean(cos(a)); sy <- mean(sin(a))
  switch(what,
    dir = { d <- atan2(sy, cx) * 180/pi; if (d < 0) d + 360 else d },
    R   = sqrt(cx^2 + sy^2),
    n   = length(a)) })
claim("戦略の平均方向", "310", 310, ang("strategy", "dir"), 0)
claim("標的の平均方向", "231", 231, ang("target", "dir"), 0)
claim("非標的の平均方向", "218", 218, ang("metabolite", "dir"), 0)
claim("戦略の R", "0.71", 0.71, ang("strategy", "R"), 2)
claim("標的の R", "0.74", 0.74, ang("target", "R"), 2)
claim("非標的の R", "0.64", 0.64, ang("metabolite", "R"), 2)
claim("戦略の数（角度）", "696", 696, ang("strategy", "n"))
claim("標的の数（角度）", "104", 104, ang("target", "n"))
claim("非標的の数（角度）", "202", 202, ang("metabolite", "n"))
## 図 5 の共通方向を求める戦略は 696 件だが、その元の、標的ごとに数えた戦略は 1,153 件
claim("標的ごとの戦略（角度の元）", "1,153", 1153, function() {
  L <- readLines(newest_log("angles"), warn = FALSE)
  m <- regmatches(L, regexpr("戦略 [0-9]+ 件のうち", L, perl = TRUE, useBytes = TRUE))
  m <- m[nzchar(m)]; if (!length(m)) stop("行が見つかりません")
  as.numeric(gsub("[^0-9]", "", m[1])) })
## 感度分析（controllability_test.R、2026-12-04 に新しい点の表で計算し直した）
claim("調整（候補数・イオン数）のオッズ比", "1.92", 1.92,
      logval("controllability_test", "\\+ n_cand, n_ion +オッズ比 [0-9.]+"), 2)
claim("調整（候補数・イオン数）の p", "0.0084", 0.0084,
      logval("controllability_test", "\\+ n_cand, n_ion .*p = [0-9.]+"), 4)
claim("調整（さらに負荷量）のオッズ比", "2.00", 2.00,
      logval("controllability_test", "\\+ r を入れる +オッズ比 [0-9.]+"), 2)
claim("調整（さらに負荷量）の p", "0.0057", 0.0057,
      logval("controllability_test", "\\+ r を入れる .*p = [0-9.]+"), 4)
claim("連続量（cos）の p", "0.016", 0.016,
      logval("controllability_test", "is_target +係数 .*p = [0-9.]+"), 3)
claim("マッチングの組数", "104", 104,
      logval("controllability_test", "マッチング [0-9]+"), NA)
claim("マッチング 標的の割合", "62%", 62,
      logval("controllability_test", "マッチング [0-9]+ 組: 標的 [0-9]+"), NA)
claim("マッチング 対照の割合", "49%", 49,
      logval("controllability_test", "マッチング .*対照 [0-9]+"), NA)
claim("マッチングの McNemar p", "0.093", 0.093,
      logval("controllability_test", "McNemar p = [0-9.]+"), 3)

say("\n===== 第一段階 =====\n")
claim("独立な標的", "166", 166,
      rd("FINAL_target_level.csv", function(D) nrow(D)))
claim("p < 0.05 の標的", "14", 14,
      rd("FINAL_target_level.csv", function(D) sum(D$p < 0.05, na.rm = TRUE)))
claim("最小 q", "0.302", 0.302,
      rd("FINAL_target_level.csv", function(D) min(p.adjust(D$p, "BH"), na.rm = TRUE)), 3)

say("\n===== 図 5 =====\n")
if (file.exists("biplot_core.csv")) {
  B <- fread("biplot_core.csv")
  say("  biplot_core.csv の列: %s / 行 %d\n", paste(names(B), collapse = ", "), nrow(B))
} else say("  biplot_core.csv がありません。\n")

###############################################################################
## 7e. 方法節と実装の突き合わせで見つかった、照合のない記述（2026-12-03）
##   methods_audit.md の区分 C。
###############################################################################
say("\n===== 方法節の記述（区分 C） =====\n")
## 反復の対比の大きさ |d| の pos と neg の相関。pair_origin.R の (4)。
claim("対比の大きさの相関 Spearman", "0.188", 0.188,
      logval("pair_origin", "対比の大きさ \\|d\\| の相関.*Spearman [0-9.]+"), 3)
claim("対比の大きさの相関 Pearson", "0.112", 0.112,
      logval("pair_origin", "対比の大きさ \\|d\\| の相関.*Pearson [0-9.]+"), 3)
## 全株の反復がファイル上で連続している。分子と分母が一致するときだけ株数を返す。
claim("反復が連続している株", "3,810", 3810, function() {
  L <- readLines(newest_log("confound_controls"), warn = FALSE)
  m <- regmatches(L, regexpr("反復が連続している株: [0-9]+ / [0-9]+", L,
                             perl = TRUE, useBytes = TRUE))
  m <- m[nzchar(m)]
  if (!length(m)) stop("反復の連続を数えた行が見つかりません")
  v <- as.numeric(regmatches(m[1], gregexpr("[0-9]+", m[1]))[[1]])
  if (v[1] != v[2]) return(-v[1])
  v[1] })
## 成分 1 の有無の影響（rank_sweep.csv）。成分 1 を残す方が良い階数もあるので
## （2026-12-03、8・20・30）、「どの階数でも悪い」ではなく差の大きさを照合する。
tryCatch({
  D <- fread("rank_sweep.csv"); L <- c(3, 5, 8, 12, 20, 30, 50)
  say("  %-6s %10s %10s %10s %10s\n", "階数", "1:L 分位", "2:L 分位", "1:L 差", "2:L 差")
  for (l in L) {
    a <- D[rank == paste0("1:", l)]; b <- D[rank == paste0("2:", l)]
    if (nrow(a) && nrow(b))
      say("  %-6d %10.3f %10.3f %+10.3f %+10.3f %s\n", l, a$med_strategy, b$med_strategy,
          a$diff, b$diff, if (a$diff < b$diff) "" else "<- 成分 1 を残す方が良い") }
}, error = function(e) say("  rank_sweep.csv が読めません: %s\n", conditionMessage(e)))
c1 <- function(col) rd("rank_sweep.csv", function(D) { L <- c(3, 5, 8, 12, 20, 30, 50)
  a <- D[match(paste0("1:", L), rank), get(col)]
  b <- D[match(paste0("2:", L), rank), get(col)]
  if (anyNA(a) || anyNA(b)) stop("rank_sweep.csv に階数が揃っていません")
  max(abs(a - b)) })
claim("成分 1 の有無による分位の差の最大", "0.005", 0.005, c1("med_strategy"), 3)
claim("成分 1 の有無による対照との差の最大", "0.020", 0.020, c1("diff"), 3)
## 同じ遺伝子集合が何個の標的に現れるかの最大。
## 注意: data.table() の key= は予約引数（キーの設定）なので列名に使わない。
claim("一つの遺伝子集合の標的数の最大（データベース全体）", "63", 63, function() {
  d <- data.table(gs = vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""),
                  target = S0$target_id)
  max(d[, uniqueN(target), by = gs]$V1) })
claim("一つの遺伝子集合の標的数の最大（細胞質・全測定）", "22", 22, function() {
  d <- data.table(gs = gkey[okk & isc], target = S0$target_id[okk & isc])
  max(d[, uniqueN(target), by = gs]$V1) })

###############################################################################
## 7f. 結果節・考察・要旨で照合されていなかった数値（2026-12-04、results_audit.md 区分 B）
##   照合漏れの点検（check_coverage.R）の穴のせいで見逃していたもの。
###############################################################################
say("\n===== 結果節の照合漏れ（区分 B） =====\n")
b2name <- setNames(gi$gene_name, gi$locus_tag)
b_of   <- function(g) unname(name2b[g])
frq1   <- function(b) mean(vapply(sb, function(v) b %in% v, TRUE))
occ    <- function(gs) function() round(100 * max(vapply(b_of(gs), frq1, 0)))
## 中核単位の表の出現率（単位の中の遺伝子の最大）
claim("中核単位の表 focA/focB",  "91%", 91, occ(c("focA", "focB")))
claim("中核単位の表 aceE",       "90%", 90, occ("aceE"))
claim("中核単位の表 L-セリンデアミナーゼ", "87%", 87, occ(c("sdaA", "sdaB", "tdcB", "tdcG", "tnaA")))
claim("中核単位の表 deoD/xapA",  "74%", 74, occ(c("deoD", "xapA")))
claim("中核単位の表 acs",        "65%", 65, occ("acs"))
claim("中核単位の表 amn",        "60%", 60, occ("amn"))
## 「一緒に現れる」: 単位の遺伝子のどれかを含む集合の数と、全部を含む集合の数が同じであること
n_any <- function(gs) function() { b <- b_of(gs)
  sum(vapply(sb, function(v) any(b %in% v), TRUE)) }
n_all <- function(gs) function() { b <- b_of(gs)
  sum(vapply(sb, function(v) all(b %in% v), TRUE)) }
SDA <- c("sdaA", "sdaB", "tdcB", "tdcG", "tnaA")
claim("focA か focB を含む集合", "861 strategies that contain either", 861, n_any(c("focA", "focB")))
claim("focA と focB を両方含む集合", "together in all 861", 861, n_all(c("focA", "focB")))
claim("L-セリンデアミナーゼのどれかを含む集合", "all 820", 820, n_any(SDA))
claim("L-セリンデアミナーゼの 5 遺伝子を全部含む集合", "together in all 820", 820, n_all(SDA))
## deoD・xapA（中核単位の表の単位 5）は、いつも一緒には現れない（2026-12-04 に確認）。
claim("deoD か xapA を含む集合", "640 of the 714", 714, n_any(c("deoD", "xapA")))
claim("deoD と xapA を両方含む集合", "640 of the 714", 640, n_all(c("deoD", "xapA")))
claim("半数以上の集合に現れる遺伝子", "13", 13, function() {
  allb <- unique(unlist(sb)); sum(vapply(allb, frq1, 0) >= 0.5) })
ovf <- function(f) function() round(100 * f(vapply(b_of(c("pta", "poxB", "adhE", "ackA")), frq1, 0)))
claim("溢流経路の出現率の最小", "26%", 26, ovf(min))
claim("溢流経路の出現率の最大", "44%", 44, ovf(max))

## 等価遺伝子の群（verify_alt_semantics.R が alt_semantics.csv に書く）
claim("等価遺伝子の群", "22", 22, rd("alt_semantics.csv", nrow))
claim("単独で止める群", "19", 19, rd("alt_semantics.csv", function(D) sum(D$verdict == "AND")))
## 残り 3 群は「複合体 or 複合体」。反応が見つからない群（no_reaction）が混ざっていないこと。
claim("複合体どうしの OR の群", "remaining three", 3,
      rd("alt_semantics.csv", function(D) sum(D$verdict %in% c("OR", "mixed"))))

## プールが母集団に占める割合
claim("プールが母集団に占める割合", "18%", 18, function()
  round(100 * length(unique(unlist(lapply(sb, function(v) unique(b2strain[v]))))) / length(univ)))

## 要旨の「7% 未満」（プール・連結性・ノルム、成分 2-3）。すべて 7% 未満なら 7 を返す。
claim("要旨: 三つの対照の再現割合の上限", "7%", 7, rd("check_control_gaps.csv", function(D) {
  m <- max(D[space == "c23" & control %in% c("プール", "連結性", "ノルム"), share_explained])
  if (m < 0.07) 7 else round(100 * m, 1) }))

## 連結: 全体が連結した戦略の割合、孤立遺伝子のない戦略の割合（connectivity_control.R の表）
clc <- function(field) function() {
  L <- readLines(newest_log("connectivity_control"), warn = FALSE)
  m <- regmatches(L, regexpr("^戦略\\s+[0-9.]+\\s+[0-9]+%\\s+[0-9]+%", L, perl = TRUE, useBytes = TRUE))
  m <- m[nzchar(m)]; if (!length(m)) stop("連結の表の行が見つかりません")
  as.numeric(regmatches(m[1], gregexpr("[0-9.]+", m[1]))[[1]])[field] }
claim("全体として連結した戦略", "no strategy", 0, clc(2L))
claim("孤立遺伝子のない戦略", "1%", 1, clc(3L))

## 群内 cos の符号（26 群）
cbg <- function(f) rd("collapse_by_group.csv", function(D) f(D[rank == "c23" & !is.na(cos_within), cos_within]))
claim("群内 cos が正の群", "8", 8, cbg(function(x) sum(x > 0)))
claim("群内 cos が負の群", "18", 18, cbg(function(x) sum(x < 0)))

## leave-one-out の p（isozyme_alignment.R は c23、full の順に出す）
claim("LOO の p（c23）", "1.8e-15", 1.8e-15,
      sg2(logval("isozyme_alignment", "Wilcoxon（群に属するほうが大きい）p = [0-9.e-]+", 1L)), NA)

## 同じイオンの組を共有する化合物の最大数（analysis_final.R の 1 節、最初の例が最大）
claim("一つのイオンの組を共有する化合物の最大", "21", 21,
      logval("analysis_final", "同一行の例 \\([0-9]+", 1L), NA)

## NADH 脱水素酵素: 載っている nuoE を各サブユニットに差し替えた分位。
##   swap_by_gene.R の altmap は nuoE 自身を含むので、行は 13（nuoE→nuoE を含む）。
nuoE <- function(f) rd("swap_by_gene.csv", function(D) f(D[rank == "c23" & gene == "nuoE"]))
claim("nuo のサブユニットの数", "thirteen", 13, nuoE(nrow))
claim("0.88-0.98 に入る nuo サブユニット", "twelve", 12,
      nuoE(function(E) sum(round(E$med, 2) >= 0.88 & round(E$med, 2) <= 0.98)))

## succ_c の唯一の戦略
claim("succ_c の戦略の数（第一段階）", "single strategy", 1,
      rd("FINAL_target_level.csv", function(D) D[target_id == "succ_c", n_strategies]))
claim("succ_c の戦略の遺伝子が pyrD sdhA dauA", "pyrD, sdhA, dauA", 1, function() {
  i <- which(S0$target_id == "succ_c" & okk)
  if (length(i) != 1L) return(-length(i))
  nm <- sort(unname(b2name[unique(gb[[i]])]))
  say("  succ_c の戦略の遺伝子: %s\n", paste(nm, collapse = " "))
  as.numeric(identical(nm, sort(c("dauA", "pyrD", "sdhA")))) })
## sdhA 単独の欠損で succinate（KEGG C00042）の z 値が正か（Fuhrer らの z 値）
claim("sdhA 欠損株の succinate の z 値が正", "raises succinate", 1, function() {
  D <- readRDS("fuhrer_cache.rds"); nm <- as.character(D$samp[[1]])
  tidy <- function(x) { h <- as.character(unlist(x[1, ])); y <- x[-1, , drop = FALSE]
    names(y) <- make.names(h, unique = TRUE); y$ion <- as.integer(y$ion); y }
  kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n); k <- which(nm == "sdhA")
  if (length(k) != 1L) stop("sdhA の株が一つに定まりません")
  zs <- c(D$Zp[kp$ion[kp$id == "C00042"], k], D$Zn[kn$ion[kn$id == "C00042"], k])
  if (!length(zs)) stop("succinate のイオンがありません")
  say("  sdhA 欠損株の succinate のイオンの z 値: %s（中央値 %.2f）\n",
      paste(sprintf("%.2f", zs), collapse = " "), median(zs))
  as.numeric(median(zs) > 0) })

## 図 5 と角度の検定の点（met_points.R の build_points が出す 1 行）
claim("点になる前の細胞質の代謝物", "485 cytosolic metabolites", 485,
      logval("controllability_angle", "代謝物の点: _c の代謝物 [0-9]+"), NA)
claim("まとめた後の点", "371 points", 371,
      logval("controllability_angle", "-> 点 [0-9]+"), NA)
claim("標的とも非標的とも言えず除いた点", "65 left out", 65,
      logval("controllability_angle", "除外 [0-9]+"), NA)
claim("標的の点（同じ行）", "104 targets", 104,
      logval("controllability_angle", "（標的 [0-9]+"), NA)
claim("非標的の点（同じ行）", "202 non-targets", 202,
      logval("controllability_angle", "非標的 [0-9]+ / 除外"), NA)

## 方法節の表（tab:points）の上の二段（points_table.R）
ptab <- function(st) rd("points_table.csv", function(D) D[step == st, n])
claim("iML1515 の細胞質の代謝物", "1,071", 1071, ptab("iML1515 の細胞質の代謝物"))
claim("KEGG 番号がある細胞質の代謝物", "755", 755, ptab("KEGG 番号がある"))
claim("イオンが注釈された細胞質の代謝物（表）", "485", 485, ptab("注釈されたイオンが一つ以上ある"))
claim("点の数（表）", "371", 371, ptab("同じイオンの組をまとめた点"))

## 考察: nuoE -> nuoA の差し替えが、調べたどの差し替えよりも大きくずれる（成分 2-3）
claim("最も大きくずれる差し替えが nuoA", "more than any other substitution", 1,
      rd("swap_by_gene.csv", function(D) {
        E <- D[rank == "c23" & is_listed == FALSE][order(-abs(delta))]
        say("  ずれの大きい差し替え: %s\n", paste(sprintf("%s->%s %+.3f", E$gene, E$to, E$delta)[1:3], collapse = ", "))
        as.numeric(E$gene[1] == "nuoE" && E$to[1] == "nuoA") }))

## 結果節 3.9: 標的の点と非標的の点の比較（points_chem.R）
pc <- function(v, col) rd("points_chem.csv", function(D) D[var == v, get(col)])
claim("イオンの数の中央値（標的の点）", "5 and 5", 5, pc("n_ion", "med_target"))
claim("イオンの数の中央値（非標的の点）", "5 and 5", 5, pc("n_ion", "med_nontarget"))
claim("イオンの数の p", "0.24", 0.24, sg2(pc("n_ion", "p_wilcox")), NA)
claim("候補の化合物の数の中央値（標的の点）", "5 and 5", 5, pc("n_cand", "med_target"))
claim("候補の化合物の数の中央値（非標的の点）", "5 and 5", 5, pc("n_cand", "med_nontarget"))
claim("候補の化合物の数の p", "0.36", 0.36, sg2(pc("n_cand", "p_wilcox")), NA)
claim("負荷量の大きさ（標的の点）", "0.087", 0.087, pc("r", "med_target"), 3)
claim("負荷量の大きさ（非標的の点）", "0.075", 0.075, pc("r", "med_nontarget"), 3)
claim("負荷量の大きさの p", "0.072", 0.072, sg2(pc("r", "p_wilcox")), NA)

###############################################################################
## 7g. まとまりは戦略を見分けるか（2026-12-18、結果節 3.11 と方法節 2.12）
##   出典: search_value.R（ふるいの採算・貪欲法）、subset_ceiling.R（部分集合と天井効果）
###############################################################################
say("\n===== まとまりは戦略を見分けるか =====\n")
## データベースの相異なる遺伝子集合（新しいスクリプトに依存せず S0 から数える）
claim("データベースの相異なる遺伝子集合", "18,566", 18566, function()
  length(unique(vapply(gb, function(v) paste(sort(unique(v)), collapse = " "), ""))))

## ふるいの採算（成分 2-3、母集団無作為）
sv <- function(r, col) rd("search_value_screen.csv",
  function(D) D[rank == "c23" & null == "univ" & recall == r, get(col)])
claim("ふるいで残す割合の設定", "95%", 95, function()
  100 * rd("search_value_screen.csv", function(D)
    max(D[rank == "c23" & null == "univ" & recall < 0.99, recall]))())
claim("95% を残すときの偽陽性率", "83%", 83, function()
  round(100 * sv(0.95, "fpr")()))
claim("95% を残すときの加速率", "1.2", 1.2, sv(0.95, "speedup"), 1)
claim("50% を残すときの偽陽性率", "3.6%", 3.6, function()
  round(100 * sv(0.50, "fpr")(), 1))
claim("50% を残すときの加速率", "28", 28, function() round(sv(0.50, "speedup")()))

## 貪欲法で組んだ集合
gv <- function(f) rd("search_value_greedy.csv", f)
claim("貪欲集合の総数", "56,619", 56619, gv(nrow))
claim("貪欲集合の 1 組あたりの最小", "39", 39,
      gv(function(D) min(D[, .N, by = .(rank, source, n)]$N)))
claim("貪欲集合の 1 組あたりの最大", "974", 974,
      gv(function(D) max(D[, .N, by = .(rank, source, n)]$N)))
claim("貪欲集合の分位", "1.000", 1, gv(function(D) median(D$pct_univ)), 3)
claim("貪欲集合とデータベースの一致", "None of them coincides", 0, gv(function(D) sum(D$in_db)))
claim("貪欲集合と 945 戦略の最大 Jaccard", "0.40", 0.40, gv(function(D) max(D$jac)), 2)
ip <- function(f) gv(function(D)
  round(100 * f(D[rank == "c23" & source == "universe", median(in_pool), by = n]$V1)))
claim("母集団から組んだ集合のプール率の最小", "11%", 11, ip(min))
claim("母集団から組んだ集合のプール率の最大", "20%", 20, ip(max))

## 極小戦略の部分集合と、天井効果の対照
sc <- function(a, f) rd("subset_ceiling.csv",
  function(D) f(D[rank == "c23" & null == "pool" & arm == a]))
up <- function(a) sc(a, function(Z)
  round(100 * sum(Z$pct_sub > Z$pct_parent) / sum(Z$pct_sub != Z$pct_parent)))
md <- function(a) sc(a, function(Z) median(Z$pct_sub - Z$pct_parent))
claim("1 個抜いた集合の件数", "22,881", 22881, sc("戦略", nrow))
claim("親より分位が高い割合（戦略）", "40%", 40, up("戦略"))
claim("分位差の中央値（戦略）", "-0.005", -0.005, md("戦略"), 3)
claim("親の分位の中央値", "0.929", 0.929, sc("戦略", function(Z) median(Z$pct_parent)), 3)
claim("親より分位が高い割合（対照）", "38%", 38, up("対照"))
claim("分位差の中央値（対照）", "-0.0052", -0.0052, md("対照"), 4)
claim("戦略と対照の Wilcoxon p", "0.23", 0.23, sg2(rd("subset_ceiling.csv", function(D) {
  g <- function(a) { Z <- D[rank == "c23" & null == "pool" & arm == a]; Z$pct_sub - Z$pct_parent }
  wilcox.test(g("戦略"), g("対照"))$p.value })), NA)
claim("分位を合わせる許容幅", "0.02", 0.02,
      logval("subset_ceiling", "±[0-9.]+、最大"), 2)

## 探索空間（方法節・結果節で使う組み合わせの数）
claim("戦略の大きさの中央値", "25", 25,
      rd("search_value_strategies.csv", function(D) median(D[rank == "c23", n])))

## 順位づけ（roc_coherence.R）。点数は母集団帰無に対する分位。
ra <- function(lab, cls) rd("roc_coherence_auc.csv",
  function(D) D[rank == lab & null == "univ" & class == cls, auc])
rb <- function(cls, bd) rd("roc_coherence_band.csv",
  function(D) D[rank == "c23" & null == "univ" & class == cls & band == bd, auc])
claim("AUC 母集団無作為",           "0.866",  0.866,  ra("c23",  "rand_univ"), 3)
claim("AUC プール無作為",           "0.840",  0.840,  ra("c23",  "rand_pool"), 3)
claim("AUC 母集団無作為（全成分）", "0.808",  0.808,  ra("full", "rand_univ"), 3)
claim("AUC プール無作為（全成分）", "0.789",  0.789,  ra("full", "rand_pool"), 3)
claim("AUC 部分集合",               "0.519",  0.519,  ra("c23",  "subset"),    3)
claim("AUC 貪欲集合",               "0.0005", 0.0005, ra("c23",  "greedy"),    4)
claim("AUC 帯 10 以下",  "0.453", 0.453, rb("rand_pool", "<=10"),  3)
claim("AUC 帯 11-20",    "0.777", 0.777, rb("rand_pool", "11-20"), 3)
claim("AUC 帯 21-30",    "0.919", 0.919, rb("rand_pool", "21-30"), 3)
claim("AUC 帯 31-50",    "0.837", 0.837, rb("rand_pool", "31-50"), 3)
claim("AUC 帯 51 以上",  "0.461", 0.461, rb("rand_pool", ">50"),   3)
claim("AUC 帯 11-50",    "0.868", 0.868, rb("rand_pool", "11-50"), 3)
claim("AUC 部分集合の帯の下限", "0.483", 0.483, rd("roc_coherence_band.csv",
  function(D) min(D[rank == "c23" & null == "univ" & class == "subset" &
                    band != "11-50", auc])), 3)
claim("AUC 部分集合の帯の上限", "0.528", 0.528, rd("roc_coherence_band.csv",
  function(D) max(D[rank == "c23" & null == "univ" & class == "subset" &
                    band != "11-50", auc])), 3)

###############################################################################
## 8. まとめ
###############################################################################
R <- rbindlist(RES)
fwrite(R, "check_numbers.csv")
say("\n===== まとめ =====\n")
print(table(R$verdict))
bad <- R[!(verdict %in% c("一致", "参考"))]
if (nrow(bad)) { say("\n一致しなかった項目:\n")
  for (i in seq_len(nrow(bad)))
    say("  %-26s 論文 %-10s 再計算 %-10s %s\n",
        bad$id[i], bad$stated[i], bad$recomputed[i], bad$verdict[i]) }
say("\ncheck_numbers.csv を書きました。\n")
