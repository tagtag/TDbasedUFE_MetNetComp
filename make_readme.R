###############################################################################
## README.md を作る
##
## なぜ:
##   検証コード一式の一覧と、出した数値の出典を一箇所にまとめる。
##   各スクリプトの説明は冒頭のコメント欄から機械的に拾う。記憶で書くと
##   取り違えるため。
##
## 拾うもの:
##   - 最初の "## " で始まる実質的な行をタイトルとする(### の罫線は飛ばす)
##   - "出力:" の次の行以降、字下げされた行をファイル名として拾う
##   - ログは logs/<stem>_*.log の最新を探す
##
## 結果のまとめ(節 3)はここに直書きしてある。数値を変えたらここを直す。
##
## Rscript make_readme.R  -> README.md
###############################################################################
PHASE <- list(
  "1. データ取得と整形" = c("download_fuhrer_metnetcomp","get_raw","check_raw_labels",
      "convert_xls","build_raw_tensor","build_tensor","assemble_tensor"),
  "2. 反復構造と変換の選択" = c("replicate_structure","pair_origin","replicate_mode",
      "choose_transform","ion_quality","ion_side_resolution"),
  "3. テンソル分解" = c("hosvd","component_readout","component_readout2",
      "component_sanity","component_2_3","resolution_vs_rank"),
  "4. 第一段階: 生産予測の直接検定" = c("check_and_first_test","analysis_main",
      "analysis_main2","analysis_block","analysis_exact","analysis_controls",
      "analysis_cluster_calibrated","analysis_final","metabolite_direct",
      "diff_a_metabolites","auc_validation"),
  "5. 第二段階: 戦略のまとまり (coherence)" = c("strategy_enrichment",
      "strategy_enrichment2","strategy_enrichment3","coherence_same_ground",
      "pool_control","rank_sweep","connectivity_control","norm_matched",
      "caveats_1_2","caveat_1_revised","recheck_cyto","core_vs_specific","core_genes"),
  "6. 標的の予測可能性" = c("interaction_test","angles","controllability",
      "controllability_angle","controllability_test","consume_hypothesis"),
  "7. 代替遺伝子と複合体" = c("isozyme_census","fetch_alternatives","core_as_complex",
      "swap_representative","swap_by_gene"),
  "8. 作業用" = c("setup_logging","make_job","patch_selection","fix_geneside",
      "verify_errata","make_readme"))

###############################################################################
## 1. 走査
###############################################################################
fs <- sort(c(list.files(".", pattern = "\\.R$"), list.files(".", pattern = "\\.py$")))
fs <- setdiff(fs, c("make_readme.R"))
stem <- sub("\\.(R|py)$", "", fs)

head_of <- function(f) {
  x <- readLines(f, warn = FALSE, n = 60)
  x <- x[grepl("^\\s*#", x)]
  x <- sub("^\\s*#+\\s?", "", x)
  x <- x[!grepl("^#*\\s*$", x)]            # 罫線と空行
  x <- x[nzchar(trimws(x))]
  if (!length(x)) return(list(title = "(説明なし)", out = character(0)))
  ti <- trimws(x[1])
  io <- grep("^\\s*出力", x)
  out <- character(0)
  if (length(io)) {
    j <- io[1]
    rest <- x[(j):min(length(x), j + 6)]
    out <- unlist(regmatches(rest,
             gregexpr("[A-Za-z0-9_./-]+\\.(csv|rds|tex|md|png|txt|html)", rest))) }
  list(title = ti, out = unique(out)) }

logof <- function(s) {
  g <- c(list.files("logs", pattern = sprintf("^%s_.*\\.log$", s), full.names = TRUE),
         list.files("pbs",  pattern = sprintf("^[0-9]*_?%s\\.log$", s), full.names = TRUE))
  g <- g[!grepl("_latest\\.log$", g)]
  if (!length(g)) return("")
  basename(g[order(file.info(g)$mtime, decreasing = TRUE)][1]) }

INFO <- lapply(fs, head_of); names(INFO) <- stem
LOG  <- vapply(stem, logof, "")

###############################################################################
## 2. 書き出し
###############################################################################
L <- c("# MetNetComp x Fuhrer 2017 検証コード一式", "",
  sprintf("最終更新: %s", format(Sys.Date())), "",
  "田村健之先生の MetNetComp(成長共役生産のための最小遺伝子欠損戦略データベース)を、",
  "Fuhrer ら 2017 の大腸菌代謝物データ(EBI BioStudies S-BSST5)で検証する。",
  "公開データのみで完結させる。", "",
  "実行はすべて `pbs/runR.sh` 経由でログを残す。ログは",
  "`logs/<名前>_<時刻>_<ジョブ番号>.log` と `logs/<名前>_latest.log`(最新への symlink)。",
  "新しいジョブは `Rscript make_job.R <script.R>` で一式を作る。", "")

used <- character(0)
for (ph in names(PHASE)) {
  mem <- intersect(PHASE[[ph]], stem)
  if (!length(mem)) next
  used <- c(used, mem)
  L <- c(L, sprintf("## %s", ph), "")
  for (s in mem) { z <- INFO[[s]]
    f <- fs[match(s, stem)]
    L <- c(L, sprintf("- **`%s`** — %s", f, z$title))
    if (length(z$out)) L <- c(L, sprintf("  - 出力: %s",
                                paste(sprintf("`%s`", z$out), collapse = ", ")))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - ログ: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

rest <- setdiff(stem, used)
if (length(rest)) {
  L <- c(L, "## その他", "")
  for (s in rest) { z <- INFO[[s]]
    L <- c(L, sprintf("- **`%s`** — %s", fs[match(s, stem)], z$title))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - ログ: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

###############################################################################
## 3. 設計と結果(手書き。数値を変えたらここを直す)
###############################################################################
L <- c(L, readLines(textConnection('
## 選択設計

標的は細胞内(`_c`)のものに限る。重複排除は検定の対象によって使い分ける。

- **設計 (b)** `_c` のみ × 大域重複排除 — 遺伝子側の検定(coherence 系)。
  同じ遺伝子集合を標的ごとに数えるのは擬似反復なので、大域で一度だけ数える。
- **設計 (d)** `_c` のみ × 標的ごと重複排除 — 標的側の検定(交互作用、制御性)。

`strategy_enrichment.R` 以降で `_c` の制限が一度落ちていた(2026-10-19 に発見)。
`patch_selection.R` で 19 本を修正し、`fix_geneside.R` で遺伝子側 11 本を
大域重複排除に戻した。主要な結論は影響を受けなかった(0.964 -> 0.965)。

## 主要な数値

### 遺伝子側(設計 (b)、945 戦略 / プール 245 / 母集団 1,338)

- coherence の分位 中央値 **0.965**(上位2-3成分)/ 0.905(全ランク)、
  0.5 超が 90% / 88%、p < 2e-16
- 説明されないもの: 大きさ(0.500)、プール(0.52)、連結性(0.530)、
  表現型の大きさ(norm-matched 0.940 / 0.930、p < 2e-16)、サブシステム注釈
- 戦略 >= 経路 は**打ち切り表現でのみ**成立: 0.965 対 0.793、p = 7.2e-5
  (全ランクでは 0.905 対 0.839、p = 0.14)
- ランク掃引: 1:1 = -0.160、**2:3 = +0.444**、full = +0.385。
  すべての L で 2:L > 1:L(第1成分は捨てる、という TD-UFE の規約が効いている)
- 多重度 J>0.5: 56 クラスタ、0.725 対 0.519、符号 p = 3.7e-5、Wilcoxon p = 9.1e-6
- 連結性: 最大成分 0.345(プール 0.179 / 母集団 0.129、p < 2e-16)。
  ただし全遺伝子が一つながりになる戦略は **0%**、孤立遺伝子のないものが 1%
- 中核 / 特異 / 全体 = 0.920 / 0.701 / **0.965**(全体が両方の部分を上回る)

### 標的側(設計 (d)、696 戦略 / 111 標的)

- 交互作用なし: 細胞レベル p = 0.91 / 0.67、標的レベル 0.24 / 0.17、
  角度残差 p = 0.98。偽陰性ではない
- 集団としての制御性: 戦略 310 度(R=0.736)、標的 232 度(R=0.755)、
  非標的 217 度(R=0.629)。重複排除後 **80.0 度 対 95.9 度**、
  90 度以内が 61% 対 46%、**OR 1.83 [1.21, 2.75], p = 0.0038**
- 感度分析はすべて同方向(調整 1.63 / +r 1.73 / 連続 +0.105 / 1:1 照合 61% 対 51%)
- 標的ごとの用量反応は出ない(すべて p > 0.4)

### 成分の同定

- **第3成分の負極 = ピリミジン de novo 経路**: ウラシル(m/z 111.0205, -0.656)、
  オロト酸(155.0098, -0.482)、ジヒドロオロト酸(157.0253, -0.166)、
  アスパラギン酸(132.0307, -0.120)、カルバモイルアスパラギン酸(175.0366, -0.087)
- 第2成分は未同定。ヘキソース+Na(203.0529, -0.565)が一方の極を占める。
  結論は全ランクでも成立するので主張には影響しない

### 中核遺伝子(945 戦略の 50% 以上に出る 13 個)

`focA` `focB` 91%(132 標的)、`aceE` 90%、`sdaA` `sdaB` 87%、`tdcB` `tdcG` 87%、
`tnaA` 87%、`eamA` 78%、`deoD` 74%、`xapA` 69%、`acs` 65%、`amn` 60%。
教科書的なオーバーフロー経路(`pta` `poxB` `adhE` `ackA`)は 26-44% にとどまる。
典型的な戦略 25 遺伝子のうち 12 が中核、41% が 13 個すべてを含む。

### 代替遺伝子と複合体

- MetNetComp の「等価な遺伝子」は複合体(AND 群)のサブユニットであり、
  アイソザイム(OR 群)ではない。群から一つが代表として載る
- 全データベース: 26,792 戦略 -> **295,438 変種(11.03 倍)**、89.2% が複数の変種を持つ
- 解析対象では中央値 1(測定済みに限ると 945 -> 1,472)
- プール 245 のうち複合体の代表は 17(6.9%)、中核 13 では `aceE` のみ
- 代表を差し替えても結論は動かない: 対象 337 戦略の中央値
  0.956 -> 0.924(c23)、0.889 -> 0.847(full)、0.5 超は 90.4% -> 89.5%
- 複合体 16 件を単位とした符号は下降 10 / 上昇 6(p = 0.45)。
  載っている代表が系統的に優れているわけではない
- ただし**サブユニットは実測では等価でない**。`nuoA` は他の 12 サブユニットが
  0.88-0.98 のところ単独で 0.694、`sucB`、`ahpC` も同様に外れる。
  FBA の上では任意の選択が、実験では任意でない

## 否定した仮説(記録)

- 戦略は連結しているから揃っている -> 連結性対照 0.530。断片的にしか繋がっていない
- 表現型の大きい遺伝子を選んでいるだけ -> norm-matched 0.940、p < 2e-16
- 標的化合物を消費する遺伝子を選んでいる -> 16 件中 14 件で touch = 0.00
- コリスミ酸族の逆転は星形/鎖形の違い -> 星度の相関が予測と逆符号(rho = +0.152)
- 代表の選び方の産物 -> 差し替えても 0.924 / 0.847

## 送付前に残っている確認

`report_errata.md` の節 B。とくに §3.2「補正後に生き残った標的は `succ_c` のみ」は
第一段階の結論そのものなので、`verify_errata.R` で確定させてから送る。
')))

writeLines(L, "README.md")
cat(sprintf("README.md を書きました(%d 行、スクリプト %d 本)\n", length(L), length(fs)))
cat(sprintf("ログが見つからなかったもの: %s\n",
            paste(stem[!nzchar(LOG)], collapse = ", ")))
