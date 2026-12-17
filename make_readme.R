###############################################################################
## make_readme.R — README.md を生成する
##
## なぜ生成するか:
##   スクリプトの一覧と説明を手で書くと必ずずれる。各スクリプトの冒頭コメントと
##   logs/ の実物から機械的に組み立てる。
##
## 手書きの部分:
##   HEAD   冒頭、データの入手、再現手順、実行環境
##   NUMS   論文の量とスクリプトの対応表、点検の一覧
##
## 結果の数値は書かない（2026-12-04）。以前は数値と結果のまとめを手で書いていたが、
## どの照合にもかかっておらず、本文を直しても README が古いまま残った。
## 数値は check_numbers.csv、解釈は論文本文が持つ。
##
## Rscript make_readme.R  -> README.md
###############################################################################

## run_all.R の段階に合わせる
PHASE <- list(
  "データ取得" = c("00_download", "get_raw", "download_fuhrer_metnetcomp",
      "check_raw_labels"),
  "テンソル構成と分解" = c("build_raw_tensor", "build_tensor", "assemble_tensor",
      "hosvd"),
  "データの性質" = c("replicate_structure", "pair_origin", "ion_quality",
      "choose_transform", "variance_components", "ion_side_resolution",
      "resolution_vs_rank"),
  "第一段階：加法部分に予測結果の再現を求める" = c("check_and_first_test",
      "analysis_main", "analysis_main2", "analysis_block", "analysis_exact",
      "analysis_controls", "analysis_cluster_calibrated", "analysis_final",
      "metabolite_direct", "diff_a_metabolites", "auc_validation"),
  "第二段階：まとまり" = c("strategy_enrichment", "strategy_enrichment2",
      "strategy_enrichment3", "coherence_same_ground", "pool_control",
      "connectivity_control", "norm_matched", "rank_sweep", "caveats_1_2",
      "caveat_1_revised", "recheck_cyto", "core_vs_specific", "core_genes",
      "subsystem_validation", "what_moves"),
  "成分の同定" = c("component_readout", "component_readout2", "component_sanity",
      "component_2_3"),
  "標的の位置" = c("interaction_test", "angles", "controllability",
      "controllability_angle", "controllability_test", "points_table", "points_chem",
      "search_value", "subset_decoys", "subset_ceiling", "consume_hypothesis",
      "target_direction", "target_shortlist"),
  "等価遺伝子・複合体・アイソザイム" = c("isozyme_census", "fetch_alternatives",
      "verify_alt_semantics", "core_as_complex", "swap_representative",
      "swap_by_gene", "core_isozymes", "collapse_isozymes", "collapse_controls",
      "collapse_by_group", "isozyme_alignment", "check_cos_within",
      "norm_summary", "confound_controls", "ion_collapse", "ion_collapse_merge",
      "pathway_collapsed", "truncation_interaction"),
  "図" = c("fig1_overview", "fig2_stage1", "fig3_coherence", "fig4_rank",
      "biplot_core"),
  "点検" = c("check_universe", "check_numbers", "check_strains",
      "check_norm_gap", "check_control_gaps", "check_terms", "check_coverage",
      "check_figrefs", "check_methods", "check_selection", "check_methods_map",
      "check_defs", "check_words", "check_discref",
      "verify_errata"),
  "作業用" = c("run_all", "run_rest", "run_analysis_stage", "make_numbers",
      "relink_logs",
      "setup_logging", "make_job", "patch_selection",
      "fix_geneside", "make_readme", "convert_xls"))

###############################################################################
## 1. 走査
###############################################################################
fs <- sort(c(list.files(".", pattern = "\\.R$"), list.files(".", pattern = "\\.py$")))
fs <- setdiff(fs, "make_readme.R")
stem <- sub("\\.(R|py)$", "", fs)

head_of <- function(f) {
  x <- readLines(f, warn = FALSE, n = 60)
  x <- x[grepl("^\\s*#", x)]
  x <- sub("^\\s*#+\\s?", "", x)
  x <- x[nzchar(trimws(x)) & !grepl("^#+\\s*$", x)]
  if (!length(x)) return(list(title = "(説明なし)", out = character(0)))
  io <- grep("^\\s*出力", x); out <- character(0)
  if (length(io)) {
    rest <- x[io[1]:min(length(x), io[1] + 6)]
    out <- unique(unlist(regmatches(rest, gregexpr(
      "[A-Za-z0-9_./-]+\\.(csv|rds|tex|md|png|pdf|txt|html)", rest)))) }
  list(title = trimws(x[1]), out = out) }

logof <- function(s) {
  g <- list.files("logs", pattern = sprintf("^%s_.*\\.log$", s), full.names = TRUE)
  g <- g[!grepl("_latest\\.log$", g)]
  if (!length(g)) return("")
  basename(g[order(file.info(g)$mtime, decreasing = TRUE)][1]) }

INFO <- lapply(fs, head_of); names(INFO) <- stem
LOG  <- vapply(stem, logof, "")

###############################################################################
## 2. 手書きの部分
###############################################################################
HEAD <- '
# MetNetComp をメタボロームで検証する

田村健之先生の [MetNetComp](https://metnetcomp.github.io/database1/indexFiles/index.html)
（成長共役生産のための最小遺伝子欠損戦略のデータベース）を、
Fuhrer ら 2017 の大腸菌単一欠損メタボロームで検証した一式である。
テンソル分解にもとづく教師なし特徴抽出（TD-UFE）を用いる。

**公開データのみで完結する。** 取得から図表まで、手元で再実行できる。

---

## データの入手

四つの公開資源を用いる。`00_download.R` がすべて取得し、件数を検証する。

| 資源 | 内容 | 出典 |
| --- | --- | --- |
| EBI BioStudies S-BSST5 | 大腸菌 Keio 単一欠損株のメタボローム。生強度 540 MB、z 値 215 MB | Fuhrer T, Zampieri M, Sevin DC, Sauer U, Zamboni N (2017) *Mol Syst Biol* 13:907 |
| MetNetComp | iML1515 の最小遺伝子欠損戦略 26,792 件・443 標的、および等価遺伝子 | Tamura T (2023) *IEEE/ACM TCBB* 20(6):3748-3758 |
| BiGG | iML1515 モデル（GPR 規則と subsystem 注釈） | King ZA et al. (2016) *Nucleic Acids Res* 44:D515-D522 |
| PRECISE-1K | 遺伝子注釈表 `gene_info.csv`（b 番号と遺伝子名・同義語） | Lamoureux CR et al. (2023) *Nucleic Acids Res* 51(19):10176-10193 — [SBRG/precise1k](https://github.com/SBRG/precise1k) (MIT) |

取得データはリポジトリに含めない（`.gitignore`）。`00_download.R` で再取得する。

```
Rscript 00_download.R
```

初回は 540 MB の取得と 443 回のアクセスで 15 分程度、二回目以降は取得済みを飛ばすので数秒で終わる。

### 取得時の注意

MetNetComp の index ページのリンクは HTML 実体参照 `&amp;` を含む。
素朴に正規表現を当てると `&_c` という不正なキーが混入し、
`amp_c` を標的とする 78 戦略が欠落する。実体参照を先に戻すこと。
`00_download.R` は取得件数（26,792 / 443 / `amp_c` 78）を `stopifnot` で検証する。

---

## 再現手順

```
Rscript run_all.R list        実行されるスクリプトを並べる（実行しない）
Rscript run_all.R figures     既存の csv から図だけ（数分）
Rscript run_all.R analysis    hosvd.rds がある前提で解析（1 時間程度）
Rscript run_all.R             取得から全部（数時間）
```

一本でも失敗したらそこで止まり、ログの末尾を表示する。
各スクリプトの出力は `logs/<名前>_<時刻>.log` に残る。

### 実行環境

確認済みの環境は次のとおり（`logs/sessionInfo.txt` も参照）。

- R 4.2.0
- `data.table` 1.14.2、`jsonlite` 2.0.0、`readxl` 1.4.3
- テンソル構成と HOSVD はメモリを 32 GB 見込む
- 取得はネットワークの出る場所で実行する

`pbs/` は京都大学化学研究所の計算機のジョブスクリプトである。
再現には不要で、`Rscript` で直接実行できる。

---
'

NUMS <- '
## 論文の量とスクリプトの対応

この README には数値を書かない。同じ数値を二か所に書くと片方だけが古くなるためである。
論文に載る数値と、それを出したスクリプト・出力・照合の結果は、`check_numbers.R` を
走らせて得られる `check_numbers.csv` にまとめてある。結果の解釈は論文本文を参照のこと。

| 量 | スクリプト | 出力 |
| --- | --- | --- |
| 戦略の件数・標的の数・区画別の件数 | `00_download.R` | `metnetcomp/iML1515_all_minimal_strategies.csv` |
| 反復の 2x2 構造 | `replicate_structure.R` | `replicate_structure.csv` |
| 対の差が技術的なものであること | `pair_origin.R` | ログ |
| 反復間信頼性 | `ion_quality.R` | `ion_quality_{pos,neg}.csv` |
| 強い要求の検定（標的ごと・クラスタごと） | `analysis_final.R` | `FINAL_{target,cluster}_level.csv` |
| まとまりの分位 | `coherence_same_ground.R` | `coherence_same_ground.csv` |
| プールの対照 | `pool_control.R` | `pool_control.csv` |
| 連結性の対照と、戦略の連結の度合い | `connectivity_control.R` | `connectivity_control.csv` |
| 効果の大きさを揃えた対照 | `norm_matched.R` | `norm_matched.csv` |
| 打ち切りの階数による違い | `rank_sweep.R` | `rank_sweep.csv` |
| 入れ子の戦略をクラスタにまとめた検定 | `caveat_1_revised.R` | `caveat_1_revised{,_clusters}.csv` |
| 中核遺伝子と中核単位 | `core_genes.R`、`core_isozymes.R` | `core_genes.csv`、`core_isozymes.csv` |
| 中核と固有の遺伝子の比較 | `core_vs_specific.R` | `core_vs_specific.csv` |
| 成分 3 のイオンの読み取り | `component_2_3.R` | `component_2_3_ions.csv` |
| 標的と非標的の向きの比較 | `controllability_angle.R`、`controllability_test.R` | `controllability_angle_dedup.csv` |
| 代謝物から点への絞り込み（方法節の表） | `points_table.R` | `points_table.csv` |
| 標的の点と非標的の点のイオンの性質の比較 | `points_chem.R` | `points_chem.csv` |
| まとまりが戦略を見分けるか（ふるいの採算・貪欲法） | `search_value.R` | `search_value_{screen,greedy,strategies}.csv` |
| 極小戦略の部分集合を比較対象にした場合 | `subset_decoys.R` | `subset_decoys_{pairs,screen}.csv` |
| 分位の天井効果の対照 | `subset_ceiling.R` | `subset_ceiling.csv` |
| 戦略と標的の個別の対応（交互作用） | `interaction_test.R` | `interaction_test.csv` |
| 等価遺伝子の群の判定 | `verify_alt_semantics.R` | `alt_semantics.csv` |
| 等価遺伝子による変種の展開 | `fetch_alternatives.R` | `alternatives.csv`、`expansion.csv` |
| 複合体の代表の差し替え | `swap_representative.R`、`swap_by_gene.R` | `swap_representative.csv`、`swap_by_gene.csv` |
| アイソザイムの群内の対の cos、leave-one-out | `isozyme_alignment.R` | `isozyme_alignment.csv` |
| 群ごとの群内 cos と、群を畳んだ効果 | `collapse_by_group.R`、`check_cos_within.R` | `collapse_by_group.csv` |
| 両側を畳んだ戦略と経路の比較 | `pathway_collapsed.R` | `pathway_collapsed.csv` |
| 打ち切りの差の差 | `truncation_interaction.R` | `truncation_interaction.csv` |
| イオンの冗長を畳んだ検定 | `ion_collapse.R` → `ion_collapse_merge.R` | `ion_collapse.csv` |
| 取得順・染色体上の位置・生育量の対照 | `confound_controls.R` | `confound_pairs.csv`、`confound_controls.csv` |
| 対照ごとの再現割合 | `check_control_gaps.R` | `check_control_gaps.csv` |
| 戦略の遺伝子のノルム比 | `norm_summary.R` | `norm_summary.csv` |
| 母集団の株と遺伝子の数 | `check_universe.R` | 標準出力 |
| 株の数 3 通りの出どころ | `check_strains.R` | 標準出力 |
| 本文が使う数値のマクロ | `make_numbers.R` | `numbers.tex` |

## 点検

| 点検 | スクリプト | 出力 |
| --- | --- | --- |
| 論文の数値の照合 | `check_numbers.R` | `check_numbers.csv` |
| 照合のない数値の洗い出し | `check_coverage.R` | `check_coverage.csv` |
| 用語集 §7B に照らした本文の点検 | `check_terms.R` | `check_terms.csv` |
| 本研究で導入した語が初出で定義されているか（用語集 §7D） | `check_defs.R` | 標準出力 |
| 英語の辞書にも用語集の一覧（§7E）にもない語の洗い出し | `check_words.R` | 標準出力 |
| 序論と考察の段落のうち、数値があるのに出どころの参照がないものの洗い出し | `check_discref.R` | 標準出力 |
| 使っている手法が方法節に定義されているか | `check_methods.R` | 標準出力 |
| 図表とパネルが本文から参照されているか | `check_figrefs.R` | 標準出力 |
| 各スクリプトが方法節どおりの戦略集合を使っているか | `check_selection.R` | 標準出力 |
| 方法節の各単位に実装の対応が書いてあるか（`methods_map.md`、`methods_audit.md`） | `check_methods_map.R` | 標準出力 |
| `_latest.log` を最新の実行に張り替える | `relink_logs.R` | 標準出力 |

---

## ライセンスと引用

コードは MIT License（`LICENSE`）。
データは各提供元の条件に従う（上の「データの入手」を参照）。

論文は準備中。公開され次第、`CITATION.cff` を差し替える。
'

###############################################################################
## 3. 組み立て
###############################################################################
L <- c(strsplit(HEAD, "\n")[[1]],
       "## スクリプト一覧", "",
       sprintf("最終更新: %s", format(Sys.Date())), "")

used <- character(0)
for (ph in names(PHASE)) {
  mem <- intersect(PHASE[[ph]], stem)
  if (!length(mem)) next
  used <- c(used, mem)
  L <- c(L, sprintf("### %s", ph), "")
  for (s in mem) { z <- INFO[[s]]; f <- fs[match(s, stem)]
    L <- c(L, sprintf("- **`%s`** — %s", f, z$title))
    if (length(z$out))
      L <- c(L, sprintf("  - 出力: %s", paste(sprintf("`%s`", z$out), collapse = ", ")))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - ログ: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

rest <- setdiff(stem, used)
if (length(rest)) {
  L <- c(L, "### その他", "")
  for (s in rest) { z <- INFO[[s]]
    L <- c(L, sprintf("- **`%s`** — %s", fs[match(s, stem)], z$title))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - ログ: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

L <- c(L, "---", strsplit(NUMS, "\n")[[1]])

writeLines(L, "README.md")
cat(sprintf("README.md を書きました（%d 行、スクリプト %d 本）\n", length(L), length(fs)))
nolog <- stem[!nzchar(LOG)]
if (length(nolog))
  cat(sprintf("ログが見つからないもの（%d 本）: %s\n", length(nolog),
              paste(nolog, collapse = ", ")))
