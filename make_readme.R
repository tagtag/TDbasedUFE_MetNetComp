###############################################################################
## make_readme.R — README.md を生成する
##
## なぜ生成するか:
##   スクリプトの一覧と説明を手で書くと必ずずれる。各スクリプトの冒頭コメントと
##   logs/ の実物から機械的に組み立てる。
##
## 手書きの部分（数値を変えたらここを直す）:
##   HEAD   冒頭、データの入手、再現手順、実行環境
##   NUMS   論文の数値とスクリプトの対応表
##   RES    結果のまとめ
##   NEG    否定した仮説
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
      "controllability_angle", "controllability_test", "points_table", "consume_hypothesis",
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
      "check_defs",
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
## 論文の数値とスクリプトの対応

| 数値 | スクリプト | 出力 |
| --- | --- | --- |
| 戦略 26,792 件・443 標的、区画別 `_c` 20,967 / `_p` 3,998 / `_e` 1,827 | `00_download.R` | `metnetcomp/iML1515_all_minimal_strategies.csv` |
| 反復の 2x2 構造（対内 +0.518 / +0.757、交差 −0.759 / −0.878、最良分割 92.7% / 98.6%） | `replicate_structure.R` | `replicate_structure.csv` |
| 対効果は技術的（pos と neg の相関 −0.012、同符号率 51.3% / 50.9%） | `pair_origin.R` | ログ |
| 反復間信頼性の中央値 0.233 / 0.388 | `ion_quality.R` | `ion_quality_{pos,neg}.csv` |
| 第一段階：166 標的中 p<0.05 が 14（期待 8.3）、BH 後 q<0.1 は 0 件、最小 q = 0.302。クラスタレベルで `succ_c` のみ q = 0.082 | `analysis_final.R` | `FINAL_{target,cluster}_level.csv` |
| まとまりの分位 中央値 0.965（成分 2:3）/ 0.905（全ランク） | `coherence_same_ground.R` | `coherence_same_ground.csv` |
| プール無作為 0.52 | `pool_control.R` | `pool_control.csv` |
| 連結性対照 0.530、最大成分 0.345、全連結の戦略は 0% | `connectivity_control.R` | `connectivity_control.csv` |
| ノルム整合対照 0.940 / 0.930 | `norm_matched.R` | `norm_matched.csv` |
| ランク掃引（2:3 で +0.444、第 1 成分は単独で −0.160） | `rank_sweep.R` | `rank_sweep.csv` |
| 多重度補正（Jaccard>0.5 で 56 クラスタ、0.725 対 0.519、p = 9.1e−6） | `caveat_1_revised.R` | `caveat_1_revised{,_clusters}.csv` |
| 中核 13 遺伝子 | `core_genes.R` | `core_genes.csv` |
| 中核 / 固有 / 全体 = 0.920 / 0.701 / 0.965 | `core_vs_specific.R` | `core_vs_specific.csv` |
| 第 3 成分 = de novo ピリミジン合成 | `component_2_3.R` | `component_2_3_ions.csv` |
| 標的は戦略の向く方向に偏る（78.6 度 対 97.1 度、オッズ比 1.99、p = 0.0055） | `controllability_angle.R` | `controllability_angle_dedup.csv` |
| 代謝物から点へ（細胞質 1,071 → KEGG 755 → イオン 485 → 点 371 = 標的 104 + 非標的 202 + 除外 65） | `points_table.R` | `points_table.csv` |
| 個別特異性は検出されない（すべて null） | `interaction_test.R` | `interaction_test.csv` |
| 等価遺伝子の群（22 群中、単独で止める群 19、複合体どうしの OR 3、同一群から 2 つ以上を含む戦略 0 件） | `verify_alt_semantics.R` | `alt_semantics.csv` |
| 変種展開 26,792 → 295,438（11.03 倍） | `fetch_alternatives.R` | `alternatives.csv`, `expansion.csv` |
| 代表を差し替えても 0.956 → 0.924 | `swap_representative.R` | `swap_representative.csv` |
| 差し替え先ごとの内訳（`nuoA` の逸脱） | `swap_by_gene.R` | `swap_by_gene.csv` |
| 中核 13 遺伝子 → 7 単位 | `core_isozymes.R` | `core_isozymes.csv` |
| アイソザイム群内の対の cos +0.032（無作為な対 +0.029、p = 0.82） | `isozyme_alignment.R` | `isozyme_alignment.csv` |
| 群ごとの群内 cos 中央値 −0.104（26 群、符号検定 p = 0.076） | `check_cos_within.R` | 標準出力 |
| 母集団 1,338 株 / 異なる遺伝子 1,333 / iML1515 1,516 遺伝子 | `check_universe.R` | 標準出力 |
| 本文の数値の突き合わせ（項目数と結果は `check_numbers.csv`） | `check_numbers.R` | `check_numbers.csv` |
| 株の数 3 通り（生 3,810 / z 値 3,807 / テンソル 3,784）の出どころ | `check_strains.R` | 標準出力 |
| ノルム一致集合 0.523（隔たりの 5.1%）、戦略が上回る対 789/945（p < 2e−16） | `check_norm_gap.R` | `check_norm_gap.csv` |
| 対照ごとの再現割合（プール 5.7 / 連結性 6.5 / ノルム 5.1 / 経路 62.8%） | `check_control_gaps.R` | `check_control_gaps.csv` |
| 戦略の遺伝子のノルム比 1.13（成分 2-3）/ 1.11（全階数） | `norm_summary.R` | `norm_summary.csv` |
| 用語集 §7B に照らした本文の点検 | `check_terms.R` | `check_terms.csv` |
| 照合のない数値の洗い出し | `check_coverage.R` | `check_coverage.csv` |
| `_latest.log` を最新の実行に張り替える | `relink_logs.R` | 標準出力 |
| 図表とパネルが本文から参照されているかの点検 | `check_figrefs.R` | 標準出力 |
| 使っている手法が方法節に定義されているかの点検 | `check_methods.R` | 標準出力 |
| 本研究で導入した語が初出で定義されているかの点検（用語集 §7D） | `check_defs.R` | 標準出力 |
| 各スクリプトが方法節どおりの戦略集合（細胞質・重複除去・945 件）を使っているかの点検 | `check_selection.R` | 標準出力 |
| 方法節の各単位に実装の対応が書いてあるかの点検（対応表は `methods_map.md`、突き合わせの記録は `methods_audit.md`） | `check_methods_map.R` | 標準出力 |
| 取得順が近い対の cos +0.122 対 +0.020（p = 6e−4）、戦略は固まっていない（分位 0.688、28.4%） | `confound_controls.R` | `confound_pairs.csv` |
| 生育量を揃えた集合 0.480 / 0.466 | `confound_controls.R` | `confound_controls.csv` |
| 相関 0.9 以上のイオンを畳むと 0.965 → 0.907。同数を無作為に落とすより 0.059 余計に下がる（96 回中 90 回、ブートストラップ区間は 0 を含まない） | `ion_collapse.R` → `ion_collapse_merge.R` | `ion_collapse.csv` |
| 本文が使う数値のマクロ生成 | `make_numbers.R` | `numbers.tex` |
| 群内 cos と低下量に相関なし（rho = −0.08、p = 0.7） | `collapse_by_group.R` | `collapse_by_group.csv` |
| 畳んだうえでの戦略 対 経路（0.843 対 0.757、p = 0.15） | `pathway_collapsed.R` | `pathway_collapsed.csv` |
| 打ち切りの差の差（+0.102、p = 1.8e−8） | `truncation_interaction.R` | `truncation_interaction.csv` |

---
'

RES <- '
## 主要な結果

### 論理の立て方

戦略が主張しているのは多重欠損株についてのことである。その効果は概念上
加法部分と非加法項に分かれるが、手元のデータでは分離できない。しかし分離する
必要がない。複数を同時に欠損させたとき個々の効果が打ち消し合う向きであれば、
合わさった効果は弱まる。**加法部分が自己矛盾していないことは、働く設計が
満たすべき性質である。**

第一段階と第二段階の違いは、加法部分に何を要求したかである。

- 第一段階：加法部分に「予測された結果の再現」を求めた。要求が強すぎる。届かない
- 第二段階：加法部分の「内部の無矛盾性」を問うた。弱いが操作的な性質。答えが出る

テンソル分解の役割は**表現の選択**であって非加法項の復元ではない。
分解も打ち切りも線形操作であり、加法部分の外にあるものは取り出さない。

### 第一段階（`analysis_final.R`）

標的レベルでは何も残らない。166 標的中 p<0.05 が 14 件（期待 8.3 件）、
BH 補正後の最小 q は 0.302。クラスタレベルでのみ `succ_c` 単独クラスタが
q = 0.082 に達した。その戦略は `pyrD`・`sdhA`・`dauA` の 3 遺伝子で、
`sdhA` は標的を消費する酵素、`dauA` は標的を運ぶ輸送体である。
加法部分だけで届いたのは、単一の酵素・輸送体と基質の直接的な関係に限られる。

### 第二段階：まとまり

- 分位の中央値 **0.965**（成分 2:3）/ 0.905（全ランク）、0.5 超が 90% / 88%
- 多重度補正後 p = 9.1e−6
- 説明されないもの：集合の大きさ（0.500）、プールの特殊性（0.52）、
  ネットワーク上の連結性（0.530）、効果の大きさ（0.940 / 0.930）、経路注釈
- 連結性については、断片的にしか繋がっていない。最大成分は 0.345 にとどまり、
  全遺伝子が一つながりになる戦略は 0%

### アイソザイムによる水増しではない

アイソザイムは全員を欠損させないと反応が止まらないため戦略に揃って載る。
しかし群内の遺伝子対の cos は +0.007 で、無作為な遺伝子対と変わらない。
各群を代表一つに畳むと 0.843 に下がるが、群内の cos と低下量に相関がない
（rho = −0.08、p = 0.7）。低下は冗長の除去ではなく、戦略の共通方向と
最もよく揃っている遺伝子を落とすことによる。補正として採らない。

### 打ち切りは戦略と経路に逆向きに効く

**水準の比較は主張に使わない。**アイソザイムの扱い方に依存するためである
（畳まない 0.965 対 0.792、畳む 0.843 対 0.757）。

代わりに差の差を見る。成分 2–3 に絞ると戦略の分位は +0.090 上がり、
経路は −0.011 と動かない（差の差 +0.102、p = 1.8e−8）。畳んでも
無作為に減らしても符号が変わらず、畳むとむしろ強くなる。
**成分 2–3 は経路の構造ではなく欠損戦略の構造が乗っている場所である。**

### 中核 7 単位

13 遺伝子が半数以上の戦略に現れるが、アイソザイムを畳むと **7 単位**である。
ギ酸の排出（`focA`+`focB`）、ピルビン酸デヒドロゲナーゼ（`aceE`）、
セリン・スレオニンの脱アミノ（5 遺伝子）、`eamA` の輸送、
プリンヌクレオシドの分解（`deoD`+`xapA`）、酢酸の再取り込み（`acs`）、
AMP ヌクレオシダーゼ（`amn`）。いずれも分解・散逸の経路であり、
教科書的なオーバーフロー経路ではない。

### データベースの構造についての知見

- 等価遺伝子は**複合体（AND 群）**であり、アイソザイム（OR 群）ではない。
  22 群すべてで群内は AND、OR 群は 0 件
- 各群から一つを選ぶ規則で展開すると 26,792 戦略 → **295,438 変種（11.03 倍）**
- ただし**実測ではサブユニットは等価でない**。`nuoA` は他の 12 サブユニットが
  0.88–0.98 を示すなかで単独で 0.694。モデル上は任意の選択が、実験では任意でない

---
'

NEG <- '
## 否定した仮説（記録）

| 仮説 | 結果 |
| --- | --- |
| 戦略は連結しているから揃っている | 連結性対照 0.530。断片的にしか繋がっていない |
| 表現型の大きい遺伝子を選んでいるだけ | ノルム整合 0.940、p < 2e−16 |
| 標的化合物を消費する遺伝子を選んでいる | 16 件中 14 件で touch = 0.00 |
| コリスミ酸族の逆転は星形／鎖形の違い | 星度の相関が予測と逆符号（rho = +0.152） |
| 複合体の代表の選び方の産物 | 差し替えても 0.956 → 0.924 |
| アイソザイムの共起による水増し | 群内 cos +0.007、無作為と同じ |
| 戦略は既知の代謝経路より揃っている | **撤回。**両側を畳むと有意でなくなる |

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

L <- c(L, "---", strsplit(NUMS, "\n")[[1]],
          strsplit(RES,  "\n")[[1]],
          strsplit(NEG,  "\n")[[1]])

writeLines(L, "README.md")
cat(sprintf("README.md を書きました（%d 行、スクリプト %d 本）\n", length(L), length(fs)))
nolog <- stem[!nzchar(LOG)]
if (length(nolog))
  cat(sprintf("ログが見つからないもの（%d 本）: %s\n", length(nolog),
              paste(nolog, collapse = ", ")))
