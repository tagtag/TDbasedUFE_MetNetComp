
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
## スクリプト一覧

最終更新: 2026-12-04

### データ取得

- **`00_download.R`** — 00_download.R — 再現に必要な公開データをすべて取得する
  - 出力: `metnetcomp/iML1515_all_minimal_strategies.csv`
  - ログ: `logs/00_download_20261130_150542_5968728.log`
- **`get_raw.R`** — 生強度ファイルの取得。ネットワークの出る場所(ログインノード等)で実行。
- **`download_fuhrer_metnetcomp.R`** — Fuhrer et al. 2017 (Mol Syst Biol) メタボローム × MetNetComp 戦略
- **`check_raw_labels.R`** — 生データ側のサンプルラベルを調べる

### テンソル構成と分解

- **`build_raw_tensor.R`** — 生強度をテンソル用にそのまま保存する  [畳み込みなし]
  - 出力: `fuhrer_raw_pos.rds`, `fuhrer_raw_neg.rds`, `fuhrer_tensor_index.rds`
- **`build_tensor.R`** — テンソルを組む  [変換なし / 生強度のまま]
  - 出力: `tensor_pos.rds`, `tensor_neg.rds`
- **`assemble_tensor.R`** — pos と neg を連結して、分解にかけるテンソルを作る
  - 出力: `tensor_all.rds`
- **`hosvd.R`** — HOSVD
  - 出力: `hosvd_mode1.rds`, `hosvd_mode3.rds`, `hosvd.rds`

### データの性質

- **`replicate_structure.R`** — 4 本の反復は対等か、それとも 2x2 か
  - ログ: `logs/replicate_structure_20261203_164757_5973430.log`
- **`pair_origin.R`** — 反復 1,2 と 3,4 を分けているものは何か
  - ログ: `logs/pair_origin_20261130_151931.log`
- **`ion_quality.R`** — イオンごとの品質を全数で出す
  - ログ: `logs/ion_quality_20261130_151943.log`
- **`choose_transform.R`** — 変換を実測で決める
  - ログ: `logs/choose_transform_20261130_151954.log`
- **`variance_components.R`** — イオンごとの分散成分 (株 / 対 / 対内)
- **`ion_side_resolution.R`** — イオン側の集合は、そもそも subsystem を区別できるのか
- **`resolution_vs_rank.R`** — 特異性が出ないのは、生物学の問題か、測定の分解能の問題か

### 第一段階：加法部分に予測結果の再現を求める

- **`check_and_first_test.R`** — 単独で動く版。Rscript check_and_first_test.R で実行できます。
- **`analysis_main.R`** — MetNetComp 予測 × Fuhrer 2017 単一欠損メタボローム
- **`analysis_main2.R`** — analysis_main.R の修正版
- **`analysis_block.R`** — ブロック保存シャッフル + 標的単位の集計
- **`analysis_exact.R`** — 厳密な帰無による標的単位の検定
- **`analysis_controls.R`** — 交絡の検証
- **`analysis_cluster_calibrated.R`** — 較正されたクラスタ検定
- **`analysis_final.R`** — 確定版
  - ログ: `logs/analysis_final_20261130_152028.log`
- **`metabolite_direct.R`** — 代謝物側を正しく見る
  - 出力: `metabolite_direct.csv`, `tensor_all.rds`
- **`auc_validation.R`** — 効果量(AUC)でやり直す
  - 出力: `auc_validation.csv`

### 第二段階：まとまり

- **`strategy_enrichment.R`** — 第一段: MetNetComp の戦略の遺伝子集合が、株特異ベクトルに揃って乗っているか
  - 出力: `strategy_enrichment.csv`
- **`strategy_enrichment2.R`** — 第一段(修正版): 帰無の母集団を直す
  - 出力: `strategy_enrichment2.csv`
- **`strategy_enrichment3.R`** — 第一段(確定版): 株モードのランクを上位 20 に絞り、入れ子の集合を畳む
  - 出力: `strategy_enrichment3.csv`
- **`coherence_same_ground.R`** — 経路と戦略を同じ土俵で測る
  - 出力: `coherence_same_ground.csv`
  - ログ: `logs/coherence_same_ground_20261130_152415.log`
- **`pool_control.R`** — 戦略のまとまりは、戦略そのものの性質か、プールの性質か
  - 出力: `pool_control.csv`
  - ログ: `logs/pool_control_20261130_152433.log`
- **`connectivity_control.R`** — 留保 3 — まとまりは「戦略だから」か「繋がっているから」か
  - 出力: `connectivity_control.csv`
  - ログ: `logs/connectivity_control_20261130_152454.log`
- **`norm_matched.R`** — まとまりは「効果の大きい遺伝子を選んでいる」だけで説明がつくか
  - 出力: `norm_matched.csv`
  - ログ: `logs/norm_matched_20261203_134814_5973143.log`
- **`rank_sweep.R`** — テンソル分解は仕事をしているか - イオンモードのランク掃引
  - 出力: `rank_sweep.csv`
  - ログ: `logs/rank_sweep_20261130_152712.log`
- **`caveats_1_2.R`** — 留保 1(多重度)と 2(小さい戦略の逆転)
  - 出力: `caveats_1_2.csv`
- **`caveat_1_revised.R`** — 留保 1 の作り直し + 大きさ依存性を結果として定量する
  - 出力: `caveat_1_revised.csv`
  - ログ: `logs/caveat_1_revised_20261130_152753.log`
- **`recheck_cyto.R`** — 宣言した設計に戻して、結果が保つか
  - 出力: `recheck_cyto.csv`
  - ログ: `logs/recheck_cyto_20261130_152807.log`
- **`core_vs_specific.R`** — 戦略の揃いは「中核」の揃いに還元されるか
  - 出力: `core_vs_specific.csv`
  - ログ: `logs/core_vs_specific_20261130_152832.log`
- **`core_genes.R`** — 繰り返し使われる遺伝子レパートリーの特定
  - 出力: `core_genes.csv`
  - ログ: `logs/core_genes_20261130_152823.log`
- **`subsystem_validation.R`** — subsystem の濃縮は、その subsystem の実体と対応しているか
- **`what_moves.R`** — 経路の遺伝子を欠損させたとき、実際に何が動くのか
  - 出力: `what_moves.csv`

### 成分の同定

- **`component_readout.R`** — 成分の読み出し、および符号付き／絶対値の不整合の修正
  - 出力: `component_readout.txt`, `strategy_abs.csv`
- **`component_readout2.R`** — 上位に来ているのは何か
  - 出力: `component_readout2.csv`
- **`component_sanity.R`** — 分解そのものが機能しているかの確認
  - 出力: `component_sanity.csv`
- **`component_2_3.R`** — 第2・第3成分は何か
  - 出力: `component_2_3_ions.csv`, `component_2_3_strains.csv`, `component_2_3_sets.csv`
  - ログ: `logs/component_2_3_20261130_152857.log`

### 標的の位置

- **`interaction_test.R`** — 戦略に、標的ごとの情報はあるか（交互作用の検定）
  - 出力: `interaction_test.csv`
  - ログ: `logs/interaction_test_20261204_001110.log`
- **`angles.R`** — 低次元表現の中で、標的はどこにいるか
  - 出力: `angles.csv`
  - ログ: `logs/angles_20261204_001043.log`
- **`controllability.R`** — 標的の制御性と、代謝物データの標的主効果は繋がるか
  - 出力: `controllability.csv`
  - ログ: `logs/controllability_test_20261204_001419.log`
- **`controllability_angle.R`** — 制御性を角度で測り直す
  - 出力: `controllability_angle.csv`
  - ログ: `logs/controllability_angle_20261204_001058.log`
- **`controllability_test.R`** — 制御性 — 事前に決めた一つの検定
  - 出力: `controllability_test.csv`
  - ログ: `logs/controllability_test_20261204_001419.log`
- **`points_table.R`** — 図 5 と角度の検定の「代謝物の点」が、iML1515 の代謝物からどう絞られるか（2026-12-04）
  - 出力: `points_table.csv`
  - ログ: `logs/points_table_20261204_090024.log`
- **`consume_hypothesis.R`** — 当たる戦略は「標的を分解する酵素を潰す」戦略か
  - 出力: `consume_hypothesis.csv`
  - ログ: `logs/consume_hypothesis_20261019_155439_5194184.log`
- **`target_direction.R`** — 戦略が向いている方向に、その戦略の標的化合物が乗っているか
  - 出力: `target_direction.csv`
  - ログ: `logs/target_direction_20261019_153410_5194161.log`
- **`target_shortlist.R`** — 当たりを名指しする - 戦略ごとの候補リスト
  - 出力: `target_shortlist.csv`, `target_shortlist_top.csv`
  - ログ: `logs/target_shortlist_20261019_154607_5194173.log`

### 等価遺伝子・複合体・アイソザイム

- **`isozyme_census.R`** — iML1515 のアイソザイム構成と、戦略の展開倍率の上界
  - 出力: `isozyme_census_reactions.csv`, `isozyme_census_genes.csv`, `isozyme_census_strategies.csv`
  - ログ: `logs/isozyme_census_20261130_152956.log`
- **`fetch_alternatives.R`** — MetNetComp の「等価な遺伝子」を取得し、戦略の展開倍率を確定する
  - 出力: `alternatives.csv`, `expansion.csv`
  - ログ: `logs/fetch_alternatives_20261130_153002.log`
- **`verify_alt_semantics.R`** — MetNetComp の alternativeGenes は AND 群か OR 群か
  - 出力: `alt_semantics.csv`
  - ログ: `logs/verify_alt_semantics_20261130_153013.log`
- **`core_as_complex.R`** — 中核遺伝子は複合体の代表か
  - 出力: `core_as_complex.csv`
  - ログ: `logs/core_as_complex_20261130_153017.log`
- **`swap_representative.R`** — 代表の選び方に結果は依存するか
  - 出力: `swap_representative.csv`
  - ログ: `logs/swap_representative_20261130_153022.log`
- **`swap_by_gene.R`** — 代表の差し替えで下がるのは、どのサブユニットのせいか
  - 出力: `swap_by_gene.csv`
  - ログ: `logs/swap_by_gene_20261130_153059.log`
- **`core_isozymes.R`** — 中核 13 遺伝子にアイソザイムは混じっているか
  - 出力: `core_isozymes.csv`
  - ログ: `logs/core_isozymes_20261130_153112.log`
- **`collapse_isozymes.R`** — アイソザイムを畳んでも戦略は揃っているか
  - 出力: `collapse_isozymes.csv`
  - ログ: `logs/collapse_isozymes_20261130_153116.log`
- **`collapse_controls.R`** — アイソザイムを畳んだときの低下は、何によるものか
  - 出力: `collapse_controls.csv`
  - ログ: `logs/collapse_controls_20261130_153308.log`
- **`collapse_by_group.R`** — 畳んだときの低下は、どの群によるものか
  - 出力: `collapse_by_group.csv`
  - ログ: `logs/collapse_by_group_20261130_153652.log`
- **`isozyme_alignment.R`** — アイソザイムを畳むと分位が下がるのはなぜか
  - 出力: `isozyme_alignment.csv`
  - ログ: `logs/isozyme_alignment_20261130_163526.log`
- **`check_cos_within.R`** — 群内 cos の確認（既存の collapse_by_group.csv から）
  - ログ: `logs/check_cos_within_20261130_165049.log`
- **`norm_summary.R`** — 戦略の遺伝子のノルムが母集団よりどれだけ大きいか
  - 出力: `norm_summary.csv`
  - ログ: `logs/norm_summary_20261203_140533_5973167.log`
- **`confound_controls.R`** — まとまりを作りうる交絡のうち、まだ潰していない 3 つを調べる
  - 出力: `confound_controls.csv`
  - ログ: `logs/confound_controls_20261203_160409_5973349.log`
- **`ion_collapse.R`** — イオンの重複がまとまりを作っていないか（threats.md の #12）
  - ログ: `logs/ion_collapse_20261203_162554_5973401.log`
- **`ion_collapse_merge.R`** — ion_collapse_*.csv を 1 本にまとめる
  - 出力: `ion_collapse.csv`
- **`pathway_collapsed.R`** — 戦略 vs 経路 — アイソザイムを畳んだうえで比べ直す
  - 出力: `pathway_collapsed.csv`
  - ログ: `logs/pathway_collapsed_20261130_171735_5968902.log`
- **`truncation_interaction.R`** — 打ち切りは戦略と経路に逆向きに効くか（差の差の検定）
  - 出力: `truncation_interaction.csv`
  - ログ: `logs/truncation_interaction_20261130_163801.log`

### 図

- **`fig1_overview.R`** — 図 1：解析の流れ（IEEE TCBB の二段ぶち抜き figure*）
  - 出力: `fig1_overview.pdf`, `fig1_overview.png`
  - ログ: `logs/fig1_overview_20261130_163911.log`
- **`fig2_stage1.R`** — 図 2：第一段階の結果（IEEE TCBB の単段幅）
  - 出力: `fig2_stage1.pdf`, `fig2_stage1.png`
  - ログ: `logs/fig2_stage1_20261130_152824.log`
- **`fig3_coherence.R`** — 図 3: まとまりの分位の分布と 5 つの対照
  - 出力: `fig3_coherence.pdf`, `fig3_coherence.csv`
  - ログ: `logs/fig3_coherence_20261130_172053.log`
- **`fig4_rank.R`** — 図 4: イオンモードの打ち切りと、打ち切りの差の差
  - 出力: `fig4_rank.pdf`
  - ログ: `logs/fig4_rank_20261130_170504.log`
- **`biplot_core.R`** — 中核 13 遺伝子の「位置」— 成分 2-3 平面のバイプロット
  - 出力: `biplot_core.pdf`, `biplot_core.png`, `biplot_core.csv`
  - ログ: `logs/biplot_core_20261204_001140.log`

### 点検

- **`check_universe.R`** — 母集団の数え方の確認
  - 出力: `hosvd.rds`, `aux/gene_info.csv`, `tensor_all.rds`
  - ログ: `logs/check_universe_20261130_173205.log`
- **`check_numbers.R`** — 論文に書いた数を、一次資料と出力 CSV から機械的に出し直して突き合わせる
  - 出力: `check_numbers.csv`
  - ログ: `logs/check_numbers_20261203_124308.log`
- **`check_strains.R`** — 株の数が 3 通りある件の確認
  - ログ: `logs/check_strains_20261203_101431.log`
- **`check_norm_gap.R`** — ノルム対照の 2 つの形を並べる
  - 出力: `check_norm_gap.csv`
  - ログ: `logs/check_norm_gap_20261203_112141.log`
- **`check_control_gaps.R`** — 対照が隔たりのどこまでを説明するか（ノルム対照以外）
  - 出力: `check_control_gaps.csv`
  - ログ: `logs/check_control_gaps_20261203_124035.log`
- **`check_terms.R`** — 用語集に照らして本文を点検する
- **`check_coverage.R`** — 本文の数値のうち、照合のないものを列挙する
- **`check_figrefs.R`** — 図と表のパネルが本文から参照されているかを確かめる
- **`check_methods.R`** — 結果・考察で使っている手法が方法節に定義されているかを確かめる
- **`check_selection.R`** — 論文の数値を出すスクリプトが、方法節どおりの戦略集合を使っているか
- **`check_methods_map.R`** — 方法節の各単位に、実装の対応が書いてあるかを確かめる
- **`check_defs.R`** — 本研究で導入した語が、初出で定義されているかを点検する（2026-12-04）
- **`verify_errata.R`** — 報告書に書いた数値の出典確認 (report_errata.md 節 B)
  - 出力: `verify_errata.txt`
  - ログ: `logs/verify_errata_20261102_185922.log`

### 作業用

- **`run_all.R`** — run_all.R — 解析を順に実行する
- **`run_rest.R`** — 通し実行が途中で止まったときの再開用ラッパ
  - ログ: `logs/run_rest_20261130_163525_5968861.log`
- **`run_analysis_stage.R`** — run_all.R の analysis 段階を呼ぶだけのラッパ。
  - ログ: `logs/run_analysis_stage_20261130_151912_5968745.log`
- **`make_numbers.R`** — 本文が使う数値を CSV から読み、numbers.tex を生成する
  - 出力: `numbers.tex`
- **`relink_logs.R`** — logs/<script>_latest.log を最新の実行に張り替える
- **`setup_logging.R`** — ログを上書きしない仕組みを入れる(ログインノードで一度だけ実行)
- **`make_job.R`** — 既存のジョブスクリプト一式を雛形にして、別の R スクリプト用の一式を作る
- **`patch_selection.R`** — 戦略選択ブロックを宣言どおりの設計に戻す
- **`fix_geneside.R`** — 遺伝子側のスクリプトを設計 (b) に戻す

### その他

- **`met_points.R`** — 図 5 と角度の検定で使う「代謝物の点」と「標的」の定義（2026-12-04）
- **`run_fig5.R`** — 図 5 と角度の解析だけをやり直す（2026-12-04）
  - ログ: `logs/run_fig5_20261204_001043_5973906.log`

---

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
