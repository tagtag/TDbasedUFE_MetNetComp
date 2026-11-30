# MetNetComp x Fuhrer 2017 検証コード一式

最終更新: 2026-11-02

田村健之先生の MetNetComp(成長共役生産のための最小遺伝子欠損戦略データベース)を、
Fuhrer ら 2017 の大腸菌代謝物データ(EBI BioStudies S-BSST5)で検証する。
公開データのみで完結させる。

実行はすべて `pbs/runR.sh` 経由でログを残す。ログは
`logs/<名前>_<時刻>_<ジョブ番号>.log` と `logs/<名前>_latest.log`(最新への symlink)。
新しいジョブは `Rscript make_job.R <script.R>` で一式を作る。

## 1. データ取得と整形

- **`download_fuhrer_metnetcomp.R`** — Fuhrer et al. 2017 (Mol Syst Biol) メタボローム × MetNetComp 戦略
- **`get_raw.R`** — 生強度ファイルの取得。ネットワークの出る場所(ログインノード等)で実行。
- **`check_raw_labels.R`** — 生データ側のサンプルラベルを調べる
- **`build_raw_tensor.R`** — 生強度をテンソル用にそのまま保存する  [畳み込みなし]
  - 出力: `fuhrer_raw_pos.rds`, `fuhrer_raw_neg.rds`, `fuhrer_tensor_index.rds`
- **`build_tensor.R`** — テンソルを組む  [変換なし / 生強度のまま]
  - 出力: `tensor_pos.rds`, `tensor_neg.rds`
- **`assemble_tensor.R`** — pos と neg を連結して、分解にかけるテンソルを作る
  - 出力: `tensor_all.rds`

## 2. 反復構造と変換の選択

- **`replicate_structure.R`** — 4 本の反復は対等か、それとも 2x2 か
- **`pair_origin.R`** — 反復 1,2 と 3,4 を分けているものは何か
- **`choose_transform.R`** — 変換を実測で決める
- **`ion_quality.R`** — イオンごとの品質を全数で出す
- **`ion_side_resolution.R`** — イオン側の集合は、そもそも subsystem を区別できるのか

## 3. テンソル分解

- **`hosvd.R`** — HOSVD
  - 出力: `hosvd_mode1.rds`, `hosvd_mode3.rds`, `hosvd.rds`
  - ログ: `logs/03_hosvd.log`
- **`component_readout.R`** — 成分の読み出し、および符号付き／絶対値の不整合の修正
  - 出力: `component_readout.txt`, `strategy_abs.csv`
- **`component_readout2.R`** — 上位に来ているのは何か
  - 出力: `component_readout2.csv`
- **`component_sanity.R`** — 分解そのものが機能しているかの確認
  - 出力: `component_sanity.csv`
- **`component_2_3.R`** — 第2・第3成分は何か
  - 出力: `component_2_3_ions.csv`, `component_2_3_strains.csv`, `component_2_3_sets.csv`
  - ログ: `logs/component_2_3_20261019_152227_5194130.log`
- **`resolution_vs_rank.R`** — 特異性が出ないのは、生物学の問題か、測定の分解能の問題か

## 4. 第一段階: 生産予測の直接検定

- **`check_and_first_test.R`** — 単独で動く版。Rscript check_and_first_test.R で実行できます。
- **`analysis_main.R`** — MetNetComp 予測 × Fuhrer 2017 単一欠損メタボローム
- **`analysis_main2.R`** — analysis_main.R の修正版
- **`analysis_block.R`** — ブロック保存シャッフル + 標的単位の集計
- **`analysis_exact.R`** — 厳密な帰無による標的単位の検定
- **`analysis_controls.R`** — 交絡の検証
- **`analysis_cluster_calibrated.R`** — 較正されたクラスタ検定
- **`analysis_final.R`** — 確定版
- **`metabolite_direct.R`** — 代謝物側を正しく見る
  - 出力: `metabolite_direct.csv`, `tensor_all.rds`
- **`auc_validation.R`** — 効果量(AUC)でやり直す
  - 出力: `auc_validation.csv`

## 5. 第二段階: 戦略のまとまり (coherence)

- **`strategy_enrichment.R`** — 第一段: MetNetComp の戦略の遺伝子集合が、株特異ベクトルに揃って乗っているか
  - 出力: `strategy_enrichment.csv`
- **`strategy_enrichment2.R`** — 第一段(修正版): 帰無の母集団を直す
  - 出力: `strategy_enrichment2.csv`
- **`strategy_enrichment3.R`** — 第一段(確定版): 株モードのランクを上位 20 に絞り、入れ子の集合を畳む
  - 出力: `strategy_enrichment3.csv`
- **`coherence_same_ground.R`** — 経路と戦略を同じ土俵で測る
  - 出力: `coherence_same_ground.csv`
- **`pool_control.R`** — 戦略のまとまりは、戦略そのものの性質か、プールの性質か
  - 出力: `pool_control.csv`
- **`rank_sweep.R`** — テンソル分解は仕事をしているか - イオンモードのランク掃引
  - 出力: `rank_sweep.csv`
  - ログ: `logs/rank_sweep_20261019_180411_5198737.log`
- **`connectivity_control.R`** — 留保 3 — まとまりは「戦略だから」か「繋がっているから」か
  - 出力: `connectivity_control.csv`
  - ログ: `logs/connectivity_control_20261019_180411_5198738.log`
- **`norm_matched.R`** — まとまりは「効果の大きい遺伝子を選んでいる」だけで説明がつくか
  - 出力: `norm_matched.csv`
  - ログ: `logs/norm_matched_20261019_190058_5198800.log`
- **`caveats_1_2.R`** — 留保 1(多重度)と 2(小さい戦略の逆転)
  - 出力: `caveats_1_2.csv`
- **`caveat_1_revised.R`** — 留保 1 の作り直し + 大きさ依存性を結果として定量する
  - 出力: `caveat_1_revised.csv`
  - ログ: `logs/caveat_1_revised_20261019_180413_5198740.log`
- **`recheck_cyto.R`** — 宣言した設計に戻して、結果が保つか
  - 出力: `recheck_cyto.csv`
  - ログ: `logs/recheck_cyto_20261019_175602_5198718.log`
- **`core_vs_specific.R`** — 戦略の揃いは「中核」の揃いに還元されるか
  - 出力: `core_vs_specific.csv`
  - ログ: `logs/core_vs_specific_20261019_191626_5198805.log`
- **`core_genes.R`** — 繰り返し使われる遺伝子レパートリーの特定
  - 出力: `core_genes.csv`
  - ログ: `logs/core_genes_20261019_192607_5198807.log`

## 6. 標的の予測可能性

- **`interaction_test.R`** — 戦略に、標的ごとの情報はあるか（交互作用の検定）
  - 出力: `interaction_test.csv`
  - ログ: `logs/interaction_test_20261019_180410_5198735.log`
- **`angles.R`** — 低次元表現の中で、標的はどこにいるか
  - 出力: `angles.csv`
  - ログ: `logs/angles_20261019_180410_5198736.log`
- **`controllability.R`** — 標的の制御性と、代謝物データの標的主効果は繋がるか
  - 出力: `controllability.csv`
  - ログ: `logs/controllability_angle_20261019_184203_5198794.log`
- **`controllability_angle.R`** — 制御性を角度で測り直す
  - 出力: `controllability_angle.csv`
  - ログ: `logs/controllability_angle_20261019_184203_5198794.log`
- **`controllability_test.R`** — 制御性 — 事前に決めた一つの検定
  - 出力: `controllability_test.csv`
- **`consume_hypothesis.R`** — 当たる戦略は「標的を分解する酵素を潰す」戦略か
  - 出力: `consume_hypothesis.csv`
  - ログ: `logs/consume_hypothesis_20261019_155439_5194184.log`

## 7. 代替遺伝子と複合体

- **`isozyme_census.R`** — iML1515 のアイソザイム構成と、戦略の展開倍率の上界
  - 出力: `isozyme_census_reactions.csv`, `isozyme_census_genes.csv`, `isozyme_census_strategies.csv`
  - ログ: `logs/isozyme_census_20261102_172353.log`
- **`fetch_alternatives.R`** — MetNetComp の「等価な遺伝子」を取得し、戦略の展開倍率を確定する
  - 出力: `alternatives.csv`, `expansion.csv`
  - ログ: `logs/fetch_alternatives_20261102_175733.log`
- **`core_as_complex.R`** — 中核遺伝子は複合体の代表か
  - 出力: `core_as_complex.csv`
  - ログ: `logs/core_as_complex_20261102_180628.log`
- **`swap_representative.R`** — 代表の選び方に結果は依存するか
  - 出力: `swap_representative.csv`
  - ログ: `logs/swap_representative_20261102_183824_5226367.log`
- **`swap_by_gene.R`** — 代表の差し替えで下がるのは、どのサブユニットのせいか
  - 出力: `swap_by_gene.csv`
  - ログ: `logs/swap_by_gene_20261102_184532_5226380.log`

## 8. 作業用

- **`setup_logging.R`** — ログを上書きしない仕組みを入れる(ログインノードで一度だけ実行)
- **`make_job.R`** — 既存のジョブスクリプト一式を雛形にして、別の R スクリプト用の一式を作る
- **`patch_selection.R`** — 戦略選択ブロックを宣言どおりの設計に戻す
- **`fix_geneside.R`** — 遺伝子側のスクリプトを設計 (b) に戻す
- **`verify_errata.R`** — 報告書に書いた数値の出典確認 (report_errata.md 節 B)
  - 出力: `verify_errata.txt`
  - ログ: `logs/verify_errata_20261102_185922.log`

## その他

- **`subsystem_validation.R`** — subsystem の濃縮は、その subsystem の実体と対応しているか
- **`target_direction.R`** — 戦略が向いている方向に、その戦略の標的化合物が乗っているか
  - ログ: `logs/target_direction_20261019_153410_5194161.log`
- **`target_shortlist.R`** — 当たりを名指しする - 戦略ごとの候補リスト
  - ログ: `logs/target_shortlist_20261019_154607_5194173.log`
- **`variance_components.R`** — イオンごとの分散成分 (株 / 対 / 対内)
- **`what_moves.R`** — 経路の遺伝子を欠損させたとき、実際に何が動くのか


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

