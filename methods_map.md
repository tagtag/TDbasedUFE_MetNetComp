# 方法節の記述と実装の対応（2026-12-03）

## なぜ作るか

方法節は、スクリプトを書いたときの「こういう計算をするつもりだった」という
記憶と、ログに出た数字と、冒頭のコメントから書いていた。**実装そのものを
開いていない。**

それでも、それらしい文章になる。書いた側も読む側も気づかない。実際に
次の 3 件が起きた。

- オッズ比を `odds ratio` とだけ書き、Fisher の正確検定であることも、
  条件付き最尤推定であって標本比ではないことも書いていなかった。
  `controllability_angle.R` の `orr()` を開いて初めて分かった
- `norm_matched.R` の 6 本のうち 5 本を読んで「同じ形だろう」と推測し、
  残り 1 本が例外だった。本文に 94.6% と書いて撤回した
- `swap_representative.R` に `random` と `forced` の 2 通りがあることを、
  CSV を見るまで知らなかった。本文が引いているのは `forced` のほう

## 使い方

方法節の段落を書くときに、この表の行を埋める。**埋められないなら実装を
開いていない証拠である。**`check_methods_map.R` は、方法節の各単位に行が
あり、実装の欄が埋まっていて、そのスクリプトが実在することを確かめる。

「要確認」は、記述が実装と対応しているかを私がまだ確かめていないという
意味である。値が間違っているという意味ではない。

書式は `方法節の単位 | 実装 | 確認日`。実装はスクリプト名と、できれば
関数名か行。

---

## 対応表

| 方法節の単位 | 実装 | 確認日 |
| --- | --- | --- |
| Gene-Deletion Strategies | `00_download.R` 第 3 節（`&amp;` の処理と件数の assert）、`check_numbers.R` 第 2 節（件数・最大 24 標的） | 2026-12-03 |
| Two Kinds of Redundancy Among Alternative Genes | `verify_alt_semantics.R`（`parse_gpr`、`ev`）、`fetch_alternatives.R`（`expansion.csv`） | 2026-12-03 |
| Metabolome Data | `replicate_structure.R`（対の相関・最頻分割）、`pair_origin.R`（対比の方向と大きさ）、`ion_quality.R`（ドリフトの符号検定） | 2026-12-03 |
| Analysis Set | `check_numbers.R` 第 2・3 節（母集団と 945 集合の導出） | 2026-12-03 |
| 945 deletion gene sets | 各スクリプトの選択行 `S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]` と `keepS`。`check_selection.R` で機械確認 | 2026-12-03 |
| Testing the Strong Demand | `analysis_final.R`（`build_M`、`SS`、`STAT`、`P`、クラスタ検定）、`analysis_exact.R`（170 標的） | 2026-12-03 |
| Tensor Representation and Decomposition | `build_tensor.R`、`assemble_tensor.R`、`hosvd.R`（下の 3 行に分けて記載） | 2026-12-03 |
| The tensor | `build_tensor.R`（サンプルごとの標準化）、`assemble_tensor.R`（連結） | 2026-12-03 |
| The decomposition | `hosvd.R` 第 2 節（`tcrossprod(TT)` の固有分解） | 2026-12-03 |
| Profiles and coefficients | `norm_matched.R` 第 1 節ほか、各スクリプトの `P[s:e,] <- blk[, univ] - rowMeans(blk)` と `A <- crossprod(H$U1, P)` | 2026-12-03 |
| Construction of the Controls | `fig3_coherence.R`（表 3 成分 2–3 の出どころ）、`make_numbers.R` | 2026-12-03 |
| Pool membership | `connectivity_control.R` `pb <- ... sample(POOL, n)` | 2026-12-03 |
| Adjacency in the metabolic network | `connectivity_control.R` 第 1 節（`HUB`、`adj`、`rand_conn`） | 2026-12-03 |
| Magnitude of the individual effects | `norm_matched.R` `nrm <- sqrt(dg)`、`draw_matched`、`pn` | 2026-12-03 |
| Growth | `confound_controls.R` 第 3 節（`grow <- A[1, ]`、`qg`、`draw_decile`） | 2026-12-03 |
| Acquisition order and position on the chromosome | `confound_controls.R` 第 1 節（`run`、`pos`）、`near_far`、`spread`、181 行の判定 | 2026-12-03 |
| Annotated pathways | `pathway_collapsed.R`（`NONPATH`、`pways`） | 2026-12-03 |
| Redundancy among the ions | `ion_collapse.R`（`CORR`、`pick_reps`、`score`）、`ion_collapse_merge.R` | 2026-12-03 |
| Choice of complex representative | `swap_representative.R`（`altmap`、`draw`、`run(forced = TRUE)`） | 2026-12-03 |
| Truncation of the Ion Mode | `rank_sweep.R`（`LS`、`LD`、`one_rank`）、`truncation_interaction.R`（`dd`） | 2026-12-03 |
| Coherence and Its Calibration | 各スクリプトの `coh`・`pct`、`R1`、`caveat_1_revised.R`（クラスタ代表）、`pathway_collapsed.R`・`collapse_*.R`（`RREP`） | 2026-12-03 |
| Tests and Intervals | `binom.test`・`wilcox.test`・`p.adjust("BH")` の各呼び出し、`ion_collapse_merge.R` `boot_med`、`fig3_coherence.R` `bmed` | 2026-12-03 |
| Directions in the Plane of Components 2 and 3 | `met_points.R`（`build_points`、`match_strategies`）を `angles.R`・`controllability_angle.R`・`biplot_core.R` が共通に使う。検定は `controllability_angle.R` の `orr`、感度分析は `controllability_test.R` | 2026-12-04 |
| Deletion gene sets counted once per target | `angles.R`・`controllability_angle.R`・`interaction_test.R` の選択行 `!duplicated(paste(target_id, gkey))` | 2026-12-03 |
| Whether Coherence Identifies Deletion Gene Sets | `search_value.R`（採算の算術・貪欲法）、`subset_decoys.R`（極小性による比較対象）、`subset_ceiling.R`（分位を合わせた対照） | 2026-12-18 |
| Screening | `search_value.R` 第 2b 節（`econ`：分位がそのまま偽陽性率、加速率は 1/alpha） | 2026-12-18 |
| Sets assembled to maximize coherence | `search_value.R` 第 2c 節（`greedy`、`mk`） | 2026-12-18 |
| Sets that are not deletion gene sets | `search_value.R`（無作為集合）、`subset_decoys.R`（部分集合の生成と `db_key` による除外） | 2026-12-18 |
| Ranking and the area under the curve | `roc_coherence.R` 第 2 節（`auc_mw`、`roc_points`、帯ごとの突き合わせ） | 2026-12-19 |
| Control for the bounded scale | `subset_ceiling.R`（分位を ±TOL で合わせた無作為集合、同じ 1 個抜き） | 2026-12-18 |

--- | --- | --- |
| Gene-Deletion Strategies | 要確認 | |
| Two Kinds of Redundancy Among Alternative Genes | 要確認 | |
| Metabolome Data | 要確認 | |
| Analysis Set | 要確認 | |
| 945 deletion gene sets | `norm_matched.R` 第 0 節（`okk`、`gkey`、`keepS`） | 2026-12-03 |
| Testing the Strong Demand | 要確認 | |
| The tensor | 要確認 | |
| The decomposition | 要確認 | |
| Profiles and coefficients | 要確認（中心化が本文と違う。methods_audit.md A1） | |
| Construction of the Controls | 要確認 | |
| Pool | 要確認 | |
| Adjacency in the metabolic network | 要確認 | |
| Magnitude of the individual effects | 要確認（成分 2–3 の層分けの長さが本文と違う。methods_audit.md A3） | |
| Growth | `confound_controls.R` 第 3 節（`qg`、`draw_decile`） | 2026-12-03 |
| Acquisition order and position on the chromosome | 要確認（判定の条件と「似ている」の定義が本文にない。methods_audit.md A10・A11） | |
| Annotated pathways | 要確認 | |
| Redundancy among the ions | 要確認（成分 2–3 の計算法が本文にない。methods_audit.md A12） | |
| Choice of complex representative | 要確認（差し替え表の作り方が本文と違う。methods_audit.md A13） | |
| Truncation of the Ion Mode | 要確認 | |
| Coherence and Its Calibration | 要確認 | |
| Tests and Intervals | 要確認 | |
| Directions in the Plane of Components 2 and 3 | 要確認（controllability_angle.R は一致。angles.R は負荷量の尺度と代謝物の数え方が違う。methods_audit.md A19・A20） | |
| Deletion gene sets counted once per target | 要確認（手元の angles.R は大域除去。methods_audit.md 区分 B） | |

---

## 確認の記録

- 2026-12-03 作成。24 単位のうち 8 単位を確認済みとした。
- 2026-12-03 訂正。全 24 単位を実装と突き合わせた（methods_audit.md）。
  確認済みとした 8 単位のうち、記述どおりだったのは 945 deletion gene sets と
  Growth の 2 単位だけで、残り 6 単位は記述と実装が違った。Profiles and coefficients は
  中心化を確かめずに確認済みとし、Deletion gene sets counted once per target は
  angles.R の重複除去を確かめずに確認済みとした。表の確定は、
  methods_audit.md の区分 A を本文に反映し、区分 B を check_selection.R で
  判定してから行う。
- 2026-12-03 リポジトリ最新版（git archive HEAD）に写しを入れ替え、全 24 単位を
  最新版と突き合わせ直した。食い違い（methods_audit.md 区分 A・C）は本文を
  実装に合わせて直し、表をすべて埋めた。
- 2026-12-18 結果節 3.11（まとまりが戦略を見分けるか）を追加したため、方法節に
  Whether Coherence Identifies Deletion Gene Sets を足し、対応する実装
  （search_value.R、subset_decoys.R、subset_ceiling.R）を記載した。
