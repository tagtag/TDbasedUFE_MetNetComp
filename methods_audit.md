# 方法節と実装の突き合わせ（2026-12-03）

方法節 24 単位のすべてについて、記述を実装（スクリプトの該当行）と照らした。
数値の照合（check_numbers.R）とは別の作業で、「書いた手順と、実行した手順が
同じか」を見ている。

## 前提として分かったこと: 手元の写しとリポジトリ最新版が食い違っている

`coherence_same_ground.R` の手元の写しには細胞質の限定（`grepl("_c$", target_id)`）が
ない。それなのに `coherence_same_ground.csv` の戦略は 945 件で、check_numbers.R の
照合を通っている。945 件は細胞質に限った場合の数なので、クラスタ上のスクリプトは
手元の写しと違う。GitHub のリポジトリは非公開で、こちらからは読めない。

2026-12-03、リポジトリ最新版（`git archive HEAD`）の R スクリプト 95 本を受け取り、
手元の写しを入れ替えた。写しと最新版が違ったのは 23 本で、区分 A・C・D の根拠に
した行はどれも最新版と同じだった（違いは戦略の選択行と、出力の書式・追加の CSV
だけ）。したがって区分 A・C・D は最新版についても成り立つ。

patch21 と patch22 は古い写しから作っていて、リポジトリには入っていない。
patch21 は connectivity_control.R の細胞質の限定を消してしまう内容なので、
取り下げた（ファイル名に _withdrawn を付けた）。

---

## 区分 A: 本文の記述が実装と違う（本文を直す。数値は変わらない）

| # | 方法節の単位 | 本文の記述 | 実装 | 箇所 |
|---|---|---|---|---|
| A1 | Profiles and coefficients | プロファイルは母集団 1,338 株の平均で中心化（式 profile） | **テンソルの全 3,784 株の平均**で中心化してから母集団に絞る | 全スクリプト共通 `P[s:e,] <- blk[, univ] - rowMeans(blk)` |
| A2 | The decomposition | コアテンソルは作らない | hosvd.R はコアテンソル（50×4×200）と U2・U3 も作る。後段で使わないだけ。保存する U1 は 50 列 | hosvd.R 4 節・7 節 |
| A3 | Magnitude of the individual effects | ‖p_k‖ で十分位に分ける | 成分 2–3 では 2 次元の係数ベクトルの長さで分ける。全階数では ‖p_k‖ | norm_matched.R `nrm <- sqrt(dg)` |
| A4 | Metabolome Data | 残差の相関を「株ごとに 6 個」 | イオン 2,000 本を抽出し、全株を一つにまとめて 6 個 | replicate_structure.R (b) |
| A5 | Metabolome Data | +0.518 は反復 1–2 と 3–4 の値 | 1–2 と 3–4 の**平均** | replicate_structure.R `within_pair <- mean(cc[1:2])` |
| A6 | Metabolome Data | 「対比を 1 株 1 個の数にする」 | 対比ベクトルの第 1 固有ベクトル（イオン 2,000 本）への射影 | pair_origin.R |
| A7 | Metabolome Data | 51.3% と 50.9% は「正」の割合 | **多数派の符号の割合**（`max(正, 負)`）。固有ベクトルの符号は任意なので「正」に意味はない | pair_origin.R `frac_sign` |
| A8 | Testing the Strong Demand | 化合物 c の z 値の平均 | 化合物の値は、その化合物に注釈されたイオンの z 値の**中央値**。さらに株ごとに全化合物の中央値を引いている | analysis_final.R 32–33 行 |
| A9 | Testing the Strong Demand | （記載なし） | 代謝物に KEGG ID が複数あるときは、測定にある最初の 1 つだけ使う | analysis_final.R 52 行 |
| A10 | Acquisition order / position | 二段のどちらかで外れれば揃えた集合は作らない | 揃えた集合を作るかは**第 1 段の分位中央値 < 0.45** だけで決まる。第 0 段は判定を表示するだけ。0.45 も本文にない | confound_controls.R 181 行 |
| A11 | Acquisition order / position | 「似ている」 | 母集団で中心化し直したプロファイルの余弦 | confound_controls.R `near_far` |
| A12 | Redundancy among the ions | 代表だけで coherence を計算し直す | 成分 2–3 では、元の U1 の 2・3 列を代表イオンに絞って射影する。分解し直さない | ion_collapse.R `score` |
| A13 | Choice of complex representative | MetNetComp がその戦略に挙げた遺伝子を、同じ複合体の別メンバーに | 遺伝子ごとの大域表（その遺伝子を含む最大の群）で差し替える。群には複合体の OR（3 群）も含まれる | swap_representative.R `altmap` |
| A14 | Two Kinds of Redundancy | GPR を選言標準形にして評価 | 構文木をそのまま評価する（選言標準形にはしない） | verify_alt_semantics.R `ev` |
| A15 | Truncation of the Ion Mode | Δ の分布は**平均**で比べる | **中央値**の差。畳んだ場合は「中央値の差」の繰り返し平均 | truncation_interaction.R `dd` |
| A16 | Coherence and Its Calibration | 1,500 回は「打ち切りの掃引」と「群ごとの寄与」だけ | collapse_controls.R（畳んだときの低下の分解）も 1,500 回 | collapse_controls.R 34 行 |
| A17 | Tests and Intervals | 符号検定は両側 | 0.5 超の割合の検定は**片側**（p < 2×10⁻¹⁶ の出典を含む） | coherence_same_ground.R 139 行ほか |
| A18 | Tests and Intervals | ブートストラップは 20,000 回で、繰り返しの中央値に使う | 図 3B の区間は**集合を 2,000 回**再抽出したもの | fig3_coherence.R `NBOOT <- 2000L` |
| A19 | Directions（angles.R） | 代謝物の方向は負荷量の平均 | 負荷量を**イオンごとの標準偏差で割った**値の平均 | angles.R 64 行 |
| A20 | Directions（angles.R） | 代謝物は 1 回だけ数える | iML1515 の代謝物 ID で数えるので、同じ化合物が区画（_c/_p/_e）ごとに別々に入る。本文の 808 はこの数え方 | angles.R `mets <- names(met2kegg)` |
| A21 | Discussion（信頼性 0.233/0.388） | 生強度で解析すると述べ、尺度の記載なし | 信頼性は log2(max(x, 1)) の尺度で計算 | ion_quality.R 43 行 |

## 区分 B: 戦略集合の選択（解決済み・問題なし）

手元の写しでは 7 本に細胞質の限定が見えなかったが、写しが古かったためである。
リポジトリ最新版（2026-12-03 に先生が確認）では 7 本すべてが細胞質に限っており、
重複除去も方法節の設計どおりだった。

| スクリプト | 側 | リポジトリ最新版の選択行 |
|---|---|---|
| coherence_same_ground.R | 遺伝子側 | `S[ok == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]` |
| connectivity_control.R | 遺伝子側 | `S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]` |
| rank_sweep.R | 遺伝子側 | `S[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]` |
| caveat_1_revised.R | 遺伝子側 | 同上 |
| component_2_3.R | 遺伝子側 | 同上 |
| angles.R | 標的側 | `S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]` |
| interaction_test.R | 標的側 | 同上 |

connectivity_control.R の履歴でも、選択行は細胞質に限った形で一度入ったきりで、
消えたことはない。patch21 が限定を消したという懸念は当たらなかった。

## 区分 C: 記述はあるが、実装か照合が見つからない

| # | 記述 | 状況 |
|---|---|---|
| C1 | 単調ドリフトは「株によらない」 | ion_quality.R はイオンごとに株をまとめた符号検定だけ。株による違いは調べていない |
| C2 | 同じ遺伝子集合が最大 24 標的に | recheck_cyto.R は全区画で数えている。照合なし（24 は check_coverage.R の除外一覧に入っている） |
| C3 | 「成分 1 を残すとどの階数でも悪い」 | rank_sweep.csv から機械的に確かめる照合がない |
| C4 | 3,810 株すべての 4 反復がファイル上で連続 | 野生株 192 反復、8・12 反復の株を含む言い方。confound_controls.R のログ「反復が連続している株」の値が要る |
| C5 | 3 mDa の注釈 | Fuhrer らのデータの性質で、コードにはない。出典を確かめていない |
| C6 | 2×2 構造は技術的 | pair_origin.R が培養差の判定として設計した量（対比の大きさの pos と neg の相関）を本文は使っていない。ログの値が要る |

## 区分 D: 数値に影響しないバグ

| # | 内容 |
|---|---|
| D1 | ion_collapse.R のログ要約 `R[thr == get("thr")]` は列どうしの比較で常に真になり、二つのしきい値が混ざる。本文の値は ion_collapse_merge.R から来ており、こちらは正しく分けている |

## 方法節どおりだったもの

&amp; の処理と件数の確認（00_download.R）、テンソルの構成（生強度・負値保持・サンプルごとの標準化・モード別・連結）、
U1 の求め方、t_c の式・標的内の中央値・順位による p・クラスタ化・モンテカルロ p（analysis_final.R）、
ハブ代謝物の除去と連結集合の成長（connectivity_control.R）、十分位による一致（norm_matched.R、confound_controls.R）、
20 万対・下位 1%・2,000 集合（confound_controls.R）、経路の作り方（pathway_collapsed.R）、
200 回・50 回の繰り返し数、17 通りの掃引、Fisher 検定とオッズ比（controllability_angle.R）。

## 対処（2026-12-03）

- 区分 A の 21 件は、本文（methods.tex、results.tex、discussion.tex、intro.tex）を
  実装どおりの記述に直した。数値は変わらない。
- 区分 C:
  - C1 ドリフトが「株によらない」は削除。平均で消える理由は「反復間の対比は
    平均に寄与しない」に置き換えた（株によるかどうかに依らない）。
  - C2 最大 24 標的は、全区画・全測定の戦略を母集団の株に読み替えて数えた値だった
    （recheck_cyto.R）。データベースの節の文としては範囲が合わないので、
    「データベース全体で最大 63、細胞質かつ全測定で最大 22」に改め、両方に照合を加えた。
  - C3 「成分 1 を残すとどの階数でも悪い」は誤りだった。照合を加えたところ、7 階数のうち
    8・20・30 では成分 1 を残す方がわずかに良い。差はどれも小さい（分位で最大 0.005、
    プール対照との差で最大 0.020）。方法節と結果節の文を「成分 1 の有無の影響は小さい」に
    改め、差の大きさに照合を加えた。成分 1 を落とす理由は、成分 1 が全体の強度を表す
    ことであって、掃引の結果ではない。
  - 図 4B の区間は「95% 区間」と書いていたが、200 回の繰り返しの 2.5–97.5% 点である。説明文を直した。
  - C4 ログで 3,810 / 3,810 を確認。本文は「4 反復」ではなく「全反復（野生株の 192 を含む）」に直し、照合を加えた。
  - C5 3 mDa の出典は未確認のまま（PMC の本文が自動取得を拒否した）。
  - C6 ログで、対比の大きさは pos と neg で相関する（Spearman 0.188、Pearson 0.112）と分かった。
    「技術的なものであって生物学的ではない」という本文の主張は根拠を失ったので撤回し、
    「由来はデータから決まらないが、平均には寄与しないので解析は由来に依らない」に改めた。
- 区分 A20 に関連して、図 5 と結果節の記述用の数（標的 111・非標的 808 と平均方向）は、
  同じ化合物の別区画を非標的に数えている。本文にはそのとおり書いた。数え方自体を
  直す（区画を畳んだ controllability_angle_dedup.csv から出す）かは未決。
