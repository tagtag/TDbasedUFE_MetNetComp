# 用語集（MetNetComp × Fuhrer 2017 論文）

最終更新: 2026-11-30 ／ 状態: **草案**

---

## 0. 取り決め

1. 本論文で使う語は、原則としてこの用語集にあるものに限る。
2. **執筆中に用語集にない語を使う場合は、その場で断り、合意のうえで本用語集に追加する。**
3. 英語表記を併記する。最終的な投稿先が英文誌になる場合、ここが対訳表になる。
4. 各項目に**出自**を記す。
   - 〔既存〕MetNetComp、BiGG、代謝工学の標準語
   - 〔本研究〕本研究で導入する語。初出時に定義を置く
   - 〔内部〕解析の管理用。論文には出さない
5. **要決定**と記した項目は、語を確定させてから執筆に入る。

---

## 1. 対象：MetNetComp 側

### 1.0 菌株設計 / strain design 〔既存〕〔2026-11-30 追加〕

目的の化合物を生産させるために、微生物の菌株をどう改変するかを決める作業。
どの遺伝子を欠損させるか、どの反応を追加するかを選ぶ。代謝工学の標準語である。

> 本論文での使い方：序論の冒頭で「成長共役は菌株設計を最適化問題に変える」
> と述べる。生産量を直接最大化しようとすると増殖との両立が保証されないが、
> 成長共役なら「最適増殖を与えるどの流束解でも生産が正」という制約を課すので、
> 増殖の最大化という単一の目的関数の問題に落ちる。
> MetNetComp は計算による菌株設計の結果を集めたものである。

### 1.1 成長共役 / growth coupling 〔既存〕

モデル上、**最適増殖を与えるどの流束解でも標的代謝物の生産速度が正になる**状態。
生産が増殖の必要条件として強制されるため、増殖を選択圧にかければ生産株が得られる、
という設計思想を指す。

> 注意：本研究が検証できるのは成長共役そのものではない。それには多重欠損株の実測が
> 要る。検証できるのは「戦略の遺伝子群が代謝的にまとまっているか」までである。

### 1.2 戦略 / (minimal gene-deletion) strategy 〔既存〕　**要決定**

MetNetComp の**データベースの 1 行**。次の組を指す。

> （標的代謝物, 戦略 ID, 欠損遺伝子集合, 予測最大増殖速度, 予測最小生産速度）

iML1515 では全 26,792 件、443 標的。

> **曖昧さ（最重要）**：同一の欠損遺伝子集合が複数の標的に現れる（最大 24 標的）。
> したがって「戦略の数」は、1 行を数えるのか遺伝子集合を数えるのかで変わる。
> 本論文では**戦略 = 1 行**とし、遺伝子集合を指すときは 1.3 の語を使う。
>
> **確認したい点**：田村先生の違和感がこの揺れによるものか、語そのもの
> （strategy という語の含み）によるものか。後者なら「欠損設計」「欠損解」などへの
> 差し替えを検討する。ただし MetNetComp 論文の語が strategy なので、
> 変えると対応が取りにくくなる。

### 1.3 欠損遺伝子集合 / deletion gene set 〔本研究〕

戦略が指定する遺伝子の集合そのもの。標的を伴わない。
本研究の遺伝子側の解析（§5 のまとまり）は、この集合を単位として行う。

### 1.4 最小性 / minimality 〔既存〕

欠損遺伝子集合のどの真部分集合も成長共役を与えないこと。
MetNetComp の minimal strategies はこれを満たす。

> 含意：集合に含まれる遺伝子はすべて**戻すと成長共役が壊れる**意味で必要である。
> 単独欠損で増殖が落ちるかどうかとは別の問題であり、迂回路を塞ぐ遺伝子は
> 単独では無害でありうる。

### 1.5 標的代謝物 / target metabolite 〔既存〕

その生産を成長共役させたい代謝物。BiGG の代謝物 ID で与えられる。

### 1.6 区画 / compartment 〔既存〕

代謝物 ID の接尾辞。`_c` 細胞質、`_p` ペリプラズム、`_e` 細胞外。
本研究は**細胞質（`_c`）標的に限定**する（内部代謝物のみが測定対象だから）。

### 1.7 欠損サイズ / deletion size 〔既存〕

欠損遺伝子集合の要素数。

### 1.8 予測増殖速度・予測生産速度 / predicted growth rate, production rate 〔既存〕

MetNetComp がフラックスバランス解析で与える値。**実測ではない**。
本文で言及するときは必ず「予測」を付ける。

---

## 2. モデルと遺伝子

### 2.1 GPR 規則 / gene–protein–reaction rule 〔既存〕

反応が**起こる**条件を遺伝子の論理式で書いたもの。`and` / `or` と括弧からなる。

> **誤用しやすい点**：これは「反応が止まる条件」ではない。欠損戦略を論じるときは
> 否定を取る必要がある。
> - `A and B` を止める：¬(A ∧ B) = ¬A ∨ ¬B → **どちらか一方**を消せば止まる
> - `A or B` を止める：¬(A ∨ B) = ¬A ∧ ¬B → **両方**を消さないと止まらない

### 2.2 選言標準形 / disjunctive normal form (DNF)、節 / clause 〔既存〕

GPR を `C1 or C2 or …` の形に展開したもの。各 `Ci`（節）は遺伝子の AND。
反応を止めるには**すべての節を壊す**必要があるので、最小欠損集合は節の最小横断集合である。

### 2.3 複合体 / enzyme complex（AND 群） 〔既存〕

同一節に属する遺伝子群。どれか一つを欠損させれば反応が止まる。
したがって戦略の中で**入れ替え可能**。

### 2.4 アイソザイム / isozyme（OR 群） 〔既存〕

異なる節に属し、それぞれ単独で反応を担える遺伝子群。
全員を欠損させないと反応が止まらないので、戦略に**揃って載る**。入れ替えの余地はない。

### 2.5 等価遺伝子 / alternative genes 〔既存〕

MetNetComp が `alternativeGenes` ファイルで与える置き換え候補。
形式は「戦略に載っている遺伝子 : 置き換え候補」。

> 本研究で確認した事実：これは**複合体（AND 群）であり、アイソザイムではない**。
> 22 群すべてで群内は AND、OR 群は 0 件。同一群から 2 つ以上を含む戦略も 0 件。

### 2.6 変種 / variant 〔本研究〕

各複合体から一つずつ選び直して得られる、同一戦略の別の書き方。
全データベースで 26,792 戦略 → 295,438 変種（11.03 倍）。

### 2.7 単位 / unit 〔本研究〕　**要決定**

**一つの反応を止めるために同時に欠損させねばならない遺伝子のまとまり。**
アイソザイム群は 1 単位、単独の遺伝子も 1 単位。

> 用途：遺伝子の個数と「塞いでいる口」の個数を区別するため。
> 中核 13 遺伝子は 7 単位である。
>
> **候補**：単位 / 遮断単位 / 反応単位 / 阻止単位。
> 「単位」は一般語すぎて他の意味と衝突する恐れがある。

### 2.8 二種類の冗長性 〔本研究〕

混同しやすいので対にして定義する。

| | 由来 | 何を膨らませるか | 結論への影響 |
| --- | --- | --- | --- |
| 複合体（AND） | 代表の選び方が任意 | 同じ戦略の**書き方の数** | なし（差し替えても不変） |
| アイソザイム（OR） | 全員を消す必要がある | 一つの戦略の**遺伝子数** | 遺伝子の数え方のみ（まとまりの値は水増しされていない） |

---

## 3. 実測データ

### 3.1 Keio コレクション 〔既存〕

大腸菌の単一遺伝子欠損株ライブラリ。本研究で用いるのは Fuhrer ら (2017) が
これを測定した代謝物データ（EBI BioStudies S-BSST5）。

### 3.2 イオン / ion 〔既存〕

フローインジェクション質量分析が検出する *m/z* の一本。**化合物ではない。**
正イオン 4,365 本、負イオン 3,169 本、計 7,534 本。

> 注意：1 化合物が複数イオンに対応し、1 イオンが複数化合物に対応する。
> 2,472 化合物のうち相異なる行は 1,402 種しかない。

### 3.3 生強度 / raw intensity、公開 *z* 値 / published *z*-score 〔既存〕

公開ファイルには両方がある。*z* 値はイオンごとに標準化され、**反復が畳まれている**。
生強度には 4 反復が残る。本研究の第二段階は生強度に戻る。

### 3.4 反復 / replicate、測定機会 / measurement occasion 〔既存／本研究〕

1 株あたり 4 反復（野生型は 192）。ただし 4 本は対等ではなく、
反復 1–2 と 3–4 が対をなす **2×2 構造**を持つ。この対は技術的なもので、
本研究ではこれを**測定機会**と呼ぶ〔本研究〕。

### 3.5 プロファイル / profile 〔本研究〕

一つの欠損株について、全イオンにわたる応答を並べたベクトル $p_k$。
4 反復の平均を取り、イオンごとに全株平均を引いたもの。

---

### 3.6 信頼性 / reliability 〔本研究〕〔2026-12-04 追加〕

イオンごとに、log2 強度で、株平均の分散 s²_b と、株内の 4 反復の分散を株で
プールした s²_w から (s²_b − s²_w/4)/s²_b を求め、0〜1 に丸めたもの。
株平均の分散のうち、反復のばらつきでは説明できない割合。実装は `ion_quality.R`。
方法節 Metabolome Data で定義する。

## 4. テンソル分解

### 4.1 3階テンソル 〔既存〕

イオン × 反復 × 株 の 3 次元配列。**反復を畳まずに保持する**のが要点。

### 4.2 HOSVD / higher-order singular value decomposition 〔既存〕

各モードについて特異ベクトルの組を得る分解。本研究で用いる唯一の分解。

### 4.3 イオンモード / 株モード / 反復モード 〔既存〕

それぞれのモードの特異ベクトル行列。本研究が使うのは**イオンモード** $U_1$ のみ。
株モードは使わない（§4.4 参照）。

### 4.4 射影係数 / projection coefficient 〔本研究〕

$A = U_1^{\top} P$ の成分 $a_{jk} = \boldsymbol{u}_j^{\top} \boldsymbol{p}_k$。
$\{\boldsymbol{u}_j\}$ は正規直交基底なので、Parseval の等式により
$\sum_j a_{jk}^2 = \|\boldsymbol{p}_k\|^2$ が成り立つ。係数ベクトルの長さは
プロファイルの長さに等しい。

> **誤解しやすい点**：株モードの特異ベクトル $V$ ではない。$V$ は単位長に
> 正規化されており、$a_{jk}$ は正規化していない。両者でまとまりの値が変わる
> ので、本文では「射影係数」と書く。
>
> **2026-12-03 訂正**：以前ここに `$U^{\top}P = \Sigma V^{\top}$ なので特異値
> $\sigma$ を含んだ係数である` と書いていたが、誤りである。$U_1$ は中心化
> していないテンソルの展開から得られ、$P$ は複製平均と行ごとの中心化を
> 経た行列なので、両者は同じ分解の因子ではなく、等式は成り立たない。
> 論文の該当箇所も Parseval の等式に置き換えた。

### 4.5 負荷量 / loading 〔既存〕〔2026-12-03 追加〕

イオン $i$ の成分 $j$ に対する負荷量は $U^{(1)}_{ij}$、すなわち
$\boldsymbol{u}_j$ の第 $i$ 要素。絶対値が大きいイオンほど、その成分が
どのイオンの変動を追っているかを強く決める。

> 本文は成分の極に並ぶイオンを負荷量の順に挙げるが、検定はしていない。
> 「この経路が有意に濃縮している」とは主張していない。

### 4.6 打ち切り / truncation 〔既存〕

イオンモードを上位 $L$ 成分に絞ること。$G_L = (U_{1,L}^{\top}P)^{\top}(U_{1,L}^{\top}P)$。
これが TD-UFE でいう特徴抽出にあたる。

### 4.7 成分 2:3 / components 2–3 〔本研究〕

第 1 成分を落として第 2・第 3 成分だけを残した表現。本研究の主たる低次元表現。
第 1 成分は強度の大きさそのものであり、単独では逆向きに出る。

---

## 5. 統計量

### 5.1 まとまり / coherence 〔本研究〕　**要決定**

欠損遺伝子集合 $S$（要素数 $n$）について

$$
\mathrm{coh}(S) \;=\; \frac{\bigl\|\sum_{k \in S} \boldsymbol{p}_k\bigr\|^{2}}
                          {n \sum_{k \in S} \|\boldsymbol{p}_k\|^{2}}
$$

値域は $[0,1]$（Cauchy–Schwarz）。すべて同じ向き・同じ長さのとき 1。

> **解釈**：$\boldsymbol{p}_k = r_k \boldsymbol{e}_k$ と書くと、$r_k$ が揃っている場合
> $\mathrm{coh} = R^2$（$R$ は向き $\boldsymbol{e}_k$ の秩序変数、いわゆる
> Kuramoto 型の resultant length）。一般には**ノルムで重みづけた秩序変数の二乗**である。
> 向きが独立なら交差項が消えるので $\mathbb{E}[\mathrm{coh}] = 1/n$。
>
> **候補**：まとまり / 整列度 / 方向一致度 / コヒーレンス。
> 「まとまり」は平易だが口語的。物理の読者には「秩序変数の二乗」と言えば通じる。
> 英語は coherence で問題ないと思われる。

### 5.2 分位 / percentile 〔本研究〕

同じ大きさの無作為な遺伝子集合を母集団から引いたときの $\mathrm{coh}$ の分布に対する、
観測値の順位（0〜1）。0.5 が帰無の中央値。
**大きさの効果はここで吸収される**ので、大きさの異なる集合を直接比較できる。

### 5.3 母集団 / universe 〔本研究〕〔2026-12-03 改訂〕

帰無分布を引く範囲。**株の集合である**（遺伝子の集合ではない。profile は株に属するため、
まとまりの計算はすべて株で行う）。iML1515 の反応に現れ、かつ Keio で測定されている
**1,338 株**。相異なる遺伝子は 1,333 で、差の 5 は 1 遺伝子に 2 株が対応するもの
（b1397, b2414, b3040, b3412, b4055）。

subsystem 注釈を持つことも条件に入っているが、**この条件は何も除いていない**。
iML1515 の 1,516 遺伝子のうち 1,515 が注釈を持ち、持たない 1 個は測定されていない。
実装上は gene→subsystem の対応表を iML1515 所属の判定に流用しているためであり、
論文には「実装どおりの条件を述べ、iML1515 所属と等価であることを示す」形で書く。

母集団のうち **1,093 株は観測側に一度も現れない**。戦略に使われないからである。
帰無側では毎回引かれ、「無作為とは何か」を定義する。帰無をプールから引かない理由は、
比較対象を「代謝遺伝子一般」に取るためであり、プールから引く問い（組み合わせが
効いているか）は別に対照として立てている。

### 5.4 プール / pool 〔本研究〕〔2026-12-03 改訂〕

**945 個の欠損遺伝子集合の和集合**。**245 株**（245 遺伝子。母集団の 18%）。
母集団を絞って得たものではなく、戦略が実際に触る範囲として決まり、結果として
母集団の部分集合になる。方向を取り違えると辿れない。

「プール対照」はここから同じ大きさを引く対照で、採点に使う帰無は母集団のままである。
変えるのは引く先だけ。結果は 0.526（成分 2-3）で、隔たりの 5.7% しか説明しない。
使用頻度は合わせていない（245 を一様に引く）。

### 5.5 対照 / control 〔既存〕

まとまりの代替説明を一つずつ潰すために作る比較集合。本研究では、
集合の大きさ、プールの特殊性、ネットワーク上の連結性、効果の大きさ（ノルム整合）、
経路注釈の五つ。

### 5.6 多重度 / multiplicity 〔既存〕

戦略どうしが入れ子で独立でないこと。Jaccard 係数でクラスタに畳んで補正する。

### 5.7 方向 / direction、共通方向 / common direction、集中度 / concentration 〔本研究〕

成分 2–3 平面上の角度。戦略の方向は所属遺伝子の射影係数の**平均**の向き。
共通方向は全戦略の円周平均、集中度は $R = |\langle e^{i\theta}\rangle|$。

### 5.8 制御性 / controllability 〔本研究〕　**要決定**

現状の用法：「フラックスバランス解析が成長共役可能と判定した代謝物は、
実測の欠損応答が到達する方向に偏って位置している」こと。

> **問題**：制御理論の controllability（任意の状態へ到達できること）とは別物であり、
> そのままでは誤解を招く。
>
> **候補**：到達方向の一致 / 標的の方向整合 / 到達可能方向との一致。
> あるいは語を立てず、毎回「標的は戦略が向く方向に偏る」と記述する。
> 一語にすると強く響きすぎる懸念がある。

### 5.9 差の差 / difference-in-differences 〔既存〕

各集合について $\Delta = $ 分位(成分 2:3) $-$ 分位(全ランク) を取り、
戦略と経路で比較する量。集合ごとの水準が落ちるので、水準の比較とは独立に立つ。

---

## 6. 解析設計〔内部・論文には方法として一文だけ〕

### 6.1 重複排除 / deduplication

同一の欠損遺伝子集合を何度数えるか。

- **大域重複排除**：遺伝子集合を全体で一度だけ数える。**遺伝子側**の検定で使う
  （同じ集合を標的ごとに数えるのは擬似反復だから）。
- **標的ごと重複排除**：標的ごとに一度だけ数える。**標的側**の検定で使う。

> 論文では「遺伝子側の検定では遺伝子集合を大域的に一度だけ数え、標的側の検定では
> 標的ごとに数えた」と方法に書く。内部で使っている「設計 (b)」「設計 (d)」という
> 呼称は論文には出さない。

---

## 5A. 比較対象と補助的な語〔2026-11-30 追加〕

### 5A.1 経路 / pathway 〔既存〕

iML1515 の subsystem 注釈から作った遺伝子集合。5 遺伝子以上、輸送・交換系を除いて
**28 種**。まとまりの比較対象として使う。

> 注意：本研究でいう「経路」は常に subsystem 注釈由来の集合を指し、
> 生化学的な経路一般を指さない。

### 5A.2 中核遺伝子 / core gene、中核単位 / core unit 〔本研究〕

解析対象の欠損遺伝子集合の半数以上に現れる遺伝子（13 個）。
アイソザイムを畳むと **7 単位**になる（§2.7）。
出現率の閾値 50% は恣意的なので、本文で明示する。

### 5A.3 エピスタシス / epistasis 〔既存〕

多重欠損の効果が単一欠損効果の和から外れること。その外れ分を**非加法項**と呼ぶ。

### 5A.4 加法部分 / additive part 〔本研究〕〔2026-11-30 追加〕

多重欠損の効果のうち、単一欠損の効果の和で書ける部分。
単一欠損データから推定できるのはここまでである。

> **本研究の論理の要**。加法部分と非加法項は、手元のデータでは分離できない。
> しかし分離する必要がない。複数遺伝子を同時に欠損させたとき、
> 個々の欠損の効果が互いに打ち消し合う向きであれば、合わさった効果は弱まる。
> **加法部分が自己矛盾していないことは、働く設計が満たすべき性質である。**
> したがって加法部分を見ることには意味がある。
>
> 使い分け：
> - 加法部分に**予測された結果の再現**を求める → 第一段階。要求が強すぎる
> - 加法部分の**内部の無矛盾性**を問う → 第二段階。これは答えられる

### 5A.5 ノルム整合 / norm-matched 〔本研究〕

対照の作り方の一つ。母集団を $\|\boldsymbol{p}_k\|$ の十分位に層別し、
検定対象と同じ層構成で引く。「効果の大きい遺伝子を集めただけではないか」を否定する。

### 5A.6 連結性 / connectivity 〔既存〕

代謝ネットワーク上で遺伝子が隣接していること（ハブ代謝物を除いた共有関係）。
**この語はネットワーク上の隣接にのみ使い**、代謝的なまとまり（§5.1）には使わない。

---

## 7. 決定済み（2026-11-30 確定）

| 項目 | 争点 | 決定 |
| --- | --- | --- |
| 1.2 戦略 | 1 行か遺伝子集合か | **1 行**。集合は「欠損遺伝子集合」 |
| 2.7 単位 | 一般語すぎないか | **単位** |
| 5.1 まとまり | 和語か音写か | **まとまり**（英 coherence） |
| 5.8 制御性 | 制御理論との衝突 | **語を立てない**。毎回「標的は戦略が向く方向に偏る」と記述 |

---

## 7A. 対訳表〔2026-11-30 追加〕

英語で執筆するため、本文で使う語の対応を一覧にする。
**同じ概念に二つの英語を当てないこと。** 下の右欄が唯一の表記である。

| 日本語 | 英語（これを使う） | 使わない表記 |
| --- | --- | --- |
| 菌株設計 | strain design | — |
| 成長共役 | growth coupling / growth-coupled | — |
| 制約ベース（手法） | constraint-based | — |
| 流束解 | flux distribution | flux solution |
| 戦略（DB の 1 行） | strategy | — |
| 欠損遺伝子集合 | deletion gene set | gene set（単独では曖昧） |
| 最小性 | minimality / minimal | — |
| 標的代謝物 | target metabolite | — |
| 区画 | compartment | — |
| 等価遺伝子 | **alternative genes** | equivalent genes |
| 複合体 | enzyme complex | — |
| アイソザイム | isozyme | isoenzyme |
| 単位 | unit | — |
| 代謝モデル | **iML1515**（実名で書く） | the model, the metabolic model |
| 遺伝子欠損（何の欠損か明示する） | gene deletion / single-gene-deletion / multiple-gene-deletion | deletion, single-deletion, multiple-deletion |
| 合わさった効果 | the combined effect of the gene deletions | the combined effect（単独） |
| ベクトルの和 | the sum of the profiles | resultant, resultant vector |
| イオンモードの打ち切り | truncation of the ion mode | — |
| 成分 j | component $j$（$U^{(1)}$ の第 $j$ 列） | factor, mode |
| 変種 | variant | — |
| 加法部分 | additive part | linear part |
| 非加法項 | non-additive term | — |
| エピスタシス | epistasis | — |
| イオン | ion | feature |
| イオンモード | ion mode | — |
| 反復 | replicate | repeat |
| 測定機会 | measurement occasion | batch |
| プロファイル | profile | — |
| 3 階テンソル | third-order tensor | 3-way tensor |
| 特異ベクトル | singular vector | — |
| 射影係数 | projection coefficient | score |
| 打ち切り | truncation | — |
| まとまり | **coherence** | alignment, consistency（文脈語としては可） |
| 秩序変数 | order parameter | — |
| 分位 | percentile | quantile |
| 母集団 | universe | background, population |
| プール | pool | gene pool |
| プール所属 | pool membership | special gene pool |
| 経路所属 | pathway membership | pathway annotation（表の性質名として） |
| 説明の割合 | share of the elevation reproduced | — |
| 対照 | control | null（統計の帰無は null distribution） |
| 擬似反復 | pseudo-replication | — |
| 多重度 | multiplicity | — |
| 重複排除 | deduplication | — |
| 経路 | pathway | — |
| 中核遺伝子 / 中核単位 | core gene / core unit | — |
| ノルム整合 | norm-matched | — |
| 連結性 | connectivity | — |
| 差の差 | difference-in-differences | — |
| Keio コレクション | Keio collection | — |
| フローインジェクション質量分析 | flow-injection mass spectrometry | FIA-MS（初出で展開する） |

---

## 7B. 機械照合用の一覧〔2026-12-03 追加〕

`check_terms.R` が読むのはこの節だけである。上の対訳表は人が読むためのもので、
機械が解釈するには曖昧すぎる（`deletion` を禁じると正しい `gene-deletion` にも
当たってしまう）。したがって、照合したい語は正規表現として明示する。
**表を直したら、この節も直すこと。**

書式は `正規表現<TAB>代わりに使う語` で、`#` で始まる行は注記である。

```terms
# 概念に二つの英語を当てない
\bthe model\b	iML1515
\bresultant\b(?! length)	the sum of the profiles（mean resultant length は定訳なので可）
\bgene pool\b	the pool
\btruncated representation\b	components 2--3
\bequivalent genes\b	alternative genes
\bisoenzymes?\b	isozyme
\bflux solutions?\b	flux distribution
# 何の欠損か明示する
\bsingle-deletion\b	single-gene-deletion
\bmultiple-deletion\b	multiple-gene-deletion
(?<!gene-)\bdeletion strategies\b	gene-deletion strategies
(?<!gene-)\bdeletion data\b	single-gene-deletion data
(?<!gene-)\bdeletion strains\b	single-gene-deletion strains
# 母集団の言い換え。finite-population correction は定訳なので除く
(?<!finite-)\bpopulation\b(?! of targets)	universe（標的の集まり population of targets は可）
\bthe former\b	名前を書く
\bthe latter\b	名前を書く
\bthe one \w+ that\b	名前を書く
\bthe (first|second|third|fourth|fifth) (one|of them|of these)\b	名前を書く
# 本研究の語を略さない（定義した語を縮めると未定義の語になる）
\bthe core\b(?!\s+(genes?|units?|tensor))	core genes / core units
```

### 7C 方法節に定義が要る語（`check_methods.R` が読む）

結果節や考察で使った手法は、方法節に定義がなければならない。下の正規表現が
結果・考察に現れ、方法節に現れなければ `check_methods.R` が異常終了する。
書式は `正規表現<TAB>説明`。`#` で始まる行は注記。

```methods
# 検定
\bsign test\b	符号検定。二項検定であることと、何を数えるか
\bWilcoxon\b	順位和か符号順位か、対応の有無
\bpaired\b	対応のある検定。何が対になるか
\bFisher\b	Fisher の正確検定
\bSpearman\b	順位相関。偏相関なら何を統制するか
\bbinomial test\b	二項検定
\bchi\^?2|\\chi\^2	カイ二乗検定
# 推定と区間
\bodds ratio\b	オッズ比。標本比か条件付き最尤推定か
\bbootstrap\b	ブートストラップ。何を何回引くか
\bCI\b	信頼区間。信頼水準とどの手法のものか
\bconfidence interval\b	信頼区間
# 多重性
\bBenjamini\b	偽発見率の制御。q 値の定義
\bfalse discovery\b	偽発見率
# 再標本化
\bpermut	並べ替え。何を並べ替えるか
\bMonte Carlo\b	モンテカルロ較正
\bmean resultant length\b	平均合成長
```


### 7D 初出で定義する語（`check_defs.R` が読む）〔2026-12-04 追加〕

§0 の取り決め「〔本研究〕の語は初出時に定義を置く」を機械で点検するための一覧。
`check_defs.R` は、本文を読む順（intro → methods → results → discussion。図表の
注も原稿に書いた位置で読む）に並べ、語ごとに次を調べる。

- 定義の語句が本文にない（使っているのに定義がない）
- 定義の語句が二度以上ある
- 定義より前で語を使っている

要旨は独立して読まれるので順序の点検から外し、使っている語を一覧で示すだけにする。
書式は `語の正規表現<TAB>定義の語句の正規表現<TAB>用語集の節`。どちらも大文字小文字を
区別しない。語を〔本研究〕として用語集に足したら、ここにも足すこと。

```defs
\bdeletion gene sets?\b	\\emph\{deletion gene sets?\}	1.3
\bvariants?\b	\\emph\{variants?\}	2.6
(?<!core )\bunits?\b(?!\s+(length|circle|vectors?))	\\emph\{units?\}	2.7
\bmeasurement occasions?\b	\\emph\{measurement occasions?\}	3.4
\bprofiles?\b	\\emph\{profiles?\}	3.5
\bprojection coefficients?\b	\\emph\{projection coefficients?\}	4.4
\bcomponents 2(--| and )3\b	\\emph\{components 2--3\}	4.7
\bcoherence\b	\\emph\{coherence\}	5.1
\bpercentiles?\b	\\emph\{percentiles?\}	5.2
\buniverse\b	\\emph\{universe\}	5.3
\bpool\b	\\emph\{pool\}	5.4
\bcommon direction\b	\\emph\{common direction\}	5.7
\bcontrollability\b	\\emph\{controllability\}	5.8
\bcore genes?\b	\\emph\{core genes?\}	5A.2
\bcore units?\b	\\emph\{core units?\}	5A.2
\badditive part\b	\\emph\{additive part\}	5A.4
\bnorm-matched\b	\\emph\{norm-matched\}	5A.5
\breliability\b	\\emph\{reliability\}	3.6
```

### 7E 英語の辞書にないが使ってよい語（`check_words.R` が読む）〔2026-12-04 追加〕

`check_words.R` は本文の語を hunspell の en_US 辞書で引き、辞書にない語のうち
ここに載っていないものを報告する。専門用語として標準の語、固有名、本研究の語だけを
理由とともに載せる。**造語をここに載せて通してはならない。本文を直す。**
書式は `語<TAB>認める理由`。

```words
# 生化学・微生物学の標準語
metabolome	代謝物の総体。標準語
cytosol	細胞質基質。標準語
cytosolic	同上の形容詞
periplasm	ペリプラズム。標準語
periplasmic	同上の形容詞
porin	外膜の孔タンパク質。標準語
isozyme	アイソザイム。標準語（用語集 §2）
isozymes	同上の複数
cofactors	補因子。標準語
centrifugation	遠心分離。標準語
deaminase	脱アミノ酵素。標準語
deamination	脱アミノ。標準語
nucleosidase	ヌクレオシダーゼ。酵素名
synthetase	合成酵素。酵素名
murein	ペプチドグリカン。標準語
polyamines	ポリアミン。標準語
aspartate	アスパラギン酸。化合物名
chorismate	コリスミ酸。化合物名
anthranilate	アントラニル酸。化合物名
prephenate	プレフェン酸。化合物名
enterobactin	エンテロバクチン。化合物名
menaquinone	メナキノン。化合物名
ubiquinone	ユビキノン。化合物名
orotate	オロト酸。化合物名
dihydroorotate	ジヒドロオロト酸。化合物名
carbamoyl	カルバモイル。化合物名の一部
dicarboxylate	ジカルボン酸。化合物名の一部
CoA	補酵素 A（acetyl-CoA）
novo	de novo（ラテン語の定型句）
Da	ダルトン（質量の単位）
mDa	ミリダルトン
# 統計・計算の標準語
exponentiated	指数をとった。数学の標準語
quantile	分位点。統計の標準語
deduplication	重複除去。計算機の標準語
namespace	名前空間。計算機の標準語
# 固有名
MetNetComp	田村のデータベース名
Keio	Keio collection（単一遺伝子欠損株のコレクション）
BiGG	BiGG Models（代謝モデルのデータベース）
Wilcoxon	人名（検定の名）
Benjamini	人名（多重検定の補正）
Hochberg	人名（同上）
Jaccard	人名（係数の名）
McNemar	人名（検定の名）
Schwarz	人名（Cauchy--Schwarz の不等式）
```

## 8. 使わないと決めた語

- **「制御する」「操作する」**：実験的介入を連想させる。本研究に介入はない。
- **「予測が当たった／外れた」**：第一段階で検証できたのは生産予測ではない。
- **「連結」**：ネットワーク上の連結（§5.5 の対照）と、代謝的なまとまりを
  区別せずに使うと混乱する。前者のみに使う。
- **「経路より揃っている」**：撤回した主張。使わない。
- **`the model`**〔2026-12-03 追加〕：iML1515 を指す語として使わない。
  初出で iML1515 が何かを述べたうえで、以後も実名で書く。
  指示語を減らす方針（§0）と同じ理由による。
- **`resultant` / `resultant vector`**〔2026-12-03 追加〕：用語集にない語。
  まとまりの定義に現れるのは profile の和なので、`the sum of the profiles`
  と書く。図中の表記も同様。
- **何の欠損か書かない `deletion`**〔2026-12-03 追加〕：`single-deletion`、
  `multiple-deletion`、`deletion strategies` のように、何を欠損させるのかを
  伏せた書き方は使わない。すべて `gene` を含める。
