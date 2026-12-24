###############################################################################
## 本文が使う数値を CSV から読み、numbers.tex を生成する
##
## なぜ作るか:
##   これまで、スクリプトが計算した数値を人が読んで本文に打ち込んでいた。
##   打ち込みを誰も確かめないので、転記ミスも、解析をやり直したあとの
##   直し忘れも起こる。実際に 0.415 と 0.416（丸めの違い）、1,515 と 1,516、
##   3,810 と 3,784 が混入した。
##
##   本文が数字ではなくマクロを書けば、転記という工程がなくなる。
##   解析をやり直せば numbers.tex が変わり、PDF の数字も変わる。
##   本文と計算が食い違うことが起こりえなくなる。
##
## 対象:
##   主張を支える数値（表 3、要旨、図の説明、打ち切りの節）に絞る。
##   イオン数や株数のような記述統計は対象にしない。やり直しても変わらず、
##   変われば check_numbers.R が捕まえるためである。
##
## 出典:
##   check_numbers.R が照合に使っているのと同じ CSV・同じ列を使う。
##   出どころを二重にしないため。意味は data_dictionary.md を見ること。
##
## 出力: numbers.tex（生成物。手で触らない）
##
## Rscript make_numbers.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

OUT <- list()
def <- function(name, value, digits = 3, kind = c("num", "pct", "int")) {
  kind <- match.arg(kind)
  if (length(value) != 1L || !is.finite(value))
    stop(sprintf("%s の値が取れません。", name))
  txt <- switch(kind,
    num = formatC(round(value, digits), format = "f", digits = digits),
    pct = paste0(formatC(round(100*value, digits), format = "f", digits = digits), "\\%"),
    int = formatC(round(value), format = "d", big.mark = ","))
  OUT[[length(OUT)+1L]] <<- sprintf("\\newcommand{\\%s}{%s}", name, txt)
  cat(sprintf("  %-22s %s\n", name, txt))
}
rd <- function(f) { if (!file.exists(f)) stop(sprintf("%s がありません。", f)); fread(f) }

cat("== まとまりと対照（成分 2-3）==\n")
F3 <- rd("fig3_coherence.csv")
g3 <- function(lab) F3[label == lab, med]
def("cohStrat",    g3("deletion strategies"))
def("ctlPool",     g3("pool-matched random"))
def("ctlAdj",      g3("adjacency-matched"))
def("ctlNorm",     g3("magnitude-matched"))
def("ctlPath",     g3("annotated pathways"))
## 0.500 からの隔たり。再現割合の分母であり、本文が割り算の形で見せる。
## 丸める前の値から引くと 0.4645 -> 0.464 となり、本文に出る 0.965 との
## 引き算（0.465）と食い違う。読者が画面の数字どおりに計算して合うように、
## 丸めた後の cohStrat から引く。割合そのものは丸める前の値で計算している
## ので、表示の整合のためだけの措置である。
def("cohAbove",    round(g3("deletion strategies"), 3) - 0.5)

cat("== 全階数 ==\n")
PC <- rd("pathway_collapsed.csv"); CC <- rd("connectivity_control.csv")
NM <- rd("norm_matched.csv")
def("cohStratFull", PC[rank == "full", strat_base])
def("ctlPoolFull",  median(CC[space == "full", pct_pool]))
def("ctlAdjFull",   median(CC[space == "full", pct_connected]))
def("ctlNormFull",  median(NM[space == "full", pct_norm_set]))
def("ctlPathFull",  PC[rank == "full", path_base])

cat("== 0.500 からの隔たりのうち再現される割合 ==\n")
CG <- rd("check_control_gaps.csv")
sh <- function(sp, lab) CG[space == sp & control == lab, share_explained]
def("sharePool",     sh("c23",  "プール"),  1, "pct")
def("shareAdj",      sh("c23",  "連結性"),  1, "pct")
def("shareNorm",     sh("c23",  "ノルム"),  1, "pct")
def("sharePath",     sh("c23",  "経路"),    1, "pct")
def("sharePoolFull", sh("full", "プール"),  1, "pct")
def("shareAdjFull",  sh("full", "連結性"),  1, "pct")
def("shareNormFull", sh("full", "ノルム"),  1, "pct")
def("sharePathFull", sh("full", "経路"),    1, "pct")

cat("== 交絡の対照（取得順・染色体上の位置・生育量）==\n")
CF <- rd("confound_controls.csv"); ZP <- rd("confound_pairs.csv")
g2 <- function(sp) CF[stage == 2 & grepl("生育量", property) & space == sp, med_control]
def("ctlGrow",     g2("c23"))
def("ctlGrowFull", g2("full"))
def("shareGrow",     (g2("c23")  - 0.5) / (g3("deletion strategies") - 0.5), 1, "pct")
def("shareGrowFull", (g2("full") - 0.5) / (PC[rank == "full", strat_base] - 0.5), 1, "pct")
s1 <- function(key, col) CF[stage == 1 & grepl(key, property), get(col)]
def("spreadRun",  s1("取得順", "med_pctile"))
def("spreadPos",  s1("染色体", "med_pctile"))
def("tighterRun", s1("取得順", "frac_tighter"), 1, "pct")
def("tighterPos", s1("染色体", "frac_tighter"), 1, "pct")
zp <- function(key, col) ZP[grepl(key, property) & space == "c23", get(col)]
def("pairRunNear", zp("取得順", "med_near"))
def("pairRunFar",  zp("取得順", "med_far"))
def("pairRunP",    zp("取得順", "p_near"), 4)
def("pairPosNear", zp("染色体", "med_near"))
def("pairPosFar",  zp("染色体", "med_far"))
def("pairPosP",    zp("染色体", "p_near"), 2)
def("rhoRunP",     zp("取得順", "p_rho"), 2)
def("rhoPosP",     zp("染色体", "p_rho"), 4)
def("rhoRun",      zp("取得順", "rho"))
def("rhoPos",      zp("染色体", "rho"))

cat("== 複製の 2x2 構造（方法節）==\n")
RP <- rd("replicate_structure.csv")
rp <- function(tg, col) RP[tag == tg, get(col)]
def("repPosWithin", rp("pos", "cor_b_within"))
def("repNegWithin", rp("neg", "cor_b_within"))
def("repPosCross",  rp("pos", "cor_b_cross"))
def("repNegCross",  rp("neg", "cor_b_cross"))
def("repPosFrac",   rp("pos", "best_frac"), 1, "pct")
def("repNegFrac",   rp("neg", "best_frac"), 1, "pct")

cat("== イオンの信頼性（序論）==\n")
## 株平均の分散のうち生物学的な割合。中央値と、中央 90% の範囲。
## 本文は以前これを「最小から最大」と書いていたが、実際は 5% 点と 95% 点
## である（最小は 0、最大は pos 0.79 / neg 0.94）。説明を直した。
relq <- function(tag, q) {
  r <- rd(sprintf("ion_quality_%s.csv", tag))$reliability
  unname(quantile(r[is.finite(r)], q)) }
def("ionRelPos",   relq("pos", 0.50), 3)
def("ionRelPosLo", relq("pos", 0.05), 2)
def("ionRelPosHi", relq("pos", 0.95), 2)
def("ionRelNeg",   relq("neg", 0.50), 3)
def("ionRelNegLo", relq("neg", 0.05), 2)
def("ionRelNegHi", relq("neg", 0.95), 2)

cat("== イオンの重複 ==\n")
IC <- rd("ion_collapse.csv")
ic <- function(t, sp, col) IC[abs(thr - t) < 1e-9 & space == sp, get(col)]
el <- g3("deletion strategies") - 0.5          # 0.500 からの隔たり
def("ionKeep",     ic(0.9, "c23", "n_ions"), 0, "int")
def("ionKeepLo",   ic(0.7, "c23", "n_ions"), 0, "int")
def("ionColl",     ic(0.9, "c23", "med_collapsed"))
def("ionRand",     ic(0.9, "c23", "med_random"))
def("ionNet",      ic(0.9, "c23", "net"))
def("ionNetLo",    ic(0.9, "c23", "boot_lo"))
def("ionNetHi",    ic(0.9, "c23", "boot_hi"))
def("ionNeg",      ic(0.9, "c23", "n_neg"), 0, "int")
def("ionNetLow",   ic(0.7, "c23", "net"))
def("shareIon",    -ic(0.9, "c23", "net") / el, 1, "pct")
def("shareIonLow", -ic(0.7, "c23", "net") / el, 1, "pct")

cat("== ノルム対照の内訳 ==\n")
NG <- rd("check_norm_gap.csv"); NS <- rd("norm_summary.csv")
def("normPairs",     NG[space == "c23",  frac_above * n_sets], 0, "int")
def("normPairsFull", NG[space == "full", frac_above * n_sets], 0, "int")
def("normRatio",     NS[space == "c23",  ratio], 2)
def("normRatioFull", NS[space == "full", ratio], 2)

cat("== 大きさ別の内訳 ==\n")
BS <- rd("check_norm_gap_bysize.csv")
bs <- function(b, col) BS[space == "c23" & band == b, get(col)]
for (z in list(c("5-10","Small"), c("11-20","Low"), c("21-30","Mid"),
               c("31-50","High"), c("51+","Large"))) {
  def(paste0("band", z[2], "N"),   bs(z[1], "n_sets"), 0, "int")
  def(paste0("band", z[2], "Med"), bs(z[1], "med_strategy")) }
def("bandMidTotal",
    sum(BS[space == "c23" & band %in% c("11-20","21-30","31-50"), n_sets]), 0, "int")

cat("== 畳んだうえでの比較と打ち切り ==\n")
TI <- rd("truncation_interaction.csv"); RS <- rd("rank_sweep.csv")
def("collStrat", PC[rank == "c23", strat_collapsed])
def("collPath",  PC[rank == "c23", path_collapsed])
def("collP",     PC[rank == "c23", p_collapsed_med], 2)
def("ddLocal",   TI[grepl("^local",  kind), diff])
def("ddRaw",     TI[kind == "raw",          diff])
def("ddRandom",  TI[grepl("^random", kind), diff])
def("rankOneMed",  RS[rank == "1:1",  med_strategy])
def("rankOneDiff", RS[rank == "1:1",  diff])
def("rankTwoThreeDiff", RS[rank == "2:3",  diff])
def("rankFullDiff",     RS[rank == "full", diff])

cat("== アイソザイム ==\n")
IA <- rd("isozyme_alignment.csv")
def("cosIn",   IA[rank == "c23", cos_in])
def("cosRand", IA[rank == "c23", cos_rand])
def("looIn",   IA[rank == "c23", lo_in])
def("looOut",  IA[rank == "c23", lo_out])

cat("== まとまりで選り分けられるか（ROC）==\n")
## 点数は母集団帰無に対する分位（論文の分位と同じ意味）。表現は成分 2-3 を
## 本文の既定とし、全成分も並べる。帯は結果節の帯と同じ切り方。
RA <- rd("roc_coherence_auc.csv")
RB <- rd("roc_coherence_band.csv")
ga <- function(lab, cls) RA[rank == lab & null == "univ" & class == cls, auc]
gb <- function(cls, bd)  RB[rank == "c23" & null == "univ" & class == cls &
                            band == bd, auc]
def("aucUniv",     ga("c23",  "rand_univ"))
def("aucPool",     ga("c23",  "rand_pool"))
def("aucUnivFull", ga("full", "rand_univ"))
def("aucPoolFull", ga("full", "rand_pool"))
def("aucSubset",   ga("c23",  "subset"))
def("aucGreedy",   ga("c23",  "greedy"), 4)
def("aucSizeI",    gb("rand_pool", "<=10"))
def("aucSizeII",   gb("rand_pool", "11-20"))
def("aucSizeIII",  gb("rand_pool", "21-30"))
def("aucSizeIV",   gb("rand_pool", "31-50"))
def("aucSizeV",    gb("rand_pool", ">50"))
def("aucMid",      gb("rand_pool", "11-50"))
def("aucSubsetLo", min(RB[rank == "c23" & null == "univ" & class == "subset" &
                          band != "11-50", auc]))
def("aucSubsetHi", max(RB[rank == "c23" & null == "univ" & class == "subset" &
                          band != "11-50", auc]))

## --- 3.8 節：部分集合の話も母集団帰無（univ）に揃える -------------------------
## これまで図と 3.8 節だけがプール帰無で採点されていた。論文の分位は 2.7 節で
## 母集団（1,338 株）に対して定義してあるので univ に合わせる。
SC   <- rd("subset_ceiling.csv")
s8   <- function(a) SC[rank == "c23" & null == "univ" & arm == a]
s8up <- function(Z) sum(Z$pct_sub > Z$pct_parent) / sum(Z$pct_sub != Z$pct_parent)
def("subsetN",         nrow(s8("戦略")), 0, "int")
def("subsetUp",        s8up(s8("戦略")), 0, "pct")
def("subsetMed",       s8("戦略")[, median(pct_sub - pct_parent)])
def("subsetParentMed", s8("戦略")[, median(pct_parent)])
def("subsetUpCtl",     s8up(s8("対照")), 0, "pct")
def("subsetMedCtl",    s8("対照")[, median(pct_sub - pct_parent)], 4)
def("subsetWilcox",    wilcox.test(s8("戦略")[, pct_sub - pct_parent],
                                   s8("対照")[, pct_sub - pct_parent])$p.value, 2)

cat("-- 3.8 節：母集団帰無とプール帰無の比較 --\n")
for (sp in c("univ", "pool")) {
  P <- SC[rank == "c23" & null == sp & arm == "戦略"]
  Q <- SC[rank == "c23" & null == sp & arm == "対照"]
  dP <- P$pct_sub - P$pct_parent; dQ <- Q$pct_sub - Q$pct_parent
  nb <- sum(dP != 0)
  cat(sprintf(paste0("  %-4s 件数 %6d  親より上 %5.1f%%  差の中央値 %+.4f  ",
                     "親の分位中央値 %.3f  対照上 %5.1f%%  ",
                     "対照差 %+.4f  符号検定 p %.3g  Wilcoxon p %.4g\n"),
      sp, nrow(P), 100 * s8up(P), median(dP), median(P$pct_parent),
      100 * s8up(Q), median(dQ),
      binom.test(sum(dP > 0), nb)$p.value,
      wilcox.test(dP, dQ)$p.value)) }

cat("== 第一段階 ==\n")
FT <- rd("FINAL_target_level.csv")
def("nTargets", nrow(FT), 0, "int")
def("nSig",     sum(FT$p < 0.05, na.rm = TRUE), 0, "int")
def("minQ",     min(p.adjust(FT$p, "BH"), na.rm = TRUE))

hdr <- c("% numbers.tex -- make_numbers.R が生成する。手で編集しないこと。",
         sprintf("%% 生成 %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
         "% 値を変えるには解析をやり直し、make_numbers.R を実行し直す。")
writeLines(c(hdr, unlist(OUT)), "numbers.tex")
cat(sprintf("\nnumbers.tex を書きました（マクロ %d 個）。\n", length(OUT)))
