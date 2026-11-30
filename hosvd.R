###############################################################################
## HOSVD
##
## 入力: tensor_all.rds   x_{i r k}  i=イオン(7534) r=反復(4) k=株(3784)
##        サンプルごとの正規化済み。イオンごとの正規化・中心化はしていない。
##
## 各モードの展開行列のグラム行列から特異ベクトルを得て、コアテンソルを作る。
##   モード1 (イオン)  7534 x 15136  -> グラム 7534^2 = 433 MB  ここが重い
##   モード2 (反復)    4 x 30136     -> 4x4
##   モード3 (株)      3784 x 30136  -> グラム 3784^2 = 109 MB
##
## 反復モードにはコンスタント方向が立つ。対(測定機会)の効果は対比方向に
## 乗るので、以後はコンスタントに対応する成分だけを見る。
##
## 出力:
##   hosvd_mode1.rds / hosvd_mode3.rds   途中キャッシュ(walltime 対策)
##   hosvd.rds   list(U1, U2, U3, d1, d2, d3, core, k_const, meta)
##               U1 は 7534 x L1、U3 は 3784 x L3、core は L1 x 4 x L3
##
## 遺伝子(イオン)モードのランクは下位まで広げない。既定は L1=50。
## 株モードは選別の対象なので広めに L3=200。
##
## メモリ: ピーク ~2.6GB (テンソル 870MB + グラム 433MB + 固有ベクトル 433MB)
##
## Rscript hosvd.R
###############################################################################
L1   <- 50L     # 保存するイオンモードのランク
L3   <- 200L    # 保存する株モードのランク
KEEP <- 300L    # キャッシュに残すランク(あとで L1/L3 を広げたくなったとき用)

t_all <- Sys.time()
tick <- function(msg, t0) cat(sprintf("  %s: %.0f 秒\n", msg,
                       as.numeric(difftime(Sys.time(), t0, units = "secs"))))

###############################################################################
## 0. 読み込み
###############################################################################
cat("tensor_all.rds を読み込み中...\n")
D  <- readRDS("tensor_all.rds")
TT <- D$T
meta <- list(ion_mode = D$ion_mode, ion_index = D$ion_index,
             strain = D$strain, n_pos = D$n_pos, n_neg = D$n_neg)
D$T <- NULL; rm(D); invisible(gc())

NI <- dim(TT)[1]; NR <- dim(TT)[2]; NS <- dim(TT)[3]
cat(sprintf("  %d イオン x %d 反復 x %d 株 (%s)\n", NI, NR, NS,
            format(object.size(TT), units = "MB")))
stopifnot(NR == 4L, length(meta$ion_mode) == NI, length(meta$strain) == NS)

###############################################################################
## 1. モード2 (反復) -- 4x4 なので先に片付ける
###############################################################################
cat("\n----- モード2 (反復) -----\n")
G2 <- matrix(0, NR, NR)
for (a in 1:NR) for (b in a:NR) {
  v <- sum(TT[, a, ] * TT[, b, ]); G2[a, b] <- v; G2[b, a] <- v
}
e2 <- eigen(G2, symmetric = TRUE)
U2 <- e2$vectors; d2 <- pmax(e2$values, 0)
## 符号の向きを揃える(成分和が正になる側)
for (j in 1:NR) if (sum(U2[, j]) < 0) U2[, j] <- -U2[, j]
sh2 <- d2 / sum(d2)
for (j in 1:NR)
  cat(sprintf("  l2=%d (寄与 %.4f): %s\n", j, sh2[j],
              paste(sprintf("%+.3f", U2[, j]), collapse = " ")))
## コンスタント方向 = 全成分がほぼ等しいもの
k_const <- which.min(apply(U2, 2, function(u) max(abs(abs(u) - 1/sqrt(NR)))))
cat(sprintf("  コンスタント方向は l2=%d (寄与 %.4f)\n", k_const, sh2[k_const]))
rm(G2, e2); invisible(gc())

###############################################################################
## 2. モード1 (イオン)
###############################################################################
if (file.exists("hosvd_mode1.rds")) {
  cat("\n----- モード1 (イオン): キャッシュを使用 -----\n")
  M1 <- readRDS("hosvd_mode1.rds"); U1k <- M1$U; d1 <- M1$d; rm(M1)
} else {
  cat("\n----- モード1 (イオン) -----\n")
  t0 <- Sys.time()
  dim(TT) <- c(NI, NR * NS)              # 列優先なので展開は dim の付け替えだけ
  G1 <- tcrossprod(TT)                   # NI x NI
  tick("グラム行列", t0)
  t0 <- Sys.time()
  e1 <- eigen(G1, symmetric = TRUE)
  tick("固有値分解", t0)
  d1  <- pmax(e1$values, 0)
  U1k <- e1$vectors[, seq_len(min(KEEP, ncol(e1$vectors))), drop = FALSE]
  rm(e1, G1); invisible(gc())
  dim(TT) <- c(NI, NR, NS)
  saveRDS(list(U = U1k, d = d1), "hosvd_mode1.rds")
  cat("  hosvd_mode1.rds を書きました\n")
}
sh1 <- d1 / sum(d1)
cat(sprintf("  寄与 上位10: %s\n", paste(sprintf("%.4f", sh1[1:10]), collapse = " ")))
cat(sprintf("  上位%d で %.3f / 上位%d で %.3f\n", L1, sum(sh1[1:L1]),
            KEEP, sum(sh1[1:min(KEEP, length(sh1))])))

###############################################################################
## 3. モード3 (株)
###############################################################################
if (file.exists("hosvd_mode3.rds")) {
  cat("\n----- モード3 (株): キャッシュを使用 -----\n")
  M3 <- readRDS("hosvd_mode3.rds"); U3k <- M3$U; d3 <- M3$d; rm(M3)
} else {
  cat("\n----- モード3 (株) -----\n")
  t0 <- Sys.time()
  dim(TT) <- c(NI * NR, NS)
  G3 <- crossprod(TT)                    # NS x NS
  tick("グラム行列", t0)
  t0 <- Sys.time()
  e3 <- eigen(G3, symmetric = TRUE)
  tick("固有値分解", t0)
  d3  <- pmax(e3$values, 0)
  U3k <- e3$vectors[, seq_len(min(KEEP, ncol(e3$vectors))), drop = FALSE]
  rm(e3, G3); invisible(gc())
  dim(TT) <- c(NI, NR, NS)
  saveRDS(list(U = U3k, d = d3), "hosvd_mode3.rds")
  cat("  hosvd_mode3.rds を書きました\n")
}
sh3 <- d3 / sum(d3)
cat(sprintf("  寄与 上位10: %s\n", paste(sprintf("%.4f", sh3[1:10]), collapse = " ")))
cat(sprintf("  上位%d で %.3f\n", L3, sum(sh3[1:L3])))

###############################################################################
## 4. コアテンソル  G(l1 l2 l3) = sum_{i r k} x_{i r k} u_{l1 i} u_{l2 r} u_{l3 k}
###############################################################################
cat("\n----- コアテンソル -----\n")
t0 <- Sys.time()
U1 <- U1k[, seq_len(L1), drop = FALSE]
U3 <- U3k[, seq_len(L3), drop = FALSE]

dim(TT) <- c(NI, NR * NS)
A <- crossprod(U1, TT)                   # L1 x (NR*NS)
dim(TT) <- c(NI, NR, NS)
dim(A)  <- c(L1, NR, NS)

B <- array(0, c(L1, NR, NS))             # モード2を掛ける
for (l2 in seq_len(NR)) {
  s <- matrix(0, L1, NS)
  for (r in seq_len(NR)) s <- s + A[, r, ] * U2[r, l2]
  B[, l2, ] <- s
}
rm(A); invisible(gc())

core <- array(0, c(L1, NR, L3))          # モード3を掛ける
for (l2 in seq_len(NR)) core[, l2, ] <- B[, l2, ] %*% U3
rm(B); invisible(gc())
tick("構成", t0)
cat(sprintf("  core: %d x %d x %d\n", L1, NR, L3))

###############################################################################
## 5. 反復モードごとのエネルギー -- コンスタントに集中しているか
###############################################################################
cat("\n----- コアの反復モード別エネルギー -----\n")
en <- vapply(seq_len(NR), function(l2) sum(core[, l2, ]^2), 0)
for (l2 in seq_len(NR))
  cat(sprintf("  l2=%d: %.4f %s\n", l2, en[l2]/sum(en),
              if (l2 == k_const) "← コンスタント" else ""))
cat("  コンスタント以外は対(測定機会)の対比。以後はここを見ない。\n")

###############################################################################
## 6. コンスタント面での大きい成分
###############################################################################
cat(sprintf("\n----- |G(l1, %d, l3)| の大きい組 -----\n", k_const))
S <- core[, k_const, ]                   # L1 x L3
o <- order(abs(S), decreasing = TRUE)[1:20]
cat(sprintf("  %4s %4s %12s\n", "l1", "l3", "G"))
for (ix in o) {
  l1 <- ((ix - 1L) %% L1) + 1L; l3 <- ((ix - 1L) %/% L1) + 1L
  cat(sprintf("  %4d %4d %12.4g\n", l1, l3, S[ix]))
}
cat("\n  l3=1 は株モードの平均方向に相当することが多いので、\n")
cat("  意味のある株ベクトルを選ぶときは l3>=2 から見てください。\n")

###############################################################################
## 7. 保存
###############################################################################
saveRDS(list(U1 = U1, U2 = U2, U3 = U3, d1 = d1, d2 = d2, d3 = d3,
             core = core, k_const = k_const, L1 = L1, L3 = L3, meta = meta),
        "hosvd.rds")
cat(sprintf("\nhosvd.rds を書きました (%.0f MB)\n", file.size("hosvd.rds")/1024^2))
cat(sprintf("全体 %.0f 秒\n", as.numeric(difftime(Sys.time(), t_all, units = "secs"))))

cat("\n次の段: 株特異ベクトル U3 の中で意味のあるものを選び、\n")
cat("        core を参照して対応するイオン特異ベクトル U1 を取り、\n")
cat("        そのベクトルに σ の最適化を当ててイオンを選ぶ。\n")
cat("        選んだイオンは meta$ion_mode / meta$ion_index で\n")
cat("        pos_ionMz / neg_ionMz と kegg の表に戻せます。\n")
