###############################################################################
## pos と neg を連結して、分解にかけるテンソルを作る
##
## 連結してよい理由:
##   反復モードのコンスタント方向に射影する成分だけを選べば、対(測定機会)の
##   効果は対比方向に乗っているので自動的に落ちる。ノイズしかない pos の
##   イオンは、株モードに構造を作らないので選ばれない。
##   f_strain のような特徴ごとの統計量で先に落とすのは、分解の判断を
##   先回りすることになるのでやらない。
##
## 正規化は build_tensor.R でモード別に済んでいる(各サンプル列が平均0 分散1)。
## したがって連結は行方向に積むだけでよい。寄与はイオン数の比で
## pos 4,365 : neg 3,169 = 58 : 42 になる。
##
## 出力: tensor_all.rds
##   list(T = 7534 x 4 x 3784, ion_mode = 各行が pos か neg か,
##        ion_index = そのモード内での行番号, strain = 株名)
##
## メモリ: ピーク ~1.4GB (連結先 912MB + 読み込み中の片方 504MB)。
##         ログインノードで厳しければ qsub へ。ネットワークは不要です。
##
## Rscript assemble_tensor.R
###############################################################################
suppressPackageStartupMessages(library(data.table))

cat("pos を読み込み中...\n")
Dp <- readRDS("tensor_pos.rds")
NP <- dim(Dp$T)[1]; NS <- dim(Dp$T)[3]; strain <- Dp$strain
cat(sprintf("  %d イオン x 4 x %d 株\n", NP, NS))

cat("neg の形だけ先に確認...\n")
Dn <- readRDS("tensor_neg.rds")
NN <- dim(Dn$T)[1]
stopifnot(dim(Dn$T)[3] == NS, identical(Dn$strain, strain))
cat(sprintf("  %d イオン x 4 x %d 株\n", NN, NS))

NI <- NP + NN
cat(sprintf("\n連結先を確保: %d x 4 x %d (%.0f MB)\n", NI, NS, NI*4*NS*8/1024^2))
TT <- array(0, c(NI, 4L, NS))
TT[1:NP, , ] <- Dp$T; rm(Dp); gc(verbose = FALSE)
TT[(NP+1L):NI, , ] <- Dn$T; rm(Dn); gc(verbose = FALSE)

ion_mode  <- rep(c("pos", "neg"), c(NP, NN))
ion_index <- c(seq_len(NP), seq_len(NN))

###############################################################################
## 反復モードを確認する
##   コンスタント方向が第1に立っていること。選ぶのはここ。
###############################################################################
cat("\n----- 反復モード -----\n")
G <- matrix(0, 4L, 4L)
for (a in 1:4) for (b in a:4) {
  v <- sum(TT[, a, ] * TT[, b, ]); G[a, b] <- v; G[b, a] <- v
}
ev <- eigen(G, symmetric = TRUE); sh <- ev$values / sum(ev$values)
for (k in 1:4) {
  u <- ev$vectors[, k]; if (sum(u) < 0) u <- -u
  cat(sprintf("  第%d (寄与 %.4f): %s %s\n", k, sh[k],
              paste(sprintf("%+.3f", u), collapse = " "),
              if (max(abs(u - 0.5)) < 0.02) "← コンスタント" else ""))
}
k_const <- which.min(apply(ev$vectors, 2, function(u) max(abs(abs(u) - 0.5))))
cat(sprintf("\nコンスタント方向は第%d。分解後はこれに射影する成分を選ぶ。\n", k_const))

###############################################################################
## 保存
###############################################################################
saveRDS(list(T = TT, ion_mode = ion_mode, ion_index = ion_index,
             strain = strain, n_pos = NP, n_neg = NN), "tensor_all.rds")
cat(sprintf("\ntensor_all.rds を書きました (%.0f MB)\n",
            file.size("tensor_all.rds")/1024^2))

cat("\n----- 分解のときの目安 -----\n")
cat(sprintf("  イオンモードの展開: %d x %d\n", NI, 4L*NS))
cat(sprintf("  その Gram 行列    : %d^2 = %.0f MB\n", NI, NI^2*8/1024^2))
cat("  ここが一番重いので qsub 推奨。株モードの Gram は 3784^2 = 109 MB。\n")
cat("\n  選んだイオンが pos か neg かは ion_mode で引けます:\n")
cat("    sel <- which(abs(u1) > threshold)\n")
cat("    table(res$ion_mode[sel])\n")
cat("  元のイオン番号(各モード内)は ion_index、\n")
cat("  そこから pos_ionMz / neg_ionMz と kegg の表に戻れます。\n")
