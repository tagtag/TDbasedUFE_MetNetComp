###############################################################################
## 分解そのものが機能しているかの確認
##
## 問い:
##   上位の株成分 u_{l3} に大きく乗っている遺伝子は、既知の代謝的まとまりを
##   再現しているか。
##     再現している -> 手法は動いている。MetNetComp の遺伝子集合がモジュール
##                     でないだけ、という読みになる。
##     再現していない -> 上流のどこかが壊れている。ここまでの null は読み直し。
##
## 参照する「既知のまとまり」:
##   iML1515 の reaction に付いている subsystem。gene_reaction_rule から
##   b番号を拾って、遺伝子 -> subsystem の対応を作る。aux/iML1515.json だけで
##   済むので計算ノードでも動く。
##
## 検定:
##   成分ごと subsystem ごとに、その subsystem の遺伝子の |u| の順位が
##   他より高いかを Wilcoxon で見る。閾値を決めずに済む。
##   母集団は「subsystem の注釈がついた株」に限る。
##   帰無の健全性は、u を並べ替えた偽の成分で同じことをして確かめる。
##
## 出力: component_sanity.csv
##
## Rscript component_sanity.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

LMAX  <- 20L     # 見る株成分 l3 = 2..LMAX
MINN  <- 5L      # これ未満の subsystem は見ない
TOPK  <- 25L     # 目で見る用に、各成分の上位何遺伝子を出すか
NPERM <- 20L     # 偽の成分を何本作るか(帰無の健全性確認)

grab <- function(f) {
  p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p
}

###############################################################################
## 0. 株モードと遺伝子名の対応
###############################################################################
H <- readRDS("hosvd.rds"); U3 <- H$U3; strain <- H$meta$strain
NS <- nrow(U3)
stopifnot(ncol(U3) >= LMAX)

gi <- fread(grab("gene_info.csv"))
name2b <- c()
for (i in seq_len(nrow(gi))) {
  b  <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i],
          if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b
}
strain2b <- name2b[strain]

###############################################################################
## 1. 遺伝子 -> subsystem
###############################################################################
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem
  if (is.null(sub) || !nzchar(sub)) next
  rule <- rx$gene_reaction_rule
  if (is.null(rule) || !nzchar(rule)) next
  bs <- unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule))))
  for (b in bs) g2s[[b]] <- unique(c(g2s[[b]], sub))
}
cat(sprintf("subsystem の注釈がある遺伝子: %d\n", length(g2s)))

has <- !is.na(strain2b) & (strain2b %in% names(g2s))
univ <- which(has)                      # 母集団 = 注釈つきの株
cat(sprintf("そのうちこのテンソルに株として入っているもの: %d / %d\n",
            length(univ), NS))

subs <- sort(unique(unlist(g2s[strain2b[univ]])))
memb <- lapply(subs, function(s)
          which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(memb) <- subs
sz <- lengths(memb)
keep <- which(sz >= MINN)
cat(sprintf("subsystem %d 種 / %d 遺伝子以上のもの %d 種\n",
            length(subs), MINN, length(keep)))

###############################################################################
## 2. 成分ごと subsystem ごとに Wilcoxon
###############################################################################
test_one <- function(u) {               # u: 母集団の長さのベクトル
  r <- rank(abs(u))
  vapply(keep, function(k) {
    ix <- memb[[k]]
    suppressWarnings(wilcox.test(r[ix], r[-ix], alternative = "greater")$p.value)
  }, 0)
}

cat(sprintf("\n----- 株成分 l3 = 2..%d -----\n", LMAX))
P <- matrix(NA_real_, LMAX - 1L, length(keep),
            dimnames = list(paste0("l3=", 2:LMAX), subs[keep]))
for (j in 2:LMAX) P[j - 1L, ] <- test_one(U3[univ, j])

Q <- matrix(p.adjust(as.vector(P), "BH"), nrow(P), ncol(P), dimnames = dimnames(P))
cat(sprintf("検定 %d 件 (成分 %d x subsystem %d)\n", length(P), nrow(P), ncol(P)))
cat(sprintf("p<0.01 : %d (期待 %.1f)   BH q<0.1 : %d   q<0.05 : %d\n",
            sum(P < .01), .01*length(P), sum(Q < .1), sum(Q < .05)))

###############################################################################
## 3. 帰無の健全性: 並べ替えた偽の成分で同じことをする
###############################################################################
cat(sprintf("\n----- 偽の成分 %d 本 (並べ替え) -----\n", NPERM))
nhit <- integer(NPERM)
for (b in seq_len(NPERM)) {
  u <- U3[univ, sample(2:LMAX, 1)][sample.int(length(univ))]
  nhit[b] <- sum(test_one(u) < .01)
}
cat(sprintf("偽の成分 1 本あたり p<0.01: %.1f ± %.1f 件 (期待 %.1f)\n",
            mean(nhit), sd(nhit), .01*length(keep)))
cat(sprintf("実際の成分 1 本あたり    : %.1f 件\n", sum(P < .01)/nrow(P)))

###############################################################################
## 4. 結果
###############################################################################
res <- data.table(l3 = rep(2:LMAX, times = ncol(P)),
                  subsystem = rep(subs[keep], each = nrow(P)),
                  n_gene = rep(sz[keep], each = nrow(P)),
                  p = as.vector(P), q = as.vector(Q))
setorder(res, p)
cat("\n--- 上位25 ---\n")
print(head(res[, .(l3, subsystem = substr(subsystem, 1, 46), n_gene,
                   p = signif(p, 3), q = signif(q, 3))], 25))

cat("\n--- 成分ごとの最良 subsystem (l3 = 2..12) ---\n")
for (j in 2:min(12L, LMAX)) {
  r <- res[l3 == j][order(p)][1]
  cat(sprintf("  l3=%2d  q=%8.3g  %s\n", j, r$q, substr(r$subsystem, 1, 56)))
}

###############################################################################
## 5. 目で見る用: 各成分の上位遺伝子
###############################################################################
cat(sprintf("\n--- 各成分で |u| が大きい上位%d 遺伝子 (l3 = 2..8) ---\n", TOPK))
for (j in 2:min(8L, LMAX)) {
  o <- order(abs(U3[univ, j]), decreasing = TRUE)[1:TOPK]
  cat(sprintf("  l3=%2d: %s\n", j, paste(strain[univ][o], collapse = " ")))
}

fwrite(res, "component_sanity.csv")
cat("\ncomponent_sanity.csv を書きました。\n")
cat("\n読み方:\n")
cat("  偽の成分と実際の成分で p<0.01 の件数が変わらない -> 分解は代謝的まとまりを\n")
cat("  捉えていない。上流を疑う。\n")
cat("  実際の成分で明らかに多い -> 手法は動いている。MetNetComp の遺伝子集合が\n")
cat("  モジュールでないだけ、という読みになる。\n")
