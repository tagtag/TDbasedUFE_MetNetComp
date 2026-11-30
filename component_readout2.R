###############################################################################
## 上位に来ているのは何か
##
## 前版で分かったこと:
##   subsystem の Wilcoxon が最も強い成分(l3=6 p=1.5e-05, l3=13 p=1.4e-05)で、
##   |u| 上位30 にその subsystem の遺伝子が 1 つも入っていなかった。
##   つまり検定は「経路の遺伝子が上位に来る」ではなく、順位分布の中位の
##   底上げを拾っている可能性がある。
##   一方で前版の [ ] は最良の subsystem 1 つしか印を付けないので、過小評価でもある。
##
## ここで確定させること:
##   (1) 上位に来ているのは代謝遺伝子か、それ以外か。
##       iML1515 に注釈があるのは全株の 35%。上位がそれを下回るなら非代謝。
##   (2) subsystem の遺伝子は |u| 順位のどこにいるのか。上位か、中位か。
##       有意な subsystem について、順位の分位点を全体と比べる。
##   (3) 複数の subsystem をまとめて数えた場合の被覆。
##   (4) MetNetComp のプールの遺伝子は上位に来るのか。
##
## 出力: component_readout2.csv
##
## Rscript component_readout2.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

LMAX <- 20L; TOPN <- c(30L, 100L, 300L); MINN <- 5L

grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

H <- readRDS("hosvd.rds"); U3 <- H$U3; strain <- H$meta$strain; NS <- nrow(U3)

gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) {
  b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b
}
strain2b <- name2b[strain]

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub))
}
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
cat(sprintf("iML1515 に注釈のある株: %d / %d (%.1f%%)  ← これが基準線\n",
            sum(annot), NS, 100*mean(annot)))

S <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S$genes_b, " ")
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain <- setNames(strain[!is.na(strain2b)], strain2b[!is.na(strain2b)])
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S[all_meas == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
poolv <- rep(FALSE, NS)
poolv[match(unique(unlist(strsplit(U$gkey, " "))), strain)] <- TRUE
cat(sprintf("MetNetComp のプール: %d / %d (%.1f%%)  ← これも基準線\n",
            sum(poolv), NS, 100*mean(poolv)))

## subsystem の所属(注釈のある株の中で)
univ <- which(annot)
subs <- sort(unique(unlist(g2s[strain2b[univ]])))
memb <- lapply(subs, function(s)
          which(vapply(strain2b[univ], function(b) s %in% g2s[[b]], TRUE)))
names(memb) <- subs
keep <- which(lengths(memb) >= MINN)

###############################################################################
## 1. 上位に来ているのは代謝遺伝子か
###############################################################################
cat("\n========== 1. 上位は代謝遺伝子か ==========\n")
cat(sprintf("%5s %s\n", "l3",
            paste(sprintf("%12s", paste0("上位", TOPN, "の注釈率")), collapse = "")))
for (j in 2:LMAX) {
  o <- order(abs(U3[, j]), decreasing = TRUE)
  cat(sprintf("%5d %s\n", j,
      paste(sprintf("%11.0f%%", vapply(TOPN, function(k) 100*mean(annot[o[1:k]]), 0)),
            collapse = "")))
}
cat(sprintf("基準線 %.1f%%。下回るなら上位は非代謝(調節系など)に偏っている。\n",
            100*mean(annot)))

###############################################################################
## 2. 有意な subsystem の遺伝子は |u| 順位のどこにいるか
###############################################################################
cat("\n========== 2. 有意な subsystem の遺伝子の位置 ==========\n")
cat("順位は 0=最小 |u|, 1=最大 |u|。全体の中央値は 0.5。\n\n")
cat(sprintf("%4s %-40s %8s %7s %7s %7s %7s\n",
            "l3", "subsystem", "p", "中央値", "75%", "90%", "上位10%に"))
out <- list()
for (j in 2:LMAX) {
  r <- rank(abs(U3[univ, j]))/length(univ)
  p <- vapply(keep, function(k) { ix <- memb[[k]]
    suppressWarnings(wilcox.test(r[ix], r[-ix], alternative = "greater")$p.value) }, 0)
  k <- keep[which.min(p)]; ix <- memb[[k]]
  q <- quantile(r[ix], c(.5, .75, .9))
  frac_top <- mean(r[ix] > 0.9)
  cat(sprintf("%4d %-40s %8.2g %7.3f %7.3f %7.3f %6.0f%%\n",
              j, substr(subs[k], 1, 40), min(p), q[1], q[2], q[3], 100*frac_top))
  out[[length(out)+1L]] <- data.table(l3 = j, subsystem = subs[k], p = min(p),
                                      med = q[1], q75 = q[2], q90 = q[3],
                                      frac_top10 = frac_top, n = length(ix))
}
cat("\n中央値が 0.5 より大きく、しかし上位10%%の割合が 10%% 前後なら、\n")
cat("効果は分布全体の底上げであって、上位を占めているわけではない。\n")

###############################################################################
## 3. 複数 subsystem をまとめた被覆、と MetNetComp プール
###############################################################################
cat("\n========== 3. 上位30 の内訳 ==========\n")
cat(sprintf("%4s %10s %10s %12s %10s\n",
            "l3", "注釈あり", "最良sub", "有意sub合計", "MNCプール"))
for (j in 2:LMAX) {
  r <- rank(abs(U3[univ, j]))/length(univ)
  p <- vapply(keep, function(k) { ix <- memb[[k]]
    suppressWarnings(wilcox.test(r[ix], r[-ix], alternative="greater")$p.value) }, 0)
  sig <- keep[p < 0.01]                      # その成分で有意な subsystem すべて
  o <- order(abs(U3[, j]), decreasing = TRUE)[1:30]
  nm_best <- strain[o] %in% strain[univ][memb[[keep[which.min(p)]]]]
  nm_sig  <- if (length(sig)) strain[o] %in% strain[univ][unique(unlist(memb[sig]))] else rep(FALSE,30)
  cat(sprintf("%4d %9.0f%% %9.0f%% %11.0f%% %9.0f%%\n", j,
              100*mean(annot[o]), 100*mean(nm_best), 100*mean(nm_sig), 100*mean(poolv[o])))
}
cat(sprintf("基準線: 注釈 %.0f%% / MNCプール %.0f%%\n",
            100*mean(annot), 100*mean(poolv)))

fwrite(rbindlist(out), "component_readout2.csv")
cat("\ncomponent_readout2.csv を書きました。\n")
