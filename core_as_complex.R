###############################################################################
## 中核遺伝子は複合体の代表か
##
## 分かったこと:
##   MetNetComp の「等価な遺伝子」は複合体のサブユニットであり、各群から一つを
##   選んで CSV に載せている（プールに 2 つ以上入っている群は 0 件で確認済み）。
##   異なる群の組成は全データベースで 22 通りしかない。
##
## したがって中核遺伝子の解釈が変わる:
##   「aceE を消す」ではなく「ピルビン酸デヒドロゲナーゼ複合体を壊す
##    （代表として aceE が載っている）」。
##
## ここで出すもの:
##   1 戦略プール 245 遺伝子のうち、複合体の代表は何個か
##   2 中核 13 遺伝子それぞれについて、所属する複合体・サイズ・測定済みの数・
##     その群が現れる標的数
##   3 出現率上位 40 について同じ表
##   4 中核のうち「単独の遺伝子を消す」ものと「複合体を壊す」ものの内訳
##
## 出力: core_as_complex.csv
##
## Rscript core_as_complex.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

MINN <- 5L; THCORE <- 0.50; TOPN <- 40L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }
if (!file.exists("alternatives.csv"))
  stop("alternatives.csv がありません。fetch_alternatives.R を先に。")

###############################################################################
## 0. 材料（設計 (b): _c のみ x 大域除去）
###############################################################################
H <- readRDS("hosvd.rds"); strain <- H$meta$strain
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
measured_b <- unique(strain2b[!is.na(strain2b)])
## b 番号 -> 遺伝子名（gene_info の第一候補）
b2name <- setNames(gi$gene_name, gi$locus_tag)
nm_of <- function(b) { v <- b2name[b]; ifelse(is.na(v) | !nzchar(v), b, v) }

mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
annot <- !is.na(strain2b) & (strain2b %in% names(g2s))
b2strain <- setNames(strain[annot], strain2b[annot])

S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse=" "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(gkey)]
sb <- lapply(strsplit(U$genes_b, " "), unique)
keep <- vapply(sb, function(v) length(v) >= MINN && all(v %in% names(b2strain)), TRUE)
sb <- sb[keep]; U <- U[keep]; NSTR <- length(sb)
POOL <- sort(unique(unlist(sb)))
cat(sprintf("戦略 %d / プール %d 遺伝子\n", NSTR, length(POOL)))

###############################################################################
## 1. 出現率と中核
###############################################################################
cnt <- table(unlist(sb))
frq <- setNames(as.integer(cnt) / NSTR, names(cnt))
ntgt <- vapply(names(cnt), function(g)
          uniqueN(U$target_id[vapply(sb, function(v) g %in% v, TRUE)]), 0L)
CORE <- names(frq)[frq >= THCORE]
cat(sprintf("出現率 %.0f%% 以上の遺伝子: %d\n", 100*THCORE, length(CORE)))

###############################################################################
## 2. 複合体との突き合わせ
###############################################################################
AL <- fread("alternatives.csv")
## 遺伝子 -> その遺伝子を含む群（組成の集合）と、その群が現れる標的数
grp_members <- unique(AL$members)
g2grp <- list()
for (m in grp_members) for (b in strsplit(m, " ")[[1]]) g2grp[[b]] <- unique(c(g2grp[[b]], m))
grp_ntarget <- AL[, uniqueN(target_id), by = members]
setkey(grp_ntarget, members)

info <- function(b) {
  gs <- g2grp[[b]]
  if (is.null(gs)) return(list(in_complex = FALSE, members = "", size = 1L,
                               n_measured = 1L, n_target_grp = 0L))
  ## その遺伝子が属する群のうち最大のもの
  sz <- vapply(gs, function(m) length(strsplit(m, " ")[[1]]), 0L)
  m  <- gs[which.max(sz)]
  mm <- strsplit(m, " ")[[1]]
  list(in_complex = TRUE, members = m, size = length(mm),
       n_measured = sum(mm %in% measured_b),
       n_target_grp = grp_ntarget[.(m), V1]) }

mk <- function(gl) rbindlist(lapply(gl, function(b) { z <- info(b)
  data.table(b = b, gene = nm_of(b), freq = frq[b], n_strategy = as.integer(cnt[b]),
             n_target = ntgt[b], in_complex = z$in_complex,
             complex_size = z$size, n_measured_in_complex = z$n_measured,
             n_target_of_complex = z$n_target_grp,
             complex_genes = if (z$in_complex)
               paste(nm_of(strsplit(z$members, " ")[[1]]), collapse = " ") else "") }))

TOP <- mk(names(sort(frq, decreasing = TRUE))[1:min(TOPN, length(frq))])
fwrite(mk(names(frq)), "core_as_complex.csv")

###############################################################################
## 3. 出力
###############################################################################
cat("\n========== 1. プール全体 ==========\n")
ALLP <- mk(POOL)
cat(sprintf("プール %d 遺伝子のうち、複合体の代表 %d (%.1f%%)\n",
            nrow(ALLP), ALLP[in_complex == TRUE, .N],
            100*ALLP[in_complex == TRUE, .N]/nrow(ALLP)))
cat("複合体の大きさの分布（プール内）:\n")
print(ALLP[in_complex == TRUE, .N, by = complex_size][order(complex_size)])

cat(sprintf("\n========== 2. 中核 %d 遺伝子 ==========\n", length(CORE)))
CT <- TOP[b %in% CORE][order(-freq)]
cat(sprintf("%-7s %6s %7s %5s %6s %6s  %s\n",
            "遺伝子", "出現率", "標的数", "複合", "大きさ", "測定済", "複合体のメンバー"))
for (i in seq_len(nrow(CT))) { r <- CT[i]
  cat(sprintf("%-7s %5.0f%% %7d %5s %6d %6d  %s\n",
              r$gene, 100*r$freq, r$n_target,
              if (r$in_complex) "○" else "-", r$complex_size,
              r$n_measured_in_complex, substr(r$complex_genes, 1, 44))) }
cat(sprintf("\n中核のうち 複合体の代表 %d / 単独 %d\n",
            CT[in_complex == TRUE, .N], CT[in_complex == FALSE, .N]))

cat(sprintf("\n========== 3. 出現率上位 %d ==========\n", TOPN))
cat(sprintf("%-7s %6s %5s %6s %6s  %s\n",
            "遺伝子", "出現率", "複合", "大きさ", "測定済", "複合体のメンバー"))
for (i in seq_len(nrow(TOP))) { r <- TOP[i]
  cat(sprintf("%-7s %5.0f%% %5s %6d %6d  %s\n",
              r$gene, 100*r$freq, if (r$in_complex) "○" else "-",
              r$complex_size, r$n_measured_in_complex,
              substr(r$complex_genes, 1, 48))) }

cat("\n========== 4. 読み方 ==========\n")
cat("複合体の代表である遺伝子については、「その遺伝子を消す」ではなく\n")
cat("「その複合体を壊す」と書くのが正確である。MetNetComp は群から一つを\n")
cat("選んで載せているだけで、どれを選ぶかは任意である。\n")
cat("「測定済」列は、その複合体のメンバーのうち Keio で測定されている数。\n")
cat("2 以上なら、別の代表で coherence を測り直す頑健性確認ができる。\n")
cat("\ncore_as_complex.csv を書きました。\n")
