###############################################################################
## 図 5 と角度の検定の「代謝物の点」が、iML1515 の代謝物からどう絞られるか（2026-12-04）
##
## 方法節の表（tab:points）の数をすべてここで出す。点の作り方と標的の分け方は
## met_points.R の build_points をそのまま呼ぶので、図 5・角度の検定と同じ定義になる。
## 材料の読み方は controllability_angle.R と同じ（iML1515.json、fuhrer_cache.rds、
## hosvd.rds のイオンの数、MetNetComp の戦略）。テンソルは読まない（点の数は負荷量に
## よらない）ので、ログインノードで数秒で終わる。
##
## 出力: points_table.csv（段階ごとの数）
## 使い方: Rscript points_table.R > logs/points_table_$(date +%Y%m%d_%H%M%S).log 2>&1
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
MINN <- 5L
grab <- function(f) { p <- file.path("aux", f)
  if (!file.exists(p)) stop(sprintf("%s がありません。", p)); p }

## 1. iML1515 の代謝物と KEGG 番号（controllability_angle.R と同じ）
mod <- fromJSON(grab("iML1515.json"), simplifyVector = FALSE)
ids <- vapply(mod$metabolites, function(mt) mt$id, "")
met2kegg <- list()
for (mt in mod$metabolites) {
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names = FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs }
n_c_all  <- sum(grepl("_c$", ids))
n_c_kegg <- sum(grepl("_c$", names(met2kegg)))

## 2. KEGG 番号からイオンへ（controllability_angle.R と同じ。イオンはテンソルの行まで）
H <- readRDS("hosvd.rds"); NI <- nrow(H$U1); NPOS <- H$meta$n_pos
strain <- H$meta$strain; rm(H); invisible(gc())
D <- readRDS("fuhrer_cache.rds")
tidy <- function(x) { h <- as.character(unlist(x[1, ])); y <- x[-1, , drop = FALSE]
  names(y) <- make.names(h, unique = TRUE); y$ion <- as.integer(y$ion); as.data.table(y) }
kp <- tidy(D$kegg_p); kn <- tidy(D$kegg_n); rm(D)
KK <- rbind(data.table(id = kp$id, row = kp$ion),
            data.table(id = kn$id, row = kn$ion + NPOS))[row <= NI]
kegg2ion <- split(KK$row, KK$id); ion2kegg <- split(KK$id, KK$row)

## 3. 解析に使う戦略の標的（controllability_angle.R と同じ選択）
gi <- fread(grab("gene_info.csv")); name2b <- c()
for (i in seq_len(nrow(gi))) { b <- gi$locus_tag[i]
  nm <- c(gi$gene_name[i], if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
            trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]))
  nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <- b }
strain2b <- name2b[strain]
g2s <- list()
for (rx in mod$reactions) {
  sub <- rx$subsystem; rule <- rx$gene_reaction_rule
  if (is.null(sub) || !nzchar(sub) || is.null(rule) || !nzchar(rule)) next
  for (b in unique(unlist(regmatches(rule, gregexpr("b[0-9]{4}", rule)))))
    g2s[[b]] <- unique(c(g2s[[b]], sub)) }
univ <- which(!is.na(strain2b) & (strain2b %in% names(g2s)))
loc  <- setNames(seq_along(univ), strain[univ])
S0 <- fread("metnetcomp/iML1515_all_minimal_strategies.csv")
gb <- strsplit(S0$genes_b, " ")
measured_b <- unique(strain2b[univ]); b2strain <- setNames(strain[univ], strain2b[univ])
S0[, okk := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S0[, gkey := vapply(gb, function(v) paste(sort(unique(b2strain[v])), collapse = " "), "")]
U <- S0[okk == TRUE & grepl("_c$", target_id)][!duplicated(paste(target_id, gkey))]
strat <- lapply(strsplit(U$gkey, " "), function(g) unname(loc[g]))
U <- U[vapply(strat, function(v) !anyNA(v) && length(v) >= MINN, TRUE)]

## 4. 点（met_points.R）。負荷量は点の数に関係しないので 0 を渡す
source("met_points.R")
PT <- build_points(met2kegg, kegg2ion, rep(0, NI), rep(0, NI),
                   used_targets = unique(U$target_id),
                   db_targets   = unique(S0$target_id[grepl("_c$", S0$target_id)]),
                   ion2kegg     = ion2kegg)
n_c_ion <- nrow(attr(PT, "per_met"))

R <- data.table(
  step = c("iML1515 の細胞質の代謝物", "KEGG 番号がある", "注釈されたイオンが一つ以上ある",
           "同じイオンの組をまとめた点", "標的", "除外", "非標的"),
  n = c(n_c_all, n_c_kegg, n_c_ion, nrow(PT), sum(PT$status == "target"),
        sum(PT$status == "dropped"), sum(PT$status == "nontarget")))
cat("\n========== 代謝物から点へ ==========\n")
for (i in seq_len(nrow(R))) cat(sprintf("%-32s %5d\n", R$step[i], R$n[i]))
stopifnot(R$n[5] + R$n[6] + R$n[7] == R$n[4])
fwrite(R, "points_table.csv")
cat("\npoints_table.csv を書きました。\n")
