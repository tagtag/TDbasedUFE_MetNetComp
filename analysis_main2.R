###############################################################################
## analysis_main.R の修正版
##
## 修正1: 遺伝子名の対応に synonyms を使う(216戦略しか残らなかった原因)
## 修正2: 検定を「スコア vs 0」から「スコア vs 帰無平均」の対応ありに
## 修正3: 同一(化合物, 遺伝子集合)の重複を排除してから数える
## 修正4: 生産速度との相関を、欠損サイズを制御した偏相関で見る
##
## Rscript analysis_main2.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

CACHE <- "fuhrer_cache.rds"
STRAT <- "metnetcomp/iML1515_all_minimal_strategies.csv"
AUX   <- "aux"; dir.create(AUX, showWarnings = FALSE)
options(timeout = max(1200, getOption("timeout")))

grab <- function(url, fname) {
  p <- file.path(AUX, fname)
  if (!file.exists(p) || file.size(p) == 0) download.file(url, p, mode="wb", quiet=TRUE)
  p
}
D <- readRDS(CACHE); Zp <- D$Zp; Zn <- D$Zn
strain_names <- as.character(D$samp[[1]])
strategies <- fread(STRAT)

tidy_kegg <- function(x) {
  hdr <- as.character(unlist(x[1,])); y <- x[-1,,drop=FALSE]
  names(y) <- make.names(hdr, unique=TRUE)
  y$ion <- as.integer(y$ion); y$score <- as.numeric(y$score)
  y$rank <- as.integer(y$rank)
  y$average.int <- suppressWarnings(as.numeric(y$average.int))
  as.data.table(y)
}
kp <- tidy_kegg(D$kegg_p); kn <- tidy_kegg(D$kegg_n)
KK <- rbind(cbind(kp[,.(id,ion,score,rank,average.int)], md="pos"),
            cbind(kn[,.(id,ion,score,rank,average.int)], md="neg"))

col_median <- function(m) apply(m, 2, median, na.rm=TRUE)
rows_for <- function(s) rbind(
  if (any(s$md=="pos")) Zp[unique(s$ion[s$md=="pos"]),,drop=FALSE],
  if (any(s$md=="neg")) Zn[unique(s$ion[s$md=="neg"]),,drop=FALSE])
build_M <- function(kk){
  ids <- sort(unique(kk$id))
  M <- matrix(NA_real_, length(ids), ncol(Zp), dimnames=list(ids, strain_names))
  for (cid in ids){ r <- rows_for(kk[id==cid])
    M[cid,] <- if (nrow(r)==1) as.numeric(r) else col_median(r) }
  M
}
M_all   <- build_M(KK)
M_rank1 <- build_M(KK[rank==1])
M_best  <- build_M(KK[order(id,-score,-average.int)][, .SD[1], by=id])

###############################################################################
## 修正1: b番号 <-> 株名 の対応に synonyms を使う
###############################################################################
cat("===== 遺伝子名の対応 =====\n")
gi <- fread(grab("https://raw.githubusercontent.com/SBRG/precise1k/master/data/annotation/gene_info.csv",
                 "gene_info.csv"))
cat("gene_info.csv の列: ", paste(names(gi)[1:min(5,ncol(gi))], collapse=", "), "\n", sep="")
cat("synonyms の例: ", paste(head(gi$synonyms[nzchar(gi$synonyms)], 3), collapse=" | "), "\n", sep="")

## 「株名 -> b番号」を正式名と synonyms の両方から作る(ブラウザ版と同じ向き)
name2b <- c()
add <- function(nm, b) { nm <- nm[nzchar(nm) & !is.na(nm)]; name2b[nm] <<- b }
for (i in seq_len(nrow(gi))) {
  b <- gi$locus_tag[i]
  add(gi$gene_name[i], b)
  if (!is.na(gi$synonyms[i]) && nzchar(gi$synonyms[i]))
    add(trimws(strsplit(gi$synonyms[i], "[;,|]")[[1]]), b)
}
cat("name -> b 対応: ", length(name2b), " 件\n", sep="")

## 測定済み b番号の集合、および b -> 使うべき株名
strain2b   <- name2b[strain_names]            # 株名 -> b (NA あり)
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain   <- setNames(strain_names[!is.na(strain2b)], strain2b[!is.na(strain2b)])
cat("株名から b を引けた: ", sum(!is.na(strain2b)), " / ", length(strain_names), "\n", sep="")
cat("測定済み b番号: ", length(measured_b), "\n", sep="")

## 旧方式(正式名のみ)との比較
b2name_only <- setNames(gi$gene_name, gi$locus_tag)
old_meas <- unique(names(b2name_only)[b2name_only %in% strain_names])
cat("旧方式(正式名のみ)での測定済み b番号: ", length(old_meas),
    "  -> 増分 ", length(measured_b) - length(old_meas), "\n", sep="")

###############################################################################
## 適格戦略
###############################################################################
cat("\n===== 適格戦略 =====\n")
mod <- fromJSON(grab("https://bigg.ucsd.edu/api/v2/models/iML1515/download",
                     "iML1515.json"), simplifyVector=FALSE)
met2kegg <- list()
for (mt in mod$metabolites){
  v <- if (is.null(mt$annotation)) character(0) else unlist(mt$annotation, use.names=FALSE)
  cs <- unique(unlist(regmatches(v, gregexpr("C\\d{5}", v))))
  if (length(cs)) met2kegg[[mt$id]] <- cs
}

S  <- copy(strategies)
gb <- strsplit(S$genes_b, " ")
S[, all_meas := vapply(gb, function(v) all(v %in% measured_b), TRUE)]
S[, genes_st := vapply(gb, function(v) paste(b2strain[v], collapse=" "), "")]
S[, is_cyto  := grepl("_c$", target_id)]
S[, kegg_id  := vapply(target_id, function(t){
     cs <- met2kegg[[t]]; if (is.null(cs)) return(NA_character_)
     h <- cs[cs %in% rownames(M_all)]; if (length(h)) h[1] else NA_character_ }, "")]

E <- S[is_cyto & !is.na(kegg_id) & all_meas]
cat("全戦略 ", nrow(S), " / 適格 ", nrow(E), " 戦略 ", uniqueN(E$target_id), " 標的\n", sep="")
cat("(前回ブラウザ版 1,171 / 169、旧 R 版 216 / 60)\n")

## 修正3: 同一(化合物, 遺伝子集合)の重複を排除
E[, gkey := vapply(gb[E[, .I]], function(v) paste(sort(v), collapse=" "), "")]
E[, dupkey := paste(kegg_id, gkey)]
U <- E[!duplicated(dupkey)]
cat("重複排除後: ", nrow(U), " 件(独立な 化合物x遺伝子集合 の組)\n", sep="")
fwrite(E[, .(target_id, strategy_id, kegg_id, deletion_size, max_growth_rate,
             min_production_rate, genes_b, genes_st)], "eligible_strategies_R2.csv")

## 'a' の全比較(78件の出どころ)
ref_a <- c(ac_c=17, acetol_c=80, aacoa_c=84, accoa_c=81, adn_e=82, ac_e=18,
           acald_e=20, alltn_e=90, actp_c=3, arab__D_c=1, amet_c=83, air_c=84,
           aps_c=73, adn_c=87, aicar_c=82, ade_e=133, adphep_LD_c=49, ahdt_c=83,
           ara5p_c=1, aconm_c=99, ametam_c=84, athtp_c=1, adpglc_c=73,
           adprib_c=97, adphep_DD_c=99, ahcys_c=80, adn_p=74, adp_c=89,
           ap4a_c=70, ade_c=78, atp_c=72)
obs_a <- S[grepl("^a", target_id), .N, by=target_id]
ca <- merge(data.table(target_id=names(ref_a), ref=as.integer(ref_a)), obs_a,
            by="target_id", all=TRUE)
ca[is.na(ref), ref:=0L][is.na(N), N:=0L][, diff:=N-ref]
cat("\n'a' 代謝物 差分:\n"); print(ca[diff!=0])

###############################################################################
## 検定(修正2・修正4)
###############################################################################
cat("\n===== 検定 =====\n")
run_test <- function(MM, label, DT, B=2000){
  gl <- strsplit(DT$genes_st, " ")
  n <- nrow(DT); obs <- rep(NA_real_, n); pv <- obs; nm <- obs
  for (i in seq_len(n)){
    k <- DT$kegg_id[i]; if (!(k %in% rownames(MM))) next
    g <- gl[[i]][gl[[i]] %in% colnames(MM)]; if (!length(g)) next
    row <- MM[k,]
    obs[i] <- mean(row[g], na.rm=TRUE)
    nulls  <- replicate(B, mean(sample(row, length(g)), na.rm=TRUE))
    pv[i]  <- (sum(nulls >= obs[i]) + 1)/(B+1)
    nm[i]  <- mean(nulls)
  }
  keep <- !is.na(obs); nn <- sum(keep)
  ## 修正2: 対応ありで「スコア > 帰無平均」を検定
  wt <- wilcox.test(obs[keep], nm[keep], paired=TRUE, alternative="greater")
  q  <- p.adjust(pv, method="BH")
  ## 修正4: 欠損サイズを制御した偏相関(順位ベース)
  rs <- rank(obs[keep]); rp <- rank(DT$min_production_rate[keep]); rz <- rank(DT$deletion_size[keep])
  pcor <- cor(residuals(lm(rs~rz)), residuals(lm(rp~rz)))
  cat(sprintf("\n--- %s  (n=%d) ---\n", label, nn))
  cat(sprintf("  スコア中央値 %+.4f / 帰無中央値 %+.4f  差 %+.4f\n",
              median(obs[keep]), median(nm[keep]), median(obs[keep]-nm[keep])))
  cat(sprintf("  対応あり Wilcoxon (score > null) : p = %s\n", format.pval(wt$p.value)))
  cat(sprintf("  置換 p<0.05 : %d / %d  (期待 %.0f, 倍率 %.1f)\n",
              sum(pv<0.05,na.rm=TRUE), nn, 0.05*nn, sum(pv<0.05,na.rm=TRUE)/(0.05*nn)))
  cat(sprintf("  BH q<0.1    : %d\n", sum(q<0.1, na.rm=TRUE)))
  cat(sprintf("  生産速度との順位相関      : %+.4f\n",
              cor(obs[keep], DT$min_production_rate[keep], method="spearman")))
  cat(sprintf("  同, 欠損サイズを制御(偏)  : %+.4f\n", pcor))
  cat(sprintf("  欠損サイズとの順位相関    : %+.4f\n",
              cor(obs[keep], DT$deletion_size[keep], method="spearman")))
  data.table(DT[, .(target_id, strategy_id, kegg_id, deletion_size, min_production_rate)],
             score=obs, null_mean=nm, p=pv, q=q)
}

cat("\n########## 全適格戦略 ##########")
a1 <- run_test(M_all,  "A 全イオン中央値", E)
b1 <- run_test(M_rank1,"B rank==1",       E)
c1 <- run_test(M_best, "C score最大の1本", E)

cat("\n########## 重複排除後(こちらが本命) ##########")
a2 <- run_test(M_all,  "A 全イオン中央値", U)
b2 <- run_test(M_rank1,"B rank==1",       U)
c2 <- run_test(M_best, "C score最大の1本", U)

fwrite(a2, "scores_U_A.csv"); fwrite(b2, "scores_U_B.csv"); fwrite(c2, "scores_U_C.csv")
cat("\n--- 重複排除後 A の上位20 ---\n")
print(head(a2[order(p, -score)], 20))
cat("\n完了\n")
