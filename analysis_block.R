###############################################################################
## ブロック保存シャッフル + 標的単位の集計
##
## 前回わかったこと:
##   - 戦略ごとに独立にランダム標的を割り当てる帰無は、実測側にあるクラスタ構造
##     (同じ標的の戦略どうしが遺伝子を共有している)を壊してしまうので甘い。
##   - そこで、標的ごとのブロックを丸ごと保ったままシャッフルする。
##   - あわせて、集計の単位を「戦略」から「標的化合物」に変える。
##     同一標的の戦略はほぼ同じものなので、1標的=1観測として扱う。
##
## Rscript analysis_block.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

CACHE<-"fuhrer_cache.rds"; AUX<-"aux"; STRAT<-"metnetcomp/iML1515_all_minimal_strategies.csv"
grab<-function(u,f){p<-file.path(AUX,f); if(!file.exists(p)) download.file(u,p,mode="wb",quiet=TRUE); p}
D<-readRDS(CACHE); Zp<-D$Zp; Zn<-D$Zn
strain_names<-as.character(D$samp[[1]]); strategies<-fread(STRAT)

tidy_kegg<-function(x){h<-as.character(unlist(x[1,])); y<-x[-1,,drop=FALSE]
  names(y)<-make.names(h,unique=TRUE); y$ion<-as.integer(y$ion); y$score<-as.numeric(y$score)
  y$rank<-as.integer(y$rank); y$average.int<-suppressWarnings(as.numeric(y$average.int)); as.data.table(y)}
kp<-tidy_kegg(D$kegg_p); kn<-tidy_kegg(D$kegg_n)
KK<-rbind(cbind(kp[,.(id,ion,score,rank,average.int)],md="pos"),
          cbind(kn[,.(id,ion,score,rank,average.int)],md="neg"))
col_median<-function(m) apply(m,2,median,na.rm=TRUE)
rows_for<-function(s) rbind(if(any(s$md=="pos")) Zp[unique(s$ion[s$md=="pos"]),,drop=FALSE],
                            if(any(s$md=="neg")) Zn[unique(s$ion[s$md=="neg"]),,drop=FALSE])
build_M<-function(kk){ids<-sort(unique(kk$id))
  M<-matrix(NA_real_,length(ids),ncol(Zp),dimnames=list(ids,strain_names))
  for(cid in ids){r<-rows_for(kk[id==cid]); M[cid,]<-if(nrow(r)==1) as.numeric(r) else col_median(r)}; M}
M <- build_M(KK)
M <- sweep(M, 2, col_median(M), "-")          # 二重中心化を既定にする

## --- 適格戦略 ---
gi<-fread(grab("https://raw.githubusercontent.com/SBRG/precise1k/master/data/annotation/gene_info.csv","gene_info.csv"))
name2b<-c()
for(i in seq_len(nrow(gi))){b<-gi$locus_tag[i]
  nm<-c(gi$gene_name[i], if(!is.na(gi$synonyms[i])&&nzchar(gi$synonyms[i])) trimws(strsplit(gi$synonyms[i],"[;,|]")[[1]]))
  nm<-nm[nzchar(nm)&!is.na(nm)]; name2b[nm]<-b}
strain2b<-name2b[strain_names]; measured_b<-unique(strain2b[!is.na(strain2b)])
b2strain<-setNames(strain_names[!is.na(strain2b)], strain2b[!is.na(strain2b)])
mod<-fromJSON(grab("https://bigg.ucsd.edu/api/v2/models/iML1515/download","iML1515.json"),simplifyVector=FALSE)
met2kegg<-list()
for(mt in mod$metabolites){v<-if(is.null(mt$annotation)) character(0) else unlist(mt$annotation,use.names=FALSE)
  cs<-unique(unlist(regmatches(v,gregexpr("C\\d{5}",v)))); if(length(cs)) met2kegg[[mt$id]]<-cs}
S<-copy(strategies); gb<-strsplit(S$genes_b," ")
S[, all_meas:=vapply(gb,function(v) all(v %in% measured_b),TRUE)]
S[, genes_st:=vapply(gb,function(v) paste(b2strain[v],collapse=" "),"")]
S[, kegg_id :=vapply(target_id,function(t){cs<-met2kegg[[t]]; if(is.null(cs)) return(NA_character_)
   h<-cs[cs %in% rownames(M)]; if(length(h)) h[1] else NA_character_},"")]
E<-S[grepl("_c$",target_id) & !is.na(kegg_id) & all_meas]
E[, gkey:=vapply(strsplit(genes_st," "),function(v) paste(sort(v),collapse=" "),"")]
U<-E[!duplicated(paste(kegg_id,gkey))]
cat("適格(重複排除後) ", nrow(U), " 戦略 / ", uniqueN(U$target_id), " 標的\n", sep="")

###############################################################################
## 1. ブロック構造の診断: 同じ標的の戦略はどれだけ似ているか
###############################################################################
cat("\n===== 1. ブロック内の遺伝子共有 =====\n")
gsets <- lapply(strsplit(U$genes_st," "), unique)
jac <- function(a,b) length(intersect(a,b))/length(union(a,b))
blk <- U[, .(n=.N), by=target_id][order(-n)]
blk[, mean_jaccard := vapply(target_id, function(t){
     idx <- which(U$target_id==t); if(length(idx)<2) return(NA_real_)
     cmb <- combn(idx,2); mean(apply(cmb,2,function(p) jac(gsets[[p[1]]],gsets[[p[2]]]))) }, 0)]
## 実効的な独立観測数の目安 (平均 Jaccard から)
blk[, n_eff := ifelse(is.na(mean_jaccard), n, pmax(1, n*(1-mean_jaccard)))]
cat("戦略数が多い標的 上位15:\n"); print(head(blk,15))
cat(sprintf("\n全体: %d 戦略 / 実効 %.0f 相当\n", nrow(U), sum(blk$n_eff)))

###############################################################################
## 2. 行ごとの統計を前計算して高速化
###############################################################################
gidx <- lapply(gsets, function(g) match(g[g %in% colnames(M)], colnames(M)))
rowmu <- rowMeans(M, na.rm=TRUE)
rowva <- apply(M, 1, var, na.rm=TRUE)
NN    <- ncol(M)

ss_for <- function(ri, idx){                # ri: M の行番号, idx: 列番号ベクトル
  n <- length(idx); if(n<1 || n>=NN) return(NA_real_)
  (mean(M[ri, idx]) - rowmu[ri]) / sqrt((rowva[ri]/n)*(NN-n)/(NN-1))
}

## 標的ごとの統計量 = そのブロックの戦略の ss の中央値
blk_stat <- function(ri, idxs) median(vapply(idxs, function(ix) ss_for(ri, ix), 0), na.rm=TRUE)

targets <- blk$target_id
tk      <- setNames(U$kegg_id[match(targets, U$target_id)], targets)
tidx    <- lapply(targets, function(t) gidx[which(U$target_id==t)])
names(tidx) <- targets
rowof   <- match(tk, rownames(M))

obs_stat <- vapply(seq_along(targets), function(i) blk_stat(rowof[i], tidx[[i]]), 0)

###############################################################################
## 3. ブロック保存シャッフル
##    各標的ブロックに、全 2,472 化合物から無作為に1つ割り当てる。
##    ブロック内の遺伝子共有構造は実測と完全に同じまま。
###############################################################################
cat("\n===== 3. ブロック保存シャッフル =====\n")
R <- 500
nulls <- matrix(NA_real_, length(targets), R)
for(r in seq_len(R)){
  rr <- sample(nrow(M), length(targets), replace=TRUE)
  for(i in seq_along(targets)) nulls[i,r] <- blk_stat(rr[i], tidx[[i]])
}
pc <- vapply(seq_along(targets), function(i)
       (sum(nulls[i,] >= obs_stat[i], na.rm=TRUE)+1)/(R+1), 0)
qc <- p.adjust(pc, "BH")

res <- data.table(target_id=targets, kegg_id=tk, n_strategies=blk$n,
                  mean_jaccard=round(blk$mean_jaccard,3),
                  stat=round(obs_stat,3),
                  null_med=round(apply(nulls,1,median,na.rm=TRUE),3),
                  p=round(pc,4), q=round(qc,3))[order(p, -stat)]

cat(sprintf("標的数 %d\n", nrow(res)))
cat(sprintf("統計量の中央値: 実測 %+.4f / シャッフル %+.4f\n",
            median(obs_stat,na.rm=TRUE), median(nulls,na.rm=TRUE)))
cat(sprintf("符号検定 (実測 > そのブロックのシャッフル中央値): p = %s\n",
            format.pval(binom.test(sum(obs_stat>apply(nulls,1,median,na.rm=TRUE),na.rm=TRUE),
                                   sum(!is.na(obs_stat)), alternative="greater")$p.value)))
cat(sprintf("p<0.05 の標的: %d / %d (期待 %.0f)   BH q<0.1: %d\n",
            sum(pc<0.05), length(pc), .05*length(pc), sum(qc<0.1)))
cat("\n--- 上位25標的 ---\n"); print(head(res,25))

fwrite(res, "target_level_results.csv")

###############################################################################
## 4. ヌクレオチド系とそれ以外
###############################################################################
cat("\n===== 4. 化合物クラス別 =====\n")
nuc <- grepl("^(a|c|g|u|t|d|i|x)?(mp|dp|tp)_c$|^(cytd|uri|thymd|adn|gsn|ins|dgsn|duri|dcyt|dad)_c$|^(ade|gua|hxan|csn|ura|thym|xan)_c$",
             res$target_id)
cat(sprintf("ヌクレオチド系と判定: %d 標的\n", sum(nuc)))
cat(sprintf("  その中央値 stat: %+.3f   p<0.05: %d / %d\n",
            median(res$stat[nuc],na.rm=TRUE), sum(res$p[nuc]<0.05), sum(nuc)))
cat(sprintf("  それ以外      : %+.3f   p<0.05: %d / %d\n",
            median(res$stat[!nuc],na.rm=TRUE), sum(res$p[!nuc]<0.05), sum(!nuc)))
cat(sprintf("Wilcoxon (ヌクレオチド系 > それ以外): p = %s\n",
            format.pval(wilcox.test(res$stat[nuc], res$stat[!nuc], alternative="greater")$p.value)))
cat("\n完了。target_level_results.csv を書きました。\n")
