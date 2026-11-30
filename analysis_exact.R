###############################################################################
## 厳密な帰無による標的単位の検定
##
## 前回の問題:
##   - シャッフル500回では最小 p = 0.002。170検定の BH を通り得ない。
##   - 上位だけ回数を増やすのは選択後の検定になるので不可。
##
## 解決:
##   ブロック保存シャッフルの帰無は「各ブロックに無作為な化合物を1つ割り当てる」。
##   ならば 2,472 化合物すべてについて統計量を出せば、それが完全な帰無分布。
##   乱数不要、モンテカルロ誤差ゼロ、最小 p = 1/2472 = 0.000405。
##
##   計算は行列積1回に帰着する:
##     A      : 遺伝子集合の重み行列 (集合数 x 株数), 各行 1/n を n 個
##     means  = M %*% t(A)                 -> (化合物 x 集合)
##     ss     = (means - rowmu) / se       解析式で標準化
##
## Rscript analysis_exact.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})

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
M <- build_M(KK); M <- sweep(M, 2, col_median(M), "-")      # 二重中心化
stopifnot(!anyNA(M))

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
cat(sprintf("適格 %d 戦略 / %d 標的\n", nrow(U), uniqueN(U$target_id)))

###############################################################################
## 1. 全(化合物 x 遺伝子集合) の標準化スコアを一度に計算
###############################################################################
cat("\n===== 1. 行列積 =====\n")
gsets <- lapply(strsplit(U$genes_st," "), function(g) unique(g[g %in% colnames(M)]))
ns    <- lengths(gsets)
NSTR  <- ncol(M); NC <- nrow(M)

A <- matrix(0, length(gsets), NSTR)
cidx <- match(colnames(M), colnames(M))   # 恒等
for(i in seq_along(gsets)) A[i, match(gsets[[i]], colnames(M))] <- 1/ns[i]
cat(sprintf("A: %d 集合 x %d 株,  M: %d 化合物 x %d 株\n", nrow(A), ncol(A), NC, NSTR))

t0 <- Sys.time()
means <- M %*% t(A)                        # (化合物 x 集合)
cat(sprintf("行列積 %.1f 秒\n", as.numeric(difftime(Sys.time(), t0, units="secs"))))

rowmu <- rowMeans(M)
rowva <- apply(M, 1, var)
se_f  <- sqrt((1/ns) * (NSTR - ns)/(NSTR - 1))     # 集合ごと
SS <- (means - rowmu) / outer(sqrt(rowva), se_f)   # (化合物 x 集合) の標準化スコア
cat(sprintf("SS: %d x %d\n", nrow(SS), ncol(SS)))

###############################################################################
## 2. 標的ごとに、全 2,472 化合物に対する統計量を出して厳密 p を得る
###############################################################################
cat("\n===== 2. 厳密な帰無 =====\n")
targets <- unique(U$target_id)
true_c  <- U$kegg_id[match(targets, U$target_id)]
cols_of <- lapply(targets, function(t) which(U$target_id == t))

res <- rbindlist(lapply(seq_along(targets), function(i){
  cc  <- cols_of[[i]]
  stat_all <- if(length(cc)==1) SS[, cc] else apply(SS[, cc, drop=FALSE], 1, median)
  ti  <- match(true_c[i], rownames(M))
  obs <- stat_all[ti]
  data.table(target_id=targets[i], kegg_id=true_c[i], n_strategies=length(cc),
             stat=obs, null_med=median(stat_all),
             p=mean(stat_all >= obs))                 # 最小 1/2472
}))
res[, q := p.adjust(p, "BH")]
setorder(res, p, -stat)

cat(sprintf("標的 %d / 最小達成可能 p = %.5f\n", nrow(res), 1/NC))
cat(sprintf("統計量の中央値: 実測 %+.4f / 帰無(各標的の中央値の中央値) %+.4f\n",
            median(res$stat), median(res$null_med)))
cat(sprintf("符号検定 (実測 > 自身の帰無中央値): p = %s\n",
            format.pval(binom.test(sum(res$stat > res$null_med), nrow(res),
                                   alternative="greater")$p.value)))
cat(sprintf("p<0.05 : %d / %d (期待 %.1f)   BH q<0.1 : %d   q<0.2 : %d\n",
            sum(res$p<0.05), nrow(res), .05*nrow(res),
            sum(res$q<0.1), sum(res$q<0.2)))
cat("\n--- 上位25 ---\n"); print(head(res,25))
fwrite(res, "target_exact_results.csv")

###############################################################################
## 3. 標的どうしの依存を畳む
##    遺伝子集合の重なりが大きい標的は同じ発見の重複。
##    標的レベルの遺伝子集合(その標的の全戦略の和集合)で Jaccard クラスタリング。
###############################################################################
cat("\n===== 3. 標的のクラスタリング =====\n")
tg <- lapply(cols_of, function(cc) unique(unlist(gsets[cc])))
J <- matrix(1, length(targets), length(targets))
for(i in 1:(length(targets)-1)) for(j in (i+1):length(targets)){
  v <- length(intersect(tg[[i]],tg[[j]]))/length(union(tg[[i]],tg[[j]]))
  J[i,j] <- J[j,i] <- v }
hc  <- hclust(as.dist(1-J), method="average")
grp <- cutree(hc, h = 0.5)          # Jaccard > 0.5 を同一クラスタ
res2 <- copy(res)[, grp := grp[match(target_id, targets)]]
cat(sprintf("170 標的 -> %d クラスタ\n", max(grp)))

## クラスタ代表 = そのクラスタで最小 p の標的。BH はクラスタ数で。
rep_dt <- res2[order(p, -stat)][, .SD[1], by=grp]
rep_dt[, q_cluster := p.adjust(p, "BH")]
setorder(rep_dt, p, -stat)
cat(sprintf("クラスタ単位: p<0.05 %d / %d (期待 %.1f)  BH q<0.1 %d  q<0.2 %d\n",
            sum(rep_dt$p<0.05), nrow(rep_dt), .05*nrow(rep_dt),
            sum(rep_dt$q_cluster<0.1), sum(rep_dt$q_cluster<0.2)))
cat("\n--- クラスタ代表 上位20 ---\n")
print(head(rep_dt[, .(grp, target_id, kegg_id, n_strategies, stat, p, q_cluster)], 20))
fwrite(res2, "target_exact_with_cluster.csv")

## 大きいクラスタの中身
cat("\n--- 要素数が多いクラスタ ---\n")
big <- res2[, .N, by=grp][order(-N)][1:6]
for(g in big$grp) cat(sprintf("  cluster %d (%d): %s\n", g, sum(res2$grp==g),
                              paste(head(res2$target_id[res2$grp==g],12), collapse=", ")))
cat("\n完了\n")
