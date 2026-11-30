###############################################################################
## 確定版
##
## 直した点:
##   クラスタ14 (ara5p_c, ru5p__D_c, ru5p__L_c, xu5p__D_c …) が p=0.0000 に
##   なったのは、これらが異性体で精密質量が同じため M の行が完全に一致し、
##   かつ遺伝子集合も同一(rpiA+rpiB)で、1観測の複製だったから。
##   それを独立な6メンバーとして帰無を作っていたので較正が壊れていた。
##
##   -> (化合物の行, 遺伝子集合) が同一の標的を1件に畳んでから検定する。
##   -> クラスタ内に残る化合物行どうしの相関も診断して出す。
##
## Rscript analysis_final.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)
R_MC <- 20000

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
M <- build_M(KK); M <- sweep(M, 2, col_median(M), "-"); stopifnot(!anyNA(M))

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

## SS と STAT
gsets<-lapply(strsplit(U$genes_st," "), function(g) unique(g[g %in% colnames(M)]))
ns<-lengths(gsets); NSTR<-ncol(M); NC<-nrow(M)
A<-matrix(0,length(gsets),NSTR); for(i in seq_along(gsets)) A[i,match(gsets[[i]],colnames(M))]<-1/ns[i]
SS <- (M %*% t(A) - rowMeans(M)) / outer(sqrt(apply(M,1,var)), sqrt((1/ns)*(NSTR-ns)/(NSTR-1)))

targets<-unique(U$target_id); true_c<-U$kegg_id[match(targets,U$target_id)]
cols_of<-lapply(targets,function(t) which(U$target_id==t)); NT<-length(targets)
STAT<-matrix(NA_real_,NT,NC,dimnames=list(targets,rownames(M)))
for(i in seq_len(NT)){cc<-cols_of[[i]]
  STAT[i,]<-if(length(cc)==1) SS[,cc] else apply(SS[,cc,drop=FALSE],1,median)}
P<-t(apply(STAT,1,function(v)(NC-rank(v,ties.method="min")+1)/NC))
ti<-match(true_c,rownames(M))
obs_stat<-STAT[cbind(seq_len(NT),ti)]; obs_p<-P[cbind(seq_len(NT),ti)]

###############################################################################
## 1. 異性体による行の重複を数える
###############################################################################
cat("===== 1. 質量が同じで区別できない化合物 =====\n")
rk_all <- apply(M, 1, function(v) paste(sprintf("%.10g", v[1:50]), collapse="|"))
cat(sprintf("全 %d 化合物 -> 区別可能な行は %d 種\n", NC, uniqueN(rk_all)))
dupgrp <- table(rk_all); big <- names(sort(dupgrp, decreasing=TRUE))[1:3]
for(b in big) cat(sprintf("  同一行の例 (%d 化合物): %s\n", sum(rk_all==b),
                          paste(head(rownames(M)[rk_all==b],8), collapse=", ")))

###############################################################################
## 2. (化合物の行, 遺伝子集合) で標的を重複排除
###############################################################################
cat("\n===== 2. 標的の重複排除 =====\n")
setkey_t <- vapply(cols_of, function(cc) paste(sort(vapply(gsets[cc],
                   function(g) paste(sort(g),collapse=" "), "")), collapse=" || "), "")
obskey <- paste(rk_all[ti], setkey_t)
keep <- !duplicated(obskey)
cat(sprintf("標的 %d -> 独立な観測 %d\n", NT, sum(keep)))
## 注意: data.table() の 'key=' は予約引数(キー設定)なので列名に使えない
dropped <- data.table(target_id=targets, okey=obskey)[, .N, by=okey][N>1]
if(nrow(dropped)) for(kk in dropped$okey)
  cat(sprintf("  畳んだ組: %s\n", paste(targets[obskey==kk], collapse=", ")))

targets<-targets[keep]; true_c<-true_c[keep]; cols_of<-cols_of[keep]
STAT<-STAT[keep,,drop=FALSE]; P<-P[keep,,drop=FALSE]
obs_stat<-obs_stat[keep]; obs_p<-obs_p[keep]; NT<-length(targets)

tgt<-data.table(target_id=targets, kegg_id=true_c, n_strategies=lengths(cols_of),
                stat=obs_stat, p=obs_p)[, q:=p.adjust(p,"BH")]
cat(sprintf("\n標的レベル: p<0.05 %d / %d (期待 %.1f)  BH 最小 q = %.3f  q<0.1 %d\n",
            sum(tgt$p<0.05), NT, .05*NT, min(tgt$q), sum(tgt$q<0.1)))
print(head(tgt[order(p,-stat)],12))

###############################################################################
## 3. クラスタリングと較正検定
###############################################################################
tg<-lapply(cols_of,function(cc) unique(unlist(gsets[cc])))
J<-matrix(1,NT,NT)
for(i in 1:(NT-1)) for(j in (i+1):NT){
  J[i,j]<-J[j,i]<-length(intersect(tg[[i]],tg[[j]]))/length(union(tg[[i]],tg[[j]]))}
grp<-cutree(hclust(as.dist(1-J),method="average"),h=0.5); G<-max(grp)
cat(sprintf("\n===== 3. クラスタ検定 (%d 標的 -> %d クラスタ, MC %d) =====\n", NT, G, R_MC))

Mrows <- M[ti[keep], , drop=FALSE]      # 各標的の化合物行
out<-vector("list",G)
for(g in seq_len(G)){
  mem<-which(grp==g); k<-length(mem)
  o_med<-median(obs_stat[mem]); o_min<-min(obs_p[mem])
  idx<-matrix(sample.int(NC,k*R_MC,replace=TRUE),nrow=k)
  Vs<-matrix(STAT[cbind(rep(mem,R_MC),as.vector(idx))],nrow=k)
  Vp<-matrix(P   [cbind(rep(mem,R_MC),as.vector(idx))],nrow=k)
  n_med<-if(k==1) as.vector(Vs) else apply(Vs,2,median)
  n_min<-if(k==1) as.vector(Vp) else Reduce(pmin,split(Vp,row(Vp)))
  ## 残存する化合物行どうしの相関(帰無の独立仮定がどれだけ妥当か)
  rc <- if(k<2) NA_real_ else {cm<-cor(t(Mrows[mem,,drop=FALSE])); mean(cm[upper.tri(cm)])}
  out[[g]]<-data.table(grp=g,size=k,best=targets[mem][which.min(obs_p[mem])],
    row_cor=round(rc,3), stat_med=round(o_med,3),
    p_med=(sum(n_med>=o_med)+1)/(R_MC+1),
    min_p=round(o_min,5), p_min=(sum(n_min<=o_min)+1)/(R_MC+1))
}
cl<-rbindlist(out)[, `:=`(q_med=p.adjust(p_med,"BH"), q_min=p.adjust(p_min,"BH"))]
setorder(cl,p_min)
cat(sprintf("統計量1(中央値): p<0.05 %d / %d  BH q<0.1 %d\n", sum(cl$p_med<0.05),G,sum(cl$q_med<0.1)))
cat(sprintf("統計量2(最小p) : p<0.05 %d / %d  BH q<0.1 %d\n", sum(cl$p_min<0.05),G,sum(cl$q_min<0.1)))
cat("\n--- 上位15クラスタ ---\n")
print(head(cl[,.(grp,size,best,row_cor,stat_med,p_med,q_med=round(q_med,4),
                 min_p,p_min,q_min=round(q_min,4))],15))
cat("\n注: row_cor が大きいクラスタは、メンバーの化合物行が似ているため\n")
cat("    帰無の独立仮定が甘く、p が小さめに出ている可能性があります。\n")

fwrite(tgt,"FINAL_target_level.csv"); fwrite(cl,"FINAL_cluster_level.csv")
cat("\n完了。FINAL_*.csv を書きました。\n")
