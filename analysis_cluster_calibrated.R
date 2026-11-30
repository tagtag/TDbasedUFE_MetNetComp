###############################################################################
## 較正されたクラスタ検定
##
## 前回の誤り:
##   クラスタ代表を「そのクラスタで最小 p の標的」として選び、その p を
##   クラスタの p 値として扱った。34標的の最小値は帰無でも小さく出るので
##   較正されていない。選択後の検定になっていた。
##
## 修正:
##   クラスタの統計量を先に定義し、帰無も同じ定義で作る。選択を入れない。
##     統計量1  cmed = メンバー標的の統計量の中央値
##     統計量2  cmin = メンバー標的の p 値の最小値   ← 「1つでも強ければ」を見る
##   帰無はどちらも「各メンバーに独立なランダム化合物を割り当てる」。
##   メンバー構成も遺伝子集合もそのままなので、クラスタ内の依存は保たれる。
##
## Rscript analysis_cluster_calibrated.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)
R_MC <- 20000      # クラスタ帰無のモンテカルロ回数(最小 p = 5e-5)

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
M <- build_M(KK); M <- sweep(M, 2, col_median(M), "-")
stopifnot(!anyNA(M))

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

###############################################################################
## 1. SS (化合物 x 遺伝子集合) と STAT (標的 x 化合物)
###############################################################################
gsets <- lapply(strsplit(U$genes_st," "), function(g) unique(g[g %in% colnames(M)]))
ns <- lengths(gsets); NSTR <- ncol(M); NC <- nrow(M)
A <- matrix(0, length(gsets), NSTR)
for(i in seq_along(gsets)) A[i, match(gsets[[i]], colnames(M))] <- 1/ns[i]
means <- M %*% t(A)
rowmu <- rowMeans(M); rowva <- apply(M,1,var)
SS <- (means - rowmu) / outer(sqrt(rowva), sqrt((1/ns)*(NSTR-ns)/(NSTR-1)))

targets <- unique(U$target_id)
true_c  <- U$kegg_id[match(targets, U$target_id)]
cols_of <- lapply(targets, function(t) which(U$target_id == t))
NT <- length(targets)

## STAT[t, c] : 標的 t の統計量を化合物 c に対して計算したもの
STAT <- matrix(NA_real_, NT, NC, dimnames=list(targets, rownames(M)))
for(i in seq_len(NT)){
  cc <- cols_of[[i]]
  STAT[i,] <- if(length(cc)==1) SS[,cc] else apply(SS[,cc,drop=FALSE],1,median)
}
## P[t, c] : 行 t の中での「c 以上の割合」= 厳密 p
P <- t(apply(STAT, 1, function(v) (NC - rank(v, ties.method="min") + 1)/NC))
ti_true <- match(true_c, rownames(M))
obs_stat <- STAT[cbind(seq_len(NT), ti_true)]
obs_p    <- P[cbind(seq_len(NT), ti_true)]

tgt <- data.table(target_id=targets, kegg_id=true_c,
                  n_strategies=lengths(cols_of), stat=obs_stat, p=obs_p)
tgt[, q := p.adjust(p, "BH")]
cat(sprintf("標的 %d / p<0.05 %d (期待 %.1f) / BH 最小 q = %.3f\n",
            NT, sum(tgt$p<0.05), .05*NT, min(tgt$q)))

###############################################################################
## 2. クラスタリング(前回と同じ)
###############################################################################
tg <- lapply(cols_of, function(cc) unique(unlist(gsets[cc])))
J <- matrix(1, NT, NT)
for(i in 1:(NT-1)) for(j in (i+1):NT){
  v <- length(intersect(tg[[i]],tg[[j]]))/length(union(tg[[i]],tg[[j]])); J[i,j]<-J[j,i]<-v }
grp <- cutree(hclust(as.dist(1-J), method="average"), h=0.5)
G <- max(grp)
cat(sprintf("%d 標的 -> %d クラスタ\n", NT, G))

###############################################################################
## 3. 較正されたクラスタ検定
##    帰無: 各メンバーに独立なランダム化合物を割り当てる。R_MC 回。
###############################################################################
cat(sprintf("\n===== クラスタ検定 (MC %d 回, 最小 p = %.1e) =====\n", R_MC, 1/(R_MC+1)))
out <- vector("list", G)
for(g in seq_len(G)){
  mem <- which(grp == g); k <- length(mem)
  ## 観測
  o_med <- median(obs_stat[mem]); o_min <- min(obs_p[mem])
  ## 帰無
  idx <- matrix(sample.int(NC, k*R_MC, replace=TRUE), nrow=k)
  Vs <- matrix(STAT[cbind(rep(mem, R_MC), as.vector(idx))], nrow=k)
  Vp <- matrix(P   [cbind(rep(mem, R_MC), as.vector(idx))], nrow=k)
  n_med <- if(k==1) as.vector(Vs) else apply(Vs, 2, median)
  n_min <- if(k==1) as.vector(Vp) else Reduce(pmin, split(Vp, row(Vp)))
  out[[g]] <- data.table(
    grp=g, size=k,
    members=paste(head(targets[mem],6), collapse=","),
    stat_med=o_med, p_med=(sum(n_med>=o_med)+1)/(R_MC+1),
    best_target=targets[mem][which.min(obs_p[mem])],
    min_p=o_min,  p_min=(sum(n_min<=o_min)+1)/(R_MC+1))
}
cl <- rbindlist(out)
cl[, q_med := p.adjust(p_med, "BH")]
cl[, q_min := p.adjust(p_min, "BH")]
setorder(cl, p_min)

cat(sprintf("統計量1 (中央値): p<0.05 %d / %d   BH q<0.1 %d\n",
            sum(cl$p_med<0.05), G, sum(cl$q_med<0.1)))
cat(sprintf("統計量2 (最小p)  : p<0.05 %d / %d   BH q<0.1 %d\n",
            sum(cl$p_min<0.05), G, sum(cl$q_min<0.1)))
cat("\n--- 全クラスタ(p_min 昇順) ---\n")
print(cl[, .(grp, size, best_target, min_p=round(min_p,5), p_min=round(p_min,5),
             q_min=round(q_min,4), stat_med=round(stat_med,3),
             p_med=round(p_med,4), q_med=round(q_med,4))])

cat("\n--- 参考: 前回の誤った扱い(最小pをそのままクラスタpとした場合) ---\n")
cl2 <- copy(cl); cl2[, q_wrong := p.adjust(min_p, "BH")]
cat(sprintf("  BH q<0.1 : %d 件 (較正後は %d 件)\n",
            sum(cl2$q_wrong<0.1), sum(cl$q_min<0.1)))

fwrite(tgt, "target_exact_final.csv"); fwrite(cl, "cluster_calibrated.csv")
cat("\n完了\n")
