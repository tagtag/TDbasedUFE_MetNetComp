###############################################################################
## 交絡の検証
##   対照1: 二重中心化(株方向の offset を除去)
##   対照2: 標的シャッフル(遺伝子集合はそのまま、標的化合物を入れ替える)
##
## 置換は解析的に置き換えました。長さ N の行から n 個を非復元抽出したときの
## 平均は   E = mean(row),  Var = (s^2/n)*(N-n)/(N-1)   が厳密に成り立つので、
## シミュレーションなしで標準化できます。これで標的シャッフルを100回回せます。
##
## Rscript analysis_controls.R
###############################################################################
suppressPackageStartupMessages({library(data.table); library(jsonlite)})
set.seed(1)

CACHE <- "fuhrer_cache.rds"; AUX <- "aux"
STRAT <- "metnetcomp/iML1515_all_minimal_strategies.csv"
grab <- function(url,f){p<-file.path(AUX,f); if(!file.exists(p)) download.file(url,p,mode="wb",quiet=TRUE); p}

D <- readRDS(CACHE); Zp <- D$Zp; Zn <- D$Zn
strain_names <- as.character(D$samp[[1]])
strategies <- fread(STRAT)

tidy_kegg <- function(x){h<-as.character(unlist(x[1,])); y<-x[-1,,drop=FALSE]
  names(y)<-make.names(h,unique=TRUE); y$ion<-as.integer(y$ion)
  y$score<-as.numeric(y$score); y$rank<-as.integer(y$rank)
  y$average.int<-suppressWarnings(as.numeric(y$average.int)); as.data.table(y)}
kp<-tidy_kegg(D$kegg_p); kn<-tidy_kegg(D$kegg_n)
KK<-rbind(cbind(kp[,.(id,ion,score,rank,average.int)],md="pos"),
          cbind(kn[,.(id,ion,score,rank,average.int)],md="neg"))
col_median<-function(m) apply(m,2,median,na.rm=TRUE)
rows_for<-function(s) rbind(
  if(any(s$md=="pos")) Zp[unique(s$ion[s$md=="pos"]),,drop=FALSE],
  if(any(s$md=="neg")) Zn[unique(s$ion[s$md=="neg"]),,drop=FALSE])
build_M<-function(kk){ids<-sort(unique(kk$id))
  M<-matrix(NA_real_,length(ids),ncol(Zp),dimnames=list(ids,strain_names))
  for(cid in ids){r<-rows_for(kk[id==cid]); M[cid,]<-if(nrow(r)==1) as.numeric(r) else col_median(r)}
  M}
M_all  <- build_M(KK)
M_best <- build_M(KK[order(id,-score,-average.int)][,.SD[1],by=id])

## --- 適格戦略(analysis_main2.R と同じ手順) ---
gi <- fread(grab("https://raw.githubusercontent.com/SBRG/precise1k/master/data/annotation/gene_info.csv","gene_info.csv"))
name2b <- c()
for(i in seq_len(nrow(gi))){b<-gi$locus_tag[i]
  nm<-c(gi$gene_name[i], if(!is.na(gi$synonyms[i])&&nzchar(gi$synonyms[i])) trimws(strsplit(gi$synonyms[i],"[;,|]")[[1]]))
  nm<-nm[nzchar(nm)&!is.na(nm)]; name2b[nm]<-b}
strain2b <- name2b[strain_names]
measured_b <- unique(strain2b[!is.na(strain2b)])
b2strain <- setNames(strain_names[!is.na(strain2b)], strain2b[!is.na(strain2b)])

mod <- fromJSON(grab("https://bigg.ucsd.edu/api/v2/models/iML1515/download","iML1515.json"), simplifyVector=FALSE)
met2kegg<-list()
for(mt in mod$metabolites){v<-if(is.null(mt$annotation)) character(0) else unlist(mt$annotation,use.names=FALSE)
  cs<-unique(unlist(regmatches(v,gregexpr("C\\d{5}",v)))); if(length(cs)) met2kegg[[mt$id]]<-cs}

S<-copy(strategies); gb<-strsplit(S$genes_b," ")
S[, all_meas := vapply(gb,function(v) all(v %in% measured_b),TRUE)]
S[, genes_st := vapply(gb,function(v) paste(b2strain[v],collapse=" "),"")]
S[, kegg_id  := vapply(target_id,function(t){cs<-met2kegg[[t]]
     if(is.null(cs)) return(NA_character_); h<-cs[cs %in% rownames(M_all)]
     if(length(h)) h[1] else NA_character_},"")]
E<-S[grepl("_c$",target_id) & !is.na(kegg_id) & all_meas]
E[, gkey := vapply(strsplit(genes_st," "),function(v) paste(sort(v),collapse=" "),"")]
U<-E[!duplicated(paste(kegg_id,gkey))]
cat("適格(重複排除後): ", nrow(U), " 件\n", sep="")

###############################################################################
## 株方向の offset を診断
###############################################################################
cat("\n===== 株方向 offset の診断 =====\n")
off <- col_median(M_all)
cat(sprintf("列中央値(株ごとの全化合物中央値) の分布: min %.3f / 25%% %.3f / 中央 %.3f / 75%% %.3f / max %.3f\n",
            min(off,na.rm=TRUE), quantile(off,.25,na.rm=TRUE), median(off,na.rm=TRUE),
            quantile(off,.75,na.rm=TRUE), max(off,na.rm=TRUE)))
cat(sprintf("|offset| > 0.2 の株: %d / %d\n", sum(abs(off)>0.2,na.rm=TRUE), length(off)))
cat("offset が大きい株 上位10:\n"); print(sort(off,decreasing=TRUE)[1:10])

dc <- function(M){ o <- col_median(M); sweep(M, 2, o, "-") }
M_all_dc  <- dc(M_all)
M_best_dc <- dc(M_best)

###############################################################################
## 解析的な標準化スコア
##   非復元抽出の平均:  E=mean(row),  Var=(s^2/n)*(N-n)/(N-1)
###############################################################################
zscore_set <- function(row, genes){
  g <- genes[genes %in% names(row)]
  v <- row[g]; v <- v[!is.na(v)]
  n <- length(v); if (n < 1) return(c(NA,NA))
  pool <- row[!is.na(row)]; N <- length(pool)
  if (N <= n) return(c(NA,NA))
  mu <- mean(pool); s2 <- var(pool)
  se <- sqrt((s2/n)*(N-n)/(N-1))
  c(mean(v), (mean(v)-mu)/se)
}

eval_all <- function(MM, DT, keggs = DT$kegg_id){
  gl <- strsplit(DT$genes_st," ")
  out <- matrix(NA_real_, nrow(DT), 2)
  for(i in seq_len(nrow(DT))){
    k <- keggs[i]; if(is.na(k) || !(k %in% rownames(MM))) next
    out[i,] <- zscore_set(MM[k,], gl[[i]])
  }
  data.table(score=out[,1], ss=out[,2], p=pnorm(out[,2], lower.tail=FALSE))
}

report <- function(MM, DT, label){
  r <- eval_all(MM, DT)
  n <- sum(!is.na(r$ss))
  hit <- sum(r$p < 0.05, na.rm=TRUE)
  q <- p.adjust(r$p, "BH")
  cat(sprintf("\n--- %s (n=%d) ---\n", label, n))
  cat(sprintf("  標準化スコアの中央値 : %+.4f  (帰無なら 0)\n", median(r$ss,na.rm=TRUE)))
  cat(sprintf("  片側 t 検定 (ss>0)   : p = %s\n",
              format.pval(t.test(r$ss, mu=0, alternative="greater")$p.value)))
  cat(sprintf("  p<0.05 : %d / %d (期待 %.0f, 倍率 %.1f)   BH q<0.1 : %d\n",
              hit, n, .05*n, hit/(.05*n), sum(q<0.1,na.rm=TRUE)))
  invisible(cbind(DT[,.(target_id,strategy_id,kegg_id,deletion_size,min_production_rate)], r))
}

cat("\n===== 対照1: 二重中心化の前後 =====")
rawA <- report(M_all,     U, "A 全イオン中央値 / 生")
dcA  <- report(M_all_dc,  U, "A 全イオン中央値 / 二重中心化")
rawC <- report(M_best,    U, "C score最大 / 生")
dcC  <- report(M_best_dc, U, "C score最大 / 二重中心化")

###############################################################################
## 対照2: 標的シャッフル
##   遺伝子集合はそのまま、標的化合物だけを入れ替えて同じ集計を行う。
##   本物の濃縮が「標的特異的」なら、シャッフルでは消えるはず。
###############################################################################
shuffle_test <- function(MM, DT, R=100, label=""){
  obs_hit <- sum(eval_all(MM, DT)$p < 0.05, na.rm=TRUE)
  pool <- rownames(MM)
  nul <- integer(R)
  for(r in seq_len(R)){
    kk <- sample(pool, nrow(DT), replace=TRUE)       # 標的を無作為な化合物に
    nul[r] <- sum(eval_all(MM, DT, keggs=kk)$p < 0.05, na.rm=TRUE)
  }
  cat(sprintf("\n%s\n  実測 %d 件 / シャッフル %0.1f ± %0.1f 件  (p = %.3f)\n",
              label, obs_hit, mean(nul), sd(nul), (sum(nul>=obs_hit)+1)/(R+1)))
  invisible(list(obs=obs_hit, null=nul))
}
cat("\n===== 対照2: 標的シャッフル(100回) =====")
s1 <- shuffle_test(M_all,     U, 100, "A 生")
s2 <- shuffle_test(M_all_dc,  U, 100, "A 二重中心化")
s3 <- shuffle_test(M_best_dc, U, 100, "C 二重中心化")

###############################################################################
## 当たりの偏り
###############################################################################
cat("\n===== 当たりが特定の化合物に偏っていないか =====\n")
hits <- dcA[p < 0.05]
cat(sprintf("二重中心化 A での p<0.05: %d 件, 異なる標的 %d 種\n",
            nrow(hits), uniqueN(hits$kegg_id)))
print(head(hits[, .N, by=.(target_id,kegg_id)][order(-N)], 12))
cat("\n適格戦略全体の標的内訳(上位12):\n")
print(head(U[, .N, by=target_id][order(-N)], 12))

fwrite(dcA, "scores_dc_A.csv"); fwrite(dcC, "scores_dc_C.csv")
cat("\n完了\n")
