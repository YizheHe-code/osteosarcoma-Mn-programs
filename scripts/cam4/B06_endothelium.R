# Standardise log group means before the 20-cell eligibility filter.
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
files <- file.path(root, "data_proc", c("sc_annotated.rds","sc_val_annotated.rds"))
stopifnot(all(file.exists(files)))
g <- c("CGAS","STING1","TBK1","IRF3","IFNB1","CXCL10","ISG15")
sets <- c(list(Full_T4=g, Upstream=g[1:2], Relay=g[3:4],
    Downstream=g[5:7], Without_downstream=g[1:4]),
  setNames(as.list(g),g))
refs <- c("OS_Osteoblastic","Myeloid")
bar <- txtProgressBar(min=0,max=10,style=3)
prepare <- function(i) {
  label <- c("Discovery","Validation")[i]
  obj <- readRDS(files[i])
  md <- obj[[]]
  stopifnot(nrow(md)==c(109593L,40506L)[i],all(c("patient","celltype") %in% names(md)))
  if(i==1) md <- md[!md$celltype %in% c("Myocyte","Lung_epithelial"),,drop=FALSE]
  stopifnot(nrow(md)==c(108863L,40506L)[i], !anyNA(md$patient), !anyNA(md$celltype),
    length(unique(md$patient))==c(11L,6L)[i])
  genes <- g
  if(!"STING1" %in% rownames(obj[["RNA"]])) genes[2] <- "TMEM173"
  stopifnot(all(genes %in% rownames(obj[["RNA"]])),
    sum(Layers(obj[["RNA"]])=="data")==1L)
  x <- LayerData(obj,assay="RNA",layer="data",features=genes)
  stopifnot(all(rownames(md) %in% colnames(x)))
  x <- as.matrix(x[genes,rownames(md),drop=FALSE])
  rownames(x) <- g
  stopifnot(all(is.finite(x)),min(x)>=0)
  setTxtProgressBar(bar,5*i-3)
  grp <- factor(paste(md$patient,md$celltype,sep="--"))
  n <- as.integer(table(grp))
  group_mean <- function(m) t(sweep(rowsum(t(m),grp,reorder=TRUE),1,n,"/"))
  m <- log1p(group_mean(expm1(x)))
  det <- group_mean(1*(x>0))
  colnames(m) <- colnames(det) <- levels(grp)
  stopifnot(all(rowSums(m>0)>=3),all(apply(m,1,sd)>0))
  z <- t(scale(t(m)))
  idx <- match(levels(grp),as.character(grp))
  meta <- data.frame(patient=as.character(md$patient[idx]),celltype=as.character(md$celltype[idx]),n=n)
  setTxtProgressBar(bar,5*i-2)
  get_ids <- function(ct) which(meta$celltype==ct & n>=20)
  en <- get_ids("Endothelial")
  pairs <- do.call(rbind,lapply(refs,function(ref){
        rr <- get_ids(ref)
        j <- match(meta$patient[en],meta$patient[rr])
        a <- en[!is.na(j)]; b <- rr[j[!is.na(j)]]
        stopifnot(length(a)==c(11L,6L)[i],identical(meta$patient[a],meta$patient[b]))
        do.call(rbind,lapply(names(sets),function(nm){
              gg <- sets[[nm]]
              e <- colMeans(z[gg,a,drop=FALSE]); r <- colMeans(z[gg,b,drop=FALSE])
              data.frame(Cohort=label,Reference=ref,Feature=nm,Patient=meta$patient[a],
                N_Endo=n[a],N_Ref=n[b],Endo=e,Ref=r,Diff=e-r,row.names=NULL)
        }))
  }))
  setTxtProgressBar(bar,5*i-1)
  coverage <- do.call(rbind,lapply(c("Endothelial",refs),function(ct){
        k <- get_ids(ct)
        data.frame(Cohort=label,Celltype=ct,Gene=g,Symbol=genes,
          Detected_patients=rowSums(m[,k,drop=FALSE]>0),Total=length(k),
          Median_cell_pct=100*apply(det[,k,drop=FALSE],1,median),row.names=NULL)
  }))
  setTxtProgressBar(bar,5*i)
  list(pairs=pairs,coverage=coverage,meta=meta,z=z,log_mean=m,detected_fraction=det)
}
D <- prepare(1L)
invisible(gc())
V <- prepare(2L)
close(bar)
exact_p <- signed_rank
stopifnot(exact_p(1:6)==0.03125,exact_p(1:8)==0.0078125,exact_p(c(0,1,-1))==1)
pairs <- rbind(D$pairs,V$pairs)
coverage <- rbind(D$coverage,V$coverage)
ans <- do.call(rbind,lapply(split(pairs,pairs[c("Cohort","Reference","Feature")]),function(d){
      x <- d$Diff
      data.frame(d[1,1:3],N=length(x),Positive=sum(x>0),Negative=sum(x<0),Zero=sum(x==0),
        Median_diff=median(x),P=exact_p(x))
}))
rownames(ans) <- NULL
stopifnot(nrow(ans)==48L,nrow(pairs)==408L)
ans$BH_all48 <- p.adjust(ans$P,method="BH")
ans <- ans[order(match(ans$Feature,names(sets)),ans$Reference,ans$Cohort),]
qc <- subset(ans,Cohort=="Discovery" & Reference=="OS_Osteoblastic" & Feature=="Full_T4")
qc$Matches_S5a <- abs(qc$Median_diff-0.591)<0.00051
write.csv(ans,file.path(out,"T4_summary.csv"),row.names=FALSE)
write.csv(pairs,file.path(out,"T4_pairs.csv"),row.names=FALSE)
write.csv(coverage,file.path(out,"T4_coverage.csv"),row.names=FALSE)
saveRDS(list(Discovery=D,Validation=V,sets=sets,session=sessionInfo()),file.path(out,"T4_cache.rds"))
print(qc,row.names=FALSE,digits=4)
