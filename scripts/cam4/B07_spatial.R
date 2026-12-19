# Reuse cohort z-scores for omissions. Compare each reduced score with zero.
library(Matrix)
b <- readRDS(input(6,"T4_cache.rds"))
exact <- signed_rank
save_csv <- function(x,n) write.csv(x,file.path(out,paste0(n,".csv")),row.names=FALSE)
show_tab <- function(x) print(x,row.names=FALSE,digits=4)
genes <- c("CGAS","STING1","TBK1","IRF3","IFNB1","CXCL10","ISG15")
stopifnot(identical(b$sets$Full_T4,genes))
cohorts <- c("Discovery","Validation")
refs <- c("OS_Osteoblastic","Myeloid")
bind <- function(x) do.call(rbind,unname(x))
stopifnot(exact(1:6)==0.03125,exact(c(-1,1,0))==1)
a <- covs <- ranks <- list()
for(co in cohorts){
  d <- b[[co]]
  m <- d$meta; z <- d$z; f <- d$detected_fraction
  stopifnot(identical(colnames(z),paste(m$patient,m$celltype,sep="--")),
    identical(dimnames(z),dimnames(f)),all(is.finite(z)),all(f>=0 & f<=1),
    !anyDuplicated(colnames(z)))
  keep <- m$n>=20
  ei <- which(keep & m$celltype=="Endothelial")
  stopifnot(length(ei)==if(co=="Discovery") 11L else 6L)
  for(ref in refs){
    ri <- match(paste(m$patient[ei],ref,sep="--"),colnames(z))
    stopifnot(!anyNA(ri),all(keep[ri]))
    delta <- z[genes,ei,drop=FALSE]-z[genes,ri,drop=FALSE]
    full <- colMeans(delta)
    old <- subset(d$pairs,Reference==ref & Feature=="Full_T4")
    stopifnot(max(abs(full-old$Diff[match(m$patient[ei],old$Patient)]))<1e-8)
    a[[paste(co,ref)]] <- bind(lapply(c("None",genes),function(g){
          diff <- colMeans(delta[setdiff(genes,g),,drop=FALSE])
          data.frame(Cohort=co,Reference=ref,Removed=g,Patient=m$patient[ei],
            Diff=diff,Shift_from_full=diff-full,row.names=NULL)
    }))
  }
  q <- m[keep,,drop=FALSE]
  q$Cohort <- co
  q$Detected_cells <- round(f["STING1",keep]*q$n)
  q$Detected_pct <- 100*f["STING1",keep]
  q$Z <- z["STING1",keep]
  q$Rank <- ave(-q$Z,q$patient,FUN=function(x) rank(x,ties.method="average"))
  q$Types <- ave(q$n,q$patient,FUN=length)
  q$Unique_top <- q$Rank==1
  ranks[[co]] <- q
  covs[[co]] <- bind(lapply(split(q,q$celltype),function(u)
      data.frame(Cohort=co,Celltype=u$celltype[1],N=nrow(u),Detected=sum(u$Detected_cells>0),
        Median_pct=median(u$Detected_pct),Min_pct=min(u$Detected_pct),
        Median_rank=median(u$Rank),Unique_top=sum(u$Unique_top))))
}
pairs <- bind(a); coverage <- bind(covs); ranking <- bind(ranks)
res <- bind(lapply(split(pairs,pairs[c("Cohort","Reference","Removed")]),function(u)
    data.frame(u[1,1:3],N=nrow(u),Positive=sum(u$Diff>0),Median_diff=median(u$Diff),
      Median_shift=median(u$Shift_from_full),P=exact(u$Diff))))
test <- res$Removed!="None"
stopifnot(sum(test)==28L,nrow(pairs)==272L)
res$BH28 <- NA_real_
res$BH28[test] <- p.adjust(res$P[test],"BH")
res <- res[order(res$Reference,res$Cohort,match(res$Removed,c("None",genes))),]
save_csv(res,"B07_LOO");save_csv(pairs,"B07_pairs")
save_csv(coverage,"B07_coverage");save_csv(ranking,"B07_ranks")

# Compute within-section correlations, then average sections within patient.
spatial <- function(){
  folder <- file.path(root,"data_raw","spatial","samples")
  files <- file.path(list.dirs(folder,recursive=FALSE),"filtered_feature_bc_matrix.h5")
  files <- files[file.exists(files)]
  sec <- sub("^GSM[0-9]+_","",basename(dirname(files)))
  pid <- paste0("P",gsub("[^0-9]","",sec))
  if(length(files)!=26L || length(unique(pid))!=19L || anyDuplicated(sec) ||
    !all(c("MR10A","MR10B","MR11A","MR11B") %in% sec))
  stop("Expected 26 unique sections / 19 patients. Found ",length(files)," H5 files in ",folder)
  if(!all(vapply(c("Seurat","Matrix","hdf5r"),requireNamespace,logical(1),quietly=TRUE)))
  stop("Spatial analysis requires Seurat, Matrix and hdf5r.")
  markers <- c("PECAM1","VWF","CDH5","EGFL7")
  pb <- txtProgressBar(min=0,max=length(files),style=3)
  on.exit(close(pb))
  one <- function(i){
    x <- Seurat::Read10X_h5(files[i])
    if(is.list(x)) x <- x[["Gene Expression"]]
    gene <- intersect(c("STING1","TMEM173"),rownames(x))
    if(length(gene)!=1L || !all(markers %in% rownames(x))) stop("Check symbols in ",sec[i])
    lib <- Matrix::colSums(x); nf <- Matrix::colSums(x>0)
    keep <- is.finite(lib) & is.finite(nf) & lib>0 & nf>0
    removed <- sum(!keep)
    stopifnot(removed == as.integer(sec[i] %in% c("MR4","PT4")))
    lib <- lib[keep]
    nf <- nf[keep]
    x <- x[,keep,drop=FALSE]
    mat <- log1p(1e4*sweep(as.matrix(x[c(gene,markers),,drop=FALSE]),2,lib,"/"))
    y <- mat[1,]; score <- colMeans(mat[-1,,drop=FALSE])
    if(sd(y)==0 || sd(score)==0) stop("Constant signal in ",sec[i])
    ry <- rank(y); rs <- rank(score)
    adj <- cor(resid(lm(ry~rank(lib)+rank(nf))),resid(lm(rs~rank(lib)+rank(nf))))
    data.frame(Section=sec[i],Patient=pid[i],Symbol=gene,Removed=removed,Spots=length(y),
      Positive_spots=sum(y>0),Pct=100*mean(y>0),Rho=cor(ry,rs),Partial=adj)
  }
  data <- list()
  for(i in seq_along(files)){
    data[[i]] <- one(i)
    setTxtProgressBar(pb,i)
    invisible(gc())
  }
  s <- bind(data)
  save_csv(s,"B07_spatial_sections")
  stopifnot(sum(s$Spots)==53307L,sum(s$Removed)==2L,all(is.finite(s$Partial)),all(is.finite(s$Rho)))
  u <- aggregate(cbind(Rho,Partial)~Patient,s,mean)
  stopifnot(nrow(u)==19)
  tab <- bind(lapply(c("Rho","Partial"),function(nm){
        r <- u[[nm]]; n <- sum(r!=0)
        data.frame(Method=nm,N=length(r),Positive=sum(r>0),Negative=sum(r<0),Zero=sum(r==0),
          Median=median(r),Mean=mean(r),Q1=unname(quantile(r,.25)),Q3=unname(quantile(r,.75)),
          P=if(n) binom.test(sum(r>0),n)$p.value else 1)
  }))
  tab$BH2 <- p.adjust(tab$P,"BH")
  save_csv(u,"B07_spatial_patients");save_csv(tab,"B07_spatial_summary")
  tab
}
sp <- spatial()
