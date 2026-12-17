# From annotated Seurat objects to paired gene contrasts and scores.
local({
  suppressPackageStartupMessages({library(Seurat); library(Matrix)})
  out <- "upload"
  dir.create(out, showWarnings=FALSE)
  stopifnot(!file.exists(file.path(out,"B05_matched_input.csv.gz")),
            !file.exists(file.path(out,"B05_all_patient_pairs.csv")))
  genes <- c("SLC39A8","SLC39A14","SLC30A10","SLC11A2","ATP2C1","ATP13A1","TMEM165","TFRC")
  sets <- list(Full_T1=genes,Core_Mn=genes[1:3],ZIP_pair=genes[1:2],SLC39A8=genes[1])
  prepare <- function(obj,label,N,K) {
    md <- obj[[]]
    stopifnot(all(c("patient","celltype") %in% names(md)))
    if(label=="Discovery") md <- md[!md$celltype %in% c("Myocyte","Lung_epithelial"),,drop=FALSE]
    stopifnot(nrow(md)==N,!anyNA(md$patient),!anyNA(md$celltype))
    x <- LayerData(obj,assay="RNA",layer="data")
    ids <- match(rownames(md),colnames(x))
    stopifnot(!anyNA(ids),!anyDuplicated(ids),!anyDuplicated(rownames(x)))
    grp <- factor(paste(md$patient,md$celltype,sep="--"))
    # 76. Aggregate in cell blocks to limit memory use.
    m <- matrix(0,nrow(x),nlevels(grp),dimnames=list(rownames(x),levels(grp)))
    for (i in seq.int(1L,N,by=2500L)) {
      ix <- i:min(N,i+2499L)
      mat <- x[,ids[ix],drop=FALSE]
      A <- sparseMatrix(i=seq_along(ix),j=as.integer(grp[ix]),x=1,
                        dims=c(length(ix),nlevels(grp)))
      m <- m + as.matrix(expm1(mat) %*% A)
    }
    m <- sweep(m,2,as.numeric(table(grp)),"/")
    m <- log1p(m[rowSums(m>0)>=3,,drop=FALSE])
    avg <- rowMeans(m)
    z <- t(scale(t(m)))
    z[is.na(z)] <- 0
    # 77. Standardise before the 20-cell filter, as in the source scripts.
    keep <- names(table(grp))[table(grp)>=20]
    stopifnot(all(genes %in% rownames(z)))
    ans <- data.frame(gene=rownames(z),mean_log=avg,bin=cut(rank(avg),20,labels=FALSE),row.names=NULL)
    ids <- sort(unique(as.character(md$patient)))
    pairs <- list()
    for(ref in c("OS_Osteoblastic","Myeloid")) {
      patients <- ids[paste(ids,"Osteoclast",sep="--") %in% keep & paste(ids,ref,sep="--") %in% keep]
      stopifnot(length(patients)==K)
      oc <- paste(patients,"Osteoclast",sep="--")
      ct <- paste(patients,ref,sep="--")
      delta <- z[,oc,drop=FALSE]-z[,ct,drop=FALSE]
      colnames(delta) <- paste0(if(ref=="Myeloid") "MY_" else "OS_",seq_len(K))
      ans <- cbind(ans,delta)
      for(nm in names(sets)){
        g <- sets[[nm]]
        x <- unname(colMeans(z[g,oc,drop=FALSE]))
        y <- unname(colMeans(z[g,ct,drop=FALSE]))
        pairs[[paste(ref,nm)]] <- data.frame(Cohort=label,patient=patients,Reference=ref,
          Gene_set=nm,Score_OC=x,Score_Ref=y,Difference=x-y)
      }
    }
    list(genes=ans,pairs=do.call(rbind,pairs))
  }
  D <- prepare(readRDS("data_proc/sc_annotated.rds"),"Discovery",108863L,8L)
  invisible(gc())
  V <- prepare(readRDS("data_proc/sc_val_annotated.rds"),"Validation",40506L,6L)
  a <- D$genes
  b <- V$genes
  pairs <- rbind(D$pairs,V$pairs)
  stopifnot(nrow(pairs)==112,nrow(a)==23711,nrow(b)==22632)
  write.csv(pairs,file.path(out,"B05_all_patient_pairs.csv"),row.names=FALSE)
  for(nm in setdiff(names(a),names(b))) b[[nm]] <- NA_real_
  result <- rbind(data.frame(cohort="Discovery",a),data.frame(cohort="Validation",b[,names(a)]))
  path <- file.path(out,"B05_matched_input.csv.gz")
  con <- gzfile(path,"wt")
  tryCatch(write.csv(result,con,row.names=FALSE,na=""),finally=close(con))
  cat("QC passed. File:",path,"\n")
})
