# Run from the repository root. Inputs and outputs may be on another drive.
run_cam4 <- function(root=getOption("cam4.root",getwd()), stages=6:13,
  id=getOption("cam4.run","run01"),
  fetch=isTRUE(getOption("cam4.download",FALSE))) {
  stopifnot(dir.exists(root),length(id)==1L,grepl("^[A-Za-z0-9_-]+$",id),
    length(stages)>0, all(stages %in% 6:13), !anyDuplicated(stages))
  root <- normalizePath(root, winslash="/")
  modules <- normalizePath("scripts/cam4",mustWork=TRUE)
  run <- file.path(root,"results","CAM4",id)
  external <- file.path(root,"data_raw","B08_external")
  oc <- file.path(external,"GSE246769_Counts.txt.gz")
  bm <- file.path(external,"GSE253355_Normal_Bone_Marrow_Atlas_Seurat_SB_v2.rds.gz")
  stage_dir <- function(i) file.path(run,sprintf("B%02d",i))
  input <- function(i,name) {
    f <- file.path(stage_dir(i),name)
    if(!file.exists(file.path(stage_dir(i),"DONE")) || !file.exists(f))
    stop("Missing completed input: ",f)
    f
  }

  # Exact two-sided signed ranks, excluding zeros and retaining average ranks.
  signed_rank <- function(x) {
    stopifnot(all(is.finite(x)),length(x)<=18)
    x <- x[x!=0]
    if(!length(x)) return(1)
    r <- rank(abs(x))
    null <- 0
    for(k in r) null <- c(null+k,null-k)
    mean(abs(null)>=abs(sum(sign(x)*r)))
  }
  stopifnot(signed_rank(1:6)==.03125,signed_rank(c(0,1,-1))==1)
  for(i in sort(stages)) {
    f <- list.files(modules,pattern=sprintf("^B%02d_.*[.]R$",i),full.names=TRUE)
    stopifnot(length(f)==1)
    out <- stage_dir(i)
    if(dir.exists(out)) stop("Output already exists. Choose a fresh run id: ",out)
    stopifnot(dir.create(out,recursive=TRUE))
    message("Running ",basename(f))
    sys.source(f,envir=new.env(parent=environment()))
    capture.output(sessionInfo(),file=file.path(out,"session.txt"))
    writeLines(basename(f),file.path(out,"DONE"))
    invisible(gc())
  }
  message("Outputs: ",run)
  invisible(run)
}
if (sys.nframe()==0L) run_cam4()
