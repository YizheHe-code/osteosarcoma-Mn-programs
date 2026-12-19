# Use existing files first. Downloads require explicit opt-in.
if(!dir.exists(external)) dir.create(external,recursive=TRUE)
acquire <- function(dest,series) {
  if(!file.exists(dest)) {
    if(!fetch) stop("Missing input: ",dest,". See the download option in README.")
    prefix <- sub("[0-9]{3}$","nnn",series)
    url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",prefix,"/",series,"/suppl/",basename(dest))
    tmp <- tempfile(tmpdir=external)
    on.exit(unlink(tmp))
    old <- options(timeout=max(7200,getOption("timeout")))
    on.exit(options(old),add=TRUE)
    stopifnot(download.file(url,tmp,mode="wb")==0)
    if(dest==bm) stopifnot(file.size(tmp)==1553862884)
    stopifnot(file.size(tmp)>0,file.rename(tmp,dest))
  }
  con <- gzfile(dest,"rb")
  on.exit(close(con),add=TRUE)
  stopifnot(length(readBin(con,"raw",n=16))==16)
}
acquire(oc,"GSE246769")
acquire(bm,"GSE253355")
stopifnot(file.size(bm)==1553862884)
write.csv(data.frame(File=basename(c(oc,bm)),Bytes=file.size(c(oc,bm))),
  file.path(out,"inputs.csv"),row.names=FALSE)
