# Recheck exported tables without loading a single cell matrix.
verify_cam4 <- function(folder) {
  read_table <- function(name) read.csv(file.path(folder,paste0(name,".csv")))
  same <- function(a,b) {
    stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b)),max(abs(a-b))<1e-9)
  }
  bh <- function(tab,column,n) {
    stopifnot(nrow(tab)==n)
    same(p.adjust(tab$P,"BH"),tab[[column]])
  }
  t4 <- read_table("T4_summary")
  bh(t4,"BH_all48",48)
  loo <- read_table("B07_LOO")
  bh(subset(loo,Removed!="None"),"BH28",28)
  spatial <- read_table("B07_spatial_summary")
  stopifnot(setequal(spatial$Method,c("Rho","Partial")),all(spatial$N==19))
  p <- mapply(function(k,n) binom.test(k,n)$p.value,spatial$Positive,spatial$N-spatial$Zero)
  same(p,spatial$P)
  bh(spatial,"BH2",2)
  oc <- read_table("B09_paired_tests")
  bh(oc,"BH34",34)
  stopifnot(all(oc$N==ifelse(oc$Contrast=="D9_vs_D2",8,5)))
  bm <- read_table("B10_STING1_summary")
  bh(subset(bm,Family=="Primary"),"BH",2)
  bh(subset(bm,Family=="Exploratory"),"BH",6)
  sensitivity <- read_table("B11_sensitivity_summary")
  bh(sensitivity,"BH18",18)
  both <- merge(subset(bm,Target=="Endothelial"),
                subset(sensitivity,Gene=="STING1" & Threshold==20),by="Reference")
  stopifnot(nrow(both)==3)
  for(nm in c("N","Median_diff","P")) same(both[[paste0(nm,".x")]],both[[paste0(nm,".y")]])
  stopifnot(nrow(read_table("T4_coverage"))==42,nrow(read_table("B07_ranks"))==128,
            nrow(read_table("B09_expression_trends"))==68,
            nrow(read_table("B10_STING1_ranking"))==7,nrow(read_table("B10_subtypes"))==6,
            nrow(read_table("B11_separation_summary"))==3)
  message("Verified 12 table dimensions, 138 BH values, 2 sign tests and 3 repeated contrasts.")
  invisible(TRUE)
}
