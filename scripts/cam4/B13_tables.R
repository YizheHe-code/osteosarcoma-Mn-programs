# Collect the twelve statistical source tables without scanning unrelated runs.
required_B13 <- c(
  "T4_summary.csv",
  "T4_coverage.csv",
  "B07_LOO.csv",
  "B07_ranks.csv",
  "B07_spatial_summary.csv",
  "B09_paired_tests.csv",
  "B09_expression_trends.csv",
  "B10_STING1_ranking.csv",
  "B10_STING1_summary.csv",
  "B10_subtypes.csv",
  "B11_sensitivity_summary.csv",
  "B11_separation_summary.csv"
)
stage <- c(6,6,7,7,7,9,9,10,10,10,11,11)
stopifnot(length(required_B13)==12)
src <- mapply(input,stage,required_B13,USE.NAMES=FALSE)
dest <- file.path(out,required_B13)
stopifnot(all(file.copy(src,dest)),all(file.size(dest)>0))
hash <- function(x) unname(tools::md5sum(x))
stopifnot(identical(hash(src),hash(dest)))
sys.source(file.path(modules,"verify.R"),envir=environment())
verify_cam4(out)
manifest <- data.frame(Stage=stage,File=required_B13,MD5=hash(dest))
write.csv(manifest,file.path(out,"manifest.csv"),row.names=FALSE)
if(requireNamespace("zip",quietly=TRUE)) {
  zip::zipr(file.path(run,"B13_tables.zip"),files=dest)
}
