# Read the normalised symbol matrix. The second RefSeq matrix is not scored.
library(data.table)
res <- out
con <- gzfile(oc,"rt")
x <- tryCatch(as.data.table(read.delim(con,check.names=FALSE)),finally=close(con))
stopifnot("Symbol" %in% names(x))
exact <- signed_rank
samples <- grep(
  "^Donor[0-9]+_d[0259]$",
  names(x),
  value = TRUE
)
stopifnot(length(samples) == 29)
genes <- c(
  "SLC39A8", "SLC39A14", "SLC11A2",
  "ATP2C1", "ATP13A1", "TMEM165", "TFRC",
  "ACP5", "CTSK", "MMP9", "DCSTAMP",
  "NFATC1", "CALCR", "CD14", "CSF1R",
  "TMEM173", "CGAS"
)
dat <- x[
  Symbol %in% genes,
  c("Symbol", samples),
  with = FALSE
]
stopifnot(
  all(genes %in% dat$Symbol),
  !anyDuplicated(dat$Symbol)
)
mat <- as.matrix(
  dat[, ..samples]
)
rownames(mat) <- dat$Symbol
stopifnot(
  all(is.finite(mat)),
  all(mat >= 0)
)
log <- log2(mat + 1)
meta <- data.table(
  Sample = samples,
  Donor = sub("_d.*", "", samples),
  Day = as.integer(
    sub(".*_d", "", samples)
  )
)
design <- with(
  meta,
  table(Donor, Day)
)
print(design)
stopifnot(
  nrow(design) == 8,
  all(design <= 1),
  all(colSums(design) == c(5, 8, 8, 8)),
  all(design[, c("2", "5", "9")] == 1)
)
long <- melt(
  as.data.table(log, keep.rownames = "Gene"),
  id.vars = "Gene",
  variable.name = "Sample",
  value.name = "Expression",
  variable.factor = FALSE
)
long <- merge(
  long,
  meta,
  by = "Sample"
)
trend <- long[
  , .(
    N = .N,
    Median = median(Expression),
    Q1 = unname(quantile(Expression, 0.25)),
    Q3 = unname(quantile(Expression, 0.75))
  ),
  by = .(Gene, Day)
]

# Pair days within donor. Adjust both contrasts and all 17 genes together.
paired <- function(g, baseline) {
  z <- long[Gene == g]
  w <- dcast(
    z,
    Donor ~ Day,
    value.var = "Expression"
  )
  a <- w[[as.character(baseline)]]
  b <- w[["9"]]
  ok <- is.finite(a) & is.finite(b)
  d <- b[ok] - a[ok]
  data.table(
    Gene = g,
    Contrast = paste0("D9_vs_D", baseline),
    N = length(d),
    Positive = sum(d > 0),
    Negative = sum(d < 0),
    Zero = sum(d == 0),
    Median_diff = median(d),
    Q1 = unname(quantile(d, 0.25)),
    Q3 = unname(quantile(d, 0.75)),
    P = exact(d)
  )
}
tests <- CJ(
  Gene = genes,
  Baseline = c(0L, 2L)
)
result_list <- vector(
  "list",
  nrow(tests)
)
pb <- txtProgressBar(
  min = 0,
  max = nrow(tests),
  style = 3
)
for (i in seq_len(nrow(tests))) {
  result_list[[i]] <- paired(
    tests$Gene[i],
    tests$Baseline[i]
  )
  setTxtProgressBar(pb, i)
}
close(pb)
results <- rbindlist(result_list)
results[
  , BH34 := p.adjust(P, method = "BH")
]
setorder(results, Contrast, P)
SLC39A8 <- dcast(
  long[Gene == "SLC39A8"],
  Donor ~ Day,
  value.var = "Expression"
)
setnames(
  SLC39A8,
  c("Donor", "D0", "D2", "D5", "D9")
)
SLC39A8[
  , `:=`(
    D9_D2 = D9 - D2,
    D9_D0 = D9 - D0,
    Increasing = D2 < D5 & D5 < D9
  )
]
stopifnot(
  nrow(results) == 34,
  all(results[Contrast == "D9_vs_D2", N] == 8),
  all(results[Contrast == "D9_vs_D0", N] == 5),
  all(is.finite(results$P)),
  all(results$P >= 0 & results$P <= 1)
)
fwrite(
  results,
  file.path(res, "B09_paired_tests.csv")
)
fwrite(
  trend,
  file.path(res, "B09_expression_trends.csv")
)
fwrite(
  SLC39A8,
  file.path(res, "B09_SLC39A8_donors.csv")
)
fwrite(
  long,
  file.path(res, "B09_expression_long.csv")
)
saveRDS(
  list(
    expression = log,
    metadata = meta,
    long = long,
    trends = trend,
    tests = results,
    SLC39A8 = SLC39A8
  ),
  file.path(res, "B09_results.rds")
)
QC_final <- data.frame(
  Donors = uniqueN(meta$Donor),
  Samples = nrow(meta),
  Genes = nrow(log),
  Tests = nrow(results),
  D9_D2_pairs = sum(is.finite(SLC39A8$D9_D2)),
  D9_D0_pairs = sum(is.finite(SLC39A8$D9_D0)),
  Saved = file.exists(
    file.path(res, "B09_results.rds")
  )
)
