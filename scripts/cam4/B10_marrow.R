# Retain the atlas annotations and use RNA counts from every counts layer.
library(Seurat)
library(Matrix)
library(data.table)
res <- out
dest <- bm
exact <- signed_rank
stopifnot(
  file.exists(dest),
  file.info(dest)$size == 1553862884
)
con <- gzfile(dest, "rb")
magic <- tryCatch(
  readBin(con, "raw", n = 2),
  finally = close(con)
)
double_gzip <- identical(
  magic,
  as.raw(c(31, 139))
)
if (double_gzip) {
  con <- gzcon(gzfile(dest, "rb"))
  bm <- tryCatch(
    readRDS(con),
    finally = close(con)
  )
} else {
  bm <- readRDS(dest)
}
stopifnot(inherits(bm, "Seurat"))
meta <- bm@meta.data
stopifnot(
  exists("bm"),
  exists("meta"),
  "RNA" %in% Assays(bm)
)
find_anno <- function(labels) {
  hit <- names(meta)[
    vapply(
      meta,
      function(x) all(labels %in% as.character(x)),
      logical(1)
    )
  ]
  stopifnot(length(hit) == 1)
  hit
}
l1 <- find_anno(
  c("Endothelial", "Myeloid", "Lymphoid")
)
l2 <- find_anno(
  c("SEC", "AEC", "Osteoblast", "Monocyte")
)
print(c(l1, l2))
md <- data.table(
  Cell = rownames(meta),
  Donor = as.character(meta$orig.ident),
  L1 = as.character(meta[[l1]]),
  L2 = as.character(meta[[l2]])
)
stopifnot(
  uniqueN(md$Donor) == 12,
  !anyNA(md),
  sum(md$L1 == "Endothelial") == 4886,
  all(
    (md$L1 == "Endothelial") ==
    (md$L2 %in% c("SEC", "AEC"))
  )
)

# Keep only the target rows dense. Compute library sizes on the full layer.
layers <- Layers(bm[["RNA"]])
print(layers)
count_layers <- grep(
  "^counts($|\\.)",
  layers,
  value = TRUE
)
stopifnot(length(count_layers) >= 1)
genes <- c(
  "TMEM173", "CGAS", "TBK1", "IRF3",
  "IFNB1", "CXCL10", "ISG15",
  "PECAM1", "VWF", "CDH5", "EGFL7",
  "SLC39A8", "SLC39A14"
)
expr_list <- vector(
  "list", length(count_layers)
)
pb <- txtProgressBar(
  min = 0,
  max = length(count_layers),
  style = 3
)
for (i in seq_along(count_layers)) {
  x <- LayerData(
    bm,
    assay = "RNA",
    layer = count_layers[i]
  )
  stopifnot(all(genes %in% rownames(x)))
  lib <- Matrix::colSums(x)
  stopifnot(
    all(is.finite(lib)),
    all(lib > 0)
  )
  small <- as.matrix(
    x[genes, , drop = FALSE]
  )
  stopifnot(
    all(is.finite(small)),
    all(small >= 0)
  )
  expr_list[[i]] <- log1p(
    sweep(small, 2, lib, "/") * 10000
  )
  setTxtProgressBar(pb, i)
}
close(pb)
expr <- do.call(cbind, expr_list)
stopifnot(
  !anyDuplicated(colnames(expr)),
  setequal(colnames(expr), md$Cell)
)
expr <- expr[, md$Cell, drop = FALSE]
stopifnot(
  identical(colnames(expr), md$Cell)
)
rm(x, small, expr_list)
gc()
md[, STING1 := as.numeric(expr["TMEM173", ])]
md[, CGAS := as.numeric(expr["CGAS", ])]
md[, Endo_marker := colMeans(
    expr[c("PECAM1", "VWF", "CDH5", "EGFL7"), ,
      drop = FALSE]
)]
summarize <- function(dt, field) {
  z <- dt[
    , .(
      Cells = .N,
      STING1_expr = log1p(mean(expm1(STING1))),
      STING1_pct = mean(STING1 > 0) * 100,
      CGAS_expr = log1p(mean(expm1(CGAS))),
      Endo_marker = mean(Endo_marker)
    ),
    by = c("Donor", field)
  ]
  setnames(z, field, "Celltype")
  z
}
broad <- summarize(md, "L1")
fine <- summarize(md, "L2")
coverage <- rbindlist(list(
    broad[
      Celltype %in% c("Endothelial", "Myeloid")
    ],
    fine[
      Celltype %in% c("Osteoblast", "Monocyte", "AEC", "SEC")
    ]
))
coverage_table <- dcast(
  coverage,
  Donor ~ Celltype,
  value.var = "Cells",
  fill = 0
)
print(coverage_table, row.names = FALSE)
eligible <- coverage[Cells >= 20]

# Rank broad compartments and compare donors within each test family.
rank <- copy(broad[Cells >= 20])
rank[
  , Rank := rank(-STING1_expr, ties.method = "average"),
  by = Donor
]
rank[
  , Unique_top := (
    STING1_expr == max(STING1_expr) &
    sum(STING1_expr == max(STING1_expr)) == 1 &
    .N >= 2
  ),
  by = Donor
]
ranking <- rank[
  , .(
    N = .N,
    Median_expr = median(STING1_expr),
    Median_pct = median(STING1_pct),
    Median_rank = median(Rank),
    Unique_top = sum(Unique_top),
    Endo_marker = median(Endo_marker)
  ),
  by = Celltype
][order(Median_rank, -Median_expr)]
contrasts <- data.table(
  Target = c(
    "Endothelial", "Endothelial",
    "Endothelial", "AEC", "SEC",
    "AEC", "SEC", "AEC"
  ),
  Reference = c(
    "Myeloid", "Osteoblast",
    "Monocyte", "Myeloid", "Myeloid",
    "Osteoblast", "Osteoblast", "SEC"
  ),
  Family = c(
    "Primary", "Primary",
    rep("Exploratory", 6)
  )
)
pair_list <- vector(
  "list", nrow(contrasts)
)
for (i in seq_len(nrow(contrasts))) {
  a <- contrasts$Target[i]
  b <- contrasts$Reference[i]
  pa <- eligible[
    Celltype == a,
    .(
      Donor,
      Expr_A = STING1_expr,
      Pct_A = STING1_pct
    )
  ]
  pb2 <- eligible[
    Celltype == b,
    .(
      Donor,
      Expr_B = STING1_expr,
      Pct_B = STING1_pct
    )
  ]
  z <- merge(pa, pb2, by = "Donor")
  if (nrow(z) == 0) next
  z[, `:=`(
      Target = a,
      Reference = b,
      Family = contrasts$Family[i],
      Diff = Expr_A - Expr_B,
      Pct_diff = Pct_A - Pct_B
  )]
  pair_list[[i]] <- z
}
pairs <- rbindlist(
  pair_list,
  use.names = TRUE,
  fill = TRUE
)
stopifnot(nrow(pairs) > 0)
summary <- pairs[
  , .(
    N = .N,
    Positive = sum(Diff > 0),
    Negative = sum(Diff < 0),
    Zero = sum(Diff == 0),
    Median_diff = median(Diff),
    Q1 = unname(quantile(Diff, 0.25)),
    Q3 = unname(quantile(Diff, 0.75)),
    Median_pct_diff = median(Pct_diff),
    P = exact(Diff)
  ),
  by = .(Family, Target, Reference)
]
summary[
  , BH := p.adjust(
    P,
    method = "BH",
    n = if (Family[1] == "Primary") 2L else 6L
  ),
  by = Family
]
primary <- summary[Family == "Primary"]
explore <- summary[Family == "Exploratory"]
subtype <- eligible[
  , .(
    N = .N,
    Median_STING1 = median(STING1_expr),
    Median_pct = median(STING1_pct),
    Median_CGAS = median(CGAS_expr),
    Median_marker = median(Endo_marker)
  ),
  by = Celltype
][order(-Median_STING1)]
stopifnot(
  ncol(expr) == 82742,
  all(is.finite(pairs$Diff)),
  all(summary$N <= 12),
  all(summary$P >= 0 & summary$P <= 1)
)
fwrite(
  coverage_table,
  file.path(res, "B10_cell_coverage.csv")
)
fwrite(
  ranking,
  file.path(res, "B10_STING1_ranking.csv")
)
fwrite(
  pairs,
  file.path(res, "B10_patient_pairs.csv")
)
fwrite(
  summary,
  file.path(res, "B10_STING1_summary.csv")
)
fwrite(
  subtype,
  file.path(res, "B10_subtypes.csv")
)
saveRDS(
  list(
    coverage = coverage_table,
    broad = broad,
    fine = fine,
    ranking = ranking,
    donor_ranks = rank,
    pairs = pairs,
    summary = summary,
    subtypes = subtype
  ),
  file.path(res, "B10_results.rds")
)
QC_final <- data.frame(
  Donors = uniqueN(md$Donor),
  Cells = nrow(md),
  Endothelial = sum(md$L1 == "Endothelial"),
  Eligible_endo = eligible[
    Celltype == "Endothelial", .N
  ],
  Primary_tests = nrow(primary),
  Exploratory_tests = nrow(explore),
  Saved = file.exists(
    file.path(res, "B10_results.rds")
  )
)
print(QC_final)
