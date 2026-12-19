# Apply the threshold to both donor groups before pairing.
library(data.table)
res <- out
exact <- signed_rank
b10 <- readRDS(input(10,"B10_results.rds"))
broad <- as.data.table(b10$broad)
fine <- as.data.table(b10$fine)
dat <- rbindlist(list(
    broad[
      Celltype %in% c("Endothelial", "Myeloid")
    ],
    fine[
      Celltype %in% c("Osteoblast", "Monocyte")
    ]
))
stopifnot(
  uniqueN(dat$Donor) == 12,
  !anyDuplicated(dat[, .(Donor, Celltype)]),
  all(is.finite(dat$STING1_expr)),
  all(is.finite(dat$CGAS_expr))
)
tasks <- CJ(
  Gene = c("STING1", "CGAS"),
  Reference = c("Myeloid", "Osteoblast", "Monocyte"),
  Threshold = c(20L, 50L, 100L)
)
pairs_list <- vector(
  "list", nrow(tasks)
)
pb <- txtProgressBar(
  min = 0,
  max = nrow(tasks),
  style = 3
)
for (i in seq_len(nrow(tasks))) {
  g <- tasks$Gene[i]
  ref <- tasks$Reference[i]
  min_cells <- tasks$Threshold[i]
  field <- paste0(g, "_expr")
  a <- dat[
    Celltype == "Endothelial" &
    Cells >= min_cells,
    .(
      Donor,
      Endothelial = get(field),
      Endo_cells = Cells
    )
  ]
  b <- dat[
    Celltype == ref &
    Cells >= min_cells,
    .(
      Donor,
      Ref_expr = get(field),
      Ref_cells = Cells
    )
  ]
  z <- merge(a, b, by = "Donor")
  if (nrow(z) > 0) {
    z[, `:=`(
        Gene = g,
        Reference = ref,
        Threshold = min_cells,
        Diff = Endothelial - Ref_expr
    )]
    pairs_list[[i]] <- z
  }
  setTxtProgressBar(pb, i)
}
close(pb)
pairs <- rbindlist(
  pairs_list,
  use.names = TRUE
)
summary <- pairs[
  , .(
    N = .N,
    Positive = sum(Diff > 0),
    Negative = sum(Diff < 0),
    Zero = sum(Diff == 0),
    Median_diff = median(Diff),
    Q1 = unname(quantile(Diff, 0.25)),
    Q3 = unname(quantile(Diff, 0.75)),
    P = exact(Diff)
  ),
  by = .(Gene, Reference, Threshold)
]
summary[
  , BH18 := p.adjust(
    P,
    method = "BH",
    n = 18
  )
]
setorder(
  summary,
  Gene, Reference, Threshold
)

# Joint directions refer to the same donor and reference at 20 cells.
direction <- dcast(
  pairs[Threshold == 20],
  Donor + Reference ~ Gene,
  value.var = "Diff"
)
stopifnot(
  all(is.finite(direction$STING1)),
  all(is.finite(direction$CGAS))
)
direction[
  , Pattern := fcase(
    STING1 > 0 & CGAS < 0, "STING1_high_CGAS_low",
    STING1 > 0 & CGAS > 0, "Both_high",
    STING1 < 0 & CGAS < 0, "Both_low",
    STING1 < 0 & CGAS > 0, "STING1_low_CGAS_high",
    default = "Zero"
  )
]
separation <- direction[
  , .(
    N = .N,
    STING1_high = sum(STING1 > 0),
    CGAS_low = sum(CGAS < 0),
    Opposite = sum(STING1 > 0 & CGAS < 0),
    Opposite_pct = round(
      mean(STING1 > 0 & CGAS < 0) * 100, 2
    )
  ),
  by = Reference
]
check <- merge(
  summary[
    Gene == "STING1" & Threshold == 20,
    .(Reference, N, Median_diff, P)
  ],
  as.data.table(b10$summary)[
    Target == "Endothelial",
    .(Reference, N, Median_diff, P)
  ],
  by = "Reference",
  suffixes = c("_B11", "_B10")
)
check[
  , Match := (
    N_B11 == N_B10 &
    abs(Median_diff_B11 - Median_diff_B10) < 1e-10 &
    abs(P_B11 - P_B10) < 1e-10
  )
]
stopifnot(
  nrow(check) == 3,
  all(check$Match),
  all(summary$N <= 12),
  all(summary$P >= 0 & summary$P <= 1)
)
fwrite(
  summary,
  file.path(res, "B11_sensitivity_summary.csv")
)
fwrite(
  pairs,
  file.path(res, "B11_donor_pairs.csv")
)
fwrite(
  direction,
  file.path(res, "B11_gene_direction.csv")
)
fwrite(
  separation,
  file.path(res, "B11_separation_summary.csv")
)
saveRDS(
  list(
    summary = summary,
    pairs = pairs,
    direction = direction,
    separation = separation,
    consistency = check
  ),
  file.path(res, "B11_results.rds")
)
