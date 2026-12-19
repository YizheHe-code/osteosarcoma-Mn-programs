# Use only the explicitly selected run. Check paired identities before plotting.
res <- out
paths <- c(B06=input(6,"T4_pairs.csv"),B07=input(7,"B07_pairs.csv"),
  Spatial=input(7,"B07_spatial_patients.csv"),B09=input(9,"B09_expression_long.csv"),
  B11=input(11,"B11_donor_pairs.csv"))
read <- function(i) {
  read.csv(
    paths[[i]],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
a <- read("B06")
b <- read("B07")
sp <- read("Spatial")
oc <- read("B09")
bm <- read("B11")
pair <- function(d, key, lev, id) {
  part <- function(v) {
    z <- d[
      d[[key]] == v,
      c(id, "Diff"),
      drop = FALSE
    ]
    stopifnot(
      nrow(z) > 0,
      !anyNA(z),
      !anyDuplicated(z[id])
    )
    z
  }
  x <- part(lev[1])
  y <- part(lev[2])
  z <- merge(
    x, y,
    by = id,
    suffixes = c(".a", ".b")
  )
  stopifnot(
    nrow(z) == nrow(x),
    nrow(z) == nrow(y),
    all(is.finite(z$Diff.a)),
    all(is.finite(z$Diff.b))
  )
  z
}
ids <- c("Cohort", "Patient")
os <- function(ref) {
  pair(
    subset(a, Reference == ref),
    "Feature",
    c("STING1", "CGAS"),
    ids
  )
}
my <- os("Myeloid")
ob <- os("OS_Osteoblastic")
loo <- pair(
  subset(b, Reference == "OS_Osteoblastic"),
  "Removed",
  c("None", "STING1"),
  ids
)
full <- subset(
  a,
  Reference == "OS_Osteoblastic" &
  Feature == "Full_T4"
)
cross <- merge(
  loo,
  full,
  by = ids
)
stopifnot(
  nrow(cross) == 17,
  !anyDuplicated(cross[ids]),
  max(abs(
      cross$Diff.a - cross$Diff
  )) < 1e-6
)
for (z in list(my, ob, loo)) {
  stopifnot(
    nrow(z) == 17,
    sum(z$Cohort == "Discovery") == 11,
    sum(z$Cohort == "Validation") == 6,
    nrow(merge(
        z[ids],
        loo[ids],
        by = ids
    )) == 17
  )
}
stopifnot(
  all(my$Diff.a > 0),
  all(my$Diff.b < 0),
  all(ob$Diff.a > 0),
  sum(loo$Diff.a > 0) == 17,
  sum(loo$Diff.b > 0) == 15
)
stopifnot(
  nrow(sp) == 19,
  !anyDuplicated(sp$Patient),
  all(is.finite(sp$Rho)),
  all(is.finite(sp$Partial)),
  all(sp$Rho > 0),
  sum(sp$Partial > 0) == 18,
  abs(median(sp$Rho) - 0.172963) < 0.0001,
  abs(median(sp$Partial) - 0.076112) < 0.0001
)
marrow <- function(ref) {
  pair(
    subset(
      bm,
      Threshold == 20 & Reference == ref
    ),
    "Gene",
    c("STING1", "CGAS"),
    "Donor"
  )
}
mm <- marrow("Myeloid")
mo <- marrow("Osteoblast")
stopifnot(
  nrow(mm) == 12,
  nrow(mo) == 12,
  setequal(mm$Donor, mo$Donor),
  all(mm$Diff.a > 0),
  sum(mm$Diff.b < 0) == 11,
  all(mo$Diff.a > 0),
  all(mo$Diff.b > 0)
)
trajectory <- function(g) {
  d <- subset(oc, Gene == g)
  stopifnot(
    nrow(d) == 29,
    !anyDuplicated(d[c("Donor", "Day")]),
    all(is.finite(d$Expression)),
    length(unique(d$Donor)) == 8,
    all(
      table(
        factor(d$Day, levels = c(0, 2, 5, 9))
      ) == c(5, 8, 8, 8)
    )
  )
  d[order(d$Donor, d$Day), ]
}
sl <- trajectory("SLC39A8")
ct <- trajectory("CTSK")
stopifnot(
  identical(sl$Donor, ct$Donor),
  identical(sl$Day, ct$Day)
)
delta <- function(d) {
  d$Expression[d$Day == 9] -
  d$Expression[d$Day == 2]
}
stopifnot(
  sum(delta(sl) > 0) == 1,
  all(delta(ct) > 0)
)
QC_input <- data.frame(
  OS_patients = nrow(my),
  Spatial_patients = nrow(sp),
  OC_donors = length(unique(sl$Donor)),
  BM_donors = nrow(mm),
  STING1_high_OS = sum(my$Diff.a > 0),
  CGAS_low_OS = sum(my$Diff.b < 0),
  STING1_high_BM = sum(mm$Diff.a > 0),
  CGAS_low_BM = sum(mm$Diff.b < 0),
  T4_match = TRUE
)
print(QC_input)

# Publication layout. Draw each pair once in each output format.
ink <- "#192E43"
teal <- "#007A79"
rust <- "#BE531C"
grey <- "#A8B7C4"
setup <- function() {
  par(
    mfrow = c(2, 2),
    mar = c(3.7, 4.25, 3.35, 0.85),
    oma = c(2.2, 0.3, 0.5, 0.5),
    cex = 1,
    las = 1,
    mgp = c(2.5, 0.6, 0),
    tcl = -0.22,
    col.axis = ink,
    col.lab = ink,
    fg = ink,
    family = "sans"
  )
}
panel <- function(
  tag, ttl, subt, xx, yy, yl,
  zero = TRUE
) {
  plot.new()
  plot.window(
    xx,
    extendrange(yy, f = 0.1),
    xaxs = "i",
    yaxs = "i"
  )
  ticks <- axTicks(2)
  abline(
    h = ticks,
    col = "#E4EBEF",
    lwd = 0.7
  )
  if (zero) {
    abline(
      h = 0,
      col = "#637889",
      lty = 2,
      lwd = 1
    )
  }
  axis(
    2,
    at = ticks,
    cex.axis = 0.82,
    col = NA,
    col.ticks = ink
  )
  mtext(
    yl,
    2,
    las = 0,
    line = 2.85,
    cex = 0.79
  )
  mtext(
    paste(tag, " ", ttl),
    3,
    adj = 0,
    line = 1.55,
    font = 2,
    cex = 0.93,
    col = ink
  )
  mtext(
    subt,
    3,
    adj = 0,
    line = 0.27,
    cex = 0.73,
    col = "#425970"
  )
}
dual <- function(
  z, tag, ttl, subt,
  yl, labs, lim = NULL
) {
  cohorts <- "Cohort" %in% names(z)
  groups <- if (cohorts) {
    c("Discovery", "Validation")
  } else {
    "All"
  }
  gr <- if (cohorts) {
    z$Cohort
  } else {
    rep("All", nrow(z))
  }
  if (is.null(lim)) {
    lim <- range(0, z$Diff.a, z$Diff.b)
  }
  panel(
    tag, ttl, subt,
    c(0.4, if (cohorts) 4.9 else 2.6),
    lim, yl
  )
  for (k in seq_along(groups)) {
    w <- z[gr == groups[k], ]
    x <- c(1, 2) + (k - 1) * 2.3
    off <- seq(
      -0.15, 0.15,
      length.out = nrow(w)
    )
    segments(
      x[1] + off,
      w$Diff.a,
      x[2] + off,
      w$Diff.b,
      col = grey,
      lwd = 0.8
    )
    for (j in 1:2) {
      v <- w[[c("Diff.a", "Diff.b")[j]]]
      points(
        x[j] + off,
        v,
        pch = 21,
        bg = c(teal, rust)[j],
        col = "white",
        lwd = 0.45,
        cex = 0.84
      )
      segments(
        x[j] - 0.21,
        median(v),
        x[j] + 0.21,
        median(v),
        lwd = 2.25,
        col = ink
      )
    }
    axis(
      1,
      at = x,
      labels = labs,
      tick = FALSE,
      cex.axis = 0.79
    )
    if (cohorts) {
      mtext(
        sprintf(
          "%s (n = %d)",
          groups[k], nrow(w)
        ),
        1,
        at = mean(x),
        line = 2,
        cex = 0.73
      )
    }
  }
}
timeplot <- function(d, tag, g, col) {
  days <- c(0, 2, 5, 9)
  panel(
    tag,
    g,
    "Osteoclast differentiation",
    c(-0.8, 9.8),
    range(d$Expression),
    "log2(normalized count + 1)",
    FALSE
  )
  for (z in split(d, d$Donor)) {
    lines(
      z$Day,
      z$Expression,
      col = grey,
      lwd = 0.9
    )
  }
  points(
    d$Day,
    d$Expression,
    pch = 21,
    bg = col,
    col = "white",
    cex = 0.85,
    lwd = 0.45
  )
  med <- sapply(
    days,
    function(x) median(
      d$Expression[d$Day == x]
    )
  )
  segments(
    days - 0.34,
    med,
    days + 0.34,
    med,
    lwd = 2.4,
    col = ink
  )
  axis(
    1,
    days,
    paste("Day", days),
    tick = FALSE,
    cex.axis = 0.78
  )
  mtext(
    paste0("n = ", c(5, 8, 8, 8)),
    1,
    at = days,
    line = 1.95,
    cex = 0.72
  )
}
Figure_S7 <- function() {
  setup()
  lim <- range(
    0,
    my$Diff.a,
    my$Diff.b,
    ob$Diff.a,
    ob$Diff.b
  )
  dual(
    my,
    "A",
    "Myeloid reference",
    "Endothelial minus myeloid",
    "Difference in gene z-score",
    c("STING1", "CGAS"),
    lim
  )
  dual(
    ob,
    "B",
    "Osteoblastic OS reference",
    "Endothelial minus osteoblastic OS",
    "Difference in gene z-score",
    c("STING1", "CGAS"),
    lim
  )
  dual(
    loo,
    "C",
    "T4 score without STING1",
    "Endothelial minus osteoblastic OS",
    "Difference in T4 score",
    c("Full", "Omit STING1")
  )
  dual(
    data.frame(
      Diff.a = sp$Rho,
      Diff.b = sp$Partial
    ),
    "D",
    "Spatial STING1 association",
    "STING1 vs endothelial markers (19 patients)",
    "Mean section correlation",
    c("Spearman", "Partial rank")
  )
  mtext(
    "Lines connect measurements from the same patient. Dark bars show medians.",
    1,
    outer = TRUE,
    cex = 0.76,
    col = ink
  )
}
Figure_S8 <- function() {
  setup()
  timeplot(
    sl,
    "A",
    "SLC39A8",
    teal
  )
  timeplot(
    ct,
    "B",
    "CTSK",
    rust
  )
  lim <- range(
    0,
    mm$Diff.a,
    mm$Diff.b,
    mo$Diff.a,
    mo$Diff.b
  )
  dual(
    mm,
    "C",
    "Marrow myeloid reference",
    "Endothelial minus myeloid (12 donors)",
    "Difference in log expression",
    c("STING1", "CGAS"),
    lim
  )
  dual(
    mo,
    "D",
    "Marrow osteoblast reference",
    "Endothelial minus osteoblast (12 donors)",
    "Difference in log expression",
    c("STING1", "CGAS"),
    lim
  )
  mtext(
    "Lines connect measurements from the same donor. Dark bars show medians.",
    1,
    outer = TRUE,
    cex = 0.76,
    col = ink
  )
}
render <- function(f, path, ext) {
  if (ext == "pdf") {
    pdf(
      path,
      width = 7.4,
      height = 7.1,
      pointsize = 10,
      useDingbats = FALSE
    )
  }
  if (ext == "png") {
    png(
      path,
      width = 7.4,
      height = 7.1,
      units = "in",
      res = 200,
      pointsize = 10
    )
  }
  if (ext == "tiff") {
    tiff(
      path,
      width = 7.4,
      height = 7.1,
      units = "in",
      res = 600,
      pointsize = 10,
      compression = "lzw"
    )
  }
  on.exit(dev.off())
  f()
}
formats <- c(
  "pdf",
  if (capabilities("png")) "png",
  if (capabilities("tiff")) "tiff"
)
plots <- list(
  Figure_S7 = Figure_S7,
  Figure_S8 = Figure_S8
)
files <- character()
pb <- txtProgressBar(
  min = 0,
  max = 2 * length(formats),
  style = 3
)
for (ext in formats) {
  for (nm in names(plots)) {
    path <- file.path(
      res,
      paste0(nm, ".", ext)
    )
    render(
      plots[[nm]],
      path,
      ext
    )
    files <- c(files, path)
    setTxtProgressBar(
      pb,
      length(files)
    )
  }
}
close(pb)
write.csv(
  data.frame(
    Source = names(paths),
    Path = basename(paths),
    MD5 = unname(tools::md5sum(paths))
  ),
  file.path(res, "Inputs.csv"),
  row.names = FALSE
)
writeLines(
  c(
    "Figure S7. Endothelial STING1 and CGAS expression in osteosarcoma.",
    "(A-B) Within-patient differences in cohort-standardized expression relative to myeloid cells and osteoblastic osteosarcoma cells.",
    "(C) Comparison of the full seven-gene T4 score with the score after omitting STING1.",
    "(D) Spot-level rank correlations between STING1 and mean endothelial marker expression (PECAM1, VWF, CDH5 and EGFL7), averaged across sections within each patient. Partial correlations account for total UMI counts and the number of detected genes. The analysis included 53,307 spots from 26 sections in 19 patients.",
    "",
    "Figure S8. External reference data for osteoclast differentiation and bone marrow.",
    "(A-B) SLC39A8 and CTSK expression during in vitro osteoclast differentiation (GSE246769). Five donors had day 0 samples and eight had samples at each subsequent time point.",
    "(C-D) Endothelial minus reference-cell expression in non-malignant bone marrow (GSE253355). Expression was calculated as log(1 + mean counts per 10,000 per cell) within each donor and cell type, requiring at least 20 cells per group. STING1 was annotated as TMEM173.",
    "",
    "Lines connect measurements from the same individual within each panel. Dark bars indicate medians. Expression contrasts do not directly measure signaling activity."
  ),
  file.path(res, "Legends.txt")
)
QC <- data.frame(
  OS_patients = nrow(my),
  Spatial_patients = nrow(sp),
  OC_donors = length(unique(sl$Donor)),
  BM_donors = nrow(mm),
  PDF = sum(grepl("\\.pdf$", files)),
  PNG = sum(grepl("\\.png$", files)),
  TIFF = sum(grepl("\\.tiff$", files)),
  Saved = all(
    file.exists(files) &
    file.size(files) > 0
  )
)
stopifnot(QC$Saved)
write.csv(
  QC,
  file.path(res, "QC.csv"),
  row.names = FALSE
)
print(QC)
