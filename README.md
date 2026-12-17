# Manganese-related gene programs in osteosarcoma

**Cell-type-specific distribution of manganese-related gene programs in the osteosarcoma microenvironment: an integrative single-cell and spatial transcriptomic study**

Yizhe He, Meiyun Zhao, Zhi Zeng and Xiaoxu Wang

## Scope and version history

This version covers the transcriptomic and drug annotation analyses in the submission. Earlier commits preserve exploratory genetic analyses outside the manuscript. The submission has seven main figures, one main table, Figures S1–S6 and Tables S1–S6. The osteoclast extension is exploratory.

## Inputs

- Single-cell discovery and validation cohorts are GEO GSE152048 and GSE162454.
- Spatial analyses use GEO GSE293065, with 26 sections from 19 patients. MR10A and MR10B are separate relapses. MR11A and MR11B are sections of one lesion.
- Bulk cohorts are TARGET-OS from UCSC Xena GDC and GEO GSE21257. The latter includes metastases at diagnosis and during follow-up.

## Analysis files

Use the repository root as the working directory. The three R analysis notebooks retain the original step numbers, with gaps and intermediate plots. Run relevant sections in order in a fresh working copy. Some sections download large files or overwrite derived results. Live databases and package versions can change the output.

- scripts/00_main_all_lessons.R contains the original processing and analyses, including single-cell annotation, Seurat module scoring, Harmony, CellChat, bulk, spatial and drug annotations.
- scripts/19_revision_checks.R prepares main figure panels, the 19-patient Figure 5 cache, Figure S4 (survival) and matched random controls.
- scripts/20_supplementary_figures_and_spatial_revision.R creates Figures S1–S3 and Figure 5, including the 25-lesion analysis. The 24-lesion calculation is retained for comparison only.
- scripts/21_export_pairs.R reconstructs the inputs for the added osteoclast comparisons from annotated Seurat objects. It consolidates the original export steps and checks expected dimensions.
- scripts/B05_matched.py computes the comparisons in Tables S6a–c. scripts/b5audit.py produces Fig. S5. scripts/checkR.py checks the discovery osteoclast T1 random control in Table S5a.

## Setup and figure dependencies

Use R with Seurat v5, data.table, scDblFinder, harmony, CellChat, presto, hdf5r, R.utils, readxl, openxlsx, lumiHumanAll.db, AnnotationDbi, jsonlite, survival, nlme, ggplot2, ggrepel, patchwork (with free), grid, ggrastr, scales, pheatmap, ragg, magick and qpdf. The download sections also use command-line curl. The plotting code assumes Arial and Cairo support.

1. Run the relevant processing sections of 00 before 19. Include the Figure 2 cache and the GSE21257 random null distributions. The scripts use data_raw/, data_proc/ and results/ locally.
2. Run 19 before 20. For 20 place the manuscript supplement at `results/tables/Additional_file_2.xlsx` for the S1_tier_genes check. It also reads the raw and annotated single-cell objects, the spatial sample folders, within-section correlations and `results/figures/final/fig5_data_19pt.rds`.
3. The optional `final/S1_to_S4.pdf` is a partial proof. Figure S5 is produced separately below. Figure 1 and Figure S6 are schematics. Final typesetting and workbook assembly are separate from these notebooks.

To check syntax without downloading data or executing analyses, run this in R from the repository root.

```r
for (f in list.files("scripts", pattern = "[.]R$", full.names = TRUE)) {
  parse(file = f, encoding = "UTF-8")
  message("OK  ", f)
}
```

## Running the exploratory analyses

Use a fresh working copy from the repository root. Place the annotated RNA objects from the original pipeline in data_proc/sc_annotated.rds and data_proc/sc_val_annotated.rds. The R export needs Seurat v5 and Matrix. Python dependencies are Python 3.12, NumPy, pandas, SciPy 1.11 or later and Matplotlib.

```sh
Rscript scripts/21_export_pairs.R
python scripts/B05_matched.py upload/B05_matched_input.csv.gz upload/B05_all_patient_pairs.csv
python scripts/checkR.py
python scripts/b5audit.py
```

The R export writes local intermediate files in upload/. Keep those files and data_proc/ out of version control. Do not redistribute source data or individual-level summaries without checking the applicable data terms. The Python steps write matched.csv, omit.csv, pooled.csv and Figure_S5_B05.pdf. The discovery T1 contrast against osteoblastic tumour cells should be approximately 0.6492. The original and expanded matched analyses have different simulation sizes and multiple-testing families. Preserve gene order for seeded sampling.

The analyses concern transcriptional scores. They do not directly measure manganese uptake or pathway activation. The original code is distributed under the repository's MIT licence.
