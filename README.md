Manganese-related gene programs in osteosarcoma
Cell-type-specific distribution of manganese-related gene programs in the osteosarcoma microenvironment: an integrative single-cell and spatial transcriptomic study
Yizhe He, Meiyun Zhao, Zhi Zeng and Xiaoxu Wang
Scope and version history
This repository contains the original research scripts and an extension for the exploratory osteoclast analyses. Historical scripts include Mendelian randomization and related GWAS analyses from an earlier project version. Those analyses are outside the current manuscript. The GWAS data and credentials used in those sections are unnecessary for the transcriptomic analyses. Legacy figure and table numbers vary. The manuscript contains seven main figures, one main table, Figs S1–S6 and Tables S1–S6.
Inputs
Single-cell discovery and validation cohorts are GEO GSE152048 and GSE162454.
Spatial analyses use GEO GSE293065, with 26 sections from 19 patients. MR10A and MR10B are separate relapses. MR11A and MR11B are sections of one lesion.
Bulk cohorts are TARGET-OS from UCSC Xena GDC and GEO GSE21257. The latter includes metastases at diagnosis and during follow-up.
Analysis files
The original R scripts are a record of sequential work, including intermediate checks and earlier variants. Review local paths, package setup and input files before running individual sections. Running every line in order is unnecessary.
scripts/00_main_all_lessons.R contains the original processing and analyses, including single-cell annotation, Seurat module scoring, Harmony, CellChat, bulk, spatial and drug annotations.
scripts/19_revision_checks.R contains checks, matched random controls, survival analyses and earlier figure preparation.
scripts/20_supplementary_figures_and_spatial_revision.R documents supplementary figures and the 25-lesion spatial revision.
scripts/21_export_pairs.R reconstructs the inputs for the added osteoclast comparisons from annotated Seurat objects. It consolidates the original export steps and checks expected dimensions.
scripts/B05_matched.py computes the comparisons in Tables S6a–c. scripts/b5audit.py produces Fig. S5. scripts/checkR.py checks the discovery osteoclast T1 random control in Table S5a.
Running the exploratory analyses
Use a fresh working copy from the repository root. Place the annotated RNA objects from the original pipeline in data_proc/sc_annotated.rds and data_proc/sc_val_annotated.rds. The R export needs Seurat v5 and Matrix. Python dependencies are Python 3.12, NumPy, pandas, SciPy 1.11 or later and Matplotlib.
```sh
Rscript scripts/21_export_pairs.R
python scripts/B05_matched.py upload/B05_matched_input.csv.gz upload/B05_all_patient_pairs.csv
python scripts/checkR.py
python scripts/b5audit.py
```
The R export writes local intermediate files in upload/. Keep those files and data_proc/ out of version control. Do not redistribute source data or individual-level summaries without checking the applicable data terms. The Python steps write matched.csv, omit.csv, pooled.csv and Figure_S5_B05.pdf. The discovery T1 contrast against osteoblastic tumour cells should be approximately 0.6492. The original and expanded matched analyses have different simulation sizes and multiple-testing families. Preserve gene order for seeded sampling.
The analyses concern transcriptional scores. They do not directly measure manganese uptake or pathway activation. The original code is distributed under the repository's MIT licence.
