# MS DMT immune-safety pharmacovigilance: public analysis code

This repository contains the unrestricted R code for the study:

> **FAERS–JADER disproportionality analysis maps immune-deficiency phenotypes of multiple sclerosis therapies and links S1P signals to receptor pharmacology**

For ease of review and deposition, the complete analysis is consolidated into exactly two R files:

1. `01_FAERS_JADER_COMPLETE.R` — FAERS setup, cohort construction, disproportionality, adjusted models, robustness analyses, publication figures, JADER import, and external replication.
2. `02_S1P_REVIEWER_COMPLETE.R` — S1P pharmacology–immune-expression modeling, molecular robustness analyses, exact permutation inference, final figure generation, BCPNN sensitivity analysis, and the molecular N=4 audit.

Every original script is retained as a clearly labelled section inside one of these files. The original filename is also retained as the execution key, allowing the original analysis order to be reproduced without maintaining dozens of separate files.

## Repository scope

This is a code-only deposit. It does not contain raw FAERS or JADER data, licensed MedDRA or MedDRA/J terminology, bilingual mappings, report-level analytical data, derived tables containing MedDRA-derived terminology, or generated manuscript figures and tables.

## Software

- R 4.4.x was used for the final analyses.
- Required and optional packages are listed in `requirements_R.txt`.
- The pipeline uses DiAna for the FAERS workflow and requires locally licensed terminology resources.

## Loading the two bundles

From the repository directory:

```r
setwd("path/to/repository")
source("01_FAERS_JADER_COMPLETE.R", encoding = "UTF-8")
source("02_S1P_REVIEWER_COMPLETE.R", encoding = "UTF-8")
```

Loading the files defines `ms_core_run()` and `ms_s1p_run()`; it does not automatically start the analyses. Available embedded sections can be listed with:

```r
ms_core_run_list()
ms_s1p_run_list()
```

## Analysis sequence

### FAERS setup and primary analysis

```r
ms_core_run("00_SETUP_DIANA_25Q3.R")
ms_core_run("00_CHECK_PROJECT.R")
ms_core_run("00_RUN_DMT_MAPPING_QC.R")
ms_core_run("01_RUN_ANALYSIS.R")
```

The main runner executes extraction, cohort construction, descriptive analyses, disproportionality, adjusted models, seriousness, time-to-onset and trends, and initial figure generation.

### Additional FAERS robustness analyses

```r
ms_core_run("02A_REPORTER_TYPE_SENSITIVITY.R")
ms_core_run("02B_MINOR_ROBUSTNESS_SUMMARIES.R")
ms_core_run("02C_PUBLICATION_FIGURES.R")
```

### JADER external replication

After placing the public JADER files and a locally licensed MedDRA/J mapping in the expected local directories:

```r
ms_core_run("10_CHECK_JADER_LINK.R")
ms_core_run("11_MS_JADER_PREFLIGHT.R")
ms_core_run("12_MS_JADER_REPLICATION.R")
```

### S1P molecular analysis

```r
ms_s1p_run("14_RUN_PHASE1_DATA_AND_QC.R")
ms_s1p_run("14_RUN_PHASE2_MODELING.R")
ms_s1p_run("14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R")
ms_s1p_run("14J_REVIEWER_RESISTANT_S1P_INFERENCE.R")
```

### Final figures and Reviewer 1 analyses

```r
ms_s1p_run("15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R")
ms_s1p_run("16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R")
```

The Reviewer 1 runner performs the BCPNN shrinkage sensitivity analysis, ROR–BCPNN concordance summaries, Supplementary Figure S13 generation, and the molecular N=4 limitations audit.

## Statistical implementation note

The BCPNN implementation uses `alpha1=beta1=gamma11=1` and `alpha=beta=2`, with the approximate lower credibility bound `IC025 = posterior mean − 2 posterior SD`. A shrinkage-supported signal requires at least three exposed events and `IC025 > 0`.

## Inputs not distributed

Users must obtain FAERS and JADER source data directly from the relevant agencies and provide appropriately licensed MedDRA/MedDRA-J resources. See `docs/LICENSED_RESOURCES_NOT_INCLUDED.md`.

## Before publication

Replace `REPOSITORY_URL_TO_BE_ADDED` in `CITATION.cff` with the final GitHub URL. A versioned release such as `v1.0.0-reviewer1-revision` is recommended, and the release URL should be added to the manuscript Data Availability Statement.

## License

The deposited code is released under the MIT License. This license applies only to the code and not to third-party data, terminology, or database resources.
