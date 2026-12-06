#!/usr/bin/env Rscript

# Complete S1P molecular, figures, and Reviewer 1 analysis bundle
# Consolidated from the original project scripts. Each original filename is
# retained as an explicit section and can be executed with ms_s1p_run("filename.R").

.ms_s1p_run_scripts <- c(
  "14A_MOLECULAR_SETUP.R",
  "14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R",
  "14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R",
  "14D_BUILD_S1P_POTENCY_MATRIX.R",
  "14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R",
  "14F_LINK_S1P_SCORES_TO_FAERS_JADER.R",
  "14G_FIT_S1P_MOLECULAR_MODELS.R",
  "14H_MOLECULAR_FIGURE_PANES.R",
  "14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R",
  "14J_REVIEWER_RESISTANT_S1P_INFERENCE.R",
  "14_RUN_PHASE1_DATA_AND_QC.R",
  "14_RUN_PHASE2_MODELING.R",
  "15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R",
  "Revise_MS_Figure4D_drug_level_exact_permutation.R",
  "16A_BCPNN_SHRINKAGE_SENSITIVITY.R",
  "16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R",
  "16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R",
  "16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R"
)

ms_s1p_run <- function(script) {
  script <- basename(as.character(script)[1L])
  if (!script %in% .ms_s1p_run_scripts) stop("Unknown bundled script: ", script)
  had_source <- exists("source", envir=.GlobalEnv, inherits=FALSE)
  old_source <- if (had_source) get("source", envir=.GlobalEnv, inherits=FALSE) else NULL
  had_sys_source <- exists("sys.source", envir=.GlobalEnv, inherits=FALSE)
  old_sys_source <- if (had_sys_source) get("sys.source", envir=.GlobalEnv, inherits=FALSE) else NULL
  had_file_exists <- exists("file.exists", envir=.GlobalEnv, inherits=FALSE)
  old_file_exists <- if (had_file_exists) get("file.exists", envir=.GlobalEnv, inherits=FALSE) else NULL
  restore <- function() {
    if (had_source) assign("source", old_source, envir=.GlobalEnv) else if (exists("source", envir=.GlobalEnv, inherits=FALSE)) rm("source", envir=.GlobalEnv)
    if (had_sys_source) assign("sys.source", old_sys_source, envir=.GlobalEnv) else if (exists("sys.source", envir=.GlobalEnv, inherits=FALSE)) rm("sys.source", envir=.GlobalEnv)
    if (had_file_exists) assign("file.exists", old_file_exists, envir=.GlobalEnv) else if (exists("file.exists", envir=.GlobalEnv, inherits=FALSE)) rm("file.exists", envir=.GlobalEnv)
  }
  on.exit(restore(), add=TRUE)
  embedded_source <- function(file, ...) {
    key <- basename(as.character(file)[1L])
    if (key %in% .ms_s1p_run_scripts) return(ms_s1p_run(key))
    base::source(file, ...)
  }
  embedded_sys_source <- function(file, envir=baseenv(), ...) {
    key <- basename(as.character(file)[1L])
    if (key %in% .ms_s1p_run_scripts) return(ms_s1p_run(key))
    base::sys.source(file, envir=envir, ...)
  }
  embedded_file_exists <- function(...) {
    paths <- c(...)
    physical <- base::file.exists(paths)
    physical | basename(paths) %in% .ms_s1p_run_scripts
  }
  assign("source", embedded_source, envir=.GlobalEnv)
  assign("sys.source", embedded_sys_source, envir=.GlobalEnv)
  assign("file.exists", embedded_file_exists, envir=.GlobalEnv)
  switch(script,
    "14A_MOLECULAR_SETUP.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14A_MOLECULAR_SETUP.R
###############################################################################
      # ==============================================================================
      # 14A_MOLECULAR_SETUP.R
      # Create directories and freeze molecular-analysis dictionaries.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_DATA <- file.path(PROJECT_ROOT, "data", "molecular")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      dirs <- c(
        MOL_DATA,
        file.path(MOL_DATA, "HPA"),
        file.path(MOL_DATA, "ChEMBL"),
        MOL_CFG,
        file.path(MOL_OUT, "00_qc"),
        file.path(MOL_OUT, "01_expression"),
        file.path(MOL_OUT, "02_binding"),
        file.path(MOL_OUT, "03_scores"),
        file.path(MOL_OUT, "04_models"),
        file.path(MOL_OUT, "05_figures")
      )
      for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
      
      if (!requireNamespace("data.table", quietly = TRUE)) {
        install.packages("data.table", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(data.table))
      
      # --------------------------------------------------------------------------
      # Frozen S1P receptor target dictionary
      # --------------------------------------------------------------------------
      TARGETS <- data.table(
        target_gene = c("S1PR1", "S1PR3", "S1PR4", "S1PR5"),
        ensembl_gene = c(
          "ENSG00000170989",
          "ENSG00000213694",
          "ENSG00000125910",
          "ENSG00000180739"
        ),
        chembl_target_id = c(
          "CHEMBL4333",
          "CHEMBL3892",
          "CHEMBL3230",
          "CHEMBL2274"
        )
      )
      fwrite(TARGETS, file.path(MOL_CFG, "S1P_target_dictionary.csv"))
      
      # --------------------------------------------------------------------------
      # Frozen drug / active-moiety dictionary
      # --------------------------------------------------------------------------
      DRUGS <- data.table(
        analysis_drug_id = c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD"),
        molecular_ligand_id = c(
          "FINGOLIMOD_P", "SIPONIMOD", "OZANIMOD", "PONESIMOD"
        ),
        molecular_ligand_name = c(
          "Fingolimod-phosphate (FTY720-P)",
          "Siponimod",
          "Ozanimod",
          "Ponesimod"
        ),
        chembl_molecule_id = c(
          "CHEMBL366208",
          "CHEMBL2336071",
          "CHEMBL3707247",
          "CHEMBL1096146"
        ),
        primary_s1p_model = c(TRUE, TRUE, TRUE, TRUE),
        notes = c(
          "Active pharmacologic metabolite of fingolimod; parent drug is a prodrug",
          "Parent active molecule",
          "Parent active molecule",
          "Parent active molecule"
        )
      )
      fwrite(DRUGS, file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      
      # --------------------------------------------------------------------------
      # HPA immune-cell -> analysis-compartment mapping
      # Multiple group membership is intentional (e.g. memory CD8 contributes to
      # both T_cell and Cytotoxic). 'Integrated' contains all differentiated immune
      # cells and excludes total PBMC to avoid double counting.
      # --------------------------------------------------------------------------
      CELL_GROUPS <- rbindlist(list(
        data.table(
          immune_cell = c("memory B-cell", "naive B-cell"),
          immune_compartment = "B_cell"
        ),
        data.table(
          immune_cell = c(
            "gdT-cell", "MAIT T-cell", "memory CD4 T-cell", "memory CD8 T-cell",
            "naive CD4 T-cell", "naive CD8 T-cell", "T-reg"
          ),
          immune_compartment = "T_cell"
        ),
        data.table(
          immune_cell = c("NK-cell"),
          immune_compartment = "NK"
        ),
        data.table(
          immune_cell = c(
            "memory CD8 T-cell", "naive CD8 T-cell",
            "gdT-cell", "MAIT T-cell", "NK-cell"
          ),
          immune_compartment = "Cytotoxic"
        ),
        data.table(
          immune_cell = c(
            "classical monocyte", "intermediate monocyte",
            "non-classical monocyte", "myeloid DC", "plasmacytoid DC"
          ),
          immune_compartment = "Myeloid"
        ),
        data.table(
          immune_cell = c(
            "neutrophil granulocytes", "eosinophil granulocytes",
            "basophil granulocytes"
          ),
          immune_compartment = "Granulocyte"
        )
      ))
      
      all_cells <- unique(CELL_GROUPS$immune_cell)
      CELL_GROUPS <- rbind(
        CELL_GROUPS,
        data.table(
          immune_cell = all_cells,
          immune_compartment = "Integrated"
        )
      )
      fwrite(CELL_GROUPS, file.path(MOL_CFG, "HPA_immune_cell_compartment_map.csv"))
      
      # --------------------------------------------------------------------------
      # Prespecified score-endpoint mapping.
      # These mappings are defined from immunobiology, not from observed effect size.
      # --------------------------------------------------------------------------
      PRIMARY_MODELS <- data.table(
        endpoint = c(
          "lymphopenia",
          "leukopenia",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp"
        ),
        immune_compartment = c(
          "T_cell",
          "Integrated",
          "T_cell",
          "T_cell",
          "Integrated"
        ),
        score_name = "score_potency_expression",
        rationale = c(
          "Lymphocyte egress / circulating lymphocyte phenotype",
          "Broad circulating leukocyte phenotype",
          "Cellular antiviral immune phenotype",
          "Cellular antiviral immune phenotype",
          "Broad cellular/opportunistic infection phenotype"
        )
      )
      fwrite(PRIMARY_MODELS, file.path(MOL_CFG, "S1P_prespecified_molecular_models.csv"))
      
      # --------------------------------------------------------------------------
      # Reproducibility metadata
      # --------------------------------------------------------------------------
      META <- data.table(
        item = c(
          "HPA_download_url",
          "HPA_release_expected",
          "ChEMBL_API_base",
          "analysis_created"
        ),
        value = c(
          "https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip",
          "25.1",
          "https://www.ebi.ac.uk/chembl/api/data",
          format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
        )
      )
      fwrite(META, file.path(MOL_OUT, "00_qc", "00_molecular_source_metadata.csv"))
      
      cat("14A complete.\n")
      cat("Molecular output root:\n  ", MOL_OUT, "\n", sep = "")

###############################################################################
# END ORIGINAL FILE: 14A_MOLECULAR_SETUP.R
###############################################################################
    }, envir=.GlobalEnv),
    "14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R
###############################################################################
      # ==============================================================================
      # 14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R
      # Download current Human Protein Atlas immune-cell RNA data and extract S1PRs.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_DATA <- file.path(PROJECT_ROOT, "data", "molecular")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      if (!file.exists(file.path(MOL_CFG, "S1P_target_dictionary.csv"))) {
        stop("Run 14A_MOLECULAR_SETUP.R first.")
      }
      if (!requireNamespace("data.table", quietly = TRUE)) {
        install.packages("data.table", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(data.table))
      
      URL <- "https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip"
      ZIP <- file.path(MOL_DATA, "HPA", "rna_immune_cell.tsv.zip")
      EXTRACT_DIR <- file.path(MOL_DATA, "HPA", "rna_immune_cell_extracted")
      dir.create(EXTRACT_DIR, recursive = TRUE, showWarnings = FALSE)
      
      if (!file.exists(ZIP) || file.info(ZIP)$size < 1000) {
        cat("Downloading HPA immune-cell RNA data...\n")
        download.file(URL, ZIP, mode = "wb", method = "libcurl", quiet = FALSE)
      } else {
        cat("Using existing HPA ZIP:\n  ", ZIP, "\n", sep = "")
      }
      
      if (file.info(ZIP)$size < 1000) stop("Downloaded HPA ZIP is unexpectedly small.")
      
      existing_tsv <- list.files(
        EXTRACT_DIR, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE
      )
      if (!length(existing_tsv)) {
        unzip(ZIP, exdir = EXTRACT_DIR)
      }
      tsv <- list.files(
        EXTRACT_DIR, pattern = "\\.tsv$", full.names = TRUE, recursive = TRUE
      )
      if (length(tsv) != 1L) {
        stop("Expected exactly one HPA TSV after extraction; found ", length(tsv))
      }
      
      cat("Reading HPA immune-cell data...\n")
      HPA <- fread(tsv[1], encoding = "UTF-8")
      
      required <- c("Gene", "Immune cell")
      missing <- setdiff(required, names(HPA))
      if (length(missing)) {
        stop("Unexpected HPA schema; missing: ", paste(missing, collapse = ", "))
      }
      
      expr_col <- intersect(c("nTPM", "pTPM", "TPM"), names(HPA))
      if (!length(expr_col)) {
        stop("No nTPM/pTPM/TPM expression column found in HPA file.")
      }
      # Prefer normalized expression, then pTPM, then TPM.
      expr_col <- expr_col[1]
      
      TARGETS <- fread(file.path(MOL_CFG, "S1P_target_dictionary.csv"))
      X <- HPA[Gene %in% TARGETS$ensembl_gene]
      X <- merge(
        X,
        TARGETS,
        by.x = "Gene",
        by.y = "ensembl_gene",
        all.x = TRUE
      )
      
      setnames(X, expr_col, "expression_value")
      X[, expression_value := as.numeric(expression_value)]
      X[, expression_metric := expr_col]
      
      if (uniqueN(X$target_gene) != nrow(TARGETS)) {
        absent <- setdiff(TARGETS$target_gene, unique(X$target_gene))
        stop("HPA target(s) missing: ", paste(absent, collapse = ", "))
      }
      
      # One value per receptor x immune-cell combination is expected.
      DUP <- X[, .N, by = .(target_gene, `Immune cell`)][N > 1]
      fwrite(DUP, file.path(MOL_OUT, "00_qc", "01_HPA_duplicate_target_cell_rows.csv"))
      if (nrow(DUP)) {
        stop("Unexpected duplicate HPA target-cell rows; inspect QC file.")
      }
      
      OUT <- X[, .(
        target_gene,
        ensembl_gene = Gene,
        immune_cell = `Immune cell`,
        expression_value,
        expression_metric
      )]
      setorder(OUT, target_gene, immune_cell)
      
      fwrite(
        OUT,
        file.path(MOL_OUT, "01_expression", "HPA_S1P_receptor_immune_cell_expression_long.csv")
      )
      
      WIDE <- dcast(
        OUT, target_gene ~ immune_cell,
        value.var = "expression_value"
      )
      fwrite(
        WIDE,
        file.path(MOL_OUT, "01_expression", "HPA_S1P_receptor_immune_cell_expression_matrix.csv")
      )
      
      QC <- OUT[, .(
        n_immune_cells = uniqueN(immune_cell),
        min_expression = min(expression_value, na.rm = TRUE),
        median_expression = median(expression_value, na.rm = TRUE),
        max_expression = max(expression_value, na.rm = TRUE)
      ), by = target_gene]
      fwrite(QC, file.path(MOL_OUT, "00_qc", "02_HPA_S1P_expression_QC.csv"))
      
      cat("14B complete.\n")
      print(QC)

###############################################################################
# END ORIGINAL FILE: 14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R
###############################################################################
    }, envir=.GlobalEnv),
    "14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R
###############################################################################
      # ==============================================================================
      # 14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R
      # Query ChEMBL REST API for human direct S1PR1/3/4/5 activity data.
      # v1.1: safely serializes nested/list API columns before CSV export.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_DATA <- file.path(PROJECT_ROOT, "data", "molecular")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      pkgs <- c("data.table", "jsonlite")
      for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
          install.packages(p, repos = "https://cloud.r-project.org")
        }
      }
      suppressPackageStartupMessages({
        library(data.table)
        library(jsonlite)
      })
      
      DRUGS <- fread(file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      TARGETS <- fread(file.path(MOL_CFG, "S1P_target_dictionary.csv"))
      
      BASE <- "https://www.ebi.ac.uk/chembl/api/data"
      
      api_json <- function(url, tries = 3L) {
        last <- NULL
        for (i in seq_len(tries)) {
          z <- tryCatch(
            jsonlite::fromJSON(url, flatten = TRUE),
            error = function(e) e
          )
          if (!inherits(z, "error")) return(z)
          last <- z
          Sys.sleep(i * 2)
        }
        stop("ChEMBL request failed after retries:\n", url, "\n", conditionMessage(last))
      }
      
      # Save current ChEMBL status/version.
      status <- api_json(paste0(BASE, "/status.json"))
      writeLines(
        jsonlite::toJSON(status, pretty = TRUE, auto_unbox = TRUE),
        file.path(MOL_DATA, "ChEMBL", "chembl_status_snapshot.json")
      )
      
      all_raw <- list()
      k <- 0L
      
      for (i in seq_len(nrow(DRUGS))) {
        for (j in seq_len(nrow(TARGETS))) {
          mol <- DRUGS$chembl_molecule_id[i]
          tar <- TARGETS$chembl_target_id[j]
      
          url <- paste0(
            BASE, "/activity.json?",
            "molecule_chembl_id=", mol,
            "&target_chembl_id=", tar,
            "&limit=1000"
          )
          cat("ChEMBL: ", DRUGS$molecular_ligand_id[i],
              " x ", TARGETS$target_gene[j], "\n", sep = "")
      
          z <- api_json(url)
          A <- as.data.table(z$activities)
      
          k <- k + 1L
          if (!nrow(A)) {
            all_raw[[k]] <- data.table(
              analysis_drug_id = DRUGS$analysis_drug_id[i],
              molecular_ligand_id = DRUGS$molecular_ligand_id[i],
              chembl_molecule_id = mol,
              target_gene = TARGETS$target_gene[j],
              chembl_target_id = tar,
              no_activity_rows = TRUE
            )
            next
          }
      
          A[, `:=`(
            analysis_drug_id = DRUGS$analysis_drug_id[i],
            molecular_ligand_id = DRUGS$molecular_ligand_id[i],
            target_gene = TARGETS$target_gene[j],
            no_activity_rows = FALSE
          )]
          all_raw[[k]] <- A
        }
      }
      
      RAW <- rbindlist(all_raw, fill = TRUE, use.names = TRUE)
      
      # --------------------------------------------------------------------------
      # Preserve the complete ChEMBL response losslessly, then create a CSV-safe
      # flattened copy. ChEMBL activity responses can contain nested/list columns
      # (e.g. activity_properties), which data.table::fwrite() cannot write directly.
      # --------------------------------------------------------------------------
      saveRDS(
        RAW,
        file.path(MOL_OUT, "02_binding", "ChEMBL_S1P_activity_raw_full.rds"),
        compress = TRUE
      )
      
      flatten_list_cell <- function(x) {
        if (is.null(x) || length(x) == 0L) return(NA_character_)
      
        # Simple scalar atomic values can be written directly.
        if (is.atomic(x) && length(x) == 1L) {
          if (is.na(x)) return(NA_character_)
          return(as.character(x))
        }
      
        # Preserve nested structure reproducibly as compact JSON.
        jsonlite::toJSON(
          x,
          auto_unbox = TRUE,
          null = "null",
          na = "null",
          digits = NA
        )
      }
      
      RAW_FLAT <- copy(RAW)
      list_cols <- names(RAW_FLAT)[vapply(RAW_FLAT, is.list, logical(1))]
      
      if (length(list_cols)) {
        cat(
          "Flattening ChEMBL list column(s) for CSV export: ",
          paste(list_cols, collapse = ", "), "\n",
          sep = ""
        )
      
        for (nm in list_cols) {
          RAW_FLAT[, (nm) := vapply(
            get(nm),
            flatten_list_cell,
            character(1)
          )]
        }
      }
      
      fwrite(
        RAW_FLAT,
        file.path(MOL_OUT, "02_binding", "ChEMBL_S1P_activity_raw.csv")
      )
      
      # Write an audit file documenting exactly which nested columns required
      # serialization. The full unmodified object remains available in the RDS file.
      fwrite(
        data.table(
          list_column = list_cols,
          serialization = "compact JSON in CSV; original object preserved in RDS"
        ),
        file.path(MOL_OUT, "00_qc", "03a_ChEMBL_list_columns_serialized.csv")
      )
      
      # Use the flattened atomic table for all downstream filtering/QC.
      RAW <- RAW_FLAT
      
      # Standardize columns defensively.
      need_cols <- c(
        "analysis_drug_id", "molecular_ligand_id", "target_gene",
        "molecule_chembl_id", "target_chembl_id", "target_organism",
        "assay_type", "standard_type", "standard_relation", "standard_value",
        "standard_units", "pchembl_value", "data_validity_comment",
        "assay_chembl_id", "document_chembl_id", "bao_label"
      )
      for (nm in setdiff(need_cols, names(RAW))) RAW[, (nm) := NA_character_]
      
      F <- RAW[no_activity_rows != TRUE]
      F[, pchembl_num := suppressWarnings(as.numeric(pchembl_value))]
      F[, standard_value_num := suppressWarnings(as.numeric(standard_value))]
      
      F <- F[
        target_organism == "Homo sapiens" &
        assay_type %in% c("B", "F") &
        standard_type %in% c("EC50", "IC50", "Ki", "Kd") &
        is.finite(pchembl_num) &
        (is.na(data_validity_comment) | data_validity_comment == "") &
        (is.na(standard_relation) | standard_relation %in% c("=", "~"))
      ]
      
      fwrite(
        F,
        file.path(MOL_OUT, "02_binding", "ChEMBL_S1P_activity_filtered_human_direct.csv")
      )
      
      PAIR_QC <- merge(
        CJ(
          analysis_drug_id = DRUGS$analysis_drug_id,
          target_gene = TARGETS$target_gene,
          unique = TRUE
        ),
        F[, .(
          n_accepted_activities = .N,
          n_documents = uniqueN(document_chembl_id),
          n_assays = uniqueN(assay_chembl_id),
          median_pChEMBL = median(pchembl_num, na.rm = TRUE),
          min_pChEMBL = min(pchembl_num, na.rm = TRUE),
          max_pChEMBL = max(pchembl_num, na.rm = TRUE)
        ), by = .(analysis_drug_id, target_gene)],
        by = c("analysis_drug_id", "target_gene"),
        all.x = TRUE
      )
      PAIR_QC[is.na(n_accepted_activities), `:=`(
        n_accepted_activities = 0L,
        n_documents = 0L,
        n_assays = 0L
      )]
      
      fwrite(
        PAIR_QC,
        file.path(MOL_OUT, "00_qc", "03_ChEMBL_S1P_pair_coverage_QC.csv")
      )
      
      cat("14C complete.\n")
      print(PAIR_QC)

###############################################################################
# END ORIGINAL FILE: 14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R
###############################################################################
    }, envir=.GlobalEnv),
    "14D_BUILD_S1P_POTENCY_MATRIX.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14D_BUILD_S1P_POTENCY_MATRIX.R
###############################################################################
      # ==============================================================================
      # 14D_BUILD_S1P_POTENCY_MATRIX.R
      # Convert the frozen experimental potency table into outcome-blind target weights
      # and compare it with raw ChEMBL coverage.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      if (!requireNamespace("data.table", quietly = TRUE)) {
        install.packages("data.table", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(data.table))
      
      P <- fread(file.path(MOL_CFG, "S1P_potency_reference_curated.csv"))
      TARGETS <- fread(file.path(MOL_CFG, "S1P_target_dictionary.csv"))
      DRUGS <- fread(file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      
      expected <- CJ(
        analysis_drug_id = DRUGS$analysis_drug_id,
        target_gene = TARGETS$target_gene,
        unique = TRUE
      )
      missing_pairs <- fsetdiff(
        expected,
        unique(P[, .(analysis_drug_id, target_gene)])
      )
      if (nrow(missing_pairs)) {
        stop("Curated potency table is incomplete. Missing drug-target pairs.")
      }
      
      P[, activity_nM := as.numeric(activity_nM)]
      if (any(!is.finite(P$activity_nM) | P$activity_nM <= 0)) {
        stop("All curated activity values must be positive finite nM values.")
      }
      
      # pActivity = -log10(activity in mol/L) = 9 - log10(activity in nM)
      # For '> value' observations, the boundary value is retained but the resulting
      # engagement weight is explicitly treated as an upper-bound sensitivity value.
      P[, pActivity := 9 - log10(activity_nM)]
      
      # Continuous engagement transform:
      # <=10 uM (p=5) -> 0
      # 100 nM (p=7) -> 0.4
      # 10 nM  (p=8) -> 0.6
      # 1 nM   (p=9) -> 0.8
      # 0.1 nM (p=10) -> 1
      P[, engagement_5to10 := pmin(1, pmax(0, (pActivity - 5) / 5))]
      
      # Binary sensitivity score families analogous to the binary score families used
      # in the TKI project.
      P[, strong_100nM := as.integer(!right_censored_gt & activity_nM <= 100)]
      P[, very_strong_10nM := as.integer(!right_censored_gt & activity_nM <= 10)]
      
      # Broadest receptor-engagement count.
      BREADTH <- P[, .(
        receptor_breadth_100nM = sum(strong_100nM),
        receptor_breadth_10nM = sum(very_strong_10nM)
      ), by = analysis_drug_id]
      
      fwrite(
        P,
        file.path(MOL_OUT, "02_binding", "S1P_curated_potency_with_weights.csv")
      )
      fwrite(
        BREADTH,
        file.path(MOL_OUT, "02_binding", "S1P_receptor_breadth_scores.csv")
      )
      
      WIDE_P <- dcast(P, analysis_drug_id ~ target_gene, value.var = "pActivity")
      fwrite(
        WIDE_P,
        file.path(MOL_OUT, "02_binding", "S1P_pActivity_matrix.csv")
      )
      
      WIDE_W <- dcast(P, analysis_drug_id ~ target_gene, value.var = "engagement_5to10")
      fwrite(
        WIDE_W,
        file.path(MOL_OUT, "02_binding", "S1P_engagement_weight_matrix.csv")
      )
      
      # Compare against available ChEMBL pChEMBL medians for QC only.
      chembl_qc_path <- file.path(MOL_OUT, "00_qc", "03_ChEMBL_S1P_pair_coverage_QC.csv")
      if (file.exists(chembl_qc_path)) {
        C <- fread(chembl_qc_path)
        CHECK <- merge(
          P[, .(analysis_drug_id, target_gene, pActivity, source_tier)],
          C[, .(analysis_drug_id, target_gene, n_accepted_activities, median_pChEMBL)],
          by = c("analysis_drug_id", "target_gene"),
          all.x = TRUE
        )
        CHECK[, curated_minus_ChEMBL := pActivity - median_pChEMBL]
        fwrite(
          CHECK,
          file.path(MOL_OUT, "00_qc", "04_curated_vs_ChEMBL_potency_QC.csv")
        )
      }
      
      cat("14D complete.\n")
      print(P[, .(
        analysis_drug_id, target_gene, activity_nM, parameter,
        right_censored_gt, pActivity, engagement_5to10,
        strong_100nM, source_tier
      )])

###############################################################################
# END ORIGINAL FILE: 14D_BUILD_S1P_POTENCY_MATRIX.R
###############################################################################
    }, envir=.GlobalEnv),
    "14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R
###############################################################################
      # ==============================================================================
      # 14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R
      # Build HPA expression-weighted receptor-engagement scores.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      if (!requireNamespace("data.table", quietly = TRUE)) {
        install.packages("data.table", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(data.table))
      
      E <- fread(file.path(
        MOL_OUT, "01_expression",
        "HPA_S1P_receptor_immune_cell_expression_long.csv"
      ))
      P <- fread(file.path(
        MOL_OUT, "02_binding",
        "S1P_curated_potency_with_weights.csv"
      ))
      MAP <- fread(file.path(MOL_CFG, "HPA_immune_cell_compartment_map.csv"))
      
      # Restrict HPA to immune cells explicitly used in the prespecified compartments.
      E <- E[immune_cell %in% unique(MAP$immune_cell)]
      E[, expr_log2 := log2(1 + pmax(expression_value, 0))]
      
      # Gene-specific 0-1 normalization across immune-cell types.
      # This preserves cell-type specificity while preventing a single highly
      # abundant receptor transcript from determining every score.
      E[, expr_gene_scaled := {
        mx <- max(expr_log2, na.rm = TRUE)
        if (is.finite(mx) && mx > 0) expr_log2 / mx else 0
      }, by = target_gene]
      
      EG <- merge(E, MAP, by = "immune_cell", allow.cartesian = TRUE)
      
      GROUP_EXPR <- EG[, .(
        n_cells = uniqueN(immune_cell),
        mean_expression = mean(expression_value, na.rm = TRUE),
        mean_expr_log2 = mean(expr_log2, na.rm = TRUE),
        mean_expr_gene_scaled = mean(expr_gene_scaled, na.rm = TRUE)
      ), by = .(target_gene, immune_compartment)]
      
      fwrite(
        GROUP_EXPR,
        file.path(MOL_OUT, "01_expression", "HPA_S1P_expression_by_immune_compartment.csv")
      )
      
      # Merge each drug-target engagement weight with each receptor's expression in
      # each immune compartment.
      X <- merge(
        P[, .(
          analysis_drug_id, molecular_ligand_id, target_gene,
          pActivity, engagement_5to10, strong_100nM, very_strong_10nM,
          source_tier
        )],
        GROUP_EXPR,
        by = "target_gene",
        allow.cartesian = TRUE
      )
      
      X[, potency_expression_component :=
          engagement_5to10 * mean_expr_gene_scaled]
      X[, binary100_expression_component :=
          strong_100nM * mean_expr_gene_scaled]
      X[, binary10_expression_component :=
          very_strong_10nM * mean_expr_gene_scaled]
      
      SCORES <- X[, .(
        score_potency_expression = sum(potency_expression_component, na.rm = TRUE),
        score_binary100_expression = sum(binary100_expression_component, na.rm = TRUE),
        score_binary10_expression = sum(binary10_expression_component, na.rm = TRUE),
        receptor_breadth_100nM = sum(strong_100nM),
        receptor_breadth_10nM = sum(very_strong_10nM)
      ), by = .(analysis_drug_id, immune_compartment)]
      
      # Standardize each score across the four drugs with equal drug weighting.
      for (v in c(
        "score_potency_expression",
        "score_binary100_expression",
        "score_binary10_expression"
      )) {
        zv <- paste0(v, "_z_drug")
        SCORES[, (zv) := {
          s <- sd(get(v), na.rm = TRUE)
          if (is.finite(s) && s > 0) (get(v) - mean(get(v), na.rm = TRUE)) / s else 0
        }, by = immune_compartment]
      }
      
      fwrite(
        X,
        file.path(MOL_OUT, "03_scores", "S1P_drug_target_expression_components.csv")
      )
      fwrite(
        SCORES,
        file.path(MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv")
      )
      
      WIDE <- dcast(
        SCORES,
        analysis_drug_id ~ immune_compartment,
        value.var = "score_potency_expression"
      )
      fwrite(
        WIDE,
        file.path(MOL_OUT, "03_scores", "S1P_potency_expression_score_matrix.csv")
      )
      
      cat("14E complete.\n")
      print(SCORES[immune_compartment %in% c(
        "B_cell", "T_cell", "NK", "Cytotoxic", "Myeloid", "Granulocyte", "Integrated"
      )])

###############################################################################
# END ORIGINAL FILE: 14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R
###############################################################################
    }, envir=.GlobalEnv),
    "14F_LINK_S1P_SCORES_TO_FAERS_JADER.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14F_LINK_S1P_SCORES_TO_FAERS_JADER.R
###############################################################################
      # ==============================================================================
      # 14F_LINK_S1P_SCORES_TO_FAERS_JADER.R
      # Merge molecular scores with final FAERS drug-specific effects and JADER
      # replication outputs.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      if (!requireNamespace("data.table", quietly = TRUE)) {
        install.packages("data.table", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(data.table))
      
      S <- fread(file.path(MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv"))
      DRUGS <- fread(file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      
      ADJ_PATH <- file.path(
        FAERS_OUT, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv"
      )
      DIS_PATH <- file.path(
        FAERS_OUT, "04_disproportionality", "all_scenarios_drug_class_disproportionality.csv"
      )
      
      if (!file.exists(ADJ_PATH)) stop("Final FAERS adjusted-model table missing: ", ADJ_PATH)
      if (!file.exists(DIS_PATH)) stop("Final FAERS disproportionality table missing: ", DIS_PATH)
      
      A <- fread(ADJ_PATH)
      D <- fread(DIS_PATH)
      
      SC <- "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
      
      FA <- A[
        scenario == SC &
        entity_type == "drug" &
        entity %in% DRUGS$analysis_drug_id &
        model_label == "core_demographic_calendar" &
        term == "exposure_x"
      ]
      
      if (!nrow(FA)) stop("No primary S1P adjusted models found.")
      
      # Keep final drug-level uncertainty.
      FA_KEEP <- FA[, .(
        analysis_drug_id = entity,
        endpoint,
        FAERS_aOR = OR,
        FAERS_aOR025 = OR025,
        FAERS_aOR975 = OR975,
        FAERS_beta = estimate,
        FAERS_SE = SE,
        FAERS_p = p_value,
        FAERS_FDR = FDR,
        FAERS_target_reports = target_reports,
        FAERS_target_event_cases = target_event_cases
      )]
      
      # If SE is absent/non-finite, reconstruct from CI.
      FA_KEEP[!is.finite(FAERS_SE) &
              is.finite(FAERS_aOR025) & is.finite(FAERS_aOR975),
              FAERS_SE := (log(FAERS_aOR975) - log(FAERS_aOR025)) / (2 * 1.96)]
      
      # Merge every immune-compartment score with every drug-specific endpoint effect.
      LINK <- merge(
        FA_KEEP,
        S,
        by = "analysis_drug_id",
        allow.cartesian = TRUE
      )
      fwrite(
        LINK,
        file.path(MOL_OUT, "03_scores", "S1P_scores_linked_to_FAERS_adjusted_effects.csv")
      )
      
      # JADER cross-database estimates are available for a subset of these drugs/endpoints.
      JPATH <- file.path(
        FAERS_OUT, "13_JADER_validation", "01_replication",
        "09_FAERS_JADER_core_replication_matched.csv"
      )
      if (file.exists(JPATH)) {
        J <- fread(JPATH)
        J <- J[
          entity_type == "drug" &
          entity %in% DRUGS$analysis_drug_id
        ]
        J[, analysis_drug_id := entity]
      
        JKEEP <- J[, .(
          analysis_drug_id, endpoint,
          JADER_ROR, JADER_ROR025, JADER_ROR975,
          JADER_aOR, JADER_aOR025, JADER_aOR975,
          JADER_adjusted_FDR
        )]
      
        LINK_J <- merge(
          LINK,
          JKEEP,
          by = c("analysis_drug_id", "endpoint"),
          all.x = TRUE
        )
        fwrite(
          LINK_J,
          file.path(MOL_OUT, "03_scores", "S1P_scores_linked_to_FAERS_and_JADER.csv")
        )
      }
      
      cat("14F complete.\n")
      cat("Linked FAERS rows:", nrow(LINK), "\n")

###############################################################################
# END ORIGINAL FILE: 14F_LINK_S1P_SCORES_TO_FAERS_JADER.R
###############################################################################
    }, envir=.GlobalEnv),
    "14G_FIT_S1P_MOLECULAR_MODELS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14G_FIT_S1P_MOLECULAR_MODELS.R
###############################################################################
      # ==============================================================================
      # 14G_FIT_S1P_MOLECULAR_MODELS.R
      #
      # A) Drug-level weighted regression + exact label permutation (primary molecular
      #    inferential layer because the molecular exposure exists at drug level).
      # B) TKI-like report-level FAERS score models (supportive sensitivity analysis).
      # C) Leave-one-drug-out report-level sensitivity.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      
      pkgs <- c("data.table", "brglm2")
      for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
          install.packages(p, repos = "https://cloud.r-project.org")
        }
      }
      suppressPackageStartupMessages(library(data.table))
      
      LINK <- fread(file.path(
        MOL_OUT, "03_scores", "S1P_scores_linked_to_FAERS_adjusted_effects.csv"
      ))
      SPEC <- fread(file.path(MOL_CFG, "S1P_prespecified_molecular_models.csv"))
      DRUGS <- fread(file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      SCORES <- fread(file.path(
        MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv"
      ))
      
      # ------------------------------------------------------------------------------
      # Exact permutations for n <= 4 drug labels
      # ------------------------------------------------------------------------------
      permute_vector <- function(x) {
        if (length(x) == 1L) return(matrix(x, nrow = 1L))
        out <- lapply(seq_along(x), function(i) {
          rest <- permute_vector(x[-i])
          cbind(x[i], rest)
        })
        do.call(rbind, out)
      }
      
      fit_drug_level <- function(ep_id, comp_id, score_name) {
        x <- LINK[
          endpoint == ep_id &
          immune_compartment == comp_id,
          .(
            analysis_drug_id,
            FAERS_aOR, FAERS_aOR025, FAERS_aOR975,
            FAERS_beta, FAERS_SE,
            score = get(score_name)
          )
        ]
        x <- unique(x, by = "analysis_drug_id")
        x <- x[
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0 &
          is.finite(score)
        ]
        x[, logOR := log(FAERS_aOR)]
      
        if (nrow(x) < 3L || uniqueN(x$score) < 2L) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            n_drugs = nrow(x),
            slope_per_1SD = NA_real_,
            slope_SE = NA_real_,
            p_wls = NA_real_,
            spearman_rho = NA_real_,
            exact_permutation_p = NA_real_,
            permutation_count = ifelse(nrow(x) > 0, factorial(nrow(x)), NA_real_)
          ))
        }
      
        s_sd <- sd(x$score)
        x[, score_z := (score - mean(score)) / s_sd]
        fit <- lm(logOR ~ score_z, data = x, weights = 1 / (FAERS_SE^2))
        sm <- summary(fit)$coefficients
      
        rho_obs <- suppressWarnings(cor(x$score, x$logOR, method = "spearman"))
        PM <- permute_vector(x$score)
        rperm <- apply(PM, 1, function(ps) {
          suppressWarnings(cor(ps, x$logOR, method = "spearman"))
        })
        pperm <- mean(abs(rperm) >= abs(rho_obs) - 1e-12, na.rm = TRUE)
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          score_name = score_name,
          n_drugs = nrow(x),
          drugs = paste(x$analysis_drug_id, collapse = ";"),
          slope_per_1SD = sm["score_z", "Estimate"],
          slope_SE = sm["score_z", "Std. Error"],
          p_wls = sm["score_z", "Pr(>|t|)"],
          spearman_rho = rho_obs,
          exact_permutation_p = pperm,
          permutation_count = nrow(PM),
          permutation_min_p_resolution = 1 / nrow(PM)
        )
      }
      
      DRUG_MODELS <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        fit_drug_level(
          SPEC$endpoint[i],
          SPEC$immune_compartment[i],
          SPEC$score_name[i]
        )
      }), fill = TRUE)
      DRUG_MODELS[, FDR_wls := p.adjust(p_wls, method = "BH")]
      DRUG_MODELS[, FDR_permutation := p.adjust(exact_permutation_p, method = "BH")]
      
      fwrite(
        DRUG_MODELS,
        file.path(MOL_OUT, "04_models", "S1P_prespecified_drug_level_molecular_models.csv")
      )
      
      # ------------------------------------------------------------------------------
      # TKI-like report-level score models
      # ------------------------------------------------------------------------------
      COHORT_PATH <- file.path(
        FAERS_OUT, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.rds"
      )
      if (!file.exists(COHORT_PATH)) stop("FAERS cohort RDS missing: ", COHORT_PATH)
      
      C <- readRDS(COHORT_PATH)
      setDT(C)
      
      S1P_IDS <- DRUGS$analysis_drug_id
      P <- C[
        ROLE_COD == "PS" &
        single_DMT_PS_SS == TRUE &
        ms_evidence_primary == TRUE &
        include_primary == TRUE &
        report_year >= 2012 &
        drug_id %in% S1P_IDS
      ]
      P <- unique(P, by = "PRIMARYID")
      
      fit_report_level <- function(ep_id, comp_id, score_name, omit_drug = NA_character_) {
        d <- copy(P)
        if (!is.na(omit_drug)) d <- d[drug_id != omit_drug]
      
        s <- SCORES[
          immune_compartment == comp_id,
          .(
            drug_id = analysis_drug_id,
            score_raw = get(score_name)
          )
        ]
        s <- unique(s, by = "drug_id")
      
        # Equal-drug standardization, then map to reports. This avoids defining the
        # molecular SD by spontaneous-report market share.
        ss <- sd(s$score_raw, na.rm = TRUE)
        if (!is.finite(ss) || ss <= 0) return(NULL)
        s[, score_z := (score_raw - mean(score_raw, na.rm = TRUE)) / ss]
      
        d <- merge(d, s, by = "drug_id", all.x = TRUE)
        d <- d[is.finite(score_z)]
        if (!ep_id %in% names(d)) return(NULL)
      
        d[, outcome_y := as.integer(get(ep_id))]
      
        n_events <- sum(d$outcome_y, na.rm = TRUE)
        if (n_events < 5L || uniqueN(d$score_z) < 2L) return(NULL)
      
        # Match the reduced demographic/calendar adjustment used by the main FAERS
        # pipeline for lower-event endpoints.
        d[, age_group_m := factor(age_group)]
        d[, SEX_m := factor(SEX)]
        d[, report_period_m := factor(report_period)]
      
        covars <- c("age_group_m", "SEX_m", "report_period_m")
        covars <- covars[vapply(covars, function(v) {
          uniqueN(d[[v]][!is.na(d[[v]])]) >= 2L
        }, logical(1))]
      
        f <- as.formula(
          paste("outcome_y ~ score_z",
                if (length(covars)) paste("+", paste(covars, collapse = " + ")) else "")
        )
      
        warns <- character()
        use_br <- n_events < 100L
      
        fit <- withCallingHandlers(
          tryCatch({
            if (use_br) {
              glm(
                f, family = binomial(), data = d,
                method = brglm2::brglmFit, type = "AS_mean"
              )
            } else {
              glm(f, family = binomial(), data = d, control = glm.control(maxit = 100))
            }
          }, error = function(e) e),
          warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
      
        if (inherits(fit, "error")) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            omitted_drug = omit_drug,
            n_reports = nrow(d),
            events = n_events,
            method = ifelse(use_br, "brglm2", "glm"),
            OR_per_1_drugSD = NA_real_,
            OR025 = NA_real_,
            OR975 = NA_real_,
            p_value = NA_real_,
            error = conditionMessage(fit),
            warnings = paste(unique(warns), collapse = " | ")
          ))
        }
      
        co <- summary(fit)$coefficients
        if (!"score_z" %in% rownames(co)) return(NULL)
      
        b <- co["score_z", "Estimate"]
        se <- co["score_z", "Std. Error"]
        pv <- co["score_z", grep("^Pr\\(", colnames(co), value = TRUE)[1]]
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          score_name = score_name,
          omitted_drug = omit_drug,
          n_reports = nrow(d),
          n_unique_drugs = uniqueN(d$drug_id),
          events = n_events,
          method = ifelse(use_br, "brglm2", "glm"),
          OR_per_1_drugSD = exp(b),
          OR025 = exp(b - 1.96 * se),
          OR975 = exp(b + 1.96 * se),
          p_value = pv,
          error = NA_character_,
          warnings = paste(unique(warns), collapse = " | ")
        )
      }
      
      REPORT_MAIN <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        fit_report_level(
          SPEC$endpoint[i],
          SPEC$immune_compartment[i],
          SPEC$score_name[i],
          NA_character_
        )
      }), fill = TRUE)
      REPORT_MAIN[, FDR := p.adjust(p_value, method = "BH")]
      
      fwrite(
        REPORT_MAIN,
        file.path(MOL_OUT, "04_models", "S1P_prespecified_report_level_score_models.csv")
      )
      
      # Leave-one-drug-out sensitivity.
      LOO <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        rbindlist(lapply(S1P_IDS, function(dd) {
          fit_report_level(
            SPEC$endpoint[i],
            SPEC$immune_compartment[i],
            SPEC$score_name[i],
            dd
          )
        }), fill = TRUE)
      }), fill = TRUE)
      
      fwrite(
        LOO,
        file.path(MOL_OUT, "04_models", "S1P_report_level_leave_one_drug_out.csv")
      )
      
      cat("14G complete.\n")
      cat("\nDrug-level models:\n")
      print(DRUG_MODELS)
      cat("\nReport-level molecular-score models:\n")
      print(REPORT_MAIN)

###############################################################################
# END ORIGINAL FILE: 14G_FIT_S1P_MOLECULAR_MODELS.R
###############################################################################
    }, envir=.GlobalEnv),
    "14H_MOLECULAR_FIGURE_PANES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14H_MOLECULAR_FIGURE_PANES.R
###############################################################################
      # ==============================================================================
      # 14H_MOLECULAR_FIGURE_PANES.R
      # Publication-oriented individual molecular-model panes, without panel letters.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      
      pkgs <- c("data.table", "ggplot2")
      for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
          install.packages(p, repos = "https://cloud.r-project.org")
        }
      }
      suppressPackageStartupMessages({
        library(data.table)
        library(ggplot2)
      })
      
      FIGDIR <- file.path(MOL_OUT, "05_figures")
      dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)
      
      P <- fread(file.path(MOL_OUT, "02_binding", "S1P_curated_potency_with_weights.csv"))
      E <- fread(file.path(MOL_OUT, "01_expression", "HPA_S1P_expression_by_immune_compartment.csv"))
      S <- fread(file.path(MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv"))
      M <- fread(file.path(MOL_OUT, "04_models", "S1P_prespecified_report_level_score_models.csv"))
      
      drug_order <- c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD")
      target_order <- c("S1PR1", "S1PR3", "S1PR4", "S1PR5")
      comp_order <- c("B_cell", "T_cell", "NK", "Cytotoxic", "Myeloid", "Granulocyte", "Integrated")
      
      # Pane 1: target potency
      P[, analysis_drug_id := factor(analysis_drug_id, levels = rev(drug_order))]
      P[, target_gene := factor(target_gene, levels = target_order)]
      
      p1 <- ggplot(P, aes(x = target_gene, y = analysis_drug_id, fill = pActivity)) +
        geom_tile() +
        geom_text(aes(label = ifelse(right_censored_gt,
                                     paste0("<", sprintf("%.1f", pActivity)),
                                     sprintf("%.1f", pActivity))),
                  size = 3.2) +
        scale_fill_gradient(low = "white", high = "#3C5488") +
        labs(x = NULL, y = NULL, fill = "pActivity") +
        theme_classic(base_size = 11) +
        theme(axis.ticks = element_blank())
      
      ggsave(file.path(FIGDIR, "Pane_S1P_receptor_potency.pdf"), p1, width = 5.8, height = 3.5)
      ggsave(file.path(FIGDIR, "Pane_S1P_receptor_potency.tiff"), p1, width = 5.8, height = 3.5, dpi = 600, compression = "lzw")
      
      # Pane 2: HPA receptor expression across prespecified immune compartments
      E <- E[immune_compartment %in% comp_order]
      E[, target_gene := factor(target_gene, levels = target_order)]
      E[, immune_compartment := factor(immune_compartment, levels = rev(comp_order))]
      
      p2 <- ggplot(E, aes(x = target_gene, y = immune_compartment, fill = mean_expr_log2)) +
        geom_tile() +
        labs(x = NULL, y = NULL, fill = "mean log2(1+expression)") +
        scale_fill_gradient(low = "white", high = "#00A087") +
        theme_classic(base_size = 11) +
        theme(axis.ticks = element_blank())
      
      ggsave(file.path(FIGDIR, "Pane_HPA_S1PR_immune_expression.pdf"), p2, width = 5.8, height = 4.3)
      ggsave(file.path(FIGDIR, "Pane_HPA_S1PR_immune_expression.tiff"), p2, width = 5.8, height = 4.3, dpi = 600, compression = "lzw")
      
      # Pane 3: expression-weighted molecular score
      S <- S[immune_compartment %in% comp_order]
      S[, analysis_drug_id := factor(analysis_drug_id, levels = rev(drug_order))]
      S[, immune_compartment := factor(immune_compartment, levels = comp_order)]
      
      p3 <- ggplot(S, aes(x = immune_compartment, y = analysis_drug_id,
                          fill = score_potency_expression)) +
        geom_tile() +
        labs(x = NULL, y = NULL, fill = "weighted score") +
        scale_fill_gradient(low = "white", high = "#E64B35") +
        theme_classic(base_size = 11) +
        theme(
          axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 35, hjust = 1)
        )
      
      ggsave(file.path(FIGDIR, "Pane_S1P_expression_weighted_scores.pdf"), p3, width = 7.2, height = 3.5)
      ggsave(file.path(FIGDIR, "Pane_S1P_expression_weighted_scores.tiff"), p3, width = 7.2, height = 3.5, dpi = 600, compression = "lzw")
      
      # Pane 4: report-level molecular score associations
      M <- M[
        is.finite(OR_per_1_drugSD) & OR_per_1_drugSD > 0 &
        is.finite(OR025) & OR025 > 0 &
        is.finite(OR975) & OR975 > 0
      ]
      M[, label := gsub("_", " ", endpoint)]
      M[, label := factor(label, levels = rev(label))]
      
      p4 <- ggplot(M, aes(x = OR_per_1_drugSD, y = label)) +
        geom_vline(xintercept = 1, linewidth = 0.4) +
        geom_errorbar(
          aes(xmin = OR025, xmax = OR975),
          width = 0.15,
          orientation = "y"
        ) +
        geom_point(size = 2.4) +
        scale_x_log10() +
        labs(x = "OR per 1 drug-level SD of molecular score", y = NULL) +
        theme_classic(base_size = 11)
      
      ggsave(file.path(FIGDIR, "Pane_S1P_molecular_score_forest.pdf"), p4, width = 6.5, height = 4.3)
      ggsave(file.path(FIGDIR, "Pane_S1P_molecular_score_forest.tiff"), p4, width = 6.5, height = 4.3, dpi = 600, compression = "lzw")
      
      cat("14H complete.\n")
      cat("Figure panes:", FIGDIR, "\n")

###############################################################################
# END ORIGINAL FILE: 14H_MOLECULAR_FIGURE_PANES.R
###############################################################################
    }, envir=.GlobalEnv),
    "14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R
###############################################################################
      # ==============================================================================
      # 14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R
      #
      # Final robustness layer for the S1P molecular model:
      #   1) alternative score definitions
      #   2) exact weighted-slope permutation inference
      #   3) receptor-ablation / receptor-only analyses
      #   4) ChEMBL-hybrid potency sensitivity
      #   5) QC + targeted repair of non-converged report-level leave-one-drug-out fits
      #   6) publication-oriented robustness panes
      #
      # IMPORTANT:
      # - No FAERS/JADER endpoint definitions or completed primary analyses are changed.
      # - Molecular score definitions remain outcome-blind.
      # - Drug-level inference is primary for the molecular layer because the
      #   molecular exposure has only four unique S1P-drug values.
      # - Report-level models are supportive sensitivity analyses.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      FAERS_OUT <- file.path(
        PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3"
      )
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      MOL_CFG <- file.path(PROJECT_ROOT, "config", "molecular")
      ROB_OUT <- file.path(MOL_OUT, "06_robustness")
      FIG_OUT <- file.path(ROB_OUT, "figures")
      
      dir.create(ROB_OUT, recursive = TRUE, showWarnings = FALSE)
      dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
      
      pkgs <- c("data.table", "ggplot2", "brglm2")
      for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
          install.packages(p, repos = "https://cloud.r-project.org")
        }
      }
      suppressPackageStartupMessages({
        library(data.table)
        library(ggplot2)
      })
      
      required <- c(
        file.path(MOL_CFG, "S1P_prespecified_molecular_models.csv"),
        file.path(MOL_CFG, "S1P_drug_dictionary.csv"),
        file.path(MOL_OUT, "01_expression",
                  "HPA_S1P_expression_by_immune_compartment.csv"),
        file.path(MOL_OUT, "03_scores",
                  "S1P_expression_weighted_scores.csv"),
        file.path(MOL_OUT, "03_scores",
                  "S1P_drug_target_expression_components.csv"),
        file.path(MOL_OUT, "03_scores",
                  "S1P_scores_linked_to_FAERS_adjusted_effects.csv"),
        file.path(MOL_OUT, "04_models",
                  "S1P_report_level_leave_one_drug_out.csv"),
        file.path(MOL_OUT, "00_qc",
                  "04_curated_vs_ChEMBL_potency_QC.csv")
      )
      missing <- required[!file.exists(required)]
      if (length(missing)) {
        stop("Missing required file(s):\n  ", paste(missing, collapse = "\n  "))
      }
      
      SPEC <- fread(file.path(MOL_CFG, "S1P_prespecified_molecular_models.csv"))
      DRUGS <- fread(file.path(MOL_CFG, "S1P_drug_dictionary.csv"))
      SCORES <- fread(file.path(
        MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv"
      ))
      COMP <- fread(file.path(
        MOL_OUT, "03_scores", "S1P_drug_target_expression_components.csv"
      ))
      LINK <- fread(file.path(
        MOL_OUT, "03_scores", "S1P_scores_linked_to_FAERS_adjusted_effects.csv"
      ))
      HPA_GROUP <- fread(file.path(
        MOL_OUT, "01_expression", "HPA_S1P_expression_by_immune_compartment.csv"
      ))
      CHEM_QC <- fread(file.path(
        MOL_OUT, "00_qc", "04_curated_vs_ChEMBL_potency_QC.csv"
      ))
      LOO_OLD <- fread(file.path(
        MOL_OUT, "04_models", "S1P_report_level_leave_one_drug_out.csv"
      ))
      
      TARGETS <- c("S1PR1", "S1PR3", "S1PR4", "S1PR5")
      S1P_IDS <- DRUGS$analysis_drug_id
      
      log_ms <- function(...) {
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
      }
      
      # ==============================================================================
      # Utility functions
      # ==============================================================================
      
      permute_vector <- function(x) {
        x <- as.numeric(x)
        if (length(x) == 1L) return(matrix(x, nrow = 1L))
        out <- lapply(seq_along(x), function(i) {
          rest <- permute_vector(x[-i])
          cbind(x[i], rest)
        })
        do.call(rbind, out)
      }
      
      weighted_slope_stat <- function(score, logOR, SE) {
        keep <- is.finite(score) & is.finite(logOR) & is.finite(SE) & SE > 0
        score <- score[keep]
        logOR <- logOR[keep]
        SE <- SE[keep]
      
        if (length(score) < 3L || length(unique(score)) < 2L) {
          return(list(
            n = length(score),
            slope = NA_real_,
            slope_SE = NA_real_,
            p_asymptotic = NA_real_
          ))
        }
      
        s <- sd(score)
        if (!is.finite(s) || s <= 0) {
          return(list(
            n = length(score),
            slope = NA_real_,
            slope_SE = NA_real_,
            p_asymptotic = NA_real_
          ))
        }
      
        z <- (score - mean(score)) / s
        fit <- lm(logOR ~ z, weights = 1 / (SE^2))
        co <- summary(fit)$coefficients
      
        list(
          n = length(score),
          slope = unname(co["z", "Estimate"]),
          slope_SE = unname(co["z", "Std. Error"]),
          p_asymptotic = unname(co["z", "Pr(>|t|)"])
        )
      }
      
      exact_permutation_stats <- function(score, logOR, SE) {
        keep <- is.finite(score) & is.finite(logOR) & is.finite(SE) & SE > 0
        score <- score[keep]
        logOR <- logOR[keep]
        SE <- SE[keep]
      
        if (length(score) < 3L || length(unique(score)) < 2L) {
          return(list(
            spearman_rho = NA_real_,
            exact_spearman_p_two_sided = NA_real_,
            exact_spearman_p_positive = NA_real_,
            exact_weighted_slope_p_two_sided = NA_real_,
            exact_weighted_slope_p_positive = NA_real_,
            permutation_count = ifelse(length(score) > 0, factorial(length(score)), NA),
            unique_score_values = length(unique(score))
          ))
        }
      
        obs_rho <- suppressWarnings(cor(score, logOR, method = "spearman"))
        obs_slope <- weighted_slope_stat(score, logOR, SE)$slope
      
        PM <- permute_vector(score)
      
        rhos <- apply(PM, 1, function(ps) {
          suppressWarnings(cor(ps, logOR, method = "spearman"))
        })
      
        slopes <- apply(PM, 1, function(ps) {
          weighted_slope_stat(ps, logOR, SE)$slope
        })
      
        tol <- 1e-12
      
        list(
          spearman_rho = obs_rho,
          exact_spearman_p_two_sided =
            mean(abs(rhos) >= abs(obs_rho) - tol, na.rm = TRUE),
          exact_spearman_p_positive =
            mean(rhos >= obs_rho - tol, na.rm = TRUE),
          exact_weighted_slope_p_two_sided =
            mean(abs(slopes) >= abs(obs_slope) - tol, na.rm = TRUE),
          exact_weighted_slope_p_positive =
            mean(slopes >= obs_slope - tol, na.rm = TRUE),
          permutation_count = nrow(PM),
          unique_score_values = length(unique(score))
        )
      }
      
      fit_drug_level_score <- function(ep_id, comp_id, score_col, score_family,
                                       source_dt = LINK) {
        x <- source_dt[
          endpoint == ep_id &
          immune_compartment == comp_id,
          .(
            analysis_drug_id,
            FAERS_aOR,
            FAERS_aOR025,
            FAERS_aOR975,
            FAERS_SE,
            score = get(score_col)
          )
        ]
        x <- unique(x, by = "analysis_drug_id")
        x <- x[
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0 &
          is.finite(score)
        ]
        x[, logOR := log(FAERS_aOR)]
      
        W <- weighted_slope_stat(x$score, x$logOR, x$FAERS_SE)
        P <- exact_permutation_stats(x$score, x$logOR, x$FAERS_SE)
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          score_family = score_family,
          score_column = score_col,
          n_drugs = W$n,
          drugs = paste(x$analysis_drug_id, collapse = ";"),
          unique_score_values = P$unique_score_values,
          slope_logOR_per_1_drugSD = W$slope,
          slope_SE = W$slope_SE,
          OR_multiplicative_per_1_drugSD =
            ifelse(is.finite(W$slope), exp(W$slope), NA_real_),
          p_WLS_asymptotic = W$p_asymptotic,
          spearman_rho = P$spearman_rho,
          exact_spearman_p_two_sided = P$exact_spearman_p_two_sided,
          exact_spearman_p_positive = P$exact_spearman_p_positive,
          exact_weighted_slope_p_two_sided =
            P$exact_weighted_slope_p_two_sided,
          exact_weighted_slope_p_positive =
            P$exact_weighted_slope_p_positive,
          permutation_count = P$permutation_count,
          minimum_nominal_permutation_resolution =
            ifelse(is.finite(P$permutation_count) && P$permutation_count > 0,
                   1 / P$permutation_count, NA_real_)
        )
      }
      
      # ==============================================================================
      # 1. Alternative score definitions
      # ==============================================================================
      
      log_ms("Testing alternative outcome-blind molecular score definitions...")
      
      SCORE_FAMILIES <- data.table(
        score_family = c(
          "continuous_potency_expression",
          "binary_100nM_expression",
          "binary_10nM_expression"
        ),
        score_column = c(
          "score_potency_expression",
          "score_binary100_expression",
          "score_binary10_expression"
        )
      )
      
      ALT <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        rbindlist(lapply(seq_len(nrow(SCORE_FAMILIES)), function(j) {
          fit_drug_level_score(
            SPEC$endpoint[i],
            SPEC$immune_compartment[i],
            SCORE_FAMILIES$score_column[j],
            SCORE_FAMILIES$score_family[j]
          )
        }), fill = TRUE)
      }), fill = TRUE)
      
      ALT[, FDR_WLS_within_score_family :=
            p.adjust(p_WLS_asymptotic, method = "BH"),
          by = score_family]
      ALT[, FDR_exact_weighted_slope_two_sided_within_score_family :=
            p.adjust(exact_weighted_slope_p_two_sided, method = "BH"),
          by = score_family]
      
      fwrite(
        ALT,
        file.path(ROB_OUT, "01_alternative_score_definition_drug_level_models.csv")
      )
      
      # Explicit QC for ties / non-identifiability.
      ALT_QC <- ALT[, .(
        endpoint,
        immune_compartment,
        score_family,
        n_drugs,
        unique_score_values,
        estimable = is.finite(slope_logOR_per_1_drugSD),
        reason = fifelse(
          !is.finite(slope_logOR_per_1_drugSD) & unique_score_values <= 1,
          "No between-drug score variation among estimable endpoint drugs",
          fifelse(
            !is.finite(slope_logOR_per_1_drugSD),
            "Not estimable",
            "Estimable"
          )
        )
      )]
      fwrite(
        ALT_QC,
        file.path(ROB_OUT, "01b_alternative_score_estimability_QC.csv")
      )
      
      # ==============================================================================
      # 2. Receptor-ablation and receptor-only analyses
      # ==============================================================================
      
      log_ms("Running receptor-ablation and receptor-only analyses...")
      
      make_variant_scores <- function(comp_id) {
        X <- COMP[immune_compartment == comp_id]
      
        variants <- list(FULL = TARGETS)
        for (r in TARGETS) {
          variants[[paste0("EXCLUDE_", r)]] <- setdiff(TARGETS, r)
        }
        for (r in TARGETS) {
          variants[[paste0("ONLY_", r)]] <- r
        }
      
        rbindlist(lapply(names(variants), function(v) {
          use_targets <- variants[[v]]
          sc <- X[target_gene %in% use_targets, .(
            score = sum(potency_expression_component, na.rm = TRUE)
          ), by = analysis_drug_id]
      
          sc[, `:=`(
            variant = v,
            included_receptors = paste(use_targets, collapse = ";"),
            n_included_receptors = length(use_targets),
            immune_compartment = comp_id
          )]
          sc
        }), fill = TRUE)
      }
      
      needed_compartments <- unique(SPEC$immune_compartment)
      VARIANT_SCORES <- rbindlist(
        lapply(needed_compartments, make_variant_scores),
        fill = TRUE
      )
      
      FULL_SCORES <- VARIANT_SCORES[variant == "FULL", .(
        analysis_drug_id,
        immune_compartment,
        full_score = score
      )]
      
      VARIANT_SCORES <- merge(
        VARIANT_SCORES,
        FULL_SCORES,
        by = c("analysis_drug_id", "immune_compartment"),
        all.x = TRUE
      )
      
      VARIANT_QC <- VARIANT_SCORES[, {
        ok <- is.finite(score) & is.finite(full_score)
        rr <- if (sum(ok) >= 3L &&
                  uniqueN(score[ok]) >= 2L &&
                  uniqueN(full_score[ok]) >= 2L) {
          suppressWarnings(cor(score[ok], full_score[ok], method = "spearman"))
        } else {
          NA_real_
        }
      
        ord_full <- analysis_drug_id[order(full_score, decreasing = TRUE)]
        ord_test <- analysis_drug_id[order(score, decreasing = TRUE)]
      
        .(
          score_rho_vs_full = rr,
          ranking_identical_to_full = identical(ord_full, ord_test),
          score_range = max(score, na.rm = TRUE) - min(score, na.rm = TRUE)
        )
      }, by = .(
        immune_compartment, variant, included_receptors, n_included_receptors
      )]
      
      fwrite(
        VARIANT_SCORES,
        file.path(ROB_OUT, "02_receptor_ablation_drug_scores.csv")
      )
      fwrite(
        VARIANT_QC,
        file.path(ROB_OUT, "02b_receptor_ablation_score_QC.csv")
      )
      
      fit_variant <- function(ep_id, comp_id, variant_id) {
        eff <- LINK[
          endpoint == ep_id &
          immune_compartment == comp_id,
          .(
            analysis_drug_id,
            FAERS_aOR,
            FAERS_aOR025,
            FAERS_aOR975,
            FAERS_SE
          )
        ]
        eff <- unique(eff, by = "analysis_drug_id")
      
        sc <- VARIANT_SCORES[
          immune_compartment == comp_id &
          variant == variant_id,
          .(
            analysis_drug_id,
            score,
            included_receptors,
            n_included_receptors
          )
        ]
      
        x <- merge(eff, sc, by = "analysis_drug_id")
        x <- x[
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0 &
          is.finite(score)
        ]
        x[, logOR := log(FAERS_aOR)]
      
        W <- weighted_slope_stat(x$score, x$logOR, x$FAERS_SE)
        P <- exact_permutation_stats(x$score, x$logOR, x$FAERS_SE)
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          variant = variant_id,
          included_receptors =
            if (nrow(x)) unique(x$included_receptors)[1] else NA_character_,
          n_included_receptors =
            if (nrow(x)) unique(x$n_included_receptors)[1] else NA_integer_,
          n_drugs = W$n,
          unique_score_values = P$unique_score_values,
          slope_logOR_per_1_drugSD = W$slope,
          OR_multiplicative_per_1_drugSD =
            ifelse(is.finite(W$slope), exp(W$slope), NA_real_),
          p_WLS_asymptotic = W$p_asymptotic,
          spearman_rho = P$spearman_rho,
          exact_weighted_slope_p_two_sided =
            P$exact_weighted_slope_p_two_sided,
          exact_weighted_slope_p_positive =
            P$exact_weighted_slope_p_positive,
          permutation_count = P$permutation_count
        )
      }
      
      variants_all <- unique(VARIANT_SCORES$variant)
      
      ABL <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        rbindlist(lapply(variants_all, function(v) {
          fit_variant(
            SPEC$endpoint[i],
            SPEC$immune_compartment[i],
            v
          )
        }), fill = TRUE)
      }), fill = TRUE)
      
      FULL_REF <- ABL[variant == "FULL", .(
        endpoint,
        immune_compartment,
        full_slope = slope_logOR_per_1_drugSD,
        full_rho = spearman_rho
      )]
      
      ABL <- merge(
        ABL,
        FULL_REF,
        by = c("endpoint", "immune_compartment"),
        all.x = TRUE
      )
      ABL[, slope_ratio_to_full :=
            slope_logOR_per_1_drugSD / full_slope]
      ABL[, delta_rho_from_full := spearman_rho - full_rho]
      
      fwrite(
        ABL,
        file.path(ROB_OUT, "03_receptor_ablation_drug_level_models.csv")
      )
      
      # ==============================================================================
      # 3. ChEMBL-hybrid potency sensitivity
      # ==============================================================================
      
      log_ms("Building ChEMBL-hybrid full-receptor sensitivity scores...")
      
      CHEM <- copy(CHEM_QC)
      CHEM[, chembl_available :=
             is.finite(median_pChEMBL)]
      
      CHEM[, sensitivity_pActivity :=
             fifelse(chembl_available, median_pChEMBL, pActivity)]
      CHEM[, sensitivity_source :=
             fifelse(chembl_available, "ChEMBL_median_pChEMBL", "curated_fill_missing_ChEMBL")]
      
      CHEM[, sensitivity_engagement :=
             pmin(1, pmax(0, (sensitivity_pActivity - 5) / 5))]
      
      CHEM_COVERAGE <- CHEM[, .(
        n_drug_target_pairs = .N,
        n_ChEMBL_pairs = sum(chembl_available),
        n_curated_fill_pairs = sum(!chembl_available),
        ChEMBL_coverage_pct = 100 * mean(chembl_available)
      )]
      
      fwrite(
        CHEM_COVERAGE,
        file.path(ROB_OUT, "04_ChEMBL_hybrid_coverage_QC.csv")
      )
      fwrite(
        CHEM[, .(
          analysis_drug_id,
          target_gene,
          curated_pActivity = pActivity,
          median_pChEMBL,
          chembl_available,
          sensitivity_pActivity,
          sensitivity_source,
          sensitivity_engagement
        )],
        file.path(ROB_OUT, "04b_ChEMBL_hybrid_pair_weights.csv")
      )
      
      CHEM_COMPONENT <- merge(
        CHEM[, .(
          analysis_drug_id,
          target_gene,
          sensitivity_pActivity,
          sensitivity_source,
          sensitivity_engagement
        )],
        HPA_GROUP[, .(
          target_gene,
          immune_compartment,
          mean_expr_gene_scaled
        )],
        by = "target_gene",
        allow.cartesian = TRUE
      )
      
      CHEM_COMPONENT[, sensitivity_component :=
                       sensitivity_engagement * mean_expr_gene_scaled]
      
      CHEM_SCORES <- CHEM_COMPONENT[, .(
        score_ChEMBL_hybrid = sum(sensitivity_component, na.rm = TRUE),
        n_ChEMBL_target_pairs = sum(sensitivity_source == "ChEMBL_median_pChEMBL"),
        n_curated_fill_target_pairs =
          sum(sensitivity_source == "curated_fill_missing_ChEMBL")
      ), by = .(analysis_drug_id, immune_compartment)]
      
      CURATED_SCORE <- SCORES[, .(
        analysis_drug_id,
        immune_compartment,
        score_curated = score_potency_expression
      )]
      
      CHEM_SCORES <- merge(
        CHEM_SCORES,
        CURATED_SCORE,
        by = c("analysis_drug_id", "immune_compartment"),
        all.x = TRUE
      )
      
      CHEM_SCORE_QC <- CHEM_SCORES[, .(
        rho_curated_vs_ChEMBL_hybrid = suppressWarnings(
          cor(score_curated, score_ChEMBL_hybrid, method = "spearman")
        ),
        pearson_curated_vs_ChEMBL_hybrid = suppressWarnings(
          cor(score_curated, score_ChEMBL_hybrid, method = "pearson")
        )
      ), by = immune_compartment]
      
      fwrite(
        CHEM_SCORES,
        file.path(ROB_OUT, "05_ChEMBL_hybrid_expression_weighted_scores.csv")
      )
      fwrite(
        CHEM_SCORE_QC,
        file.path(ROB_OUT, "05b_ChEMBL_hybrid_score_agreement_QC.csv")
      )
      
      LINK_CHEM <- merge(
        LINK,
        CHEM_SCORES[, .(
          analysis_drug_id,
          immune_compartment,
          score_ChEMBL_hybrid
        )],
        by = c("analysis_drug_id", "immune_compartment"),
        all.x = TRUE
      )
      
      CHEM_MODELS <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        fit_drug_level_score(
          SPEC$endpoint[i],
          SPEC$immune_compartment[i],
          "score_ChEMBL_hybrid",
          "ChEMBL_hybrid_full_receptor_panel",
          source_dt = LINK_CHEM
        )
      }), fill = TRUE)
      
      CHEM_MODELS[, FDR_WLS :=
                    p.adjust(p_WLS_asymptotic, method = "BH")]
      CHEM_MODELS[, FDR_exact_weighted_slope_two_sided :=
                    p.adjust(exact_weighted_slope_p_two_sided, method = "BH")]
      
      fwrite(
        CHEM_MODELS,
        file.path(ROB_OUT, "06_ChEMBL_hybrid_drug_level_models.csv")
      )
      
      # Also identify the pure-ChEMBL complete receptor subset for transparency.
      COMPLETE_TARGETS <- CHEM[
        , .(n_drugs_with_ChEMBL = sum(chembl_available)),
        by = target_gene
      ][n_drugs_with_ChEMBL == length(S1P_IDS), target_gene]
      
      fwrite(
        data.table(
          target_gene = TARGETS,
          complete_ChEMBL_across_all_4_drugs = TARGETS %in% COMPLETE_TARGETS
        ),
        file.path(ROB_OUT, "06b_pure_ChEMBL_complete_receptor_QC.csv")
      )
      
      # ==============================================================================
      # 4. Existing leave-one-drug-out QC and targeted repair
      # ==============================================================================
      
      log_ms("Auditing existing report-level leave-one-drug-out fits...")
      
      LOO_OLD[, bad_fit :=
        !is.finite(OR_per_1_drugSD) |
        !is.finite(OR025) |
        !is.finite(OR975) |
        OR_per_1_drugSD <= 0 |
        OR025 <= 0 |
        OR975 <= 0 |
        grepl("did not converge|numerically 0 or 1", warnings, ignore.case = TRUE)
      ]
      
      LOO_QC <- LOO_OLD[, .(
        n_leave_one_out_fits = .N,
        n_finite_clean = sum(!bad_fit),
        n_problematic = sum(bad_fit)
      ), by = endpoint]
      
      fwrite(
        LOO_QC,
        file.path(ROB_OUT, "07_existing_leave_one_drug_out_QC.csv")
      )
      
      BAD <- LOO_OLD[bad_fit == TRUE]
      
      LOO_PATCHED <- copy(LOO_OLD)
      LOO_PATCHED[, repaired_in_14I := FALSE]
      LOO_PATCHED[, repair_method := NA_character_]
      
      if (nrow(BAD)) {
        log_ms("Problematic LOO fits detected:", nrow(BAD),
               "- attempting targeted Jeffreys/bias-reduced repair.")
      
        COHORT_PATH <- file.path(
          FAERS_OUT, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.rds"
        )
      
        if (!file.exists(COHORT_PATH)) {
          warning(
            "Cannot repair LOO fits because cohort RDS is unavailable: ",
            COHORT_PATH
          )
        } else {
          C <- readRDS(COHORT_PATH)
          setDT(C)
      
          PCOHORT <- C[
            ROLE_COD == "PS" &
            single_DMT_PS_SS == TRUE &
            ms_evidence_primary == TRUE &
            include_primary == TRUE &
            report_year >= 2012 &
            drug_id %in% S1P_IDS
          ]
          PCOHORT <- unique(PCOHORT, by = "PRIMARYID")
      
          refit_bad_loo <- function(ep_id, comp_id, score_name, omit_id) {
            d <- copy(PCOHORT)[drug_id != omit_id]
      
            s <- SCORES[
              immune_compartment == comp_id,
              .(
                drug_id = analysis_drug_id,
                score_raw = get(score_name)
              )
            ]
            s <- unique(s, by = "drug_id")
      
            # Match 14G: equal-drug standardization is defined from all four drugs,
            # then the omitted drug is absent from the report cohort.
            ss <- sd(s$score_raw, na.rm = TRUE)
            if (!is.finite(ss) || ss <= 0) return(NULL)
            s[, score_z := (score_raw - mean(score_raw, na.rm = TRUE)) / ss]
      
            d <- merge(d, s, by = "drug_id", all.x = TRUE)
            d <- d[is.finite(score_z)]
      
            if (!ep_id %in% names(d)) return(NULL)
            d[, outcome_y := as.integer(get(ep_id))]
      
            if (sum(d$outcome_y, na.rm = TRUE) < 5L ||
                uniqueN(d$score_z) < 2L) {
              return(NULL)
            }
      
            d[, age_group_m := factor(age_group)]
            d[, SEX_m := factor(SEX)]
            d[, report_period_m := factor(report_period)]
      
            covars <- c("age_group_m", "SEX_m", "report_period_m")
            covars <- covars[vapply(covars, function(v) {
              uniqueN(d[[v]][!is.na(d[[v]])]) >= 2L
            }, logical(1))]
      
            f <- as.formula(
              paste(
                "outcome_y ~ score_z",
                if (length(covars)) {
                  paste("+", paste(covars, collapse = " + "))
                } else {
                  ""
                }
              )
            )
      
            fit_types <- c("MPL_Jeffreys", "AS_mean", "AS_median")
            chosen <- NULL
            chosen_type <- NA_character_
            warn_all <- character()
      
            for (tp in fit_types) {
              warns <- character()
      
              fit_try <- withCallingHandlers(
                tryCatch(
                  glm(
                    f,
                    family = binomial(),
                    data = d,
                    method = brglm2::brglmFit,
                    type = tp,
                    control = brglm2::brglm_control(
                      maxit = 1000,
                      epsilon = 1e-10
                    )
                  ),
                  error = function(e) e
                ),
                warning = function(w) {
                  warns <<- c(warns, conditionMessage(w))
                  invokeRestart("muffleWarning")
                }
              )
      
              warn_all <- c(warn_all, warns)
      
              if (inherits(fit_try, "error")) next
      
              co <- suppressWarnings(summary(fit_try)$coefficients)
              if (!"score_z" %in% rownames(co)) next
      
              b <- unname(co["score_z", "Estimate"])
              se <- unname(co["score_z", "Std. Error"])
      
              if (isTRUE(fit_try$converged) &&
                  is.finite(b) && is.finite(se) &&
                  is.finite(exp(b))) {
                chosen <- fit_try
                chosen_type <- tp
                break
              }
            }
      
            if (is.null(chosen)) return(NULL)
      
            co <- summary(chosen)$coefficients
            b <- unname(co["score_z", "Estimate"])
            se <- unname(co["score_z", "Std. Error"])
            pcol <- grep("^Pr\\(", colnames(co), value = TRUE)
            pv <- if (length(pcol)) {
              unname(co["score_z", pcol[1]])
            } else {
              NA_real_
            }
      
            data.table(
              endpoint = ep_id,
              immune_compartment = comp_id,
              score_name = score_name,
              omitted_drug = omit_id,
              n_reports = nrow(d),
              n_unique_drugs = uniqueN(d$drug_id),
              events = sum(d$outcome_y),
              method = paste0("brglm2_", chosen_type),
              OR_per_1_drugSD = exp(b),
              OR025 = exp(b - 1.96 * se),
              OR975 = exp(b + 1.96 * se),
              p_value = pv,
              error = NA_character_,
              warnings = if (length(warn_all)) {
                paste(unique(warn_all), collapse = " | ")
              } else {
                NA_character_
              },
              bad_fit = FALSE,
              repaired_in_14I = TRUE,
              repair_method = paste0("brglm2_", chosen_type)
            )
          }
      
          repaired <- rbindlist(lapply(seq_len(nrow(BAD)), function(i) {
            refit_bad_loo(
              BAD$endpoint[i],
              BAD$immune_compartment[i],
              BAD$score_name[i],
              BAD$omitted_drug[i]
            )
          }), fill = TRUE)
      
          if (nrow(repaired)) {
            keys <- c(
              "endpoint", "immune_compartment",
              "score_name", "omitted_drug"
            )
      
            old_good <- LOO_PATCHED[
              !repaired,
              on = keys
            ]
      
            # Simpler and safer: remove rows that were successfully repaired and append
            # the repaired versions.
            rep_keys <- unique(repaired[, ..keys])
            LOO_PATCHED <- LOO_PATCHED[
              !rep_keys,
              on = keys
            ]
            LOO_PATCHED <- rbindlist(
              list(LOO_PATCHED, repaired),
              fill = TRUE,
              use.names = TRUE
            )
          }
        }
      }
      
      setorder(LOO_PATCHED, endpoint, omitted_drug)
      fwrite(
        LOO_PATCHED,
        file.path(ROB_OUT, "08_leave_one_drug_out_patched.csv")
      )
      
      LOO_SUM <- LOO_PATCHED[
        is.finite(OR_per_1_drugSD) & OR_per_1_drugSD > 0,
        .(
          n_estimable = .N,
          n_positive_direction = sum(OR_per_1_drugSD > 1),
          all_estimable_positive = all(OR_per_1_drugSD > 1),
          min_OR = min(OR_per_1_drugSD),
          max_OR = max(OR_per_1_drugSD),
          n_CI_excluding_1_positive = sum(OR025 > 1, na.rm = TRUE)
        ),
        by = endpoint
      ]
      
      fwrite(
        LOO_SUM,
        file.path(ROB_OUT, "09_leave_one_drug_out_robustness_summary.csv")
      )
      
      # ==============================================================================
      # 5. Compact interpretation/QC summary
      # ==============================================================================
      
      CONT <- ALT[score_family == "continuous_potency_expression"]
      
      SUMMARY <- data.table(
        metric = c(
          "Prespecified molecular endpoints",
          "Continuous-score models with positive weighted slope",
          "Continuous-score models with Spearman rho = 1",
          "Continuous-score models with nominal WLS p < 0.05",
          "Continuous-score models with exact weighted-slope two-sided p < 0.05",
          "Drug-target pairs in ChEMBL-hybrid panel",
          "Drug-target pairs using observed ChEMBL median",
          "Drug-target pairs requiring curated fill",
          "Existing LOO fits with numerical/nonconvergence problem before repair"
        ),
        value = c(
          nrow(CONT),
          sum(CONT$slope_logOR_per_1_drugSD > 0, na.rm = TRUE),
          sum(abs(CONT$spearman_rho - 1) < 1e-12, na.rm = TRUE),
          sum(CONT$p_WLS_asymptotic < 0.05, na.rm = TRUE),
          sum(CONT$exact_weighted_slope_p_two_sided < 0.05, na.rm = TRUE),
          CHEM_COVERAGE$n_drug_target_pairs[1],
          CHEM_COVERAGE$n_ChEMBL_pairs[1],
          CHEM_COVERAGE$n_curated_fill_pairs[1],
          nrow(BAD)
        )
      )
      
      fwrite(
        SUMMARY,
        file.path(ROB_OUT, "10_molecular_robustness_summary.csv")
      )
      
      # ==============================================================================
      # 6. Publication-oriented individual figure panes
      # ==============================================================================
      
      log_ms("Generating robustness figure panes...")
      
      endpoint_labels <- c(
        lymphopenia = "Lymphopenia",
        leukopenia = "Leukopenia",
        herpes_zoster = "Herpes zoster",
        herpesvirus = "Herpesvirus",
        opportunistic_fungal_pjp = "Opportunistic/fungal/PJP"
      )
      
      score_labels <- c(
        continuous_potency_expression = "Continuous potency × expression",
        binary_100nM_expression = "≤100 nM × expression",
        binary_10nM_expression = "≤10 nM × expression"
      )
      
      # Pane: alternative-score weighted slopes
      PALT <- ALT[is.finite(slope_logOR_per_1_drugSD)]
      PALT[, endpoint_label := endpoint_labels[endpoint]]
      PALT[, score_label := score_labels[score_family]]
      PALT[, endpoint_label := factor(
        endpoint_label,
        levels = rev(unname(endpoint_labels))
      )]
      
      p1 <- ggplot(
        PALT,
        aes(
          x = slope_logOR_per_1_drugSD,
          y = endpoint_label,
          shape = score_label
        )
      ) +
        geom_vline(xintercept = 0, linewidth = 0.4) +
        geom_point(
          position = position_dodge(width = 0.55),
          size = 2.5
        ) +
        labs(
          x = "Weighted slope of log(aOR) per 1 drug-level SD",
          y = NULL,
          shape = NULL
        ) +
        theme_classic(base_size = 11)
      
      ggsave(
        file.path(FIG_OUT, "Pane_alternative_score_robustness.pdf"),
        p1, width = 7.8, height = 4.8
      )
      ggsave(
        file.path(FIG_OUT, "Pane_alternative_score_robustness.tiff"),
        p1, width = 7.8, height = 4.8,
        dpi = 600, compression = "lzw"
      )
      
      # Pane: receptor-exclusion slopes only (FULL + EXCLUDE)
      PABL <- ABL[
        variant == "FULL" | grepl("^EXCLUDE_", variant)
      ]
      PABL <- PABL[is.finite(slope_logOR_per_1_drugSD)]
      PABL[, endpoint_label := endpoint_labels[endpoint]]
      PABL[, variant_label := fifelse(
        variant == "FULL",
        "Full model",
        paste("Without", sub("^EXCLUDE_", "", variant))
      )]
      
      p2 <- ggplot(
        PABL,
        aes(
          x = variant_label,
          y = endpoint_label,
          fill = slope_logOR_per_1_drugSD
        )
      ) +
        geom_tile() +
        geom_text(
          aes(label = sprintf("%.2f", slope_logOR_per_1_drugSD)),
          size = 3.1
        ) +
        scale_fill_gradient2(
          low = "#3C5488",
          mid = "white",
          high = "#E64B35",
          midpoint = 0
        ) +
        labs(
          x = NULL,
          y = NULL,
          fill = "Slope"
        ) +
        theme_classic(base_size = 10) +
        theme(
          axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 35, hjust = 1)
        )
      
      ggsave(
        file.path(FIG_OUT, "Pane_receptor_ablation_heatmap.pdf"),
        p2, width = 7.3, height = 4.7
      )
      ggsave(
        file.path(FIG_OUT, "Pane_receptor_ablation_heatmap.tiff"),
        p2, width = 7.3, height = 4.7,
        dpi = 600, compression = "lzw"
      )
      
      # Pane: curated vs ChEMBL-hybrid scores for the two prespecified compartments
      PCHEM <- CHEM_SCORES[
        immune_compartment %in% unique(SPEC$immune_compartment)
      ]
      
      p3 <- ggplot(
        PCHEM,
        aes(
          x = score_curated,
          y = score_ChEMBL_hybrid,
          label = analysis_drug_id
        )
      ) +
        geom_abline(
          slope = 1, intercept = 0,
          linetype = 2, linewidth = 0.4
        ) +
        geom_point(size = 2.5) +
        geom_text(vjust = -0.7, size = 3) +
        facet_wrap(~ immune_compartment, scales = "free") +
        labs(
          x = "Curated comparative-panel score",
          y = "ChEMBL-hybrid score"
        ) +
        theme_classic(base_size = 11)
      
      ggsave(
        file.path(FIG_OUT, "Pane_curated_vs_ChEMBL_hybrid_scores.pdf"),
        p3, width = 7.2, height = 3.8
      )
      ggsave(
        file.path(FIG_OUT, "Pane_curated_vs_ChEMBL_hybrid_scores.tiff"),
        p3, width = 7.2, height = 3.8,
        dpi = 600, compression = "lzw"
      )
      
      # Pane: leave-one-drug-out supportive models
      PLOO <- LOO_PATCHED[
        is.finite(OR_per_1_drugSD) &
        is.finite(OR025) &
        is.finite(OR975) &
        OR_per_1_drugSD > 0 &
        OR025 > 0 &
        OR975 > 0
      ]
      if (nrow(PLOO)) {
        PLOO[, endpoint_label := endpoint_labels[endpoint]]
        PLOO[, omitted_label := paste("omit", omitted_drug)]
      
        p4 <- ggplot(
          PLOO,
          aes(
            x = OR_per_1_drugSD,
            y = endpoint_label,
            shape = omitted_label
          )
        ) +
          geom_vline(xintercept = 1, linewidth = 0.4) +
          geom_errorbar(
            aes(xmin = OR025, xmax = OR975),
            width = 0.12,
            orientation = "y",
            position = position_dodge(width = 0.55)
          ) +
          geom_point(
            size = 2,
            position = position_dodge(width = 0.55)
          ) +
          scale_x_log10() +
          labs(
            x = "Report-level OR per 1 drug-level SD",
            y = NULL,
            shape = NULL
          ) +
          theme_classic(base_size = 10)
      
        ggsave(
          file.path(FIG_OUT, "Pane_leave_one_drug_out_sensitivity.pdf"),
          p4, width = 8.3, height = 5.2
        )
        ggsave(
          file.path(FIG_OUT, "Pane_leave_one_drug_out_sensitivity.tiff"),
          p4, width = 8.3, height = 5.2,
          dpi = 600, compression = "lzw"
        )
      }
      
      # ==============================================================================
      # 7. Audit note
      # ==============================================================================
      
      audit <- c(
        "S1P molecular robustness analysis completed.",
        "Primary molecular inferential unit remains the drug (maximum n=4).",
        "Alternative score families: continuous potency-expression, <=100 nM binary-expression, <=10 nM binary-expression.",
        "Exact permutation inference includes both rank-based and inverse-variance-weighted slope statistics.",
        "One-sided positive exact permutation p-values are reported only as prespecified-direction supportive statistics; two-sided values remain available.",
        "Receptor-ablation analyses are mechanistic sensitivity analyses and should not be interpreted as causal receptor attribution.",
        paste0(
          "ChEMBL-hybrid full receptor panel coverage: ",
          CHEM_COVERAGE$n_ChEMBL_pairs[1], "/",
          CHEM_COVERAGE$n_drug_target_pairs[1],
          " drug-target pairs directly informed by ChEMBL; ",
          CHEM_COVERAGE$n_curated_fill_pairs[1],
          " pair(s) filled from the frozen curated potency matrix."
        ),
        paste0(
          "Existing report-level LOO problematic fits before repair: ",
          nrow(BAD), "."
        ),
        "Report-level molecular models are supportive because the molecular exposure has only four unique drug-level values.",
        "No completed FAERS or JADER primary estimate was modified."
      )
      
      writeLines(
        audit,
        file.path(ROB_OUT, "README_MOLECULAR_ROBUSTNESS_RESULTS.txt")
      )
      
      log_ms("14I molecular robustness analysis completed.")
      log_ms("Outputs:", ROB_OUT)
      print(SUMMARY)

###############################################################################
# END ORIGINAL FILE: 14I_MOLECULAR_ROBUSTNESS_AND_RECEPTOR_ABLATION.R
###############################################################################
    }, envir=.GlobalEnv),
    "14J_REVIEWER_RESISTANT_S1P_INFERENCE.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14J_REVIEWER_RESISTANT_S1P_INFERENCE.R
###############################################################################
      # ==============================================================================
      # 14J_REVIEWER_RESISTANT_S1P_INFERENCE.R
      # Patch version: 1.1 (custom-ordering fix)
      #
      # Reviewer-resistant reanalysis of the S1P molecular-score component of the
      # MS DMT FAERS/JADER project.
      #
      # WHY THIS SCRIPT EXISTS
      # ----------------------
      # S1P molecular scores are defined at the DRUG level (4 S1P modulators), not at
      # the individual FAERS-report level. Conventional report-level model p-values
      # therefore overstate the effective inferential sample size if interpreted as
      # molecular-score inference. This script makes the drug the primary inferential
      # unit and relegates report-level models to supportive sensitivity analyses.
      #
      # PRIMARY inference:
      #   1) drug-level inverse-variance weighted regression of final FAERS adjusted
      #      log ORs on outcome-blind molecular scores;
      #   2) exact permutation of molecular-score labels across drug labels;
      #   3) exact Spearman permutation;
      #   4) drug-level leave-one-drug-out direction/influence analysis.
      #
      # SUPPORTIVE sensitivity:
      #   5) report-level adjusted logistic model using the same full/reduced
      #      covariate hierarchy as the main FAERS pipeline, BUT inference is based on
      #      exact DRUG-LABEL permutation (24 assignments for 4 drugs), not the naive
      #      report-level Wald p-value.
      #
      # The script does NOT rerun FAERS extraction, JADER, HPA, ChEMBL, or score
      # construction. It consumes the frozen outputs already generated by scripts
      # 14A-14I and the final FAERS cohort.
      # ===============================================================================
      
      options(stringsAsFactors = FALSE)
      options(timeout = max(900, getOption("timeout")))
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      MOL_OUT <- file.path(FAERS_OUT, "14_molecular_model")
      NEW_OUT <- file.path(MOL_OUT, "07_reviewer_resistant_inference")
      dir.create(NEW_OUT, recursive = TRUE, showWarnings = FALSE)
      
      pkgs <- c("data.table")
      for (p in pkgs) {
        if (!requireNamespace(p, quietly = TRUE)) {
          install.packages(p, repos = "https://cloud.r-project.org")
        }
      }
      suppressPackageStartupMessages(library(data.table))
      
      log_msg <- function(...) {
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
      }
      
      # -----------------------------------------------------------------------------
      # Frozen prespecified S1P molecular hypotheses
      # -----------------------------------------------------------------------------
      S1P_IDS <- c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD")
      
      SPEC <- data.table(
        endpoint = c(
          "lymphopenia",
          "leukopenia",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp"
        ),
        immune_compartment = c(
          "T_cell",
          "Integrated",
          "T_cell",
          "T_cell",
          "Integrated"
        ),
        score_name = "score_potency_expression"
      )
      
      # -----------------------------------------------------------------------------
      # Required frozen inputs
      # -----------------------------------------------------------------------------
      LINK_FILE <- file.path(
        MOL_OUT, "03_scores", "S1P_scores_linked_to_FAERS_adjusted_effects.csv"
      )
      SCORE_FILE <- file.path(
        MOL_OUT, "03_scores", "S1P_expression_weighted_scores.csv"
      )
      COHORT_FILE <- file.path(
        FAERS_OUT, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.rds"
      )
      
      for (f in c(LINK_FILE, SCORE_FILE, COHORT_FILE)) {
        if (!file.exists(f)) stop("Required input is missing: ", f)
      }
      
      LINK <- fread(LINK_FILE)
      SCORES <- fread(SCORE_FILE)
      
      req_link <- c(
        "analysis_drug_id", "endpoint", "FAERS_aOR", "FAERS_aOR025",
        "FAERS_aOR975", "FAERS_SE", "immune_compartment",
        "score_potency_expression"
      )
      if (!all(req_link %in% names(LINK))) {
        stop("LINK file is missing columns: ", paste(setdiff(req_link, names(LINK)), collapse = ", "))
      }
      
      req_score <- c(
        "analysis_drug_id", "immune_compartment", "score_potency_expression"
      )
      if (!all(req_score %in% names(SCORES))) {
        stop("SCORES file is missing columns: ", paste(setdiff(req_score, names(SCORES)), collapse = ", "))
      }
      
      # -----------------------------------------------------------------------------
      # Exact permutation helpers
      # -----------------------------------------------------------------------------
      permute_vector <- function(x) {
        if (length(x) == 1L) return(matrix(x, nrow = 1L))
        out <- lapply(seq_along(x), function(i) {
          rest <- permute_vector(x[-i])
          cbind(x[i], rest)
        })
        do.call(rbind, out)
      }
      
      PERM4_INDEX <- permute_vector(seq_along(S1P_IDS))
      
      # Equal-drug standardization across the full four-drug S1P universe.
      # This prevents spontaneous-report market share from defining the score SD and
      # keeps the 1-SD unit fixed even when a drug-specific adjusted OR is not estimable
      # for one endpoint.
      get_score_map <- function(compartment, score_name = "score_potency_expression") {
        s <- SCORES[
          immune_compartment == compartment & analysis_drug_id %in% S1P_IDS,
          .(analysis_drug_id, score_raw = get(score_name))
        ]
        s <- unique(s, by = "analysis_drug_id")
        s <- merge(
          data.table(analysis_drug_id = S1P_IDS), s,
          by = "analysis_drug_id", all.x = TRUE, sort = FALSE
        )
        s <- s[order(match(s$analysis_drug_id, S1P_IDS))]
        if (any(!is.finite(s$score_raw))) {
          stop("Missing/non-finite score for compartment ", compartment)
        }
        ss <- sd(s$score_raw)
        if (!is.finite(ss) || ss <= 0) stop("Non-variable score for ", compartment)
        s[, score_z_four_drug := (score_raw - mean(score_raw)) / ss]
        s
      }
      
      weighted_fit <- function(score_z, logOR, SE) {
        keep <- is.finite(score_z) & is.finite(logOR) & is.finite(SE) & SE > 0
        score_z <- score_z[keep]
        logOR <- logOR[keep]
        SE <- SE[keep]
      
        n <- length(score_z)
        if (n < 3L || uniqueN(score_z) < 2L) {
          return(list(n = n, slope = NA_real_, slope_se = NA_real_,
                      p_asymptotic = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_))
        }
      
        fit <- lm(logOR ~ score_z, weights = 1 / (SE^2))
        co <- summary(fit)$coefficients
        b <- unname(co["score_z", "Estimate"])
        se <- unname(co["score_z", "Std. Error"])
        p <- unname(co["score_z", "Pr(>|t|)"])
        df <- n - 2L
        crit <- if (df > 0) qt(0.975, df = df) else NA_real_
      
        list(
          n = n,
          slope = b,
          slope_se = se,
          p_asymptotic = p,
          ci_lo = if (is.finite(crit)) b - crit * se else NA_real_,
          ci_hi = if (is.finite(crit)) b + crit * se else NA_real_
        )
      }
      
      # -----------------------------------------------------------------------------
      # 1. PRIMARY drug-level inference
      # -----------------------------------------------------------------------------
      log_msg("Running primary drug-level exact-permutation molecular inference...")
      
      fit_primary_drug_level <- function(ep_id, comp_id, score_name) {
        smap <- get_score_map(comp_id, score_name)
      
        x <- LINK[
          endpoint == ep_id & immune_compartment == comp_id,
          .(
            analysis_drug_id,
            FAERS_aOR,
            FAERS_aOR025,
            FAERS_aOR975,
            FAERS_SE
          )
        ]
        x <- unique(x, by = "analysis_drug_id")
        x <- merge(x, smap, by = "analysis_drug_id", all.x = TRUE, sort = FALSE)
        x <- x[
          analysis_drug_id %in% S1P_IDS &
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0 &
          is.finite(score_z_four_drug)
        ]
        x <- x[order(match(x$analysis_drug_id, S1P_IDS))]
        x[, logOR := log(FAERS_aOR)]
      
        W <- weighted_fit(x$score_z_four_drug, x$logOR, x$FAERS_SE)
      
        if (nrow(x) < 3L) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            n_drugs = nrow(x),
            drugs = paste(x$analysis_drug_id, collapse = ";"),
            slope_logOR_per_1_four_drug_SD = NA_real_,
            slope_SE = NA_real_,
            OR_multiplicative_per_1_four_drug_SD = NA_real_,
            OR025_t_based = NA_real_,
            OR975_t_based = NA_real_,
            p_WLS_asymptotic_secondary = NA_real_,
            spearman_rho = NA_real_,
            exact_weighted_slope_p_two_sided = NA_real_,
            exact_weighted_slope_p_positive = NA_real_,
            exact_spearman_p_two_sided = NA_real_,
            exact_spearman_p_positive = NA_real_,
            permutation_count = NA_integer_,
            minimum_permutation_resolution = NA_real_
          ))
        }
      
        # Exact permutation among the molecular-score values represented by the
        # estimable drugs for this endpoint. The score z-scale remains defined by all
        # four S1P drugs.
        PM <- permute_vector(x$score_z_four_drug)
        slopes <- apply(PM, 1L, function(ps) {
          weighted_fit(ps, x$logOR, x$FAERS_SE)$slope
        })
        rho_obs <- suppressWarnings(cor(
          x$score_z_four_drug, x$logOR, method = "spearman"
        ))
        rhos <- apply(PM, 1L, function(ps) {
          suppressWarnings(cor(ps, x$logOR, method = "spearman"))
        })
        tol <- 1e-12
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          score_name = score_name,
          n_drugs = nrow(x),
          drugs = paste(x$analysis_drug_id, collapse = ";"),
          slope_logOR_per_1_four_drug_SD = W$slope,
          slope_SE = W$slope_se,
          OR_multiplicative_per_1_four_drug_SD = exp(W$slope),
          OR025_t_based = exp(W$ci_lo),
          OR975_t_based = exp(W$ci_hi),
          p_WLS_asymptotic_secondary = W$p_asymptotic,
          spearman_rho = rho_obs,
          exact_weighted_slope_p_two_sided = mean(
            abs(slopes) >= abs(W$slope) - tol, na.rm = TRUE
          ),
          exact_weighted_slope_p_positive = mean(
            slopes >= W$slope - tol, na.rm = TRUE
          ),
          exact_spearman_p_two_sided = mean(
            abs(rhos) >= abs(rho_obs) - tol, na.rm = TRUE
          ),
          exact_spearman_p_positive = mean(
            rhos >= rho_obs - tol, na.rm = TRUE
          ),
          permutation_count = nrow(PM),
          minimum_permutation_resolution = 1 / nrow(PM)
        )
      }
      
      PRIMARY <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        fit_primary_drug_level(
          SPEC$endpoint[i],
          SPEC$immune_compartment[i],
          SPEC$score_name[i]
        )
      }), fill = TRUE)
      
      PRIMARY[, FDR_exact_weighted_slope_two_sided := p.adjust(
        exact_weighted_slope_p_two_sided, method = "BH"
      )]
      PRIMARY[, FDR_WLS_asymptotic_secondary := p.adjust(
        p_WLS_asymptotic_secondary, method = "BH"
      )]
      
      fwrite(
        PRIMARY,
        file.path(NEW_OUT, "01_primary_drug_level_exact_permutation.csv")
      )
      
      # -----------------------------------------------------------------------------
      # 2. Drug-level leave-one-drug-out influence analysis
      # -----------------------------------------------------------------------------
      log_msg("Running drug-level leave-one-drug-out influence analysis...")
      
      LOO_LIST <- list()
      k <- 0L
      for (i in seq_len(nrow(SPEC))) {
        ep_id <- SPEC$endpoint[i]
        comp_id <- SPEC$immune_compartment[i]
        score_name <- SPEC$score_name[i]
        smap <- get_score_map(comp_id, score_name)
      
        x <- LINK[
          endpoint == ep_id & immune_compartment == comp_id,
          .(analysis_drug_id, FAERS_aOR, FAERS_SE)
        ]
        x <- unique(x, by = "analysis_drug_id")
        x <- merge(x, smap, by = "analysis_drug_id", all.x = TRUE, sort = FALSE)
        x <- x[
          analysis_drug_id %in% S1P_IDS &
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0 &
          is.finite(score_z_four_drug)
        ]
        x <- x[order(match(x$analysis_drug_id, S1P_IDS))]
        x[, logOR := log(FAERS_aOR)]
      
        if (nrow(x) < 4L) {
          k <- k + 1L
          LOO_LIST[[k]] <- data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            omitted_drug = NA_character_,
            n_remaining_drugs = nrow(x),
            slope_logOR_per_1_four_drug_SD = NA_real_,
            OR_multiplicative_per_1_four_drug_SD = NA_real_,
            direction_positive = NA,
            status = "not_run_fewer_than_4_estimable_drugs"
          )
          next
        }
      
        for (omit in x$analysis_drug_id) {
          xx <- x[analysis_drug_id != omit]
          W <- weighted_fit(xx$score_z_four_drug, xx$logOR, xx$FAERS_SE)
          k <- k + 1L
          LOO_LIST[[k]] <- data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            omitted_drug = omit,
            n_remaining_drugs = nrow(xx),
            slope_logOR_per_1_four_drug_SD = W$slope,
            OR_multiplicative_per_1_four_drug_SD = exp(W$slope),
            direction_positive = is.finite(W$slope) && W$slope > 0,
            status = "estimable"
          )
        }
      }
      LOO <- rbindlist(LOO_LIST, fill = TRUE)
      fwrite(LOO, file.path(NEW_OUT, "02_drug_level_leave_one_drug_out.csv"))
      
      LOO_SUM <- LOO[status == "estimable", .(
        n_loo = .N,
        n_positive = sum(direction_positive, na.rm = TRUE),
        all_positive = all(direction_positive, na.rm = TRUE),
        min_OR_per_1SD = min(OR_multiplicative_per_1_four_drug_SD, na.rm = TRUE),
        max_OR_per_1SD = max(OR_multiplicative_per_1_four_drug_SD, na.rm = TRUE)
      ), by = endpoint]
      fwrite(LOO_SUM, file.path(NEW_OUT, "03_drug_level_leave_one_out_summary.csv"))
      
      # -----------------------------------------------------------------------------
      # 3. SUPPORTIVE report-level model with exact DRUG-LABEL permutation inference
      # -----------------------------------------------------------------------------
      log_msg("Loading primary S1P FAERS report cohort...")
      C <- readRDS(COHORT_FILE)
      setDT(C)
      
      needed_cohort <- c(
        "PRIMARYID", "drug_id", "ROLE_COD", "single_DMT_PS_SS",
        "ms_evidence_primary", "include_primary", "report_year",
        "age_group", "SEX", "report_period", "ms_subtype",
        "reporter_group", "polypharmacy_group"
      )
      if (!all(needed_cohort %in% names(C))) {
        stop("Cohort is missing columns: ", paste(setdiff(needed_cohort, names(C)), collapse = ", "))
      }
      
      P <- C[
        ROLE_COD == "PS" &
        single_DMT_PS_SS == TRUE &
        ms_evidence_primary == TRUE &
        include_primary == TRUE &
        report_year >= 2012 &
        drug_id %in% S1P_IDS
      ]
      P <- unique(P, by = "PRIMARYID")
      
      # Main FAERS covariate hierarchy.
      FULL_COVARS <- c(
        "age_group", "SEX", "report_period",
        "ms_subtype", "reporter_group", "polypharmacy_group"
      )
      REDUCED_COVARS <- c("age_group", "SEX", "report_period")
      FULL_EVENT_THRESHOLD <- 60L
      REDUCED_EVENT_THRESHOLD <- 20L
      
      fit_report_permutation <- function(ep_id, comp_id, score_name) {
        if (!ep_id %in% names(P)) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            status = "endpoint_missing"
          ))
        }
      
        smap <- get_score_map(comp_id, score_name)
        smap <- smap[order(match(smap$analysis_drug_id, S1P_IDS))]
        score_vec <- smap$score_z_four_drug
        names(score_vec) <- smap$analysis_drug_id
      
        d <- copy(P)
        d[, outcome_y := as.integer(get(ep_id))]
        d[, score_z := score_vec[drug_id]]
        d <- d[is.finite(score_z) & !is.na(outcome_y)]
      
        n_events <- sum(d$outcome_y, na.rm = TRUE)
        if (n_events < REDUCED_EVENT_THRESHOLD || uniqueN(d$drug_id) < 3L) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            n_reports = nrow(d),
            n_unique_drugs = uniqueN(d$drug_id),
            events = n_events,
            status = "insufficient_support"
          ))
        }
      
        chosen_model <- if (n_events >= FULL_EVENT_THRESHOLD) "full" else "reduced"
        covars <- if (chosen_model == "full") FULL_COVARS else REDUCED_COVARS
      
        # Normalize missing/empty values before factorization.
        for (v in covars) {
          if (is.character(d[[v]])) {
            d[is.na(get(v)) | get(v) == "", (v) := "Unknown"]
          }
          d[, (v) := factor(get(v))]
        }
        covars <- covars[vapply(covars, function(v) {
          uniqueN(d[[v]][!is.na(d[[v]])]) >= 2L
        }, logical(1))]
      
        rhs <- paste(c("score_z", covars), collapse = " + ")
        f_obs <- as.formula(paste("outcome_y ~", rhs))
      
        warns <- character()
        fit_obs <- withCallingHandlers(
          tryCatch(
            glm(f_obs, family = binomial(), data = d, control = glm.control(maxit = 100)),
            error = function(e) e
          ),
          warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
      
        if (inherits(fit_obs, "error")) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            n_reports = nrow(d),
            n_unique_drugs = uniqueN(d$drug_id),
            events = n_events,
            model_complexity = chosen_model,
            status = "observed_model_error",
            error = conditionMessage(fit_obs),
            warnings = paste(unique(warns), collapse = " | ")
          ))
        }
      
        co <- summary(fit_obs)$coefficients
        if (!"score_z" %in% rownames(co)) {
          return(data.table(
            endpoint = ep_id,
            immune_compartment = comp_id,
            score_name = score_name,
            n_reports = nrow(d),
            n_unique_drugs = uniqueN(d$drug_id),
            events = n_events,
            model_complexity = chosen_model,
            status = "score_coefficient_missing"
          ))
        }
      
        b_obs <- unname(co["score_z", "Estimate"])
        se_obs <- unname(co["score_z", "Std. Error"])
        pcol <- grep("^Pr\\(", colnames(co), value = TRUE)
        p_naive <- if (length(pcol)) unname(co["score_z", pcol[1]]) else NA_real_
      
        # Build nuisance design matrix once. glm.fit is then used for the 24 score
        # permutations to avoid repeatedly rebuilding the factor design matrix.
        f_nuis <- if (length(covars)) {
          as.formula(paste("~", paste(covars, collapse = " + ")))
        } else {
          ~ 1
        }
        X0 <- model.matrix(f_nuis, data = d)
        y <- d$outcome_y
        drug_index <- match(d$drug_id, S1P_IDS)
      
        beta_perm <- rep(NA_real_, nrow(PERM4_INDEX))
        conv_perm <- rep(FALSE, nrow(PERM4_INDEX))
      
        for (j in seq_len(nrow(PERM4_INDEX))) {
          # donor scores are reassigned to recipient drug labels; every report from a
          # recipient drug receives the same permuted drug-level score.
          perm_map <- score_vec[PERM4_INDEX[j, ]]
          xperm <- perm_map[drug_index]
          X <- cbind(X0, score_perm = xperm)
      
          fitp <- suppressWarnings(tryCatch(
            glm.fit(
              x = X,
              y = y,
              family = binomial(),
              control = glm.control(maxit = 100)
            ),
            error = function(e) NULL
          ))
      
          if (!is.null(fitp) && isTRUE(fitp$converged)) {
            bp <- tail(fitp$coefficients, 1L)
            if (is.finite(bp)) {
              beta_perm[j] <- bp
              conv_perm[j] <- TRUE
            }
          }
        }
      
        tol <- 1e-12
        usable <- is.finite(beta_perm)
        p_perm_two <- if (any(usable)) {
          mean(abs(beta_perm[usable]) >= abs(b_obs) - tol)
        } else NA_real_
        p_perm_pos <- if (any(usable)) {
          mean(beta_perm[usable] >= b_obs - tol)
        } else NA_real_
      
        data.table(
          endpoint = ep_id,
          immune_compartment = comp_id,
          score_name = score_name,
          n_reports = nrow(d),
          n_unique_drugs = uniqueN(d$drug_id),
          events = n_events,
          model_complexity = chosen_model,
          covariates = paste(covars, collapse = ";"),
          beta_report_level = b_obs,
          OR_per_1_four_drug_SD = exp(b_obs),
          OR025_model_based_descriptive = exp(b_obs - 1.96 * se_obs),
          OR975_model_based_descriptive = exp(b_obs + 1.96 * se_obs),
          naive_report_level_Wald_p_do_not_use_for_primary_inference = p_naive,
          exact_drug_label_permutation_p_two_sided = p_perm_two,
          exact_drug_label_permutation_p_positive = p_perm_pos,
          permutation_count_planned = nrow(PERM4_INDEX),
          permutation_count_converged = sum(usable),
          minimum_nominal_resolution_if_all_24_converge = 1 / 24,
          status = ifelse(sum(usable) == 24L, "complete", "some_permutation_fits_failed"),
          warnings = paste(unique(warns), collapse = " | ")
        )
      }
      
      REPORT_PERM <- rbindlist(lapply(seq_len(nrow(SPEC)), function(i) {
        fit_report_permutation(
          SPEC$endpoint[i],
          SPEC$immune_compartment[i],
          SPEC$score_name[i]
        )
      }), fill = TRUE)
      
      if ("exact_drug_label_permutation_p_two_sided" %in% names(REPORT_PERM)) {
        REPORT_PERM[, FDR_exact_drug_label_permutation_two_sided := p.adjust(
          exact_drug_label_permutation_p_two_sided, method = "BH"
        )]
      }
      
      fwrite(
        REPORT_PERM,
        file.path(NEW_OUT, "04_supportive_report_level_exact_drug_label_permutation.csv")
      )
      
      # -----------------------------------------------------------------------------
      # 4. Global directional-coherence permutation across the five prespecified
      #    endpoints. This uses ONE common permutation of drug labels across all
      #    endpoints and therefore does not treat endpoints as independent replicates.
      #    The two-sided p-value is primary for this global sensitivity; the positive
      #    one-sided p-value is reported only because a positive direction was
      #    prespecified biologically.
      # -----------------------------------------------------------------------------
      log_msg("Running global cross-endpoint directional-coherence permutation...")
      
      endpoint_data <- vector("list", nrow(SPEC))
      for (i in seq_len(nrow(SPEC))) {
        ep_id <- SPEC$endpoint[i]
        comp_id <- SPEC$immune_compartment[i]
        score_name <- SPEC$score_name[i]
        smap <- get_score_map(comp_id, score_name)
        score_named <- smap$score_z_four_drug
        names(score_named) <- smap$analysis_drug_id
      
        x <- LINK[
          endpoint == ep_id & immune_compartment == comp_id,
          .(analysis_drug_id, FAERS_aOR, FAERS_SE)
        ]
        x <- unique(x, by = "analysis_drug_id")
        x <- x[
          analysis_drug_id %in% S1P_IDS &
          is.finite(FAERS_aOR) & FAERS_aOR > 0 &
          is.finite(FAERS_SE) & FAERS_SE > 0
        ]
        x <- x[order(match(x$analysis_drug_id, S1P_IDS))]
        x[, logOR := log(FAERS_aOR)]
        endpoint_data[[i]] <- list(
          endpoint = ep_id,
          comp = comp_id,
          x = x,
          score_named = score_named
        )
      }
      
      GLOBAL <- data.table(
        permutation_id = seq_len(nrow(PERM4_INDEX)),
        rho_sum = NA_real_,
        n_endpoint_rhos = NA_integer_
      )
      
      for (j in seq_len(nrow(PERM4_INDEX))) {
        donor_ids <- S1P_IDS[PERM4_INDEX[j, ]]
        names(donor_ids) <- S1P_IDS
        rhos <- rep(NA_real_, length(endpoint_data))
      
        for (i in seq_along(endpoint_data)) {
          ed <- endpoint_data[[i]]
          x <- ed$x
          score_named <- ed$score_named
          # Recipient drug gets score from the donor drug specified by the common
          # four-drug label permutation.
          ps <- score_named[donor_ids[x$analysis_drug_id]]
          rhos[i] <- suppressWarnings(cor(ps, x$logOR, method = "spearman"))
        }
      
        GLOBAL$rho_sum[j] <- sum(rhos, na.rm = TRUE)
        GLOBAL$n_endpoint_rhos[j] <- sum(is.finite(rhos))
      }
      
      # Identity is the row where indices are 1:4.
      identity_row <- which(apply(PERM4_INDEX, 1, function(z) all(z == seq_along(S1P_IDS))))
      obs_global <- GLOBAL$rho_sum[identity_row]
      tol <- 1e-12
      GLOBAL_SUMMARY <- data.table(
        global_statistic = "sum_of_prespecified_endpoint_Spearman_rho_under_common_drug_label_permutation",
        n_endpoints = nrow(SPEC),
        observed_rho_sum = obs_global,
        exact_global_p_two_sided = mean(abs(GLOBAL$rho_sum) >= abs(obs_global) - tol),
        exact_global_p_positive = mean(GLOBAL$rho_sum >= obs_global - tol),
        permutation_count = nrow(GLOBAL),
        minimum_permutation_resolution = 1 / nrow(GLOBAL)
      )
      
      fwrite(GLOBAL, file.path(NEW_OUT, "05_global_directional_coherence_all_permutations.csv"))
      fwrite(GLOBAL_SUMMARY, file.path(NEW_OUT, "06_global_directional_coherence_summary.csv"))
      
      # -----------------------------------------------------------------------------
      # 5. Compact inference hierarchy / manuscript-facing QC
      # -----------------------------------------------------------------------------
      MERGED <- merge(
        PRIMARY,
        REPORT_PERM[, .(
          endpoint,
          report_level_OR_per_1_four_drug_SD = OR_per_1_four_drug_SD,
          report_level_exact_drug_label_perm_p_two_sided = exact_drug_label_permutation_p_two_sided,
          report_level_exact_drug_label_perm_p_positive = exact_drug_label_permutation_p_positive,
          report_level_model_complexity = model_complexity,
          report_level_events = events
        )],
        by = "endpoint", all.x = TRUE
      )
      
      fwrite(MERGED, file.path(NEW_OUT, "07_primary_and_supportive_inference_summary.csv"))
      
      QC <- data.table(
        item = c(
          "Molecular exposure unit",
          "Primary inferential unit",
          "Primary p-value",
          "Primary multiplicity adjustment",
          "Supportive report-level inference",
          "Cluster-robust SE",
          "Random-intercept model with drug-level score",
          "Grouped-binomial model",
          "Minimum two-sided exact-p resolution with 4 drugs",
          "Minimum two-sided exact-p resolution with 3 estimable drugs"
        ),
        decision = c(
          "drug",
          "drug",
          "exact permutation of drug-level molecular-score labels using inverse-variance-weighted slope",
          "BH across the 5 prespecified molecular endpoints",
          "same FAERS covariate hierarchy as main analysis; p-value from exact 4-drug label permutation; naive Wald p retained for audit only",
          "not used as primary inference: only 4 clusters makes sandwich inference unreliable",
          "not used: score is constant within drug and only 4 drug clusters are available",
          "not used as primary inference: binomial report counts would still make precision depend heavily on within-drug report volume",
          "1/24 = 0.041667",
          "1/6 = 0.166667"
        )
      )
      fwrite(QC, file.path(NEW_OUT, "08_inference_hierarchy_and_method_QC.csv"))
      
      # Dynamic manuscript-facing interpretation note.
      n_pos <- sum(PRIMARY$slope_logOR_per_1_four_drug_SD > 0, na.rm = TRUE)
      n_exact05 <- sum(PRIMARY$exact_weighted_slope_p_two_sided < 0.05, na.rm = TRUE)
      n_fdr05 <- sum(PRIMARY$FDR_exact_weighted_slope_two_sided < 0.05, na.rm = TRUE)
      
      note <- c(
        "REVIEWER-RESISTANT S1P MOLECULAR INFERENCE — INTERPRETATION NOTE",
        "",
        paste0("Prespecified endpoints: ", nrow(PRIMARY)),
        paste0("Positive primary drug-level weighted slopes: ", n_pos, "/", nrow(PRIMARY)),
        paste0("Primary exact weighted-slope two-sided p < 0.05: ", n_exact05, "/", nrow(PRIMARY)),
        paste0("Primary exact weighted-slope FDR < 0.05: ", n_fdr05, "/", nrow(PRIMARY)),
        paste0("Global rho-sum two-sided exact p: ", signif(GLOBAL_SUMMARY$exact_global_p_two_sided, 4)),
        paste0("Global rho-sum prespecified-positive exact p: ", signif(GLOBAL_SUMMARY$exact_global_p_positive, 4)),
        "",
        "Interpretation hierarchy:",
        "1. PRIMARY: drug-level inverse-variance-weighted association + exact drug-label permutation.",
        "2. SUPPORTIVE: report-level adjusted OR point estimates, but molecular inference uses exact drug-label permutation rather than the naive Wald p-value.",
        "3. ROBUSTNESS: drug-level leave-one-drug-out only where all 4 drug-specific adjusted effects are estimable.",
        "4. The effective molecular sample size is the number of S1P drugs, not the number of FAERS reports.",
        "5. With 4 drugs, the minimum exact two-sided nominal p-value is 1/24 (0.041667); after BH correction across 5 endpoints, conventional FDR <0.05 may be mathematically unattainable even for maximally ordered patterns.",
        "6. With only 3 estimable drug effects, the minimum exact p resolution is 1/6 (0.166667); such endpoint-specific analyses cannot achieve p<0.05 under exact permutation and should be interpreted through direction/coherence rather than nominal significance.",
        "",
        "Recommended manuscript language:",
        "Because molecular receptor-engagement scores were defined at the drug level, primary molecular inference used drug-level inverse-variance-weighted models with exact permutation of drug labels. Report-level models were retained only as supportive analyses, and their molecular-score significance was evaluated by exact drug-label permutation rather than by conventional report-level Wald tests."
      )
      writeLines(note, file.path(NEW_OUT, "09_RECOMMENDED_INTERPRETATION.txt"))
      
      # -----------------------------------------------------------------------------
      # 6. Completion
      # -----------------------------------------------------------------------------
      log_msg("14J complete. Outputs written to:", NEW_OUT)
      cat("\nPrimary drug-level results:\n")
      print(PRIMARY)
      cat("\nSupportive report-level drug-label permutation results:\n")
      print(REPORT_PERM)
      cat("\nGlobal coherence:\n")
      print(GLOBAL_SUMMARY)
      cat("\nPlease upload the entire 07_reviewer_resistant_inference folder for review before manuscript/figure revision.\n")

###############################################################################
# END ORIGINAL FILE: 14J_REVIEWER_RESISTANT_S1P_INFERENCE.R
###############################################################################
    }, envir=.GlobalEnv),
    "14_RUN_PHASE1_DATA_AND_QC.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14_RUN_PHASE1_DATA_AND_QC.R
###############################################################################
      source("14A_MOLECULAR_SETUP.R")
      source("14B_DOWNLOAD_HPA_IMMUNE_EXPRESSION.R")
      source("14C_DOWNLOAD_CHEMBL_S1P_BIOACTIVITY.R")
      source("14D_BUILD_S1P_POTENCY_MATRIX.R")
      cat("\nPHASE 1 COMPLETE.\n")
      cat("STOP HERE and review/upload 14_molecular_model/00_qc, 01_expression, and 02_binding before Phase 2.\n")

###############################################################################
# END ORIGINAL FILE: 14_RUN_PHASE1_DATA_AND_QC.R
###############################################################################
    }, envir=.GlobalEnv),
    "14_RUN_PHASE2_MODELING.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 14_RUN_PHASE2_MODELING.R
###############################################################################
      source("14E_BUILD_EXPRESSION_WEIGHTED_S1P_SCORES.R")
      source("14F_LINK_S1P_SCORES_TO_FAERS_JADER.R")
      source("14G_FIT_S1P_MOLECULAR_MODELS.R")
      source("14H_MOLECULAR_FIGURE_PANES.R")
      cat("\nPHASE 2 COMPLETE.\n")

###############################################################################
# END ORIGINAL FILE: 14_RUN_PHASE2_MODELING.R
###############################################################################
    }, envir=.GlobalEnv),
    "15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R
###############################################################################
      # ==============================================================================
      # 15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R
      #
      # MS DMT immune-deficiency FAERS + JADER + molecular model
      #
      # Purpose
      # -------
      # Regenerate ALL main-figure and supplementary-figure panes from saved analysis
      # outputs in ONE script, using the visual conventions of the recent
      # acalabrutinib/AJH and ICI-AIHA/ITP projects:
      #
      #   - individual panes only; NO panel letters
      #   - NO plot titles/subtitles
      #   - large typography
      #   - ggpubr publication theme
      #   - ggsci NPG palette
      #   - ROR/OR axes on log10 scale
      #   - dashed null line at 1
      #   - bottom legends with wrapped labels when crowded
      #   - TIFF 600 dpi, LZW compression + matching PDF
      #   - white background
      #   - no minor grid; no horizontal major grid on forest plots
      #
      # The script DOES NOT rerun FAERS, JADER, or molecular models.
      # It only reads completed outputs and regenerates publication panes.
      #
      # Output
      # ------
      # outputs/MS_FAERS_immune_deficiency_25Q3/15_final_figure_panes/
      #   Main_Figures/
      #   Supplementary_Figures/
      #   figure_pane_manifest.csv
      #   generation_log.txt
      #
      # Version: 1.4.6
      # Fixes: targeted QC revisions + Fig4D endpoint-domain mapping data.table NSE fix
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      FAERS_OUT <- file.path(
        PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3"
      )
      FIG_ROOT <- file.path(FAERS_OUT, "15_final_figure_panes")
      MAIN_DIR <- file.path(FIG_ROOT, "Main_Figures")
      SUPP_DIR <- file.path(FIG_ROOT, "Supplementary_Figures")
      
      dir.create(MAIN_DIR, recursive = TRUE, showWarnings = FALSE)
      dir.create(SUPP_DIR, recursive = TRUE, showWarnings = FALSE)
      
      # ------------------------------------------------------------------------------
      # 1. Packages
      # ------------------------------------------------------------------------------
      
      required_pkgs <- c(
        "data.table",
        "dplyr",
        "tidyr",
        "stringr",
        "forcats",
        "ggplot2",
        "ggsci",
        "ggpubr",
        "scales",
        "grid"
      )
      
      missing_pkgs <- required_pkgs[
        !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
      ]
      
      if (length(missing_pkgs)) {
        stop(
          "Missing R packages: ",
          paste(missing_pkgs, collapse = ", "),
          "\nInstall with: install.packages(c(",
          paste(sprintf('"%s"', missing_pkgs), collapse = ", "),
          "))"
        )
      }
      
      suppressPackageStartupMessages({
        library(data.table)
        library(dplyr)
        library(tidyr)
        library(stringr)
        library(forcats)
        library(ggplot2)
        library(ggsci)
        library(ggpubr)
        library(scales)
        library(grid)
      })
      
      # ------------------------------------------------------------------------------
      # 2. Global figure style
      # ------------------------------------------------------------------------------
      
      TIFF_DPI <- 600
      TIFF_COMPRESSION <- "lzw"
      
      BASE_SIZE <- 18
      AXIS_TITLE_SIZE <- 20
      AXIS_TEXT_SIZE <- 17
      STRIP_TEXT_SIZE <- 18
      LEGEND_TITLE_SIZE <- 17
      LEGEND_TEXT_SIZE <- 16
      
      NPG <- ggsci::pal_npg("nrc")(10)
      
      COL_RED    <- NPG[1]  # #E64B35FF
      COL_BLUE   <- NPG[2]  # #4DBBD5FF
      COL_GREEN  <- NPG[3]  # #00A087FF
      COL_NAVY   <- NPG[4]  # #3C5488FF
      COL_ORANGE <- NPG[5]  # #F39B7FFF
      COL_LBLUE  <- NPG[6]  # #8491B4FF
      COL_BROWN  <- NPG[7]
      COL_GRAY   <- "#7F7F7F"
      COL_LIGHT  <- "#D9D9D9"
      
      NPG_CLASS <- c(
        anti_CD20_approved = COL_RED,
        S1P_modulator = COL_BLUE,
        immune_reconstitution = COL_GREEN,
        fumarate = COL_NAVY,
        alpha4_integrin = COL_ORANGE,
        DHODH_inhibitor = NPG[6],
        interferon_beta = NPG[7],
        platform_reference = NPG[8]
      )
      
      theme_pane <- function(
        legend_position = "right",
        remove_x_grid = FALSE,
        remove_y_grid = TRUE
      ) {
        th <- ggpubr::theme_pubr(base_size = BASE_SIZE) +
          theme(
            plot.title = element_blank(),
            plot.subtitle = element_blank(),
            plot.caption = element_blank(),
            axis.title = element_text(
              face = "bold",
              size = AXIS_TITLE_SIZE,
              colour = "black"
            ),
            axis.text = element_text(
              size = AXIS_TEXT_SIZE,
              colour = "black"
            ),
            strip.text = element_text(
              face = "bold",
              size = STRIP_TEXT_SIZE,
              colour = "black"
            ),
            legend.position = legend_position,
            legend.title = element_text(
              face = "bold",
              size = LEGEND_TITLE_SIZE
            ),
            legend.text = element_text(
              size = LEGEND_TEXT_SIZE
            ),
            legend.key.width = unit(1.05, "cm"),
            legend.key.height = unit(0.65, "cm"),
            panel.grid.minor = element_blank(),
            plot.margin = margin(10, 14, 10, 10)
          )
      
        if (isTRUE(remove_y_grid)) {
          th <- th + theme(panel.grid.major.y = element_blank())
        }
        if (isTRUE(remove_x_grid)) {
          th <- th + theme(panel.grid.major.x = element_blank())
        }
        th
      }
      
      theme_heat <- function() {
        ggpubr::theme_pubr(base_size = BASE_SIZE) +
          theme(
            plot.title = element_blank(),
            plot.subtitle = element_blank(),
            axis.title = element_blank(),
            axis.text = element_text(
              size = AXIS_TEXT_SIZE,
              colour = "black"
            ),
            axis.text.x = element_text(
              angle = 38,
              hjust = 1,
              vjust = 1
            ),
            legend.position = "right",
            legend.title = element_text(
              face = "bold",
              size = LEGEND_TITLE_SIZE
            ),
            legend.text = element_text(
              size = LEGEND_TEXT_SIZE
            ),
            panel.grid = element_blank(),
            axis.ticks = element_blank(),
            plot.margin = margin(10, 14, 10, 10)
          )
      }
      
      ror_breaks <- c(
        0.03125, 0.0625, 0.125, 0.25, 0.5,
        1, 2, 4, 8, 16, 32, 64, 128, 256
      )
      
      log_or_scale <- function() {
        scale_x_log10(
          breaks = ror_breaks,
          labels = function(x) {
            ifelse(
              x >= 1,
              scales::number(x, accuracy = 1),
              scales::number(x, accuracy = 0.01)
            )
          },
          expand = expansion(mult = c(0.03, 0.08))
        )
      }
      
      # ------------------------------------------------------------------------------
      # 3. Helpers
      # ------------------------------------------------------------------------------
      
      generation_log <- character()
      manifest <- data.table(
        figure = character(),
        pane = character(),
        file_tiff = character(),
        file_pdf = character(),
        width_in = numeric(),
        height_in = numeric(),
        description = character(),
        status = character()
      )
      
      log_msg <- function(...) {
        x <- paste(...)
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", x, "\n")
        generation_log <<- c(
          generation_log,
          paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", x)
        )
      }
      
      safe_label <- function(x) {
        x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
        gsub("_+", "_", x)
      }
      
      pretty_endpoint <- function(x) {
        x_chr <- as.character(x)
        map <- c(
          hypogammaglobulinemia = "Hypogammaglobulinemia",
          immunoglobulin_decreased_strict = "Immunoglobulin decreased",
          infection_any = "Any infection",
          opportunistic_fungal_pjp = "Opportunistic/fungal/PJP",
          serious_opportunistic_excluding_PML = "Serious opportunistic infection",
          herpesvirus = "Herpesvirus",
          herpes_zoster = "Herpes zoster",
          pneumonia = "Pneumonia",
          sepsis = "Sepsis",
          severe_infection_like = "Severe infection-like",
          lymphopenia = "Lymphopenia",
          leukopenia = "Leukopenia",
          neutropenia = "Neutropenia",
          cytopenia = "Cytopenia",
          CD4_lymphocyte_decreased = "CD4 lymphocytes decreased",
          progressive_multifocal_leukoencephalopathy = "PML",
          JC_virus_infection = "JC virus infection",
          hepatitis_B_reactivation = "HBV reactivation",
          tuberculosis = "Tuberculosis",
          secondary_immunodeficiency_exploratory = "Secondary immunodeficiency"
        )
        out <- unname(map[x_chr])
        fallback <- stringr::str_to_sentence(
          stringr::str_replace_all(x_chr, "_", " ")
        )
        use_fallback <- is.na(out) & !is.na(x_chr)
        out[use_fallback] <- fallback[use_fallback]
        out[is.na(x_chr)] <- NA_character_
        out
      }
      
      pretty_drug <- function(x) {
        x_chr <- as.character(x)
        map <- c(
          OCRELIZUMAB = "Ocrelizumab",
          OFATUMUMAB = "Ofatumumab",
          UBLITUXIMAB = "Ublituximab",
          RITUXIMAB = "Rituximab",
          FINGOLIMOD = "Fingolimod",
          SIPONIMOD = "Siponimod",
          OZANIMOD = "Ozanimod",
          PONESIMOD = "Ponesimod",
          ALEMTUZUMAB = "Alemtuzumab",
          CLADRIBINE = "Cladribine",
          DIMETHYL_FUMARATE = "Dimethyl fumarate",
          DIROXIMEL_FUMARATE = "Diroximel fumarate",
          MONOMETHYL_FUMARATE = "Monomethyl fumarate",
          NATALIZUMAB = "Natalizumab",
          TERIFLUNOMIDE = "Teriflunomide",
          INTERFERON_BETA_1A = "Interferon beta-1a",
          INTERFERON_BETA_1B = "Interferon beta-1b",
          PEGINTERFERON_BETA_1A = "Peginterferon beta-1a",
          GLATIRAMER_ACETATE = "Glatiramer acetate"
        )
        out <- unname(map[x_chr])
        fallback <- stringr::str_to_sentence(
          stringr::str_replace_all(x_chr, "_", " ")
        )
        use_fallback <- is.na(out) & !is.na(x_chr)
        out[use_fallback] <- fallback[use_fallback]
        out[is.na(x_chr)] <- NA_character_
        out
      }
      
      pretty_class <- function(x) {
        x_chr <- as.character(x)
        map <- c(
          anti_CD20_approved = "Anti-CD20",
          S1P_modulator = "S1P modulator",
          immune_reconstitution = "Immune reconstitution",
          fumarate = "Fumarate",
          alpha4_integrin = "α4-integrin",
          DHODH_inhibitor = "DHODH inhibitor",
          interferon_beta = "Interferon beta",
          platform_reference = "Platform reference"
        )
        out <- unname(map[x_chr])
        fallback <- stringr::str_to_sentence(
          stringr::str_replace_all(x_chr, "_", " ")
        )
        use_fallback <- is.na(out) & !is.na(x_chr)
        out[use_fallback] <- fallback[use_fallback]
        out[is.na(x_chr)] <- NA_character_
        out
      }
      
      wrap_legend <- function(x, width = 17) {
        vapply(
          as.character(x),
          function(z) paste(strwrap(z, width = width), collapse = "\n"),
          character(1)
        )
      }
      
      all_files <- list.files(
        FAERS_OUT,
        full.names = TRUE,
        recursive = TRUE,
        include.dirs = FALSE
      )
      
      find_file <- function(regex, required = FALSE) {
        hit <- all_files[
          grepl(regex, basename(all_files), ignore.case = TRUE, perl = TRUE)
        ]
        if (!length(hit)) {
          if (required) stop("No file matching: ", regex)
          return(NA_character_)
        }
        hit[1]
      }
      
      read_csv_if <- function(path) {
        if (is.na(path) || !file.exists(path)) return(NULL)
        tryCatch(
          fread(path),
          error = function(e) {
            log_msg("Could not read:", path, "|", conditionMessage(e))
            NULL
          }
        )
      }
      
      save_pane <- function(
        p,
        figure,
        pane,
        description,
        width = 8.5,
        height = 6.2,
        supplement = FALSE
      ) {
        outdir <- if (supplement) SUPP_DIR else MAIN_DIR
      
        base <- paste0(figure, "_", pane)
        tiff_file <- file.path(outdir, paste0(base, ".tiff"))
        pdf_file <- file.path(outdir, paste0(base, ".pdf"))
      
        ok <- TRUE
        err <- NULL
      
        tryCatch({
          ggsave(
            tiff_file,
            p,
            device = "tiff",
            width = width,
            height = height,
            units = "in",
            dpi = TIFF_DPI,
            compression = TIFF_COMPRESSION,
            bg = "white",
            limitsize = FALSE
          )
          ggsave(
            pdf_file,
            p,
            device = cairo_pdf,
            width = width,
            height = height,
            units = "in",
            bg = "white",
            limitsize = FALSE
          )
        }, error = function(e) {
          ok <<- FALSE
          err <<- conditionMessage(e)
        })
      
        manifest <<- rbind(
          manifest,
          data.table(
            figure = figure,
            pane = pane,
            file_tiff = if (ok) tiff_file else NA_character_,
            file_pdf = if (ok) pdf_file else NA_character_,
            width_in = width,
            height_in = height,
            description = description,
            status = if (ok) "generated" else paste("ERROR:", err)
          ),
          fill = TRUE
        )
      
        if (ok) {
          log_msg("Generated", base)
        } else {
          log_msg("FAILED", base, "|", err)
        }
      
        invisible(p)
      }
      
      record_skip <- function(
        figure, pane, description, reason, supplement = FALSE
      ) {
        manifest <<- rbind(
          manifest,
          data.table(
            figure = figure,
            pane = pane,
            file_tiff = NA_character_,
            file_pdf = NA_character_,
            width_in = NA_real_,
            height_in = NA_real_,
            description = description,
            status = paste("SKIPPED:", reason)
          ),
          fill = TRUE
        )
        log_msg("Skipped", figure, pane, "|", reason)
      }
      
      select_primary_adjusted <- function(A) {
        X <- copy(A)
      
        if ("scenario" %in% names(X)) {
          X <- X[
            scenario == "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
          ]
        }
        if ("model_label" %in% names(X)) {
          X <- X[model_label == "core_demographic_calendar"]
        }
        if ("term" %in% names(X)) {
          X <- X[term == "exposure_x"]
        }
      
        for (z in intersect(
          c("OR", "OR025", "OR975", "FDR", "p_value"), names(X)
        )) {
          set(X, j = z, value = suppressWarnings(as.numeric(X[[z]])))
        }
      
        X
      }
      
      select_primary_disprop <- function(D) {
        X <- copy(D)
        if ("scenario" %in% names(X)) {
          X <- X[
            scenario == "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
          ]
        }
        if ("comparator_mode" %in% names(X)) {
          X <- X[comparator_mode == "all_other"]
        }
      
        for (z in intersect(
          c("ROR", "ROR025", "ROR975", "FDR_ROR", "a"), names(X)
        )) {
          set(X, j = z, value = suppressWarnings(as.numeric(X[[z]])))
        }
      
        X
      }
      
      make_heatmap <- function(
        X,
        entity_col = "entity",
        endpoint_col = "endpoint",
        estimate_col = "OR",
        fdr_col = "FDR",
        entity_pretty = identity,
        endpoint_order = NULL,
        entity_order = NULL,
        limits = c(-4, 4),
        show_stars = TRUE
      ) {
        d <- as.data.table(copy(X))
        d <- d[
          is.finite(get(estimate_col)) &
          get(estimate_col) > 0
        ]
      
        d[, log2_est := log2(get(estimate_col))]
        d[, entity_plot := entity_pretty(get(entity_col))]
        d[, endpoint_plot := pretty_endpoint(get(endpoint_col))]
      
        if (!is.null(endpoint_order)) {
          ep_levels <- pretty_endpoint(endpoint_order)
          d[, endpoint_plot := factor(
            endpoint_plot,
            levels = ep_levels
          )]
        }
        if (!is.null(entity_order)) {
          en_levels <- entity_pretty(entity_order)
          d[, entity_plot := factor(
            entity_plot,
            levels = rev(en_levels)
          )]
        } else {
          en_levels <- unique(d$entity_plot)
          d[, entity_plot := factor(
            entity_plot,
            levels = rev(en_levels)
          )]
        }
      
        if (show_stars && fdr_col %in% names(d)) {
          d[, sig := fifelse(
            is.finite(get(fdr_col)) & get(fdr_col) < 0.05,
            "•",
            ""
          )]
        } else {
          d[, sig := ""]
        }
      
        ggplot(
          d,
          aes(
            x = endpoint_plot,
            y = entity_plot,
            fill = log2_est
          )
        ) +
          geom_tile(
            linewidth = 0.35,
            colour = "white"
          ) +
          geom_text(
            aes(label = sig),
            size = 5.5,
            colour = "black"
          ) +
          scale_fill_gradient2(
            low = COL_BLUE,
            mid = "white",
            high = COL_RED,
            midpoint = 0,
            limits = limits,
            oob = scales::squish,
            name = "log2 OR"
          ) +
          labs(x = NULL, y = NULL) +
          theme_heat()
      }
      
      make_forest <- function(
        X,
        estimate = "OR",
        lcl = "OR025",
        ucl = "OR975",
        y = "endpoint_plot",
        colour = NULL,
        colour_values = NULL,
        colour_name = NULL,
        legend_rows = 2,
        xlab = "Adjusted odds ratio (log scale)",
        facet = NULL
      ) {
        # Copy function arguments to names that cannot be shadowed by columns such
        # as `estimate` in the underlying model table. This is important for
        # data.table's non-standard evaluation.
        est_col <- as.character(estimate)[1]
        lcl_col <- as.character(lcl)[1]
        ucl_col <- as.character(ucl)[1]
        y_col <- as.character(y)[1]
        colour_col <- if (is.null(colour)) NULL else as.character(colour)[1]
        facet_col <- if (is.null(facet)) NULL else as.character(facet)[1]
      
        d <- as.data.table(copy(X))
      
        required_cols <- c(est_col, lcl_col, ucl_col, y_col)
        if (!is.null(colour_col)) required_cols <- c(required_cols, colour_col)
        if (!is.null(facet_col)) required_cols <- c(required_cols, facet_col)
      
        missing_cols <- setdiff(required_cols, names(d))
        if (length(missing_cols)) {
          stop(
            "make_forest(): missing column(s): ",
            paste(missing_cols, collapse = ", ")
          )
        }
      
        # Use explicit [[ ]] indexing outside data.table NSE so a data column named
        # `estimate` cannot mask the function argument.
        keep <- (
          is.finite(d[[est_col]]) &
          is.finite(d[[lcl_col]]) &
          is.finite(d[[ucl_col]]) &
          d[[est_col]] > 0 &
          d[[lcl_col]] > 0 &
          d[[ucl_col]] > 0
        )
        d <- d[keep]
      
        aes_base <- aes(
          x = .data[[est_col]],
          y = .data[[y_col]]
        )
      
        if (!is.null(colour_col)) {
          aes_base <- aes(
            x = .data[[est_col]],
            y = .data[[y_col]],
            colour = .data[[colour_col]]
          )
        }
      
        pos <- if (!is.null(colour_col)) {
          position_dodge(width = 0.58)
        } else {
          position_identity()
        }
      
        p <- ggplot(d, aes_base) +
          geom_vline(
            xintercept = 1,
            linetype = "dashed",
            linewidth = 0.6,
            colour = COL_GRAY
          ) +
          geom_errorbar(
            aes(
              xmin = .data[[lcl_col]],
              xmax = .data[[ucl_col]]
            ),
            width = 0.16,
            linewidth = 0.85,
            orientation = "y",
            position = pos
          ) +
          geom_point(
            size = 3.5,
            position = pos
          ) +
          log_or_scale() +
          labs(
            x = xlab,
            y = NULL
          ) +
          theme_pane(
            legend_position = if (!is.null(colour_col)) "bottom" else "none"
          )
      
        if (!is.null(colour_col) && !is.null(colour_values)) {
          p <- p +
            scale_colour_manual(
              values = colour_values,
              name = colour_name,
              guide = guide_legend(
                nrow = legend_rows,
                byrow = TRUE,
                override.aes = list(size = 4)
              )
            )
        }
      
        if (!is.null(facet_col)) {
          p <- p + facet_wrap(vars(.data[[facet_col]]))
        }
      
        p
      }
      
      # ------------------------------------------------------------------------------
      # 4. Core data
      # ------------------------------------------------------------------------------
      
      adj_file <- file.path(
        FAERS_OUT,
        "05_adjusted_models",
        "adjusted_drug_class_models_all_scenarios.csv"
      )
      dis_file <- file.path(
        FAERS_OUT,
        "04_disproportionality",
        "all_scenarios_drug_class_disproportionality.csv"
      )
      cohort_file <- file.path(
        FAERS_OUT,
        "02_cohort",
        "MS_FAERS_analysis_ready_report_DMT_cohort.rds"
      )
      
      ADJ_ALL <- if (file.exists(adj_file)) fread(adj_file) else NULL
      DIS_ALL <- if (file.exists(dis_file)) fread(dis_file) else NULL
      ADJ <- if (!is.null(ADJ_ALL)) select_primary_adjusted(ADJ_ALL) else NULL
      DIS <- if (!is.null(DIS_ALL)) select_primary_disprop(DIS_ALL) else NULL
      
      # Class dictionary fallback.
      class_map <- data.table(
        drug_id = c(
          "OCRELIZUMAB", "OFATUMUMAB", "UBLITUXIMAB",
          "FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD",
          "ALEMTUZUMAB", "CLADRIBINE",
          "DIMETHYL_FUMARATE", "DIROXIMEL_FUMARATE",
          "MONOMETHYL_FUMARATE",
          "NATALIZUMAB",
          "TERIFLUNOMIDE",
          "INTERFERON_BETA_1A", "INTERFERON_BETA_1B",
          "PEGINTERFERON_BETA_1A",
          "GLATIRAMER_ACETATE"
        ),
        dmt_class = c(
          rep("anti_CD20_approved", 3),
          rep("S1P_modulator", 4),
          rep("immune_reconstitution", 2),
          rep("fumarate", 3),
          "alpha4_integrin",
          "DHODH_inhibitor",
          rep("interferon_beta", 3),
          "platform_reference"
        )
      )
      
      endpoint_order <- c(
        "hypogammaglobulinemia",
        "immunoglobulin_decreased_strict",
        "lymphopenia",
        "leukopenia",
        "neutropenia",
        "cytopenia",
        "CD4_lymphocyte_decreased",
        "infection_any",
        "herpes_zoster",
        "herpesvirus",
        "opportunistic_fungal_pjp",
        "serious_opportunistic_excluding_PML",
        "pneumonia",
        "sepsis",
        "severe_infection_like",
        "JC_virus_infection",
        "progressive_multifocal_leukoencephalopathy",
        "hepatitis_B_reactivation",
        "tuberculosis",
        "secondary_immunodeficiency_exploratory"
      )
      
      endpoint_domain <- data.table(
        endpoint = endpoint_order,
        domain = c(
          "Humoral", "Humoral",
          "Cellular/cytopenic", "Cellular/cytopenic",
          "Cellular/cytopenic", "Cellular/cytopenic",
          "Cellular/cytopenic",
          "Infection", "Viral", "Viral",
          "Opportunistic", "Opportunistic",
          "Infection", "Infection", "Infection",
          "Viral", "Viral", "Viral",
          "Opportunistic", "Humoral"
        )
      )
      
      domain_cols <- c(
        "Humoral" = COL_RED,
        "Cellular/cytopenic" = COL_BLUE,
        "Viral" = COL_GREEN,
        "Opportunistic" = COL_ORANGE,
        "Infection" = COL_NAVY
      )
      
      # ==============================================================================
      # MAIN FIGURE 1 — Cohort and phenotype burden
      # ==============================================================================
      
      if (file.exists(cohort_file)) {
        log_msg("Reading primary cohort for Figure 1...")
        C <- readRDS(cohort_file)
        setDT(C)
      
        needed <- c(
          "PRIMARYID", "drug_id", "ROLE_COD", "single_DMT_PS_SS",
          "ms_evidence_primary", "include_primary", "report_year"
        )
      
        if (all(needed %in% names(C))) {
          CP <- C[
            ROLE_COD == "PS" &
            single_DMT_PS_SS == TRUE &
            ms_evidence_primary == TRUE &
            include_primary == TRUE &
            report_year >= 2012
          ]
          CP <- unique(CP, by = "PRIMARYID")
          CP <- merge(CP, class_map, by = "drug_id", all.x = TRUE)
      
          # Figure 1A: class report counts
          D1A <- CP[, .N, by = dmt_class][!is.na(dmt_class)]
          D1A[, class_plot := pretty_class(dmt_class)]
          D1A[, class_plot := forcats::fct_reorder(class_plot, N)]
      
          class_pal <- setNames(
            NPG_CLASS[D1A$dmt_class],
            D1A$class_plot
          )
      
          p1a <- ggplot(
            D1A,
            aes(
              x = N,
              y = class_plot,
              fill = class_plot
            )
          ) +
            geom_col(width = 0.72) +
            geom_text(
              aes(label = scales::comma(N)),
              hjust = -0.08,
              size = 5.0
            ) +
            scale_fill_manual(
              values = class_pal,
              guide = "none"
            ) +
            scale_x_continuous(
              labels = scales::comma,
              expand = expansion(mult = c(0, 0.22))
            ) +
            coord_cartesian(clip = "off") +
            labs(
              x = "Primary MS reports",
              y = NULL
            ) +
            theme_pane(
              legend_position = "none",
              remove_y_grid = TRUE
            ) +
            theme(
              plot.margin = margin(8, 32, 8, 8)
            )
      
          save_pane(
            p1a,
            "Figure1", "Pane_A",
            "Primary single-DMT MS report counts by therapeutic class",
            width = 9.4, height = 5.8
          )
      
          # Figure 1B: individual drug counts
          D1B <- CP[, .N, by = .(drug_id, dmt_class)]
          D1B[, drug_plot := pretty_drug(drug_id)]
          D1B[, drug_plot := forcats::fct_reorder(drug_plot, N)]
          D1B[, class_plot := pretty_class(dmt_class)]
      
          pal_b <- setNames(
            NPG_CLASS[D1B$dmt_class],
            D1B$class_plot
          )
      
          p1b <- ggplot(
            D1B,
            aes(
              x = N,
              y = drug_plot,
              fill = class_plot
            )
          ) +
            geom_col(width = 0.72) +
            scale_fill_manual(
              values = pal_b,
              name = NULL,
              guide = guide_legend(
                nrow = 3,
                byrow = TRUE
              )
            ) +
            scale_x_continuous(
              labels = scales::comma,
              expand = expansion(mult = c(0, 0.12))
            ) +
            coord_cartesian(clip = "off") +
            labs(
              x = "Primary MS reports",
              y = NULL
            ) +
            theme_pane(
              legend_position = "bottom"
            ) +
            theme(
              legend.text = element_text(size = 10.5),
              plot.margin = margin(8, 28, 8, 8)
            )
      
          save_pane(
            p1b,
            "Figure1", "Pane_B",
            "Primary single-DMT MS report counts by individual DMT",
            width = 10.8, height = 8.6
          )
      
          # Figure 1C: endpoint burden
          eps_present <- endpoint_order[endpoint_order %in% names(CP)]
      
          if (length(eps_present)) {
            D1C <- rbindlist(lapply(eps_present, function(ep) {
              z <- CP[[ep]]
              data.table(
                endpoint = ep,
                N = sum(
                  as.integer(z %in% c(TRUE, 1, "TRUE", "1")),
                  na.rm = TRUE
                )
              )
            }))
      
            D1C <- merge(
              D1C,
              endpoint_domain,
              by = "endpoint",
              all.x = TRUE
            )
            D1C[, endpoint_plot := pretty_endpoint(endpoint)]
            D1C[, endpoint_plot := forcats::fct_reorder(endpoint_plot, N)]
      
            p1c <- ggplot(
              D1C,
              aes(
                x = N,
                y = endpoint_plot,
                fill = domain
              )
            ) +
              geom_col(width = 0.72) +
              scale_fill_manual(
                values = domain_cols,
                name = NULL,
                guide = guide_legend(
                  nrow = 2,
                  byrow = TRUE
                )
              ) +
              scale_x_continuous(
                labels = scales::comma,
                expand = expansion(mult = c(0, 0.14))
              ) +
              coord_cartesian(clip = "off") +
              labs(
                x = "Endpoint-positive reports",
                y = NULL
              ) +
              theme_pane(
                legend_position = "bottom"
              ) +
              theme(
                legend.text = element_text(size = 14.5),
                legend.key.width = unit(1.5, "cm"),
                legend.key.height = unit(0.75, "cm"),
                legend.spacing.x = unit(0.35, "cm"),
                plot.margin = margin(8, 30, 10, 8)
              )
      
            save_pane(
              p1c,
              "Figure1", "Pane_C",
              "Primary FAERS endpoint-positive report burden",
              width = 11.6, height = 9.1
            )
          } else {
            record_skip(
              "Figure1", "Pane_C",
              "Primary FAERS endpoint-positive report burden",
              "Endpoint flag columns not found in cohort."
            )
          }
        } else {
          record_skip(
            "Figure1", "Pane_A",
            "Primary single-DMT MS report counts by therapeutic class",
            paste("Missing cohort columns:", paste(setdiff(needed, names(C)), collapse = ", "))
          )
          record_skip(
            "Figure1", "Pane_B",
            "Primary single-DMT MS report counts by individual DMT",
            "Primary cohort could not be reconstructed."
          )
          record_skip(
            "Figure1", "Pane_C",
            "Primary FAERS endpoint-positive report burden",
            "Primary cohort could not be reconstructed."
          )
        }
      } else {
        for (pn in c("Pane_A", "Pane_B", "Pane_C")) {
          record_skip(
            "Figure1", pn,
            "Cohort/endpoint burden pane",
            "Cohort RDS not found."
          )
        }
      }
      
      # ==============================================================================
      # MAIN FIGURE 2 — Primary adjusted phenotype architecture
      # ==============================================================================
      
      if (!is.null(ADJ) &&
          all(c("entity_type", "entity", "endpoint", "OR") %in% names(ADJ))) {
      
        # Figure 2A: class-level heatmap
        class_eps <- c(
          "hypogammaglobulinemia",
          "immunoglobulin_decreased_strict",
          "lymphopenia",
          "leukopenia",
          "neutropenia",
          "cytopenia",
          "infection_any",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp",
          "pneumonia",
          "sepsis",
          "progressive_multifocal_leukoencephalopathy"
        )
      
        D2A <- ADJ[
          entity_type == "class" &
          endpoint %in% class_eps
        ]
      
        if (nrow(D2A)) {
          p2a <- make_heatmap(
            D2A,
            entity_pretty = pretty_class,
            endpoint_order = class_eps,
            limits = c(-3.5, 3.5)
          )
      
          save_pane(
            p2a,
            "Figure2", "Pane_A",
            "Adjusted class-level immune phenotype heatmap",
            width = 10.5, height = 6.0
          )
        } else {
          record_skip(
            "Figure2", "Pane_A",
            "Adjusted class-level immune phenotype heatmap",
            "No class-level adjusted rows."
          )
        }
      
        # Figure 2B: selected drug-level heatmap
        selected_drugs <- c(
          "OCRELIZUMAB", "OFATUMUMAB",
          "FINGOLIMOD", "SIPONIMOD", "OZANIMOD",
          "ALEMTUZUMAB", "CLADRIBINE",
          "NATALIZUMAB",
          "DIMETHYL_FUMARATE", "DIROXIMEL_FUMARATE"
        )
      
        D2B <- ADJ[
          entity_type == "drug" &
          entity %in% selected_drugs &
          endpoint %in% class_eps
        ]
      
        if (nrow(D2B)) {
          p2b <- make_heatmap(
            D2B,
            entity_pretty = pretty_drug,
            endpoint_order = class_eps,
            entity_order = selected_drugs,
            limits = c(-3.5, 3.5)
          )
      
          save_pane(
            p2b,
            "Figure2", "Pane_B",
            "Selected drug-level adjusted immune phenotype heatmap",
            width = 10.7, height = 7.4
          )
        } else {
          record_skip(
            "Figure2", "Pane_B",
            "Selected drug-level adjusted immune phenotype heatmap",
            "No selected drug-level adjusted rows."
          )
        }
      } else {
        record_skip(
          "Figure2", "Pane_A",
          "Adjusted class-level immune phenotype heatmap",
          "Adjusted-model table unavailable."
        )
        record_skip(
          "Figure2", "Pane_B",
          "Selected drug-level adjusted immune phenotype heatmap",
          "Adjusted-model table unavailable."
        )
      }
      
      # ==============================================================================
      # MAIN FIGURE 3 — Mechanism-focused adjusted forest plots
      # ==============================================================================
      
      make_mechanism_forest <- function(
        drug_ids,
        endpoints,
        palette,
        description,
        pane
      ) {
        if (is.null(ADJ)) {
          record_skip(
            "Figure3", pane, description,
            "Adjusted-model table unavailable."
          )
          return(invisible(NULL))
        }
      
        d <- ADJ[
          entity_type == "drug" &
          entity %in% drug_ids &
          endpoint %in% endpoints
        ]
      
        if (!nrow(d)) {
          record_skip(
            "Figure3", pane, description,
            "No matching adjusted rows."
          )
          return(invisible(NULL))
        }
      
        d[, endpoint_plot := pretty_endpoint(endpoint)]
        d[, drug_plot := pretty_drug(entity)]
      
        ep_levels <- pretty_endpoint(endpoints)
        d[, endpoint_plot := factor(
          endpoint_plot,
          levels = rev(ep_levels)
        )]
      
        drug_levels <- pretty_drug(drug_ids)
        d[, drug_plot := factor(
          drug_plot,
          levels = drug_levels
        )]
      
        pal <- setNames(
          palette[seq_along(drug_levels)],
          drug_levels
        )
      
        p <- make_forest(
          d,
          estimate = "OR",
          lcl = "OR025",
          ucl = "OR975",
          y = "endpoint_plot",
          colour = "drug_plot",
          colour_values = pal,
          colour_name = NULL,
          legend_rows = 2,
          xlab = "Adjusted odds ratio (log scale)"
        )
      
        save_pane(
          p,
          "Figure3", pane,
          description,
          width = 9.2,
          height = 7.2
        )
      }
      
      make_mechanism_forest(
        drug_ids = c("OCRELIZUMAB", "OFATUMUMAB", "UBLITUXIMAB"),
        endpoints = c(
          "hypogammaglobulinemia",
          "immunoglobulin_decreased_strict",
          "infection_any",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp",
          "pneumonia",
          "sepsis"
        ),
        palette = c(COL_RED, COL_ORANGE, COL_BROWN),
        description = "Anti-CD20 adjusted phenotype forest plot",
        pane = "Pane_A"
      )
      
      make_mechanism_forest(
        drug_ids = c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD"),
        endpoints = c(
          "lymphopenia",
          "leukopenia",
          "neutropenia",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp",
          "JC_virus_infection"
        ),
        palette = c(COL_BLUE, COL_NAVY, COL_LBLUE, NPG[9]),
        description = "S1P-modulator adjusted phenotype forest plot",
        pane = "Pane_B"
      )
      
      make_mechanism_forest(
        drug_ids = c("ALEMTUZUMAB", "CLADRIBINE"),
        endpoints = c(
          "lymphopenia",
          "leukopenia",
          "neutropenia",
          "cytopenia",
          "herpes_zoster",
          "herpesvirus",
          "opportunistic_fungal_pjp",
          "pneumonia",
          "sepsis"
        ),
        palette = c(COL_GREEN, NPG[8]),
        description = "Immune-reconstitution adjusted phenotype forest plot",
        pane = "Pane_C"
      )
      
      # ==============================================================================
      # MAIN FIGURE 4 — S1P molecular pharmacology
      # ==============================================================================
      
      mol_root <- file.path(FAERS_OUT, "14_molecular_model")
      
      # Figure 4A: receptor potency
      p_file <- file.path(
        mol_root, "02_binding", "S1P_curated_potency_with_weights.csv"
      )
      
      if (file.exists(p_file)) {
        P <- fread(p_file)
        if (all(c("analysis_drug_id", "target_gene", "pActivity") %in% names(P))) {
          P[, drug_plot := pretty_drug(analysis_drug_id)]
          drug_ord <- pretty_drug(
            c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD")
          )
          P[, drug_plot := factor(
            drug_plot,
            levels = rev(drug_ord)
          )]
          P[, target_gene := factor(
            target_gene,
            levels = c("S1PR1", "S1PR3", "S1PR4", "S1PR5")
          )]
      
          if ("right_censored_gt" %in% names(P)) {
            P[, cell_lab := fifelse(
              right_censored_gt == TRUE,
              paste0("<", sprintf("%.1f", pActivity)),
              sprintf("%.1f", pActivity)
            )]
          } else {
            P[, cell_lab := sprintf("%.1f", pActivity)]
          }
      
          p4a <- ggplot(
            P,
            aes(
              x = target_gene,
              y = drug_plot,
              fill = pActivity
            )
          ) +
            geom_tile(
              colour = "white",
              linewidth = 0.55
            ) +
            geom_text(
              aes(label = cell_lab),
              size = 5
            ) +
            scale_fill_gradientn(
              colours = c("white", COL_BLUE, COL_NAVY),
              name = "pActivity"
            ) +
            labs(x = NULL, y = NULL) +
            theme_heat() +
            theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
      
          save_pane(
            p4a,
            "Figure4", "Pane_A",
            "S1P receptor pharmacology potency matrix",
            width = 7.1, height = 4.6
          )
        } else {
          record_skip(
            "Figure4", "Pane_A",
            "S1P receptor pharmacology potency matrix",
            "Required molecular potency columns missing."
          )
        }
      } else {
        record_skip(
          "Figure4", "Pane_A",
          "S1P receptor pharmacology potency matrix",
          "Potency file not found."
        )
      }
      
      # Figure 4B: HPA receptor expression
      e_file <- file.path(
        mol_root,
        "01_expression",
        "HPA_S1P_expression_by_immune_compartment.csv"
      )
      
      if (file.exists(e_file)) {
        E <- fread(e_file)
      
        expr_col <- intersect(
          c(
            "mean_expr_gene_scaled",
            "mean_expr_log2",
            "mean_expression"
          ),
          names(E)
        )
      
        if (length(expr_col) &&
            all(c("target_gene", "immune_compartment") %in% names(E))) {
      
          comps <- c(
            "B_cell", "T_cell", "NK",
            "Cytotoxic", "Myeloid", "Granulocyte", "Integrated"
          )
      
          EE <- E[immune_compartment %in% comps]
          EE[, target_gene := factor(
            target_gene,
            levels = c("S1PR1", "S1PR3", "S1PR4", "S1PR5")
          )]
          EE[, immune_compartment := factor(
            immune_compartment,
            levels = rev(comps)
          )]
      
          p4b <- ggplot(
            EE,
            aes(
              x = target_gene,
              y = immune_compartment,
              fill = .data[[expr_col[1]]]
            )
          ) +
            geom_tile(
              colour = "white",
              linewidth = 0.55
            ) +
            scale_fill_gradientn(
              colours = c("white", COL_GREEN, COL_NAVY),
              name = "Expression"
            ) +
            labs(x = NULL, y = NULL) +
            theme_heat() +
            theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
      
          save_pane(
            p4b,
            "Figure4", "Pane_B",
            "HPA S1P receptor expression across immune compartments",
            width = 7.1, height = 5.4
          )
        } else {
          record_skip(
            "Figure4", "Pane_B",
            "HPA S1P receptor expression across immune compartments",
            "Required expression columns missing."
          )
        }
      } else {
        record_skip(
          "Figure4", "Pane_B",
          "HPA S1P receptor expression across immune compartments",
          "HPA expression file not found."
        )
      }
      
      # Figure 4C: expression-weighted scores
      s_file <- file.path(
        mol_root,
        "03_scores",
        "S1P_expression_weighted_scores.csv"
      )
      
      if (file.exists(s_file)) {
        S <- fread(s_file)
      
        if (all(c(
          "analysis_drug_id",
          "immune_compartment",
          "score_potency_expression"
        ) %in% names(S))) {
      
          comps <- c(
            "B_cell", "T_cell", "NK",
            "Cytotoxic", "Myeloid", "Granulocyte", "Integrated"
          )
          SS <- S[immune_compartment %in% comps]
          SS[, drug_plot := pretty_drug(analysis_drug_id)]
          SS[, drug_plot := factor(
            drug_plot,
            levels = rev(pretty_drug(
              c("FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD")
            ))
          )]
          SS[, immune_compartment := factor(
            immune_compartment,
            levels = comps
          )]
      
          p4c <- ggplot(
            SS,
            aes(
              x = immune_compartment,
              y = drug_plot,
              fill = score_potency_expression
            )
          ) +
            geom_tile(
              colour = "white",
              linewidth = 0.55
            ) +
            scale_fill_gradientn(
              colours = c("white", COL_ORANGE, COL_RED),
              name = "Weighted\nscore"
            ) +
            labs(x = NULL, y = NULL) +
            theme_heat()
      
          save_pane(
            p4c,
            "Figure4", "Pane_C",
            "Expression-weighted S1P receptor-engagement scores",
            width = 8.3, height = 4.9
          )
        } else {
          record_skip(
            "Figure4", "Pane_C",
            "Expression-weighted S1P receptor-engagement scores",
            "Required score columns missing."
          )
        }
      } else {
        record_skip(
          "Figure4", "Pane_C",
          "Expression-weighted S1P receptor-engagement scores",
          "Molecular score file not found."
        )
      }
      
      # Figure 4D: report-level molecular score forest
      m_file <- file.path(
        mol_root,
        "04_models",
        "S1P_prespecified_report_level_score_models.csv"
      )
      
      if (file.exists(m_file)) {
        M <- fread(m_file)
      
        if (all(c(
          "endpoint",
          "OR_per_1_drugSD",
          "OR025",
          "OR975"
        ) %in% names(M))) {
      
          MM <- M[
            is.finite(OR_per_1_drugSD) &
            is.finite(OR025) &
            is.finite(OR975)
          ]
          MM[, endpoint_plot := pretty_endpoint(endpoint)]
          MM[, endpoint_plot := factor(
            endpoint_plot,
            levels = rev(pretty_endpoint(c(
              "lymphopenia",
              "leukopenia",
              "herpes_zoster",
              "herpesvirus",
              "opportunistic_fungal_pjp"
            )))
          )]
          MM[, domain_plot := endpoint_domain$domain[match(MM$endpoint, endpoint_domain$endpoint)]]
          MM <- MM[!is.na(domain_plot)]
      
          p4d <- make_forest(
            MM,
            estimate = "OR_per_1_drugSD",
            lcl = "OR025",
            ucl = "OR975",
            y = "endpoint_plot",
            colour = "domain_plot",
            colour_values = domain_cols,
            colour_name = NULL,
            legend_rows = 1,
            xlab = "OR per 1 drug-SD of molecular score"
          ) +
            theme(
              legend.position = "none",
              plot.margin = margin(10, 26, 20, 12)
            )
      
          save_pane(
            p4d,
            "Figure4", "Pane_D",
            "Supportive report-level molecular-score associations",
            width = 10.2, height = 5.4
          )
        } else {
          record_skip(
            "Figure4", "Pane_D",
            "Supportive report-level molecular-score associations",
            "Required molecular model columns missing."
          )
        }
      } else {
        record_skip(
          "Figure4", "Pane_D",
          "Supportive report-level molecular-score associations",
          "Molecular model output not found."
        )
      }
      
      # ==============================================================================
      # MAIN FIGURE 5 — FAERS/JADER external replication
      # ==============================================================================
      
      j_file <- file.path(
        FAERS_OUT,
        "13_JADER_validation",
        "01_replication",
        "09_FAERS_JADER_core_replication_matched.csv"
      )
      
      if (file.exists(j_file)) {
        J <- fread(j_file)
      
        J[, pair_label := paste(
          ifelse(entity_type == "class", pretty_class(entity), pretty_drug(entity)),
          pretty_endpoint(endpoint),
          sep = " — "
        )]
      
        pair_order <- unique(J$pair_label)
        J[, pair_label := factor(
          pair_label,
          levels = rev(pair_order)
        )]
      
        # 5A crude ROR paired forest
        if (all(c(
          "FAERS_ROR", "FAERS_ROR025", "FAERS_ROR975",
          "JADER_ROR", "JADER_ROR025", "JADER_ROR975"
        ) %in% names(J))) {
      
          JJ <- rbindlist(list(
            J[, .(
              pair_label,
              database = "FAERS",
              estimate = FAERS_ROR,
              lcl = FAERS_ROR025,
              ucl = FAERS_ROR975
            )],
            J[, .(
              pair_label,
              database = "JADER",
              estimate = JADER_ROR,
              lcl = JADER_ROR025,
              ucl = JADER_ROR975
            )]
          ))
      
          pal_db <- c(
            "FAERS" = COL_RED,
            "JADER" = COL_BLUE
          )
      
          p5a <- make_forest(
            JJ,
            estimate = "estimate",
            lcl = "lcl",
            ucl = "ucl",
            y = "pair_label",
            colour = "database",
            colour_values = pal_db,
            colour_name = NULL,
            legend_rows = 1,
            xlab = "Reporting odds ratio (log scale)"
          )
      
          save_pane(
            p5a,
            "Figure5", "Pane_A",
            "Paired FAERS-JADER crude ROR replication forest",
            width = 10.5, height = 8.2
          )
        } else {
          record_skip(
            "Figure5", "Pane_A",
            "Paired FAERS-JADER crude ROR replication forest",
            "Required ROR columns missing."
          )
        }
      
        # 5B adjusted OR paired forest
        if (all(c(
          "FAERS_aOR", "FAERS_aOR025", "FAERS_aOR975",
          "JADER_aOR", "JADER_aOR025", "JADER_aOR975"
        ) %in% names(J))) {
      
          JA <- rbindlist(list(
            J[, .(
              pair_label,
              database = "FAERS",
              estimate = FAERS_aOR,
              lcl = FAERS_aOR025,
              ucl = FAERS_aOR975
            )],
            J[, .(
              pair_label,
              database = "JADER",
              estimate = JADER_aOR,
              lcl = JADER_aOR025,
              ucl = JADER_aOR975
            )]
          ))
      
          pal_db <- c(
            "FAERS" = COL_RED,
            "JADER" = COL_BLUE
          )
      
          p5b <- make_forest(
            JA,
            estimate = "estimate",
            lcl = "lcl",
            ucl = "ucl",
            y = "pair_label",
            colour = "database",
            colour_values = pal_db,
            colour_name = NULL,
            legend_rows = 1,
            xlab = "Adjusted odds ratio (log scale)"
          )
      
          save_pane(
            p5b,
            "Figure5", "Pane_B",
            "Paired FAERS-JADER adjusted OR replication forest",
            width = 10.5, height = 8.2
          )
        } else {
          record_skip(
            "Figure5", "Pane_B",
            "Paired FAERS-JADER adjusted OR replication forest",
            "Required adjusted-OR columns missing."
          )
        }
      
        # 5C adjusted OR scatter
        if (all(c("FAERS_aOR", "JADER_aOR") %in% names(J))) {
          JS <- J[
            is.finite(FAERS_aOR) &
            is.finite(JADER_aOR) &
            FAERS_aOR > 0 &
            JADER_aOR > 0
          ]
      
          if (nrow(JS)) {
            JS[, domain_plot := if ("domain" %in% names(JS)) {
              wrap_legend(domain, 20)
            } else {
              "Core pair"
            }]
      
            p5c <- ggplot(
              JS,
              aes(
                x = log2(FAERS_aOR),
                y = log2(JADER_aOR)
              )
            ) +
              geom_hline(
                yintercept = 0,
                linetype = "dashed",
                linewidth = 0.45,
                colour = COL_GRAY
              ) +
              geom_vline(
                xintercept = 0,
                linetype = "dashed",
                linewidth = 0.45,
                colour = COL_GRAY
              ) +
              geom_abline(
                slope = 1,
                intercept = 0,
                linetype = "dotted",
                linewidth = 0.65,
                colour = COL_NAVY
              ) +
              geom_point(
                size = 4,
                colour = COL_RED
              ) +
              labs(
                x = "FAERS log2 adjusted OR",
                y = "JADER log2 adjusted OR"
              ) +
              theme_pane(
                legend_position = "none",
                remove_y_grid = FALSE
              )
      
            save_pane(
              p5c,
              "Figure5", "Pane_C",
              "FAERS versus JADER adjusted-effect concordance",
              width = 6.5, height = 6.2
            )
          }
        }
      
        # 5D replication summary bars
        finite_ror <- J[
          is.finite(FAERS_ROR) &
          is.finite(JADER_ROR)
        ]
      
        n_ror <- nrow(finite_ror)
        dir_n <- sum(
          sign(log(finite_ror$FAERS_ROR)) ==
          sign(log(finite_ror$JADER_ROR)),
          na.rm = TRUE
        )
        strict_n <- sum(
          finite_ror$FAERS_ROR025 > 1 &
          finite_ror$JADER_ROR025 > 1,
          na.rm = TRUE
        )
      
        finite_adj <- J[
          is.finite(FAERS_aOR) &
          is.finite(JADER_aOR)
        ]
      
        n_adj <- nrow(finite_adj)
        adj_dir_n <- sum(
          sign(log(finite_adj$FAERS_aOR)) ==
          sign(log(finite_adj$JADER_aOR)),
          na.rm = TRUE
        )
      
        D5D <- data.table(
          metric = c(
            "ROR direction\nconcordance",
            "Positive ROR in\nboth databases",
            "Adjusted OR direction\nconcordance"
          ),
          percent = c(
            if (n_ror) 100 * dir_n / n_ror else NA_real_,
            if (n_ror) 100 * strict_n / n_ror else NA_real_,
            if (n_adj) 100 * adj_dir_n / n_adj else NA_real_
          ),
          numerator = c(dir_n, strict_n, adj_dir_n),
          denominator = c(n_ror, n_ror, n_adj)
        )
      
        D5D[, metric := factor(metric, levels = metric)]
      
        p5d <- ggplot(
          D5D,
          aes(
            x = metric,
            y = percent,
            fill = metric
          )
        ) +
          geom_col(width = 0.66) +
          geom_text(
            aes(
              label = paste0(
                numerator, "/", denominator,
                "\n", sprintf("%.1f%%", percent)
              )
            ),
            vjust = -0.25,
            size = 5.1
          ) +
          scale_fill_manual(
            values = c(COL_RED, COL_BLUE, COL_GREEN),
            guide = "none"
          ) +
          scale_y_continuous(
            limits = c(0, 114),
            breaks = c(0, 25, 50, 75, 100),
            labels = function(x) paste0(x, "%"),
            expand = c(0, 0)
          ) +
          labs(
            x = NULL,
            y = "Replicated comparisons"
          ) +
          theme_pane(
            legend_position = "none",
            remove_y_grid = TRUE
          ) +
          theme(
            axis.text.x = element_text(
              size = 14,
              face = "bold",
              lineheight = 0.95,
              margin = margin(t = 6)
            ),
            plot.margin = margin(10, 14, 18, 12)
          )
      
        save_pane(
          p5d,
          "Figure5", "Pane_D",
          "Cross-database replication summary",
          width = 8.4, height = 6.0
        )
      } else {
        for (pn in c("Pane_A", "Pane_B", "Pane_C", "Pane_D")) {
          record_skip(
            "Figure5", pn,
            "FAERS-JADER external validation pane",
            "Matched replication file not found."
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S1 — Full adjusted drug × endpoint heatmap
      # ==============================================================================
      
      if (!is.null(ADJ) &&
          all(c("entity_type", "entity", "endpoint", "OR") %in% names(ADJ))) {
      
        DS1 <- ADJ[
          entity_type == "drug" &
          entity %in% class_map$drug_id &
          endpoint %in% endpoint_order
        ]
      
        if (nrow(DS1)) {
          drug_order_full <- class_map$drug_id
      
          ps1 <- make_heatmap(
            DS1,
            entity_pretty = pretty_drug,
            endpoint_order = endpoint_order,
            entity_order = drug_order_full,
            limits = c(-4, 4)
          ) +
            theme(
              axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                vjust = 1,
                size = 14.5
              ),
              plot.margin = margin(10, 20, 28, 10)
            )
      
          save_pane(
            ps1,
            "FigureS1", "Pane_A",
            "Full adjusted drug-by-endpoint phenotype heatmap",
            width = 15.2, height = 10.8,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S2 — Full primary ROR drug × endpoint heatmap
      # ==============================================================================
      
      if (!is.null(DIS) &&
          all(c("entity_type", "entity", "endpoint", "ROR") %in% names(DIS))) {
      
        DS2 <- DIS[
          entity_type == "drug" &
          entity %in% class_map$drug_id &
          endpoint %in% endpoint_order
        ]
      
        if (nrow(DS2)) {
          tmp <- copy(DS2)
          tmp[, OR := ROR]
          if ("FDR_ROR" %in% names(tmp)) {
            tmp[, FDR := FDR_ROR]
          } else {
            tmp[, FDR := NA_real_]
          }
      
          ps2 <- make_heatmap(
            tmp,
            entity_pretty = pretty_drug,
            endpoint_order = endpoint_order,
            entity_order = class_map$drug_id,
            limits = c(-4, 4)
          ) +
            guides(
              fill = guide_colourbar(
                title = "log2 ROR"
              )
            )
      
          save_pane(
            ps2,
            "FigureS2", "Pane_A",
            "Full primary ROR drug-by-endpoint heatmap",
            width = 13.5, height = 10.2,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S3 — Scenario robustness for sentinel associations
      # ==============================================================================
      
      if (!is.null(ADJ_ALL) &&
          all(c(
            "scenario", "entity_type", "entity", "endpoint",
            "OR", "OR025", "OR975"
          ) %in% names(ADJ_ALL))) {
      
        sentinel <- data.table(
          entity_type = c(
            "drug", "drug", "drug", "drug", "drug", "drug"
          ),
          entity = c(
            "OCRELIZUMAB",
            "FINGOLIMOD",
            "SIPONIMOD",
            "ALEMTUZUMAB",
            "CLADRIBINE",
            "NATALIZUMAB"
          ),
          endpoint = c(
            "hypogammaglobulinemia",
            "lymphopenia",
            "lymphopenia",
            "neutropenia",
            "lymphopenia",
            "progressive_multifocal_leukoencephalopathy"
          )
        )
      
        AS <- copy(ADJ_ALL)
      
        if ("model_label" %in% names(AS)) {
          AS <- AS[model_label == "core_demographic_calendar"]
        }
        if ("term" %in% names(AS)) {
          AS <- AS[term == "exposure_x"]
        }
      
        AS <- merge(
          AS,
          sentinel,
          by = c("entity_type", "entity", "endpoint")
        )
      
        if (nrow(AS)) {
          AS[, pair_plot := paste(
            pretty_drug(entity),
            pretty_endpoint(endpoint),
            sep = " — "
          )]
          AS[, pair_plot := factor(
            pair_plot,
            levels = rev(unique(pair_plot))
          )]
      
          scenario_labels <- c(
            "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" =
              "Primary PS",
            "SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS" =
              "PS/SS contemporary",
            "SENS_PS_SS_SINGLE_APPROVED_PLUS_RITUXIMAB_FULL" =
              "PS/SS + rituximab",
            "SENS_PS_SS_SINGLE_CONTEMPORARY_PLUS_RITUXIMAB_MITOX_FULL" =
              "PS/SS + historical"
          )
      
          AS[, scenario_plot := ifelse(
            scenario %in% names(scenario_labels),
            scenario_labels[scenario],
            wrap_legend(scenario, 18)
          )]
      
          scen_levels <- unique(AS$scenario_plot)
          AS[, scenario_plot := factor(
            scenario_plot,
            levels = scen_levels
          )]
      
          pal_scen <- setNames(
            NPG[seq_along(scen_levels)],
            scen_levels
          )
      
          ps3 <- make_forest(
            AS,
            estimate = "OR",
            lcl = "OR025",
            ucl = "OR975",
            y = "pair_plot",
            colour = "scenario_plot",
            colour_values = pal_scen,
            colour_name = NULL,
            legend_rows = 2,
            xlab = "Adjusted odds ratio (log scale)"
          )
      
          save_pane(
            ps3,
            "FigureS3", "Pane_A",
            "Cross-scenario robustness of sentinel FAERS associations",
            width = 10.2, height = 6.8,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S4 — Reporter-type sensitivity
      # ==============================================================================
      
      # The minor-analysis reporter table changed schema during project development.
      # Rather than rely on one exact filename/column set, discover and normalize the
      # available reporter-sensitivity output by BOTH filename and column contents.
      
      pick_col <- function(nms, exact = character(), regex = character()) {
        low <- tolower(nms)
        if (length(exact)) {
          for (e in tolower(exact)) {
            hit <- which(low == e)
            if (length(hit)) return(nms[hit[1]])
          }
        }
        if (length(regex)) {
          for (rx in regex) {
            hit <- which(grepl(rx, nms, ignore.case = TRUE, perl = TRUE))
            if (length(hit)) return(nms[hit[1]])
          }
        }
        NA_character_
      }
      
      csv_files_all <- all_files[grepl("\\.csv$", all_files, ignore.case = TRUE)]
      
      normalize_reporter_output <- function(path) {
        X <- tryCatch(fread(path), error = function(e) NULL)
        if (is.null(X) || !nrow(X)) return(NULL)
      
        # Reporter-stratum column: first use names, then inspect values.
        reporter_candidates <- names(X)[grepl(
          "reporter|subset|strat|population|group",
          names(X), ignore.case = TRUE
        )]
        value_candidates <- names(X)[vapply(X, function(v) {
          zz <- tolower(as.character(v))
          any(grepl("hcp|health.*care|consumer", zz), na.rm = TRUE)
        }, logical(1))]
        reporter_candidates <- unique(c(reporter_candidates, value_candidates))
      
        reporter_col <- NA_character_
        if (length(reporter_candidates)) {
          for (cc in reporter_candidates) {
            zz <- tolower(as.character(X[[cc]]))
            if (any(grepl("hcp|health.*care|consumer", zz), na.rm = TRUE)) {
              reporter_col <- cc
              break
            }
          }
        }
        if (is.na(reporter_col)) return(NULL)
      
        endpoint_col <- pick_col(
          names(X),
          exact = c("endpoint", "AE_group", "outcome"),
          regex = c("endpoint", "ae[_ ]?group", "outcome")
        )
        if (is.na(endpoint_col)) return(NULL)
      
        entity_col <- pick_col(
          names(X),
          exact = c("entity", "drug_id", "class_id", "target"),
          regex = c("^entity$", "drug.*id", "class.*id", "^target$")
        )
        entity_type_col <- pick_col(
          names(X),
          exact = c("entity_type"),
          regex = c("entity.*type")
        )
      
        # Prefer a directly reported OR/aOR and 95% CI.
        or_col <- pick_col(
          names(X),
          exact = c("OR", "aOR", "adjusted_OR"),
          regex = c("^a?or$", "adjusted.*or$", "or.*estimate")
        )
        lcl_col <- pick_col(
          names(X),
          exact = c("OR025", "OR_025", "LCL", "lower", "CI_lower"),
          regex = c("or.*025", "or.*lower", "lower.*95", "ci.*lower", "(^|_)lcl($|_)")
        )
        ucl_col <- pick_col(
          names(X),
          exact = c("OR975", "OR_975", "UCL", "upper", "CI_upper"),
          regex = c("or.*975", "or.*upper", "upper.*95", "ci.*upper", "(^|_)ucl($|_)")
        )
      
        if (!is.na(or_col) && !is.na(lcl_col) && !is.na(ucl_col)) {
          X[, estimate_plot__ := suppressWarnings(as.numeric(get(or_col)))]
          X[, lcl_plot__ := suppressWarnings(as.numeric(get(lcl_col)))]
          X[, ucl_plot__ := suppressWarnings(as.numeric(get(ucl_col)))]
        } else {
          # Fallback: bias-reduced/logistic model coefficient + SE.
          beta_col <- pick_col(
            names(X),
            exact = c("estimate", "beta", "coefficient", "coef"),
            regex = c("^estimate$", "^beta$", "coefficient", "^coef$")
          )
          se_col <- pick_col(
            names(X),
            exact = c("SE", "std_error", "std.error", "standard_error"),
            regex = c("(^|_)se($|_)", "std.*error", "standard.*error")
          )
          if (is.na(beta_col) || is.na(se_col)) return(NULL)
      
          X[, beta_plot__ := suppressWarnings(as.numeric(get(beta_col)))]
          X[, se_plot__ := suppressWarnings(as.numeric(get(se_col)))]
          X[, estimate_plot__ := exp(beta_plot__)]
          X[, lcl_plot__ := exp(beta_plot__ - 1.96 * se_plot__)]
          X[, ucl_plot__ := exp(beta_plot__ + 1.96 * se_plot__)]
        }
      
        X[, reporter_plot__ := as.character(get(reporter_col))]
        X[, endpoint_plot__ := as.character(get(endpoint_col))]
        X[, entity_plot_raw__ := if (!is.na(entity_col)) {
          as.character(get(entity_col))
        } else {
          "Overall"
        }]
        X[, entity_type_raw__ := if (!is.na(entity_type_col)) {
          as.character(get(entity_type_col))
        } else {
          NA_character_
        }]
        X[, source_file__ := basename(path)]
      
        X[
          is.finite(estimate_plot__) &
          is.finite(lcl_plot__) &
          is.finite(ucl_plot__) &
          estimate_plot__ > 0 &
          lcl_plot__ > 0 &
          ucl_plot__ > 0
        ]
      }
      
      reporter_candidates <- csv_files_all[
        grepl("reporter", basename(csv_files_all), ignore.case = TRUE)
      ]
      
      # The actual minor-analysis table has reporter information in its contents even
      # if its filename differs; inspect small/medium CSVs when needed.
      if (!length(reporter_candidates)) {
        reporter_candidates <- csv_files_all[
          file.info(csv_files_all)$size < 25 * 1024^2
        ]
      }
      
      REP_NORM <- NULL
      reporter_source <- NA_character_
      for (ff in reporter_candidates) {
        Z <- normalize_reporter_output(ff)
        if (!is.null(Z) && nrow(Z)) {
          # Require both HCP and consumer-like levels for the intended sensitivity.
          vv <- tolower(unique(Z$reporter_plot__))
          has_hcp <- any(grepl("hcp|health.*care", vv))
          has_cons <- any(grepl("consumer", vv))
          if (has_hcp && has_cons) {
            REP_NORM <- Z
            reporter_source <- ff
            break
          }
        }
      }
      
      if (!is.null(REP_NORM) && nrow(REP_NORM)) {
        R <- copy(REP_NORM)
      
        R[, reporter_plot := fcase(
          grepl("hcp|health.*care", reporter_plot__, ignore.case = TRUE), "HCP reporters",
          grepl("consumer", reporter_plot__, ignore.case = TRUE), "Consumer reporters",
          default = reporter_plot__
        )]
      
        R[, endpoint_plot := pretty_endpoint(endpoint_plot__)]
        R[, entity_pretty__ := fifelse(
          grepl("class", entity_type_raw__, ignore.case = TRUE),
          pretty_class(entity_plot_raw__),
          pretty_drug(entity_plot_raw__)
        )]
        R[entity_plot_raw__ == "Overall", entity_pretty__ := "Overall"]
        R[, pair_plot := paste(entity_pretty__, endpoint_plot, sep = " — ")]
      
        # Keep the biologically central reporter-sensitivity comparisons. If the
        # source uses a different naming scheme, fall back to the best-supported rows.
        focus_entities <- c(
          "anti_CD20_approved", "OCRELIZUMAB", "OFATUMUMAB",
          "S1P_modulator", "FINGOLIMOD", "SIPONIMOD",
          "ALEMTUZUMAB", "CLADRIBINE", "NATALIZUMAB"
        )
        focus_eps <- c(
          "hypogammaglobulinemia",
          "immunoglobulin_decreased_strict",
          "lymphopenia",
          "leukopenia",
          "neutropenia",
          "opportunistic_fungal_pjp",
          "progressive_multifocal_leukoencephalopathy"
        )
      
        R_focus <- R[
          entity_plot_raw__ %in% focus_entities &
          endpoint_plot__ %in% focus_eps
        ]
      
        if (uniqueN(R_focus$pair_plot) >= 4) {
          R <- R_focus
        }
      
        # Avoid an unreadable 37-pair panel; preserve complete results in the source
        # table while displaying up to 14 distinct biologically informative pairs.
        if (uniqueN(R$pair_plot) > 14) {
          support_col <- pick_col(
            names(R),
            exact = c("target_event_cases", "events", "a", "n_events"),
            regex = c("target.*event", "^events$", "^a$", "n.*event")
          )
          if (!is.na(support_col)) {
            ord <- R[, .(
              support__ = max(suppressWarnings(as.numeric(get(support_col))), na.rm = TRUE)
            ), by = pair_plot][order(-support__)]
            keep_pairs <- ord$pair_plot[seq_len(min(14, nrow(ord)))]
            R <- R[pair_plot %in% keep_pairs]
          } else {
            keep_pairs <- unique(R$pair_plot)[seq_len(14)]
            R <- R[pair_plot %in% keep_pairs]
          }
        }
      
        R[, pair_plot := factor(pair_plot, levels = rev(unique(pair_plot)))]
        R[, reporter_plot := factor(
          reporter_plot,
          levels = c("HCP reporters", "Consumer reporters")
        )]
      
        pal_rep <- c(
          "HCP reporters" = COL_RED,
          "Consumer reporters" = COL_BLUE
        )
      
        ps4 <- make_forest(
          R,
          estimate = "estimate_plot__",
          lcl = "lcl_plot__",
          ucl = "ucl_plot__",
          y = "pair_plot",
          colour = "reporter_plot",
          colour_values = pal_rep,
          colour_name = NULL,
          legend_rows = 1,
          xlab = "Adjusted odds ratio (log scale)"
        )
      
        save_pane(
          ps4,
          "FigureS4", "Pane_A",
          paste0(
            "Reporter-type sensitivity analysis; source: ",
            basename(reporter_source)
          ),
          width = 10.4, height = 8.0,
          supplement = TRUE
        )
      } else {
        # Last-resort but still scientifically meaningful fallback: reporter-group
        # endpoint burden in the frozen primary cohort. This guarantees a pane while
        # explicitly avoiding fabrication of an unavailable effect estimate.
        if (exists("CP") && "reporter_group" %in% names(CP)) {
          focus_eps <- intersect(c(
            "hypogammaglobulinemia",
            "immunoglobulin_decreased_strict",
            "lymphopenia",
            "opportunistic_fungal_pjp",
            "progressive_multifocal_leukoencephalopathy"
          ), names(CP))
      
          if (length(focus_eps)) {
            RR <- rbindlist(lapply(focus_eps, function(ep) {
              CP[, .(
                n_reports = .N,
                events = sum(as.integer(get(ep) %in% c(TRUE, 1, "TRUE", "1")), na.rm = TRUE)
              ), by = reporter_group][, endpoint := ep]
            }), fill = TRUE)
            RR[, reporter_plot := fcase(
              reporter_group %in% c("physician", "pharmacist", "nurse"), "HCP reporters",
              reporter_group == "consumer", "Consumer reporters",
              default = NA_character_
            )]
            RR <- RR[!is.na(reporter_plot)]
            RR <- RR[, .(
              n_reports = sum(n_reports),
              events = sum(events)
            ), by = .(endpoint, reporter_plot)]
            RR[, event_rate_per_1000 := 1000 * events / pmax(n_reports, 1)]
            RR[, endpoint_plot := factor(
              pretty_endpoint(endpoint),
              levels = rev(pretty_endpoint(focus_eps))
            )]
      
            ps4 <- ggplot(
              RR,
              aes(
                x = event_rate_per_1000,
                y = endpoint_plot,
                colour = reporter_plot
              )
            ) +
              geom_point(
                size = 3.5,
                position = position_dodge(width = 0.55)
              ) +
              scale_colour_manual(
                values = c(
                  "HCP reporters" = COL_RED,
                  "Consumer reporters" = COL_BLUE
                ),
                name = NULL
              ) +
              labs(
                x = "Endpoint reports per 1,000 primary reports",
                y = NULL
              ) +
              theme_pane(legend_position = "bottom")
      
            save_pane(
              ps4,
              "FigureS4", "Pane_A",
              "Reporter-group descriptive endpoint burden fallback",
              width = 9.2, height = 6.2,
              supplement = TRUE
            )
          }
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S5 — Deduplication robustness
      # ==============================================================================
      
      # Support both wide and long minor-analysis deduplication tables. The original
      # v1/v1.2 figure script assumed paired ROR columns; the actual project output can
      # instead be stored in long form.
      
      dedup_candidates <- csv_files_all[
        grepl(
          "dedup|duplicate|rb_dup|robust",
          basename(csv_files_all),
          ignore.case = TRUE
        )
      ]
      
      normalize_dedup_output <- function(path) {
        X <- tryCatch(fread(path), error = function(e) NULL)
        if (is.null(X) || !nrow(X)) return(NULL)
      
        nms <- names(X)
      
        # ---- Wide format ---------------------------------------------------------
        primary_col <- pick_col(
          nms,
          regex = c(
            "primary.*ror", "ror.*primary", "default.*ror", "ror.*default"
          )
        )
        strict_col <- pick_col(
          nms,
          regex = c(
            "strict.*ror", "ror.*strict", "susp.*ror", "ror.*susp",
            "only.*susp.*ror", "ror.*only.*susp"
          )
        )
      
        if (!is.na(primary_col) && !is.na(strict_col)) {
          return(data.table(
            primary_ROR__ = suppressWarnings(as.numeric(X[[primary_col]])),
            strict_ROR__ = suppressWarnings(as.numeric(X[[strict_col]])),
            source_file__ = basename(path)
          ))
        }
      
        # ---- Long format ---------------------------------------------------------
        ror_col <- pick_col(nms, exact = c("ROR"), regex = c("^ror$"))
        rule_col <- pick_col(
          nms,
          exact = c("dedup_rule", "deduplication_rule", "rule", "subset", "analysis"),
          regex = c("dedup.*rule", "duplicate.*rule", "^rule$", "^subset$", "^analysis$")
        )
      
        if (!is.na(ror_col) && !is.na(rule_col)) {
          vals <- unique(as.character(X[[rule_col]]))
          primary_level <- vals[grepl(
            "primary|default|rb_duplicates$|rule_based$",
            vals, ignore.case = TRUE
          )][1]
          strict_level <- vals[grepl(
            "strict|only.*susp|susp.*only|rb_duplicates_only_susp|stricter",
            vals, ignore.case = TRUE
          )][1]
      
          if (!is.na(primary_level) && !is.na(strict_level)) {
            id_cols <- intersect(
              c("entity_type", "entity", "endpoint", "drug_id", "class_id", "AE_group"),
              names(X)
            )
            if (!length(id_cols)) {
              X[, row_order__ := seq_len(.N), by = get(rule_col)]
              id_cols <- "row_order__"
            }
      
            XX <- X[get(rule_col) %in% c(primary_level, strict_level)]
            XX[, variant__ := fifelse(
              get(rule_col) == primary_level,
              "primary",
              "strict"
            )]
            XX[, ror__ := suppressWarnings(as.numeric(get(ror_col)))]
            XX[, id__ := do.call(paste, c(.SD, sep = "||")), .SDcols = id_cols]
      
            W <- dcast(
              XX,
              id__ ~ variant__,
              value.var = "ror__",
              fun.aggregate = function(z) z[1]
            )
      
            if (all(c("primary", "strict") %in% names(W))) {
              return(data.table(
                primary_ROR__ = W$primary,
                strict_ROR__ = W$strict,
                source_file__ = basename(path)
              ))
            }
          }
        }
      
        NULL
      }
      
      DED_NORM <- NULL
      dedup_source <- NA_character_
      for (ff in dedup_candidates) {
        Z <- normalize_dedup_output(ff)
        if (!is.null(Z)) {
          Z <- Z[
            is.finite(primary_ROR__) &
            is.finite(strict_ROR__) &
            primary_ROR__ > 0 &
            strict_ROR__ > 0
          ]
          if (nrow(Z) >= 10) {
            DED_NORM <- Z
            dedup_source <- ff
            break
          }
        }
      }
      
      if (!is.null(DED_NORM) && nrow(DED_NORM)) {
        DD <- copy(DED_NORM)
        DD[, ratio__ := strict_ROR__ / primary_ROR__]
        med_ratio <- median(DD$ratio__, na.rm = TRUE)
        rho <- suppressWarnings(cor(
          log2(DD$primary_ROR__),
          log2(DD$strict_ROR__),
          method = "spearman",
          use = "complete.obs"
        ))
      
        ps5 <- ggplot(
          DD,
          aes(
            x = log2(primary_ROR__),
            y = log2(strict_ROR__)
          )
        ) +
          geom_hline(
            yintercept = 0,
            linetype = "dashed",
            linewidth = 0.45,
            colour = COL_GRAY
          ) +
          geom_vline(
            xintercept = 0,
            linetype = "dashed",
            linewidth = 0.45,
            colour = COL_GRAY
          ) +
          geom_abline(
            slope = 1,
            intercept = 0,
            linetype = "dotted",
            linewidth = 0.7,
            colour = COL_NAVY
          ) +
          geom_point(
            size = 2.8,
            alpha = 0.65,
            colour = COL_RED
          ) +
          annotate(
            "text",
            x = -Inf,
            y = Inf,
            hjust = -0.05,
            vjust = 1.3,
            size = 5,
            label = paste0(
              "n = ", nrow(DD),
              "\nSpearman ρ = ", sprintf("%.3f", rho),
              "\nMedian ROR ratio = ", sprintf("%.3f", med_ratio)
            )
          ) +
          labs(
            x = "Primary deduplication log2 ROR",
            y = "Stricter deduplication log2 ROR"
          ) +
          theme_pane(legend_position = "none")
      
        save_pane(
          ps5,
          "FigureS5", "Pane_A",
          paste0(
            "Deduplication robustness scatter plot; source: ",
            basename(dedup_source)
          ),
          width = 7.0, height = 6.6,
          supplement = TRUE
        )
      } else {
        # Fallback to any minor-analysis summary containing unchanged/changed counts.
        summary_candidates <- dedup_candidates[file.info(dedup_candidates)$size < 5 * 1024^2]
        made_s5 <- FALSE
        for (ff in summary_candidates) {
          X <- tryCatch(fread(ff), error = function(e) NULL)
          if (is.null(X) || !nrow(X)) next
      
          same_col <- pick_col(
            names(X),
            regex = c("same.*signal", "signal.*same", "unchanged", "concord")
          )
          if (!is.na(same_col)) {
            v <- X[[same_col]]
            if (is.logical(v) || all(na.omit(unique(v)) %in% c(0, 1, TRUE, FALSE))) {
              same_n <- sum(as.logical(v), na.rm = TRUE)
              changed_n <- sum(!as.logical(v), na.rm = TRUE)
              DB <- data.table(
                status = c("Unchanged", "Changed"),
                n = c(same_n, changed_n)
              )
              DB[, pct := 100 * n / sum(n)]
      
              ps5 <- ggplot(DB, aes(x = status, y = pct, fill = status)) +
                geom_col(width = 0.65) +
                geom_text(
                  aes(label = paste0(n, "\n", sprintf("%.1f%%", pct))),
                  vjust = -0.25,
                  size = 5.2
                ) +
                scale_fill_manual(
                  values = c("Unchanged" = COL_BLUE, "Changed" = COL_RED),
                  guide = "none"
                ) +
                scale_y_continuous(
                  limits = c(0, 108),
                  labels = function(x) paste0(x, "%")
                ) +
                labs(x = NULL, y = "Signal classification") +
                theme_pane(legend_position = "none")
      
              save_pane(
                ps5,
                "FigureS5", "Pane_A",
                paste0("Deduplication signal-classification robustness; source: ", basename(ff)),
                width = 6.4, height = 5.8,
                supplement = TRUE
              )
              made_s5 <- TRUE
              break
            }
          }
        }
      
        if (!made_s5) {
          # This should be exceptional; record a diagnostic pane rather than silently
          # omitting S5 from the supplement.
          diag <- data.table(
            candidate = basename(dedup_candidates),
            size_kb = round(file.info(dedup_candidates)$size / 1024, 1)
          )
          fwrite(diag, file.path(FIG_ROOT, "S5_dedup_source_diagnostics.csv"))
      
          ps5 <- ggplot() +
            annotate(
              "text", x = 0, y = 0,
              label = "Deduplication robustness source table\nrequires schema review",
              size = 6
            ) +
            xlim(-1, 1) + ylim(-1, 1) +
            theme_void(base_size = BASE_SIZE)
      
          save_pane(
            ps5,
            "FigureS5", "Pane_A",
            "Diagnostic placeholder; see S5_dedup_source_diagnostics.csv",
            width = 6.8, height = 4.8,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S6 — Corticosteroid/immunosuppressant sensitivity
      # ==============================================================================
      
      # The sensitivity estimates are already in the validated adjusted-model table:
      # model_label = core_demographic_calendar versus
      # model_label = steroid_immunosuppressant_sensitivity. Therefore S6 can be
      # generated deterministically without guessing a separate filename.
      
      made_s6 <- FALSE
      
      if (!is.null(ADJ_ALL) &&
          all(c(
            "scenario", "model_label", "term", "entity_type",
            "entity", "endpoint", "OR"
          ) %in% names(ADJ_ALL))) {
      
        SX <- copy(ADJ_ALL)[
          scenario == "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" &
          term == "exposure_x" &
          model_label %in% c(
            "core_demographic_calendar",
            "steroid_immunosuppressant_sensitivity"
          )
        ]
      
        SX[, OR_num__ := suppressWarnings(as.numeric(OR))]
        SX <- SX[is.finite(OR_num__) & OR_num__ > 0]
      
        if (nrow(SX)) {
          id_cols <- c("entity_type", "entity", "endpoint")
          W <- dcast(
            SX,
            entity_type + entity + endpoint ~ model_label,
            value.var = "OR_num__",
            fun.aggregate = function(z) z[1]
          )
      
          if (all(c(
            "core_demographic_calendar",
            "steroid_immunosuppressant_sensitivity"
          ) %in% names(W))) {
      
            W <- W[
              is.finite(core_demographic_calendar) &
              is.finite(steroid_immunosuppressant_sensitivity) &
              core_demographic_calendar > 0 &
              steroid_immunosuppressant_sensitivity > 0
            ]
      
            if (nrow(W)) {
              W[, relative_change_pct__ := 100 * (
                steroid_immunosuppressant_sensitivity /
                core_demographic_calendar - 1
              )]
              med_abs_change <- median(abs(W$relative_change_pct__), na.rm = TRUE)
              rho <- suppressWarnings(cor(
                log2(W$core_demographic_calendar),
                log2(W$steroid_immunosuppressant_sensitivity),
                method = "spearman",
                use = "complete.obs"
              ))
      
              ps6 <- ggplot(
                W,
                aes(
                  x = log2(core_demographic_calendar),
                  y = log2(steroid_immunosuppressant_sensitivity)
                )
              ) +
                geom_hline(
                  yintercept = 0,
                  linetype = "dashed",
                  linewidth = 0.45,
                  colour = COL_GRAY
                ) +
                geom_vline(
                  xintercept = 0,
                  linetype = "dashed",
                  linewidth = 0.45,
                  colour = COL_GRAY
                ) +
                geom_abline(
                  slope = 1,
                  intercept = 0,
                  linetype = "dotted",
                  linewidth = 0.7,
                  colour = COL_NAVY
                ) +
                geom_point(
                  size = 2.8,
                  alpha = 0.65,
                  colour = COL_GREEN
                ) +
                annotate(
                  "text",
                  x = -Inf,
                  y = Inf,
                  hjust = -0.05,
                  vjust = 1.3,
                  size = 5,
                  label = paste0(
                    "n = ", nrow(W),
                    "\nSpearman ρ = ", sprintf("%.3f", rho),
                    "\nMedian |OR change| = ", sprintf("%.1f%%", med_abs_change)
                  )
                ) +
                labs(
                  x = "Primary-model log2 adjusted OR",
                  y = "Log2 OR with steroid/IS adjustment"
                ) +
                theme_pane(legend_position = "none") +
                theme(
                  plot.margin = margin(10, 16, 12, 20)
                )
      
              save_pane(
                ps6,
                "FigureS6", "Pane_A",
                "Corticosteroid/immunosuppressant adjusted-model sensitivity",
                width = 8.6, height = 6.8,
                supplement = TRUE
              )
              made_s6 <- TRUE
            }
          }
        }
      }
      
      # Guaranteed fallback: concomitant-steroid prevalence by DMT from the validated
      # descriptive table. This is used only if the paired model rows are unavailable.
      if (!made_s6) {
        steroid_desc_file <- file.path(
          FAERS_OUT,
          "03_descriptive",
          "reports_and_conmeds_by_drug_and_scenario.csv"
        )
      
        if (file.exists(steroid_desc_file)) {
          SD <- fread(steroid_desc_file)
          if (all(c("scenario", "drug_id", "steroid_C_pct") %in% names(SD))) {
            SD <- SD[
              scenario == "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" &
              is.finite(steroid_C_pct)
            ]
            SD[, drug_plot := pretty_drug(drug_id)]
            SD[, drug_plot := forcats::fct_reorder(drug_plot, steroid_C_pct)]
      
            ps6 <- ggplot(
              SD,
              aes(
                x = steroid_C_pct,
                y = drug_plot
              )
            ) +
              geom_col(
                width = 0.7,
                fill = COL_GREEN
              ) +
              scale_x_continuous(
                labels = function(x) paste0(x, "%"),
                expand = expansion(mult = c(0, 0.08))
              ) +
              labs(
                x = "Concomitant systemic corticosteroid/ACTH reports",
                y = NULL
              ) +
              theme_pane(legend_position = "none") +
              theme(plot.margin = margin(10, 16, 12, 12))
      
            save_pane(
              ps6,
              "FigureS6", "Pane_A",
              "Concomitant systemic corticosteroid/ACTH prevalence by DMT",
              width = 10.0, height = 7.5,
              supplement = TRUE
            )
            made_s6 <- TRUE
          }
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S7 — Time to onset
      # ==============================================================================
      
      made_s7 <- FALSE
      
      if (file.exists(cohort_file)) {
        CTTO <- readRDS(cohort_file)
        setDT(CTTO)
      
        tto_col <- intersect(c("TTO_DAYS", "DIANA_TTO_DAYS"), names(CTTO))
        endpoint_cols <- intersect(c(
          "hypogammaglobulinemia",
          "lymphopenia",
          "opportunistic_fungal_pjp",
          "progressive_multifocal_leukoencephalopathy"
        ), names(CTTO))
      
        needed_tto <- c(
          "PRIMARYID", "drug_id", "ROLE_COD", "single_DMT_PS_SS",
          "ms_evidence_primary", "include_primary"
        )
      
        if (length(tto_col) && length(endpoint_cols) && all(needed_tto %in% names(CTTO))) {
          tto_num <- suppressWarnings(as.numeric(CTTO[[tto_col[1]]]))
          set(CTTO, j = "tto_days_plot", value = tto_num)
      
          TT0 <- CTTO[
            ROLE_COD == "PS" &
            single_DMT_PS_SS == TRUE &
            ms_evidence_primary == TRUE &
            include_primary == TRUE &
            is.finite(tto_days_plot) &
            tto_days_plot >= 0,
            c("PRIMARYID", "drug_id", "tto_days_plot", endpoint_cols),
            with = FALSE
          ]
      
          TT <- melt(
            TT0,
            id.vars = c("PRIMARYID", "drug_id", "tto_days_plot"),
            measure.vars = endpoint_cols,
            variable.name = "endpoint",
            value.name = "endpoint_flag"
          )
          TT <- TT[endpoint_flag == 1]
          TT[, n_by_pair := .N, by = .(endpoint, drug_id)]
          TT <- TT[n_by_pair >= 3]
      
          if (nrow(TT)) {
            TT_pairs <- unique(TT[, .(endpoint, drug_id, n_by_pair)])
            setorder(TT_pairs, endpoint, -n_by_pair, drug_id)
            TT_pairs <- TT_pairs[, head(.SD, 8), by = endpoint]
            TT <- TT[TT_pairs, on = .(endpoint, drug_id)]
            TT[, endpoint_plot := pretty_endpoint(endpoint)]
            TT[, drug_plot := pretty_drug(drug_id)]
            TT[, drug_plot := factor(drug_plot, levels = unique(pretty_drug(TT_pairs$drug_id)))]
      
            drug_pal <- setNames(
              rep(NPG, length.out = length(unique(TT$drug_plot))),
              unique(TT$drug_plot)
            )
      
            p7 <- ggplot(
              TT,
              aes(
                x = drug_plot,
                y = tto_days_plot,
                fill = drug_plot,
                group = drug_plot
              )
            ) +
              geom_boxplot(
                width = 0.72,
                outlier.shape = 16,
                outlier.size = 1.8,
                alpha = 0.92
              ) +
              facet_wrap(
                ~ endpoint_plot,
                scales = "free_x",
                ncol = 2
              ) +
              scale_fill_manual(values = drug_pal, guide = "none") +
              labs(
                x = NULL,
                y = "Time to onset, days"
              ) +
              theme_pane(
                legend_position = "none",
                remove_y_grid = FALSE
              ) +
              theme(
                axis.text.x = element_text(
                  angle = 45,
                  hjust = 1,
                  vjust = 1,
                  size = 13.5
                ),
                panel.spacing = unit(1.0, "lines"),
                plot.margin = margin(10, 14, 16, 12)
              )
      
            save_pane(
              p7,
              "FigureS7", "Pane_A",
              "Selected FAERS time-to-onset distributions",
              width = 12.2, height = 8.8,
              supplement = TRUE
            )
            made_s7 <- TRUE
          }
        }
      }
      
      if (!made_s7) {
        tto_file <- find_file(
          "(tto|time.*onset).*summary.*\\.csv$"
        )
        TTO <- read_csv_if(tto_file)
      
        if (!is.null(TTO)) {
          med <- intersect(
            c("median_days", "median_TTO", "median", "TTO_median"),
            names(TTO)
          )
          q1 <- intersect(
            c("q25_days", "Q1", "p25", "IQR_low", "Q1_days"),
            names(TTO)
          )
          q3 <- intersect(
            c("q75_days", "Q3", "p75", "IQR_high", "Q3_days"),
            names(TTO)
          )
      
          if (length(med) && "endpoint" %in% names(TTO)) {
            TT <- copy(TTO)
      
            if ("drug_id" %in% names(TT)) {
              TT[, drug_plot := pretty_drug(drug_id)]
            } else if ("entity" %in% names(TT)) {
              TT[, drug_plot := pretty_drug(entity)]
            } else {
              TT[, drug_plot := "Reported DMT"]
            }
            TT[, endpoint_plot := pretty_endpoint(endpoint)]
            TT <- TT[
              is.finite(get(med[1])) &
              get(med[1]) >= 0
            ]
      
            if (nrow(TT) > 18 && "n_TTO" %in% names(TT)) {
              TT <- TT[order(endpoint, -n_TTO)]
              TT <- TT[, head(.SD, 6), by = endpoint]
            }
      
            TT[, drug_plot := factor(drug_plot, levels = unique(drug_plot))]
            drug_pal <- setNames(
              rep(NPG, length.out = length(unique(TT$drug_plot))),
              unique(TT$drug_plot)
            )
      
            p7 <- ggplot(
              TT,
              aes(
                x = drug_plot,
                y = .data[[med[1]]],
                colour = drug_plot
              )
            ) +
              geom_point(size = 3.2) +
              facet_wrap(~ endpoint_plot, scales = "free_x", ncol = 2) +
              scale_colour_manual(values = drug_pal, guide = "none") +
              labs(x = NULL, y = "Median time to onset, days") +
              theme_pane(legend_position = "none", remove_y_grid = FALSE) +
              theme(
                axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 13.5),
                panel.spacing = unit(1.0, "lines"),
                plot.margin = margin(10, 14, 16, 12)
              )
      
            if (length(q1) && length(q3)) {
              p7 <- p7 +
                geom_errorbar(
                  aes(
                    ymin = .data[[q1[1]]],
                    ymax = .data[[q3[1]]]
                  ),
                  width = 0.16,
                  linewidth = 0.85
                )
            }
      
            save_pane(
              p7,
              "FigureS7", "Pane_A",
              "Selected FAERS time-to-onset summaries",
              width = 12.0, height = 8.4,
              supplement = TRUE
            )
            made_s7 <- TRUE
          }
        }
      }
      
      if (!made_s7) {
        record_skip(
          "FigureS7", "Pane_A",
          "Selected FAERS time-to-onset summaries",
          "TTO data not found or insufficient for plotting.",
          supplement = TRUE
        )
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S8 — JADER spontaneous-only sensitivity
      # ==============================================================================
      
      j_sp_file <- file.path(
        FAERS_OUT,
        "13_JADER_validation",
        "01_replication",
        "05_JADER_core_replication_ROR_spontaneous_sensitivity.csv"
      )
      j_pr_file <- file.path(
        FAERS_OUT,
        "13_JADER_validation",
        "01_replication",
        "04_JADER_core_replication_ROR_primary.csv"
      )
      
      if (file.exists(j_sp_file) && file.exists(j_pr_file)) {
        JP <- fread(j_pr_file)
        JS <- fread(j_sp_file)
      
        keys <- intersect(
          c("entity_type", "entity", "endpoint"),
          intersect(names(JP), names(JS))
        )
      
        if (length(keys) == 3 &&
            all(c("ROR", "ROR_LCL95", "ROR_UCL95") %in% names(JP)) &&
            all(c("ROR", "ROR_LCL95", "ROR_UCL95") %in% names(JS))) {
      
          # Build the paired primary/spontaneous tables explicitly.
          # Avoid mixing character column names and expressions under with=FALSE.
          A <- JP[, c(
            setNames(mget(keys), keys),
            list(
              primary_ROR = ROR,
              primary_LCL = ROR_LCL95,
              primary_UCL = ROR_UCL95
            )
          )]
      
          B <- JS[, c(
            setNames(mget(keys), keys),
            list(
              spont_ROR = ROR,
              spont_LCL = ROR_LCL95,
              spont_UCL = ROR_UCL95
            )
          )]
      
          X <- merge(A, B, by = keys)
      
          X[, pair_plot := paste(
            ifelse(entity_type == "class", pretty_class(entity), pretty_drug(entity)),
            pretty_endpoint(endpoint),
            sep = " — "
          )]
          X[, pair_plot := factor(
            pair_plot,
            levels = rev(unique(pair_plot))
          )]
      
          XX <- rbindlist(list(
            X[, .(
              pair_plot,
              subset = "Primary JADER",
              estimate = primary_ROR,
              lcl = primary_LCL,
              ucl = primary_UCL
            )],
            X[, .(
              pair_plot,
              subset = "Spontaneous-only JADER",
              estimate = spont_ROR,
              lcl = spont_LCL,
              ucl = spont_UCL
            )]
          ))
      
          pal <- c(
            "Primary JADER" = COL_RED,
            "Spontaneous-only JADER" = COL_BLUE
          )
      
          ps8 <- make_forest(
            XX,
            estimate = "estimate",
            lcl = "lcl",
            ucl = "ucl",
            y = "pair_plot",
            colour = "subset",
            colour_values = pal,
            colour_name = NULL,
            legend_rows = 1,
            xlab = "Reporting odds ratio (log scale)"
          )
      
          save_pane(
            ps8,
            "FigureS8", "Pane_A",
            "JADER primary versus spontaneous-only replication sensitivity",
            width = 10.4, height = 8.0,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S9 — Alternative molecular score definitions
      # ==============================================================================
      
      rob_root <- file.path(
        mol_root,
        "06_robustness"
      )
      
      alt_file <- file.path(
        rob_root,
        "01_alternative_score_definition_drug_level_models.csv"
      )
      
      if (file.exists(alt_file)) {
        ALT <- fread(alt_file)
      
        if (all(c(
          "endpoint",
          "score_family",
          "slope_logOR_per_1_drugSD"
        ) %in% names(ALT))) {
      
          AA <- ALT[
            is.finite(slope_logOR_per_1_drugSD)
          ]
          AA[, endpoint_plot := pretty_endpoint(endpoint)]
          score_map <- c(
            continuous_potency_expression = "Continuous",
            binary_100nM_expression = "≤100 nM",
            binary_10nM_expression = "≤10 nM"
          )
          AA[, score_plot := unname(score_map[as.character(score_family)])]
          AA[is.na(score_plot), score_plot := as.character(score_family)]
      
          AA[, endpoint_plot := factor(
            endpoint_plot,
            levels = rev(pretty_endpoint(c(
              "lymphopenia",
              "leukopenia",
              "herpes_zoster",
              "herpesvirus",
              "opportunistic_fungal_pjp"
            )))
          )]
      
          lev <- unique(AA$score_plot)
          pal <- setNames(
            c(COL_RED, COL_BLUE, COL_GREEN)[seq_along(lev)],
            lev
          )
      
          ps9 <- ggplot(
            AA,
            aes(
              x = slope_logOR_per_1_drugSD,
              y = endpoint_plot,
              colour = score_plot
            )
          ) +
            geom_vline(
              xintercept = 0,
              linetype = "dashed",
              linewidth = 0.6,
              colour = COL_GRAY
            ) +
            geom_point(
              size = 3.5,
              position = position_dodge(width = 0.55)
            ) +
            scale_colour_manual(
              values = pal,
              name = NULL,
              guide = guide_legend(
                nrow = 2,
                byrow = TRUE
              )
            ) +
            labs(
              x = "Weighted slope of log OR per 1 drug-SD",
              y = NULL
            ) +
            theme_pane(
              legend_position = "bottom"
            ) +
            theme(
              plot.margin = margin(10, 18, 14, 12)
            )
      
          save_pane(
            ps9,
            "FigureS9", "Pane_A",
            "Alternative molecular score-definition robustness",
            width = 11.0, height = 6.2,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S10 — Receptor ablation
      # ==============================================================================
      
      abl_file <- file.path(
        rob_root,
        "03_receptor_ablation_drug_level_models.csv"
      )
      
      if (file.exists(abl_file)) {
        ABL <- fread(abl_file)
      
        if (all(c(
          "endpoint",
          "variant",
          "slope_logOR_per_1_drugSD"
        ) %in% names(ABL))) {
      
          AB <- ABL[
            variant == "FULL" |
            grepl("^EXCLUDE_", variant)
          ]
          AB <- AB[
            is.finite(slope_logOR_per_1_drugSD)
          ]
      
          AB[, endpoint_plot := pretty_endpoint(endpoint)]
          AB[, variant_plot := fifelse(
            variant == "FULL",
            "Full model",
            paste("Without", sub("^EXCLUDE_", "", variant))
          )]
      
          variant_order <- c(
            "Full model",
            "Without S1PR1",
            "Without S1PR3",
            "Without S1PR4",
            "Without S1PR5"
          )
          AB[, variant_plot := factor(
            variant_plot,
            levels = variant_order
          )]
      
          ep_order <- pretty_endpoint(c(
            "lymphopenia",
            "leukopenia",
            "herpes_zoster",
            "herpesvirus",
            "opportunistic_fungal_pjp"
          ))
          AB[, endpoint_plot := factor(
            endpoint_plot,
            levels = rev(ep_order)
          )]
      
          ps10 <- ggplot(
            AB,
            aes(
              x = variant_plot,
              y = endpoint_plot,
              fill = slope_logOR_per_1_drugSD
            )
          ) +
            geom_tile(
              colour = "white",
              linewidth = 0.55
            ) +
            geom_text(
              aes(
                label = sprintf("%.2f", slope_logOR_per_1_drugSD)
              ),
              size = 4.5
            ) +
            scale_fill_gradient2(
              low = COL_BLUE,
              mid = "white",
              high = COL_RED,
              midpoint = 0,
              name = "Slope"
            ) +
            labs(x = NULL, y = NULL) +
            theme_heat()
      
          save_pane(
            ps10,
            "FigureS10", "Pane_A",
            "S1P receptor-ablation sensitivity analysis",
            width = 8.4, height = 5.8,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S11 — Curated vs ChEMBL-hybrid molecular scores
      # ==============================================================================
      
      chem_file <- file.path(
        rob_root,
        "05_ChEMBL_hybrid_expression_weighted_scores.csv"
      )
      
      if (file.exists(chem_file)) {
        CH <- fread(chem_file)
      
        if (all(c(
          "analysis_drug_id",
          "immune_compartment",
          "score_curated",
          "score_ChEMBL_hybrid"
        ) %in% names(CH))) {
      
          CC <- CH[
            immune_compartment %in% c("T_cell", "Integrated")
          ]
          CC[, drug_plot := pretty_drug(analysis_drug_id)]
          compartment_map <- c(
            T_cell = "T cell",
            Integrated = "Integrated"
          )
          CC[, immune_compartment_plot := unname(
            compartment_map[as.character(immune_compartment)]
          )]
          CC[is.na(immune_compartment_plot),
             immune_compartment_plot := as.character(immune_compartment)]
      
          CC <- CC[order(immune_compartment_plot, score_curated)]
          CC[, x_span := max(score_curated, na.rm = TRUE) - min(score_curated, na.rm = TRUE),
             by = immune_compartment_plot]
          CC[, y_span := max(score_ChEMBL_hybrid, na.rm = TRUE) - min(score_ChEMBL_hybrid, na.rm = TRUE),
             by = immune_compartment_plot]
          CC[, rank_x := seq_len(.N), by = immune_compartment_plot]
          CC[, n_group := .N, by = immune_compartment_plot]
          CC[, label_x := fifelse(
            rank_x == n_group,
            score_curated - pmax(0.04, 0.04 * pmax(x_span, 1)),
            score_curated + pmax(0.02, 0.02 * pmax(x_span, 1))
          )]
          CC[, label_hjust := fifelse(rank_x == n_group, 1, 0)]
          CC[, label_y := score_ChEMBL_hybrid +
               rep(c(0.035, -0.03, 0.035, -0.03, 0.02, -0.02), length.out = .N) * pmax(y_span, 0.25),
             by = immune_compartment_plot]
      
          ps11 <- ggplot(
            CC,
            aes(
              x = score_curated,
              y = score_ChEMBL_hybrid
            )
          ) +
            geom_abline(
              slope = 1,
              intercept = 0,
              linetype = "dashed",
              linewidth = 0.55,
              colour = COL_GRAY
            ) +
            geom_point(
              size = 4,
              colour = COL_NAVY
            ) +
            geom_text(
              aes(
                x = label_x,
                y = label_y,
                label = drug_plot,
                hjust = label_hjust
              ),
              size = 4.1
            ) +
            facet_wrap(
              ~ immune_compartment_plot,
              scales = "free"
            ) +
            labs(
              x = "Curated experimental molecular score",
              y = "ChEMBL-hybrid molecular score"
            ) +
            theme_pane(
              legend_position = "none",
              remove_y_grid = FALSE
            ) +
            theme(
              plot.margin = margin(10, 20, 14, 12)
            )
      
          save_pane(
            ps11,
            "FigureS11", "Pane_A",
            "Curated versus ChEMBL-hybrid molecular-score agreement",
            width = 9.4, height = 5.8,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # SUPPLEMENTARY FIGURE S12 — Leave-one-drug-out molecular sensitivity
      # ==============================================================================
      
      loo_file <- file.path(
        rob_root,
        "08_leave_one_drug_out_patched.csv"
      )
      
      if (file.exists(loo_file)) {
        L <- fread(loo_file)
      
        if (all(c(
          "endpoint",
          "omitted_drug",
          "OR_per_1_drugSD",
          "OR025",
          "OR975"
        ) %in% names(L))) {
      
          LL <- L[
            is.finite(OR_per_1_drugSD) &
            is.finite(OR025) &
            is.finite(OR975) &
            OR_per_1_drugSD > 0 &
            OR025 > 0 &
            OR975 > 0
          ]
      
          LL[, endpoint_plot := pretty_endpoint(endpoint)]
          LL[, omit_plot := paste(
            "Omit",
            pretty_drug(omitted_drug)
          )]
      
          LL[, endpoint_plot := factor(
            endpoint_plot,
            levels = rev(pretty_endpoint(c(
              "lymphopenia",
              "leukopenia",
              "herpes_zoster",
              "herpesvirus",
              "opportunistic_fungal_pjp"
            )))
          )]
      
          lev <- unique(LL$omit_plot)
          pal <- setNames(
            NPG[seq_along(lev)],
            lev
          )
      
          ps12 <- make_forest(
            LL,
            estimate = "OR_per_1_drugSD",
            lcl = "OR025",
            ucl = "OR975",
            y = "endpoint_plot",
            colour = "omit_plot",
            colour_values = pal,
            colour_name = NULL,
            legend_rows = 2,
            xlab = "OR per 1 drug-level SD (log scale)"
          )
      
          save_pane(
            ps12,
            "FigureS12", "Pane_A",
            "Leave-one-S1P-drug-out molecular-score sensitivity",
            width = 9.5, height = 6.4,
            supplement = TRUE
          )
        }
      }
      
      # ==============================================================================
      # 6. Save manifest and log
      # ==============================================================================
      
      fwrite(
        manifest,
        file.path(FIG_ROOT, "figure_pane_manifest.csv")
      )
      
      writeLines(
        generation_log,
        file.path(FIG_ROOT, "generation_log.txt")
      )
      
      # Human-readable index.
      index_txt <- c(
        "MS DMT FAERS/JADER/Molecular figure-pane regeneration",
        "",
        "STYLE:",
        "- separate panes; no panel letters",
        "- no plot titles/subtitles",
        "- ggpubr theme + NPG palette",
        "- large typography",
        "- log10 ROR/OR axes with dashed null line",
        "- TIFF 600 dpi LZW + PDF",
        "",
        "MAIN FIGURES:",
        "Figure 1: cohort / DMT / endpoint burden",
        "Figure 2: primary adjusted phenotype architecture",
        "Figure 3: mechanism-focused adjusted forest plots",
        "Figure 4: S1P molecular pharmacology and score modeling",
        "Figure 5: FAERS-JADER external replication",
        "",
        "SUPPLEMENTARY FIGURES:",
        "S1: full adjusted drug x endpoint heatmap",
        "S2: full primary ROR drug x endpoint heatmap",
        "S3: cross-scenario robustness",
        "S4: reporter-type sensitivity (when source CSV is discoverable)",
        "S5: deduplication robustness (when paired source CSV is discoverable)",
        "S6: steroid sensitivity (when paired source CSV is discoverable)",
        "S7: selected time-to-onset summaries (when source CSV is discoverable)",
        "S8: JADER spontaneous-only sensitivity",
        "S9: alternative molecular-score definitions",
        "S10: receptor ablation",
        "S11: curated vs ChEMBL-hybrid molecular scores",
        "S12: leave-one-drug-out molecular sensitivity",
        "",
        "See figure_pane_manifest.csv for generated/skipped status."
      )
      
      writeLines(
        index_txt,
        file.path(FIG_ROOT, "README_FIGURE_PANES.txt")
      )
      
      log_msg("All available figure panes regenerated.")
      log_msg("Output:", FIG_ROOT)
      print(manifest)

###############################################################################
# END ORIGINAL FILE: 15_REGENERATE_ALL_MAIN_AND_SUPPLEMENTARY_FIGURE_PANES.R
###############################################################################
    }, envir=.GlobalEnv),
    "Revise_MS_Figure4D_drug_level_exact_permutation.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: Revise_MS_Figure4D_drug_level_exact_permutation.R
###############################################################################
      #!/usr/bin/env Rscript
      
      # Revise Figure 4D for the MS DMT FAERS/JADER manuscript
      # Primary molecular inference: drug-level IVW slope + exact drug-label permutation
      # This script reads completed molecular outputs only. It does not rerun FAERS,
      # JADER, HPA, ChEMBL, potency scoring, or any regression/permutation analysis.
      
      options(stringsAsFactors = FALSE)
      
      required_packages <- c("ggplot2")
      missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                                     quietly = TRUE, FUN.VALUE = logical(1))]
      if (length(missing_packages)) {
        stop("Install required package(s) before running: ",
             paste(missing_packages, collapse = ", "))
      }
      
      library(ggplot2)
      
      # -----------------------------------------------------------------------------
      # 1. Paths
      # -----------------------------------------------------------------------------
      
      # Run from the project root, or replace project_root with the explicit path.
      project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      inference_dir <- file.path(
        project_root,
        "outputs/MS_FAERS_immune_deficiency_25Q3/14_molecular_model/07_reviewer_resistant_inference"
      )
      
      # Allow the script to be run from inside the extracted output directory.
      if (!dir.exists(inference_dir) &&
          file.exists(file.path(project_root, "01_primary_drug_level_exact_permutation.csv"))) {
        inference_dir <- project_root
      }
      
      input_file <- file.path(inference_dir, "01_primary_drug_level_exact_permutation.csv")
      global_file <- file.path(inference_dir, "06_global_directional_coherence_summary.csv")
      if (!file.exists(input_file)) {
        stop(
          "Cannot find: ", input_file, "\n",
          "Run this script from the project root or set project_root explicitly."
        )
      }
      if (!file.exists(global_file)) {
        stop("Cannot find global-coherence summary: ", global_file)
      }
      
      output_dir <- file.path(
        project_root,
        "outputs/MS_FAERS_immune_deficiency_25Q3/14_molecular_model/08_revised_figure4D"
      )
      if (identical(inference_dir, project_root)) {
        output_dir <- file.path(project_root, "08_revised_figure4D")
      }
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      
      # -----------------------------------------------------------------------------
      # 2. Read and validate frozen primary results
      # -----------------------------------------------------------------------------
      
      d <- read.csv(input_file, check.names = FALSE)
      global <- read.csv(global_file, check.names = FALSE)
      
      needed <- c(
        "endpoint", "immune_compartment", "n_drugs",
        "OR_multiplicative_per_1_four_drug_SD", "spearman_rho",
        "exact_weighted_slope_p_two_sided",
        "FDR_exact_weighted_slope_two_sided"
      )
      missing_cols <- setdiff(needed, names(d))
      if (length(missing_cols)) {
        stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
      }
      
      expected_endpoints <- c(
        "lymphopenia", "leukopenia", "herpes_zoster", "herpesvirus",
        "opportunistic_fungal_pjp"
      )
      if (!setequal(d$endpoint, expected_endpoints)) {
        stop("Endpoint mismatch. Expected exactly the five prespecified molecular endpoints.")
      }
      
      if (any(!is.finite(d$OR_multiplicative_per_1_four_drug_SD)) ||
          any(d$OR_multiplicative_per_1_four_drug_SD <= 0)) {
        stop("All multiplicative OR slopes must be finite and >0.")
      }
      
      global_needed <- c(
        "n_endpoints", "observed_rho_sum", "exact_global_p_two_sided",
        "exact_global_p_positive", "permutation_count"
      )
      if (nrow(global) != 1L || any(!global_needed %in% names(global))) {
        stop("Global directional-coherence summary has an unexpected structure.")
      }
      if (global$n_endpoints != 5L || global$observed_rho_sum != 5 ||
          global$permutation_count != 24L) {
        stop("Global directional-coherence QC failed.")
      }
      
      # Guard against accidentally plotting a stale molecular output.
      qc_expected <- data.frame(
        endpoint = expected_endpoints,
        expected_n = c(4L, 4L, 3L, 3L, 3L),
        expected_or = c(4.0383248433, 2.6664267623, 3.0639333010,
                        2.7185520590, 2.9188639084)
      )
      qc <- merge(d, qc_expected, by = "endpoint", all.x = TRUE, sort = FALSE)
      if (any(qc$n_drugs != qc$expected_n) ||
          any(abs(qc$OR_multiplicative_per_1_four_drug_SD - qc$expected_or) > 1e-6)) {
        stop("Frozen-result QC failed. Confirm that the latest reviewer-resistant output is being used.")
      }
      
      # -----------------------------------------------------------------------------
      # 3. Display data
      # -----------------------------------------------------------------------------
      
      endpoint_labels <- c(
        lymphopenia = "Lymphopenia",
        leukopenia = "Leukopenia",
        herpes_zoster = "Herpes zoster",
        herpesvirus = "Herpesvirus",
        opportunistic_fungal_pjp = "Opportunistic/fungal/PJP"
      )
      
      display_order <- rev(expected_endpoints)
      d$endpoint_label <- unname(endpoint_labels[d$endpoint])
      d$endpoint_label <- factor(d$endpoint_label,
                                 levels = unname(endpoint_labels[display_order]))
      d$compartment_label <- ifelse(d$immune_compartment == "T_cell",
                                    "T-cell score", "Integrated score")
      d$or_value <- d$OR_multiplicative_per_1_four_drug_SD
      d$p_exact <- d$exact_weighted_slope_p_two_sided
      d$fdr_exact <- d$FDR_exact_weighted_slope_two_sided
      
      fmt_p <- function(x) {
        ifelse(x < 0.001, "<0.001", sub("^0", "", sprintf("%.3f", x)))
      }
      
      d$right_label <- sprintf(
        "OR %.2f   n=%d   exact P=%s   q=%s",
        d$or_value, d$n_drugs, fmt_p(d$p_exact), fmt_p(d$fdr_exact)
      )
      
      # Preserve the five-row visual order after data operations.
      d <- d[order(d$endpoint_label), , drop = FALSE]
      
      # -----------------------------------------------------------------------------
      # 4. Revised Figure 4D
      # -----------------------------------------------------------------------------
      
      nejm_blue <- "#0072B2"
      nejm_orange <- "#D55E00"
      neutral_grey <- "#6B7280"
      
      # Keep the lollipop panel confined to the data range. Statistical annotations
      # are placed in a dedicated white margin to the right, outside the panel.
      panel_x_max <- 4.30
      annotation_x <- 4.43
      
      p <- ggplot(d, aes(x = or_value, y = endpoint_label,
                         color = compartment_label)) +
        geom_vline(xintercept = 1, linewidth = 0.55, linetype = "dashed",
                   color = neutral_grey) +
        geom_segment(aes(x = 1, xend = or_value, yend = endpoint_label),
                     linewidth = 0.75, alpha = 0.72, show.legend = FALSE) +
        geom_point(size = 3.3, stroke = 0.3) +
        geom_text(aes(x = annotation_x, label = right_label),
                  hjust = 0, color = "black", size = 3.70,
                  family = "sans", show.legend = FALSE) +
        scale_x_log10(
          breaks = c(1, 1.5, 2, 3, 4),
          labels = c("1", "1.5", "2", "3", "4"),
          expand = expansion(mult = c(0.01, 0.01))
        ) +
        scale_color_manual(
          values = c("T-cell score" = nejm_blue, "Integrated score" = nejm_orange),
          breaks = c("T-cell score", "Integrated score")
        ) +
        labs(
          x = "Multiplicative reporting OR per 1 four-drug SD",
          y = NULL,
          color = NULL,
          caption = sprintf(
            "Global directional coherence: rho sum = %.1f; exact one-sided P=%s; two-sided P=%s",
            global$observed_rho_sum,
            fmt_p(global$exact_global_p_positive),
            fmt_p(global$exact_global_p_two_sided)
          )
        ) +
        coord_cartesian(xlim = c(0.85, panel_x_max), clip = "off") +
        theme_minimal(base_size = 12.0, base_family = "sans") +
        theme(
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(color = "#E5E7EB", linewidth = 0.35),
          axis.text.y = element_text(color = "black", size = 11.2,
                                     margin = margin(r = 5)),
          axis.text.x = element_text(color = "black", size = 10.5),
          axis.title.x = element_text(color = "black", size = 11.2,
                                      margin = margin(t = 7)),
          legend.position = "top",
          legend.justification = "left",
          legend.text = element_text(color = "black", size = 10.8),
          legend.key.width = grid::unit(0.7, "lines"),
          plot.caption = element_text(size = 9.6, color = "black", hjust = 0,
                                      margin = margin(t = 7)),
          plot.margin = margin(9, 330, 9, 9)
        )
      
      # No t-based CIs are drawn: with only 3 drugs they become extremely wide and
      # visually misleading. Exact permutation P values and n_drugs carry inference.
      
      ggsave(file.path(output_dir, "Figure_4D_primary_drug_level_exact_permutation.pdf"),
             p, width = 10.5, height = 4.8, units = "in", device = cairo_pdf)
      
      ggsave(file.path(output_dir, "Figure_4D_primary_drug_level_exact_permutation.png"),
             p, width = 10.5, height = 4.8, units = "in", dpi = 600,
             bg = "white")
      
      tiff(
        filename = file.path(output_dir, "Figure_4D_primary_drug_level_exact_permutation.tif"),
        width = 10.5, height = 4.8, units = "in", res = 600,
        compression = "lzw", bg = "white"
      )
      print(p)
      dev.off()
      
      # -----------------------------------------------------------------------------
      # 5. Auditable source table and proposed legend
      # -----------------------------------------------------------------------------
      
      source_table <- d[, c(
        "endpoint", "endpoint_label", "immune_compartment", "n_drugs", "or_value",
        "spearman_rho", "p_exact", "fdr_exact"
      )]
      names(source_table) <- c(
        "endpoint", "display_label", "immune_compartment", "n_drugs",
        "multiplicative_OR_per_1_four_drug_SD", "spearman_rho",
        "exact_permutation_P_two_sided", "BH_FDR_across_5_endpoints"
      )
      write.csv(source_table,
                file.path(output_dir, "Figure_4D_plotted_values.csv"),
                row.names = FALSE, na = "")
      
      legend_text <- paste0(
        "Figure 4D. Drug-level molecular association with prespecified immune and ",
        "infectious reporting phenotypes. Points show multiplicative reporting odds ",
        "ratios per 1 four-drug standard deviation of the prespecified ",
        "expression-weighted receptor-engagement score, estimated from inverse-variance-",
        "weighted models of drug-specific adjusted FAERS log odds ratios. Molecular ",
        "inference used exact permutation of drug-level score labels; n denotes the ",
        "number of S1P modulators with estimable drug-specific effects and rho denotes ",
        "Spearman rank correlation. The effective molecular sample size was the number ",
        "of drugs, not the number of reports. Confidence intervals are not displayed ",
        "because t-based intervals are unstable and visually uninformative with three ",
        "to four drugs. All five slopes were positive; none met BH FDR <0.05 across the ",
        "five prespecified endpoints. Across the five prespecified endpoints, the ",
        "observed Spearman rho sum was ", sprintf("%.1f", global$observed_rho_sum),
        "; the exact global directional-coherence P value was ",
        sprintf("%.4f", global$exact_global_p_positive),
        " for the prespecified positive-direction alternative and ",
        sprintf("%.4f", global$exact_global_p_two_sided), " two-sided."
      )
      writeLines(legend_text,
                 file.path(output_dir, "Figure_4D_revised_legend.txt"),
                 useBytes = TRUE)
      
      message("Revised Figure 4D written to: ", normalizePath(output_dir, winslash = "/"))
      message("Primary inference plotted; naive report-level Wald P values were not used.")

###############################################################################
# END ORIGINAL FILE: Revise_MS_Figure4D_drug_level_exact_permutation.R
###############################################################################
    }, envir=.GlobalEnv),
    "16A_BCPNN_SHRINKAGE_SENSITIVITY.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 16A_BCPNN_SHRINKAGE_SENSITIVITY.R
###############################################################################
      # Reviewer revision analysis: Bayesian BCPNN shrinkage sensitivity
      #
      # Place this file in the project root beside 01D_DISPROPORTIONALITY.R and run:
      #   source("16A_BCPNN_SHRINKAGE_SENSITIVITY.R", encoding = "UTF-8")
      #
      # This stage consumes the existing 2x2 counts written by 01D. It does not
      # rebuild the FAERS cohort and does not refit the adjusted logistic models.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("16A_BCPNN_SHRINKAGE_SENSITIVITY.R")
      PROJECT_ROOT <- Sys.getenv("MS_FAERS_PROJECT_ROOT", unset = dirname(SCRIPT_PATH))
      PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      suppressPackageStartupMessages(library(data.table))
      
      INPUT_FILE <- file.path(
        CFG$output_dir, "04_disproportionality",
        "all_scenarios_drug_class_disproportionality.csv"
      )
      OUT_DIR <- file.path(CFG$output_dir, "11_reviewer_revision", "01_BCPNN_shrinkage")
      dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
      
      if (!file.exists(INPUT_FILE)) {
        stop(
          "Required disproportionality output is missing: ", INPUT_FILE, "\n",
          "Run source('01D_DISPROPORTIONALITY.R') first."
        )
      }
      
      x <- fread(INPUT_FILE)
      required <- c(
        "scenario", "entity_type", "entity", "comparator_mode", "endpoint",
        "target_reports", "comparator_reports", "a", "b", "c", "d",
        "ROR", "ROR025", "ROR975"
      )
      missing_cols <- setdiff(required, names(x))
      if (length(missing_cols)) stop("Input is missing columns: ", paste(missing_cols, collapse = ", "))
      
      for (nm in c("a", "b", "c", "d")) {
        if (any(!is.finite(x[[nm]]) | x[[nm]] < 0)) stop("Invalid 2x2 counts in column ", nm)
        # fread may store whole-number counts as 32-bit integers.  Products such as
        # a * N and marginal1 * marginal2 can exceed .Machine$integer.max even when
        # every individual count is valid, so force floating-point arithmetic.
        set(x, j = nm, value = as.numeric(x[[nm]]))
      }
      
      # Original BCPNN approximation used by the Uppsala Monitoring Centre.
      # Priors: alpha1=beta1=gamma11=1; alpha=beta=2. The posterior expectation
      # and variance are evaluated on the log2 observed-to-expected scale. The
      # approximate 95% credibility bounds use +/- 2 posterior SD, as in the
      # original implementation. IC025 > 0 is the prespecified positive criterion.
      calc_bcpnn <- function(a, b, c, d) {
        C <- a + b + c + d
        cx <- a + b
        cy <- a + c
        alpha1 <- 1
        beta1 <- 1
        gamma11 <- 1
        alpha <- 2
        beta <- 2
      
        gamma <- gamma11 * (C + alpha) * (C + beta) /
          ((cx + alpha1) * (cy + beta1))
      
        eic <- log2(
          ((a + gamma11) * (C + alpha) * (C + beta)) /
            ((C + gamma) * (cx + alpha1) * (cy + beta1))
        )
      
        vic <- (1 / log(2)^2) * (
          (C - a + gamma - gamma11) /
            ((a + gamma11) * (1 + C + gamma)) +
            (C - cx + alpha - alpha1) /
            ((cx + alpha1) * (1 + C + alpha)) +
            (C - cy + beta - beta1) /
            ((cy + beta1) * (1 + C + beta))
        )
      
        sdic <- if (is.finite(vic) && vic >= 0) sqrt(vic) else NA_real_
        c(
          BCPNN_IC = eic,
          BCPNN_IC025 = eic - 2 * sdic,
          BCPNN_IC975 = eic + 2 * sdic,
          BCPNN_posterior_SD = sdic,
          BCPNN_gamma = gamma
        )
      }
      
      bcp <- t(vapply(
        seq_len(nrow(x)),
        function(i) calc_bcpnn(x$a[i], x$b[i], x$c[i], x$d[i]),
        numeric(5)
      ))
      x <- cbind(x, as.data.table(bcp))
      
      # data.table evaluates all right-hand sides of one := call before adding any of
      # its new columns.  Create raw_OE_ratio first, then derive raw_IC from it.
      x[, `:=`(
        total_reports_2x2 = a + b + c + d,
        raw_OE_ratio = fifelse(
          (a + b) > 0 & (a + c) > 0,
          a * (a + b + c + d) / ((a + b) * (a + c)),
          NA_real_
        ),
        BCPNN_signal = is.finite(BCPNN_IC025) & BCPNN_IC025 > 0,
        BCPNN_signal_with_min3 = a >= 3 & is.finite(BCPNN_IC025) & BCPNN_IC025 > 0
      )]
      x[, raw_IC_recalculated := log2(raw_OE_ratio)]
      x[, shrinkage_from_raw_IC := BCPNN_IC - raw_IC_recalculated]
      
      if ("ROR_signal" %in% names(x)) {
        x[, ROR_BCPNN_class := fcase(
          ROR_signal & BCPNN_signal_with_min3, "positive_by_both",
          ROR_signal & !BCPNN_signal_with_min3, "ROR_only_not_BCPNN",
          !ROR_signal & BCPNN_signal_with_min3, "BCPNN_only_not_ROR",
          default = "negative_by_both"
        )]
      }
      
      primary_scenario <- "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
      primary <- x[
        scenario == primary_scenario & comparator_mode == "all_other"
      ]
      if (!nrow(primary)) {
        stop("Primary scenario not found in input: ", primary_scenario)
      }
      
      fwrite(x, file.path(OUT_DIR, "01_all_scenarios_BCPNN_shrinkage.csv"))
      fwrite(primary, file.path(OUT_DIR, "02_primary_drug_class_BCPNN_shrinkage.csv"))
      
      qc <- data.table(
        item = c(
          "Input file", "Input rows", "Primary rows", "BCPNN prior",
          "BCPNN positive criterion", "Minimum event count retained for reviewer comparison",
          "Raw IC handling"
        ),
        value = c(
          INPUT_FILE, nrow(x), nrow(primary),
          "alpha1=beta1=gamma11=1; alpha=beta=2",
          "approximate posterior IC025 > 0",
          "a >= 3",
          "Recalculated only for comparison; existing delta-method IC is not relabeled as Bayesian"
        )
      )
      fwrite(qc, file.path(OUT_DIR, "03_BCPNN_method_and_run_QC.csv"))
      
      cat("\nBCPNN shrinkage sensitivity complete.\n")
      cat("Input rows: ", nrow(x), "\n", sep = "")
      cat("Primary rows: ", nrow(primary), "\n", sep = "")
      cat("Output: ", OUT_DIR, "\n", sep = "")
      

###############################################################################
# END ORIGINAL FILE: 16A_BCPNN_SHRINKAGE_SENSITIVITY.R
###############################################################################
    }, envir=.GlobalEnv),
    "16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R
###############################################################################
      # Reviewer revision analysis: BCPNN concordance summaries and figure
      #
      # Run after 16A_BCPNN_SHRINKAGE_SENSITIVITY.R.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R")
      PROJECT_ROOT <- Sys.getenv("MS_FAERS_PROJECT_ROOT", unset = dirname(SCRIPT_PATH))
      PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      suppressPackageStartupMessages({
        library(data.table)
        library(ggplot2)
      })
      
      IN_DIR <- file.path(CFG$output_dir, "11_reviewer_revision", "01_BCPNN_shrinkage")
      IN_FILE <- file.path(IN_DIR, "02_primary_drug_class_BCPNN_shrinkage.csv")
      OUT_DIR <- file.path(CFG$output_dir, "11_reviewer_revision", "02_shrinkage_summary")
      dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
      
      if (!file.exists(IN_FILE)) stop("Run 16A first. Missing: ", IN_FILE)
      x <- fread(IN_FILE)
      required <- c(
        "entity_type", "entity", "endpoint", "target_reports", "a", "ROR",
        "ROR025", "ROR975", "BCPNN_IC", "BCPNN_IC025", "BCPNN_IC975",
        "BCPNN_signal_with_min3"
      )
      missing_cols <- setdiff(required, names(x))
      if (length(missing_cols)) stop("BCPNN file is missing: ", paste(missing_cols, collapse = ", "))
      
      if (!"ROR_signal" %in% names(x)) {
        x[, ROR_signal := a >= 3 & is.finite(ROR025) & ROR025 > 1]
      }
      x[, concordance_class := fcase(
        ROR_signal & BCPNN_signal_with_min3, "ROR and BCPNN positive",
        ROR_signal & !BCPNN_signal_with_min3, "ROR positive; BCPNN negative",
        !ROR_signal & BCPNN_signal_with_min3, "BCPNN positive; ROR negative",
        default = "Both negative"
      )]
      
      summary_overall <- x[, .(
        tested_pairs = .N,
        ROR_positive = sum(ROR_signal, na.rm = TRUE),
        BCPNN_positive = sum(BCPNN_signal_with_min3, na.rm = TRUE),
        positive_by_both = sum(ROR_signal & BCPNN_signal_with_min3, na.rm = TRUE),
        ROR_only = sum(ROR_signal & !BCPNN_signal_with_min3, na.rm = TRUE),
        BCPNN_only = sum(!ROR_signal & BCPNN_signal_with_min3, na.rm = TRUE),
        both_negative = sum(!ROR_signal & !BCPNN_signal_with_min3, na.rm = TRUE)
      ), by = entity_type]
      fwrite(summary_overall, file.path(OUT_DIR, "01_ROR_BCPNN_concordance_summary.csv"))
      
      transition <- x[, .N, by = .(entity_type, concordance_class)][order(entity_type, concordance_class)]
      fwrite(transition, file.path(OUT_DIR, "02_ROR_BCPNN_concordance_crosstab.csv"))
      
      # Reviewer-focused audit: all ROR-positive pairs plus sparse pairs and named
      # newer therapies. This prevents a favorable-only selection of BCPNN results.
      named_newer <- c(
        "ponesimod", "ublituximab", "monomethyl_fumarate", "ozanimod",
        "siponimod", "ofatumumab"
      )
      audit <- x[
        entity_type == "drug" &
          (ROR_signal | BCPNN_signal_with_min3 | a < 10 | target_reports < 2000 |
             tolower(entity) %chin% named_newer)
      ][order(entity, endpoint)]
      audit[, interpretation := fcase(
        ROR_signal & BCPNN_signal_with_min3, "robust_to_BCPNN_shrinkage",
        ROR_signal & !BCPNN_signal_with_min3, "not_supported_after_BCPNN_shrinkage",
        !ROR_signal & BCPNN_signal_with_min3, "BCPNN_only_review_required",
        default = "no_positive_signal"
      )]
      keep <- c(
        "entity", "endpoint", "target_reports", "a", "b", "c", "d",
        "ROR", "ROR025", "ROR975", "ROR_signal",
        "raw_IC_recalculated", "BCPNN_IC", "BCPNN_IC025", "BCPNN_IC975",
        "BCPNN_signal_with_min3", "shrinkage_from_raw_IC", "interpretation"
      )
      fwrite(audit[, ..keep], file.path(OUT_DIR, "03_sparse_and_newer_DMT_signal_audit.csv"))
      
      # Manuscript-facing compact table: all primary ROR-positive drug-level signals.
      publication <- x[entity_type == "drug" & ROR_signal][order(entity, endpoint)]
      publication[, BCPNN_support := fifelse(
        BCPNN_signal_with_min3, "supported", "not supported"
      )]
      pub_keep <- c(
        "entity", "endpoint", "target_reports", "a", "ROR", "ROR025", "ROR975",
        "BCPNN_IC", "BCPNN_IC025", "BCPNN_IC975", "BCPNN_support"
      )
      fwrite(publication[, ..pub_keep], file.path(OUT_DIR, "04_primary_ROR_signals_with_BCPNN_support.csv"))
      
      # Supplementary diagnostic figure. Values above zero on both axes satisfy the
      # respective lower-bound criteria. Point size reflects observed exposed cases.
      plot_dt <- x[
        entity_type == "drug" & a >= 3 & is.finite(ROR025) & ROR025 > 0 &
          is.finite(BCPNN_IC025)
      ]
      plot_dt[, sparse_support := fcase(
        a < 5, "3-4 exposed cases",
        a < 10, "5-9 exposed cases",
        default = ">=10 exposed cases"
      )]
      
      p <- ggplot(plot_dt, aes(x = log2(ROR025), y = BCPNN_IC025)) +
        geom_hline(yintercept = 0, linewidth = 0.45, linetype = 2, color = "#333333") +
        geom_vline(xintercept = 0, linewidth = 0.45, linetype = 2, color = "#333333") +
        geom_point(aes(size = pmin(a, 100), color = sparse_support), alpha = 0.75) +
        scale_color_manual(values = c(
          "3-4 exposed cases" = "#D55E00",
          "5-9 exposed cases" = "#E69F00",
          ">=10 exposed cases" = "#0072B2"
        )) +
        scale_size_continuous(range = c(1.8, 7), name = "Exposed cases\n(capped at 100)") +
        labs(
          x = "log2 lower 95% ROR confidence bound",
          y = "Bayesian IC025",
          color = "Observed support"
        ) +
        theme_classic(base_size = 12) +
        theme(
          axis.text = element_text(color = "black"),
          axis.title = element_text(color = "black"),
          legend.text = element_text(color = "black"),
          legend.title = element_text(color = "black")
        )
      
      ggsave(file.path(OUT_DIR, "05_ROR_vs_BCPNN_lower_bound_diagnostic.png"), p,
             width = 8.2, height = 6.4, units = "in", dpi = 600, bg = "white")
      ggsave(file.path(OUT_DIR, "05_ROR_vs_BCPNN_lower_bound_diagnostic.pdf"), p,
             width = 8.2, height = 6.4, units = "in", device = cairo_pdf)
      
      cat("\nReviewer shrinkage summaries complete.\n")
      print(summary_overall)
      cat("Output: ", OUT_DIR, "\n", sep = "")
      

###############################################################################
# END ORIGINAL FILE: 16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R
###############################################################################
    }, envir=.GlobalEnv),
    "16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R
###############################################################################
      # Reviewer revision analysis: formal audit of the four-drug molecular inference
      #
      # This script does not refit the molecular models. It summarizes the exact
      # permutation resolution, multiplicity results, and leave-one-drug-out influence
      # already generated by 14J_REVIEWER_RESISTANT_S1P_INFERENCE.R.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R")
      PROJECT_ROOT <- Sys.getenv("MS_FAERS_PROJECT_ROOT", unset = dirname(SCRIPT_PATH))
      PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
      setwd(PROJECT_ROOT)
      suppressPackageStartupMessages(library(data.table))
      
      BASE_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      IN_DIR <- file.path(BASE_OUT, "14_molecular_model", "07_reviewer_resistant_inference")
      OUT_DIR <- file.path(BASE_OUT, "11_reviewer_revision", "03_molecular_N4_audit")
      dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
      
      primary_file <- file.path(IN_DIR, "01_primary_drug_level_exact_permutation.csv")
      loo_file <- file.path(IN_DIR, "03_drug_level_leave_one_out_summary.csv")
      global_file <- file.path(IN_DIR, "06_global_directional_coherence_summary.csv")
      needed <- c(primary_file, loo_file, global_file)
      if (any(!file.exists(needed))) {
        stop(
          "Required 14J outputs are missing:\n  ",
          paste(needed[!file.exists(needed)], collapse = "\n  "),
          "\nRun source('14J_REVIEWER_RESISTANT_S1P_INFERENCE.R') first."
        )
      }
      
      primary <- fread(primary_file)
      loo <- fread(loo_file)
      global <- fread(global_file)
      
      required <- c(
        "endpoint", "n_drugs", "permutation_count", "minimum_permutation_resolution",
        "exact_weighted_slope_p_two_sided", "exact_weighted_slope_p_positive",
        "FDR_exact_weighted_slope_two_sided", "slope_logOR_per_1_four_drug_SD"
      )
      missing_cols <- setdiff(required, names(primary))
      if (length(missing_cols)) stop("Primary molecular output is missing: ", paste(missing_cols, collapse = ", "))
      
      audit <- merge(primary, loo, by = "endpoint", all.x = TRUE)
      audit[, `:=`(
        effective_sample_size_warning = fifelse(
          n_drugs <= 4,
          "Very small drug-level sample; chance ordering and single-drug leverage remain material",
          ""
        ),
        exact_resolution_warning = fifelse(
          permutation_count <= 24,
          paste0("Only ", permutation_count, " label permutations; minimum attainable p=",
                 format(minimum_permutation_resolution, digits = 5)),
          ""
        ),
        multiplicity_interpretation = fcase(
          FDR_exact_weighted_slope_two_sided < 0.05, "multiplicity_supported",
          exact_weighted_slope_p_two_sided < 0.05, "nominal_exact_only_not_BH_supported",
          default = "not_nominally_supported"
        ),
        clinical_interpretation = paste(
          "Exploratory ecological triangulation only; does not establish receptor-level causation,",
          "comparative clinical risk, or a basis for treatment ranking"
        )
      )]
      
      keep <- c(
        "endpoint", "immune_compartment", "score_name", "n_drugs", "drugs",
        "slope_logOR_per_1_four_drug_SD", "OR_multiplicative_per_1_four_drug_SD",
        "exact_weighted_slope_p_two_sided", "exact_weighted_slope_p_positive",
        "FDR_exact_weighted_slope_two_sided", "permutation_count",
        "minimum_permutation_resolution", "n_loo", "n_positive", "all_positive",
        "min_OR_per_1SD", "max_OR_per_1SD", "multiplicity_interpretation",
        "effective_sample_size_warning", "exact_resolution_warning", "clinical_interpretation"
      )
      keep <- intersect(keep, names(audit))
      fwrite(audit[, ..keep], file.path(OUT_DIR, "01_molecular_N4_endpoint_audit.csv"))
      
      global[, interpretation := paste(
        "Global common-label permutation is directional, based on 24 permutations,",
        "and remains exploratory because the same four drugs contribute across endpoints"
      )]
      fwrite(global, file.path(OUT_DIR, "02_global_coherence_interpretation.csv"))
      
      method_note <- data.table(
        item = c(
          "Inferential unit", "Maximum drug count", "Four-drug exact resolution",
          "Three-drug exact resolution", "Multiplicity", "Causal interpretation",
          "Clinical ranking"
        ),
        statement = c(
          "Drug, not report",
          max(primary$n_drugs, na.rm = TRUE),
          "1/24 = 0.041667",
          "1/6 = 0.166667",
          "Benjamini-Hochberg correction across five prespecified endpoint hypotheses",
          "Not supported; cross-source score-outcome concordance is ecological and hypothesis-generating",
          "Not supported"
        )
      )
      fwrite(method_note, file.path(OUT_DIR, "03_molecular_claims_boundary_QC.csv"))
      
      cat("\nMolecular N=4 limitations audit complete.\n")
      cat("Output: ", OUT_DIR, "\n", sep = "")
      

###############################################################################
# END ORIGINAL FILE: 16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R
###############################################################################
    }, envir=.GlobalEnv),
    "16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R
###############################################################################
      # Run all additional reviewer analyses in the required order.
      # Place all four 16*.R files in the project root and run this file.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      RUNNER_PATH <- find_this_file("16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R")
      PROJECT_ROOT <- dirname(RUNNER_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      
      scripts <- c(
        "16A_BCPNN_SHRINKAGE_SENSITIVITY.R",
        "16B_SHRINKAGE_SUMMARIES_AND_FIGURE.R",
        "16C_MOLECULAR_N4_LIMITATIONS_AUDIT.R"
      )
      missing <- scripts[!file.exists(file.path(PROJECT_ROOT, scripts))]
      if (length(missing)) stop("Missing reviewer scripts: ", paste(missing, collapse = ", "))
      
      for (s in scripts) {
        message("\nRunning ", s, " ...")
        source(file.path(PROJECT_ROOT, s), encoding = "UTF-8", chdir = FALSE)
      }
      
      message("\nAll additional reviewer analyses completed successfully.")
      

###############################################################################
# END ORIGINAL FILE: 16_RUN_ALL_REVIEWER_ADDITIONAL_ANALYSES.R
###############################################################################
    }, envir=.GlobalEnv)
  )
}

ms_s1p_run_list <- function() .ms_s1p_run_scripts
