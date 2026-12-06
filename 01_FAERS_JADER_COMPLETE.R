#!/usr/bin/env Rscript

# Complete FAERS and JADER analysis bundle
# Consolidated from the original project scripts. Each original filename is
# retained as an explicit section and can be executed with ms_core_run("filename.R").

.ms_core_run_scripts <- c(
  "00_initialize_25Q3_v4.R",
  "01_diana_import_helpers_25Q3_v4.R",
  "02_model_helpers_25Q3_v4.R",
  "03_stage_runtime_25Q3_v4.R",
  "04_scenario_helpers_25Q3_v4.R",
  "check_prerequisites.R",
  "JADER_REUSABLE_PIPELINE_v1.R",
  "00_SETUP_DIANA_25Q3.R",
  "00_CHECK_PROJECT.R",
  "00_PREFLIGHT_DMT_RAWNAME_QC.R",
  "00_RUN_DMT_MAPPING_QC.R",
  "01A_EXTRACT_DIANA_25Q3.R",
  "01B_BUILD_COHORT.R",
  "01C_DESCRIPTIVE_AND_CONMEDS.R",
  "01D_DISPROPORTIONALITY.R",
  "01E_ADJUSTED_MODELS.R",
  "01F_SERIOUSNESS.R",
  "01G_TTO_AND_TRENDS.R",
  "01H_FIGURES_AND_FINALIZE.R",
  "01_RUN_ANALYSIS.R",
  "02A_REPORTER_TYPE_SENSITIVITY.R",
  "02B_MINOR_ROBUSTNESS_SUMMARIES.R",
  "02C_PUBLICATION_FIGURES.R",
  "10_CHECK_JADER_LINK.R",
  "11_MS_JADER_PREFLIGHT.R",
  "12_MS_JADER_REPLICATION.R"
)

ms_core_run <- function(script) {
  script <- basename(as.character(script)[1L])
  if (!script %in% .ms_core_run_scripts) stop("Unknown bundled script: ", script)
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
    if (key %in% .ms_core_run_scripts) return(ms_core_run(key))
    base::source(file, ...)
  }
  embedded_sys_source <- function(file, envir=baseenv(), ...) {
    key <- basename(as.character(file)[1L])
    if (key %in% .ms_core_run_scripts) return(ms_core_run(key))
    base::sys.source(file, envir=envir, ...)
  }
  embedded_file_exists <- function(...) {
    paths <- c(...)
    physical <- base::file.exists(paths)
    physical | basename(paths) %in% .ms_core_run_scripts
  }
  assign("source", embedded_source, envir=.GlobalEnv)
  assign("sys.source", embedded_sys_source, envir=.GlobalEnv)
  assign("file.exists", embedded_file_exists, envir=.GlobalEnv)
  switch(script,
    "00_initialize_25Q3_v4.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/common/00_initialize_25Q3_v4.R
###############################################################################
      #!/usr/bin/env Rscript
      
      ###############################################################################
      # 00_initialize_25Q3_v4.R (v4.1 25Q3 + expanded historical-DMT analysis)
      #
      # Shared initialization for the checkpointed MS FAERS workflow.
      # Loads configuration, packages, dictionaries, paths, and general helper
      # functions. It does not import DiAna data or run statistical analyses.
      #
      # Design priorities
      #   * Single-release import from the cumulative DiAna 25Q3 database.
      #   * Memory-aware candidate-report extraction with release-keyed caching.
      #   * Internal case-version/duplicate diagnostics where fields are available.
      #   * Broad DMT universe: contemporary approved agents, rituximab and selected
      #     legacy/off-label/investigational therapies.
      #   * Drug-linked MS indication where available, with prespecified sensitivity
      #     definitions for report-level MS indication and MS-specific product names.
      #   * Primary-suspect and PS/SS scenarios; single-DMT primary analysis.
      #   * Reuse of the nine MedDRA 29.0 immune endpoints from the TKI project.
      #   * MS-specific endpoints: lymphopenia, neutropenia, leukopenia, PML,
      #     herpes zoster, tuberculosis, HBV reactivation, CD4 decrease and broad
      #     secondary immunodeficiency.
      #   * Detailed co-medication extraction, especially systemic corticosteroids.
      #   * Drug- and class-level ROR/PRR/IC analyses; adjusted and bias-reduced
      #     report-level models; steroid interaction sensitivity; seriousness and TTO.
      #
      # IMPORTANT INTERPRETIVE NOTE
      # Concomitant corticosteroids can be true infection-risk modifiers, but in MS
      # they are also commonly given for relapse treatment. Because timing is often
      # incomplete in FAERS, steroid adjustment can introduce protopathic/collider
      # bias. The script therefore treats steroid adjustment as a sensitivity model,
      # while preserving detailed descriptive outputs by drug, class, role and event.
      # Antimicrobials and immunoglobulin replacement are captured descriptively but
      # are not used as primary confounder adjustments because they may be downstream
      # of the immune-deficiency/infection outcome.
      ###############################################################################
      
      options(stringsAsFactors = FALSE)
      options(timeout = max(900, getOption("timeout")))
      
      ###############################################################################
      # 0. USER CONFIGURATION
      ###############################################################################
      
      PROJECT_ROOT <- Sys.getenv("MS_FAERS_PROJECT_ROOT", unset = getwd())
      PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = FALSE)
      
      CFG <- list(
        project_dir = PROJECT_ROOT,
        output_dir = file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3"),
        cache_dir = file.path(PROJECT_ROOT, "cache", "MS_FAERS_DiAna_release_cache"),
      
        # DiAna 25Q3 is a cumulative cleaned FAERS database through 2025-09-30.
        # Do not loop over earlier DiAna releases: each release is cumulative and
        # historical releases would create overlapping copies of the same reports.
        diana_release = "25Q3",
        analysis_start_date = "2004-01-01",
        analysis_end_date = "2025-09-30",
        primary_start_year = 2012L,
      
        # DiAna input. Run 00_SETUP_DIANA_25Q3.R once from the project root, or set
        # auto_setup_diana=TRUE for an interactive setup attempt at analysis start.
        input_mode = "DIANA",
        auto_setup_diana = FALSE,
        force_reextract = FALSE,
        # Version the candidate cache whenever upstream DMT mapping changes.
        # This prevents a corrected extractor from silently reusing an old cache.
        candidate_cache_version = "dmtmap_v4_25Q3_expanded",
        import_ther = TRUE,
        import_drug_supp = TRUE,
      
        # Licensed MedDRA files are not distributed. Either provide a previously
        # generated endpoint dictionary CSV in data/endpoint_dictionary/ or place
        # licensed MedDRA 29.0 ASCII files in data/MedDRA/.
        endpoint_dictionary_file = file.path(
          PROJECT_ROOT, "data", "endpoint_dictionary",
          "AE_group_dictionary_MedDRA29_for_models.csv"
        ),
        meddra_dir = file.path(PROJECT_ROOT, "data", "MedDRA"),
      
        # Analysis thresholds.
        minimum_target_reports_signal = 20L,
        minimum_event_cases_signal = 3L,
        minimum_target_reports_adjusted = 50L,
        minimum_target_event_cases_adjusted = 3L,
        minimum_total_events_full_model = 60L,
        minimum_total_events_reduced_model = 20L,
        rare_event_threshold = 50L,
      
        # Computational controls.
        install_missing_packages = TRUE,
        data_table_threads = 4L,
        run_adjusted_models = TRUE,
        run_steroid_interactions = TRUE,
        run_seriousness_models = TRUE,
        run_tto_analysis = TRUE,
        make_figures = TRUE,
      
        # Limit expensive adjusted-model scenarios. All scenarios still receive
        # descriptive and disproportionality outputs.
        adjusted_scenarios = c(
          "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS",
          "SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS",
          "SENS_PS_SS_SINGLE_APPROVED_PLUS_RITUXIMAB_FULL",
          "SENS_PS_SS_SINGLE_CONTEMPORARY_PLUS_RITUXIMAB_MITOX_FULL"
        )
      )
      
      # Optional project-local overrides. Edit config/project_config.R rather than
      # modifying this analysis script. The file should define CFG_OVERRIDES as a list.
      config_file <- file.path(PROJECT_ROOT, "config", "project_config.R")
      if (file.exists(config_file)) {
        config_env <- new.env(parent = globalenv())
        config_env$PROJECT_ROOT <- PROJECT_ROOT
        sys.source(config_file, envir = config_env)
        if (exists("CFG_OVERRIDES", envir = config_env, inherits = FALSE)) {
          overrides <- get("CFG_OVERRIDES", envir = config_env, inherits = FALSE)
          if (!is.list(overrides)) stop("CFG_OVERRIDES must be a named list: ", config_file)
          unknown <- setdiff(names(overrides), names(CFG))
          if (length(unknown) > 0) {
            stop("Unknown configuration field(s): ", paste(unknown, collapse = ", "))
          }
          CFG[names(overrides)] <- overrides
        }
      }
      
      ###############################################################################
      # 1. PACKAGES AND DIRECTORIES
      ###############################################################################
      
      required_pkgs <- c("data.table", "stringr", "ggplot2")
      optional_pkgs <- c("brglm2", "sandwich", "lmtest", "scales", "patchwork")
      
      install_or_stop <- function(pkgs, optional = FALSE) {
        missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
        if (length(missing) == 0) return(invisible(TRUE))
        if (isTRUE(CFG$install_missing_packages)) {
          install.packages(missing, dependencies = TRUE)
        }
        still_missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
        if (length(still_missing) > 0 && !optional) {
          stop("Missing required packages: ", paste(still_missing, collapse = ", "))
        }
        if (length(still_missing) > 0 && optional) {
          warning("Optional packages unavailable: ", paste(still_missing, collapse = ", "))
        }
        invisible(length(still_missing) == 0)
      }
      
      install_or_stop(required_pkgs, optional = FALSE)
      install_or_stop(optional_pkgs, optional = TRUE)
      
      suppressPackageStartupMessages({
        library(data.table)
        library(stringr)
        library(ggplot2)
      })
      
      setDTthreads(max(1L, min(as.integer(CFG$data_table_threads), getDTthreads())))
      dir.create(CFG$output_dir, recursive = TRUE, showWarnings = FALSE)
      dir.create(CFG$cache_dir, recursive = TRUE, showWarnings = FALSE)
      for (d in c("00_dictionaries", "01_extraction", "02_cohort", "03_descriptive",
                  "04_disproportionality", "05_adjusted_models", "06_conmeds",
                  "07_seriousness", "08_time_to_onset", "09_figures", "10_logs")) {
        dir.create(file.path(CFG$output_dir, d), recursive = TRUE, showWarnings = FALSE)
      }
      
      log_file <- file.path(CFG$output_dir, "10_logs", "MS_FAERS_run_log.txt")
      log_msg <- function(...) {
        msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(..., collapse = ""))
        message(msg)
        cat(msg, "\n", file = log_file, append = TRUE)
      }
      
      ###############################################################################
      # 2. GENERAL HELPERS
      ###############################################################################
      
      std_txt <- function(x) {
        x <- as.character(x)
        x[is.na(x)] <- ""
        x <- toupper(trimws(x))
        x <- gsub("[[:space:]]+", " ", x)
        x
      }
      
      name_key <- function(x) {
        x <- std_txt(x)
        x <- gsub("[^A-Z0-9]+", " ", x)
        x <- gsub("[[:space:]]+", " ", trimws(x))
        x
      }
      
      find_col <- function(dt, candidates, required = TRUE, component = "table") {
        nms <- names(dt)
        idx <- match(toupper(candidates), toupper(nms))
        idx <- idx[!is.na(idx)]
        if (length(idx) > 0) return(nms[idx[1]])
        if (required) {
          stop("Could not find required column in ", component, ". Tried: ",
               paste(candidates, collapse = ", "), ". Available: ", paste(nms, collapse = ", "))
        }
        NA_character_
      }
      
      get_col_or <- function(dt, col, default = NA_character_) {
        if (is.na(col) || !col %in% names(dt)) return(rep(default, nrow(dt)))
        dt[[col]]
      }
      
      validate_diana_release <- function(x) {
        x <- toupper(trimws(as.character(x)[1]))
        if (!grepl("^[0-9]{2}Q[1-4]$", x)) {
          stop("CFG$diana_release must use DiAna format such as '25Q3'.")
        }
        x
      }
      
      CFG$diana_release <- validate_diana_release(CFG$diana_release)
      ANALYSIS_START_DATE <- as.IDate(CFG$analysis_start_date)
      ANALYSIS_END_DATE <- as.IDate(CFG$analysis_end_date)
      if (is.na(ANALYSIS_START_DATE) || is.na(ANALYSIS_END_DATE) ||
          ANALYSIS_START_DATE > ANALYSIS_END_DATE) {
        stop("Invalid analysis_start_date/analysis_end_date in config/project_config.R")
      }
      
      parse_faers_date <- function(x) {
        x <- gsub("[^0-9]", "", as.character(x))
        x[!is.na(x) & x == ""] <- NA_character_
        precision <- fifelse(nchar(x) >= 8, "day",
                      fifelse(nchar(x) == 6, "month",
                        fifelse(nchar(x) == 4, "year", NA_character_)))
        padded <- fifelse(nchar(x) >= 8, substr(x, 1, 8),
                   fifelse(nchar(x) == 6, paste0(x, "01"),
                     fifelse(nchar(x) == 4, paste0(x, "0101"), NA_character_)))
        date <- suppressWarnings(as.IDate(padded, format = "%Y%m%d"))
        data.table(date = date, precision = precision)
      }
      
      period_from_year <- function(y) {
        y <- suppressWarnings(as.integer(y))
        fcase(
          is.na(y), "Unknown",
          y <= 2011, "2004-2011",
          y <= 2015, "2012-2015",
          y <= 2019, "2016-2019",
          y <= 2022, "2020-2022",
          y <= 2024, "2023-2024",
          default = "2025"
        )
      }
      
      safe_write <- function(x, path) {
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        if (is.null(x)) x <- data.table()
        if (is.data.frame(x) && ncol(x) == 0L) {
          con <- file(path, open = "wb")
          close(con)
        } else {
          fwrite(x, path)
        }
        invisible(path)
      }
      
      ###############################################################################
      # 3. DMT DICTIONARY
      ###############################################################################
      
      make_dmt_dictionary <- function() {
        master <- data.table(
          drug_id = c(
            "INTERFERON_BETA_1A", "INTERFERON_BETA_1B", "PEGINTERFERON_BETA_1A",
            "GLATIRAMER_ACETATE", "TERIFLUNOMIDE",
            "DIMETHYL_FUMARATE", "DIROXIMEL_FUMARATE", "MONOMETHYL_FUMARATE",
            "FINGOLIMOD", "SIPONIMOD", "OZANIMOD", "PONESIMOD",
            "NATALIZUMAB", "ALEMTUZUMAB", "CLADRIBINE",
            "OCRELIZUMAB", "OFATUMUMAB", "UBLITUXIMAB", "TOLEBRUTINIB",
            "RITUXIMAB", "MITOXANTRONE", "DACLIZUMAB",
            "CYCLOPHOSPHAMIDE", "AZATHIOPRINE", "METHOTREXATE", "MYCOPHENOLATE_MOFETIL",
            "EVOBRUTINIB", "FENEBRUTINIB", "REMIBRUTINIB", "MASITINIB",
            "LAQUINIMOD", "IBUDILAST"
          ),
          drug_name = c(
            "Interferon beta-1a", "Interferon beta-1b", "Peginterferon beta-1a",
            "Glatiramer acetate", "Teriflunomide",
            "Dimethyl fumarate", "Diroximel fumarate", "Monomethyl fumarate",
            "Fingolimod", "Siponimod", "Ozanimod", "Ponesimod",
            "Natalizumab", "Alemtuzumab", "Cladribine",
            "Ocrelizumab", "Ofatumumab", "Ublituximab", "Tolebrutinib",
            "Rituximab", "Mitoxantrone", "Daclizumab",
            "Cyclophosphamide", "Azathioprine", "Methotrexate", "Mycophenolate mofetil",
            "Evobrutinib", "Fenebrutinib", "Remibrutinib", "Masitinib",
            "Laquinimod", "Ibudilast"
          ),
          drug_class = c(
            "interferon", "interferon", "interferon",
            "glatiramer", "DHODH_inhibitor",
            "fumarate", "fumarate", "fumarate",
            "S1P_modulator", "S1P_modulator", "S1P_modulator", "S1P_modulator",
            "alpha4_integrin_inhibitor", "immune_reconstitution", "immune_reconstitution",
            "anti_CD20", "anti_CD20", "anti_CD20", "BTK_inhibitor",
            "anti_CD20_off_label", "legacy_cytotoxic", "withdrawn_biologic",
            "off_label_immunosuppressant", "off_label_immunosuppressant",
            "off_label_immunosuppressant", "off_label_immunosuppressant",
            "investigational_BTK", "investigational_BTK", "investigational_BTK",
            "investigational_kinase", "investigational_other", "investigational_other"
          ),
          analysis_tier = c(
            rep("contemporary_approved", 18),
            "recent_EU_approved_2026_not_in_primary_FAERS_window",  # tolebrutinib
            "off_label_high_relevance", "legacy_or_withdrawn", "legacy_or_withdrawn",
            rep("off_label_exploratory", 4),
            rep("investigational_exploratory", 6)
          ),
          include_primary = c(rep(TRUE, 18), FALSE, FALSE, FALSE, FALSE,
                              rep(FALSE, 4), rep(FALSE, 6)),
          include_approved_plus_rituximab = c(rep(TRUE, 18), FALSE, TRUE, FALSE, FALSE,
                                              rep(FALSE, 4), rep(FALSE, 6))
        )
      
        # Additional prespecified universes for historical sensitivity and direct
        # comparability with the 2026 Frontiers in Pharmacology MS-DMT FAERS paper.
        # The Frontiers Methods enumerate 14 active substances despite referring to
        # 13 DMTs in the text. These flags do not alter the primary cohort.
        master[, include_contemporary_plus_rituximab_mitox :=
                 include_primary | drug_id %in% c("RITUXIMAB", "MITOXANTRONE")]
        master[, include_extended_historical_DMT :=
                 include_primary | drug_id %in% c("RITUXIMAB", "MITOXANTRONE", "DACLIZUMAB")]
        frontiers_2026_ids <- c(
          "OCRELIZUMAB", "OFATUMUMAB", "RITUXIMAB", "NATALIZUMAB", "ALEMTUZUMAB",
          "DIMETHYL_FUMARATE", "DIROXIMEL_FUMARATE",
          "FINGOLIMOD", "SIPONIMOD", "PONESIMOD", "OZANIMOD",
          "MITOXANTRONE", "CLADRIBINE", "TERIFLUNOMIDE"
        )
        master[, include_frontiers_2026_universe := drug_id %in% frontiers_2026_ids]
      
        aliases <- rbindlist(list(
          data.table(drug_id="INTERFERON_BETA_1A", alias=c("INTERFERON BETA 1A","INTERFERON BETA-1A","AVONEX","REBIF","REBIDOSE"), ms_product_term=TRUE),
          data.table(drug_id="INTERFERON_BETA_1B", alias=c("INTERFERON BETA 1B","INTERFERON BETA-1B","BETASERON","BETA SERON","BETAFERON","EXTAVIA"), ms_product_term=TRUE),
          data.table(drug_id="PEGINTERFERON_BETA_1A", alias=c("PEGINTERFERON BETA 1A","PEGINTERFERON BETA-1A","PLEGRIDY"), ms_product_term=TRUE),
          data.table(drug_id="GLATIRAMER_ACETATE", alias=c("GLATIRAMER ACETATE","GLATIRAMER","COPAXONE","GLATOPA"), ms_product_term=TRUE),
          data.table(drug_id="TERIFLUNOMIDE", alias=c("TERIFLUNOMIDE","AUBAGIO"), ms_product_term=TRUE),
          data.table(
            drug_id="DIMETHYL_FUMARATE",
            alias=c(
              "DIMETHYL FUMARATE", "DIMETHYLFUMARATE",
              "TECFIDERA", "TECFIDERA DR", "TECFIDERA DELAYED RELEASE",
              "BG 12", "BG-12", "BG12",
              "FUMARIC ACID DIMETHYL ESTER", "DIMETHYL ESTER OF FUMARIC ACID",
              "SKILARENCE"
            ),
            # Generic dimethyl fumarate and Skilarence are not treated as MS-specific
            # product terms because dimethyl fumarate also has non-MS use. Disease
            # restriction is recovered through report-level or drug-linked MS evidence.
            ms_product_term=c(FALSE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,FALSE,FALSE,FALSE)
          ),
          data.table(drug_id="DIROXIMEL_FUMARATE", alias=c("DIROXIMEL FUMARATE","VUMERITY"), ms_product_term=TRUE),
          data.table(drug_id="MONOMETHYL_FUMARATE", alias=c("MONOMETHYL FUMARATE","BAFIERTAM"), ms_product_term=TRUE),
          data.table(drug_id="FINGOLIMOD", alias=c("FINGOLIMOD","GILENYA","TASCENSO ODT","TASCENSO"), ms_product_term=TRUE),
          data.table(drug_id="SIPONIMOD", alias=c("SIPONIMOD","MAYZENT"), ms_product_term=TRUE),
          data.table(drug_id="OZANIMOD", alias=c("OZANIMOD","ZEPOSIA"), ms_product_term=FALSE),
          data.table(drug_id="PONESIMOD", alias=c("PONESIMOD","PONVORY"), ms_product_term=TRUE),
          data.table(drug_id="NATALIZUMAB", alias=c("NATALIZUMAB","TYSABRI","TYRUKO","NATALIZUMAB SZTN","NATALIZUMAB-SZTN"), ms_product_term=FALSE),
          data.table(drug_id="ALEMTUZUMAB", alias=c("ALEMTUZUMAB","LEMTRADA","CAMPATH"), ms_product_term=c(FALSE,TRUE,FALSE)),
          data.table(drug_id="CLADRIBINE", alias=c("CLADRIBINE","MAVENCLAD","LEUSTATIN"), ms_product_term=c(FALSE,TRUE,FALSE)),
          data.table(drug_id="OCRELIZUMAB", alias=c("OCRELIZUMAB","OCREVUS","OCREVUS ZUNOVO","OCRELIZUMAB HYALURONIDASE","OCRELIZUMAB AND HYALURONIDASE OCSQ"), ms_product_term=TRUE),
          data.table(drug_id="OFATUMUMAB", alias=c("OFATUMUMAB","KESIMPTA","ARZERRA"), ms_product_term=c(FALSE,TRUE,FALSE)),
          data.table(drug_id="UBLITUXIMAB", alias=c("UBLITUXIMAB","BRIUMVI","UBLITUXIMAB XIIY","UBLITUXIMAB-XIIY"), ms_product_term=c(FALSE,TRUE,FALSE,FALSE)),
          data.table(drug_id="TOLEBRUTINIB", alias=c("TOLEBRUTINIB","CENRIFKI","SAR442168","SAR 442168"), ms_product_term=TRUE),
          data.table(drug_id="RITUXIMAB", alias=c("RITUXIMAB","RITUXAN","MABTHERA","TRUXIMA","RUXIENCE","RIABNI","RITUXIMAB ABBS","RITUXIMAB PVVR","RITUXIMAB ARRX"), ms_product_term=FALSE),
          data.table(drug_id="MITOXANTRONE", alias=c("MITOXANTRONE","NOVANTRONE"), ms_product_term=FALSE),
          data.table(drug_id="DACLIZUMAB", alias=c("DACLIZUMAB","ZINBRYTA","ZENAPAX"), ms_product_term=c(FALSE,TRUE,FALSE)),
          data.table(drug_id="CYCLOPHOSPHAMIDE", alias=c("CYCLOPHOSPHAMIDE","CYTOXAN","ENDOXAN"), ms_product_term=FALSE),
          data.table(drug_id="AZATHIOPRINE", alias=c("AZATHIOPRINE","IMURAN"), ms_product_term=FALSE),
          data.table(drug_id="METHOTREXATE", alias=c("METHOTREXATE","TREXALL","OTREXUP","RASUVO"), ms_product_term=FALSE),
          data.table(drug_id="MYCOPHENOLATE_MOFETIL", alias=c("MYCOPHENOLATE MOFETIL","MYCOPHENOLATE","CELLCEPT"), ms_product_term=FALSE),
          data.table(drug_id="EVOBRUTINIB", alias=c("EVOBRUTINIB","M2951"), ms_product_term=FALSE),
          data.table(drug_id="FENEBRUTINIB", alias=c("FENEBRUTINIB","GDC 0853","GDC-0853"), ms_product_term=FALSE),
          data.table(drug_id="REMIBRUTINIB", alias=c("REMIBRUTINIB","LOU064","LOU 064"), ms_product_term=FALSE),
          data.table(drug_id="MASITINIB", alias=c("MASITINIB","AB1010","AB 1010"), ms_product_term=FALSE),
          data.table(drug_id="LAQUINIMOD", alias=c("LAQUINIMOD","ABR 215062","ABR-215062"), ms_product_term=FALSE),
          data.table(drug_id="IBUDILAST", alias=c("IBUDILAST","MN 166","MN-166"), ms_product_term=FALSE)
        ), use.names = TRUE, fill = TRUE)
        aliases[, alias_key := name_key(alias)]
        aliases[, alias_length := nchar(alias_key)]
        aliases <- merge(aliases, master, by = "drug_id", all.x = TRUE)
        setorder(aliases, -alias_length)
        list(master = master, aliases = aliases)
      }
      
      DMT <- make_dmt_dictionary()
      safe_write(DMT$master, file.path(CFG$output_dir, "00_dictionaries", "MS_DMT_master_dictionary.csv"))
      safe_write(DMT$aliases, file.path(CFG$output_dir, "00_dictionaries", "MS_DMT_alias_dictionary.csv"))
      
      ###############################################################################
      # 4. CONCOMITANT-MEDICATION DICTIONARY
      ###############################################################################
      
      make_conmed_dictionary <- function() {
        x <- rbindlist(list(
          data.table(category="systemic_corticosteroid", alias=c(
            "METHYLPREDNISOLONE","METHYLPREDNISOLONE SODIUM SUCCINATE","SOLU MEDROL","SOLU-MEDROL","MEDROL",
            "PREDNISONE","PREDNISOLONE","PREDNISOLONE SODIUM PHOSPHATE",
            "DEXAMETHASONE","DEXAMETHASONE SODIUM PHOSPHATE","HYDROCORTISONE",
            "HYDROCORTISONE SODIUM SUCCINATE","BETAMETHASONE",
            "TRIAMCINOLONE","CORTISONE","DEFLAZACORT","METHYLPREDNISOLONE ACETATE"), covariate_eligible=TRUE),
          data.table(category="high_dose_relapse_steroid_proxy", alias=c(
            "METHYLPREDNISOLONE","METHYLPREDNISOLONE SODIUM SUCCINATE","SOLU MEDROL","SOLU-MEDROL"), covariate_eligible=TRUE),
          data.table(category="ACTH_relapse_therapy", alias=c("CORTICOTROPIN","ACTHAR","ACTH","REPOSITORY CORTICOTROPIN"), covariate_eligible=TRUE),
          data.table(category="immunoglobulin_replacement", alias=c(
            "IMMUNE GLOBULIN","IMMUNOGLOBULIN","INTRAVENOUS IMMUNE GLOBULIN","IVIG","SUBCUTANEOUS IMMUNE GLOBULIN","SCIG",
            "GAMUNEX","GAMUNEX C","PRIVIGEN","GAMMAGARD","HIZENTRA","CUVITRU","PANZYGA","OCTAGAM","FLEBOGAMMA"), covariate_eligible=FALSE),
          data.table(category="other_conventional_immunosuppressant", alias=c(
            "AZATHIOPRINE","MYCOPHENOLATE MOFETIL","MYCOPHENOLATE","CYCLOPHOSPHAMIDE","METHOTREXATE",
            "TACROLIMUS","CYCLOSPORINE","CICLOSPORIN","SIROLIMUS","EVEROLIMUS","LEFLUNOMIDE"), covariate_eligible=TRUE),
          data.table(category="other_immunosuppressive_biologic", alias=c(
            "INFLIXIMAB","ADALIMUMAB","ETANERCEPT","TOCILIZUMAB","ABATACEPT","USTEKINUMAB","SECUKINUMAB",
            "ECULIZUMAB","INEBILIZUMAB","SATralizumab","BELIMUMAB"), covariate_eligible=TRUE),
          data.table(category="antiviral_herpes_prophylaxis_or_treatment", alias=c(
            "ACYCLOVIR","ACICLOVIR","VALACYCLOVIR","VALACICLOVIR","FAMCICLOVIR"), covariate_eligible=FALSE),
          data.table(category="PJP_prophylaxis_or_treatment", alias=c(
            "TRIMETHOPRIM SULFAMETHOXAZOLE","CO TRIMOXAZOLE","COTRIMOXAZOLE","BACTRIM","ATOVAQUONE","DAPSONE","PENTAMIDINE"), covariate_eligible=FALSE),
          data.table(category="HBV_prophylaxis_or_treatment", alias=c(
            "ENTECAVIR","TENOFOVIR","TENOFOVIR DISOPROXIL","TENOFOVIR ALAFENAMIDE","LAMIVUDINE"), covariate_eligible=FALSE),
          data.table(category="tuberculosis_treatment", alias=c(
            "ISONIAZID","RIFAMPIN","RIFAMPICIN","RIFABUTIN","PYRAZINAMIDE","ETHAMBUTOL"), covariate_eligible=FALSE),
          data.table(category="granulocyte_growth_factor", alias=c(
            "FILGRASTIM","PEGFILGRASTIM","LENOGRASTIM","LIPEGFILGRASTIM","SARGRAMOSTIM"), covariate_eligible=FALSE),
          data.table(category="antibiotic_broad_proxy", alias=c(
            "AMOXICILLIN","AMOXICILLIN CLAVULANATE","AZITHROMYCIN","CLARITHROMYCIN","DOXYCYCLINE",
            "CEFTRIAXONE","CEPHALEXIN","CIPROFLOXACIN","LEVOFLOXACIN","MOXIFLOXACIN","PIPERACILLIN TAZOBACTAM","MEROPENEM","VANCOMYCIN"), covariate_eligible=FALSE),
          data.table(category="antifungal_proxy", alias=c(
            "FLUCONAZOLE","VORICONAZOLE","POSACONAZOLE","ITRACONAZOLE","ISAVUCONAZOLE","AMPHOTERICIN B","CASPOFUNGIN","MICAFUNGIN","ANIDULAFUNGIN"), covariate_eligible=FALSE)
        ), use.names = TRUE, fill = TRUE)
        x[, alias_key := name_key(alias)]
        x[, alias_length := nchar(alias_key)]
        setorder(x, -alias_length)
        unique(x)
      }
      
      CONMED_DICT <- make_conmed_dictionary()
      safe_write(CONMED_DICT, file.path(CFG$output_dir, "00_dictionaries", "MS_conmedication_dictionary.csv"))
      
      ###############################################################################
      # 5. NAME MAPPING AND INDICATION CLASSIFICATION
      ###############################################################################
      
      map_unique_names <- function(values, alias_dt, id_cols, alias_col = "alias_key") {
        vals <- unique(data.table(SUBSTANCE_STD = std_txt(values)))
        vals <- vals[SUBSTANCE_STD != ""]
        vals[, substance_key := paste0(" ", name_key(SUBSTANCE_STD), " ")]
        maps <- vector("list", nrow(alias_dt))
        for (i in seq_len(nrow(alias_dt))) {
          ak <- alias_dt[[alias_col]][i]
          if (is.na(ak) || ak == "") next
          hit <- vals[grepl(paste0(" ", ak, " "), substance_key, fixed = TRUE)]
          if (nrow(hit) == 0) next
          add <- alias_dt[rep(i, nrow(hit)), unique(c(id_cols, alias_col)), with = FALSE]
          add[, SUBSTANCE_STD := hit$SUBSTANCE_STD]
          add[, match_length := nchar(ak)]
          maps[[i]] <- add
        }
        out <- rbindlist(maps, use.names = TRUE, fill = TRUE)
        if (nrow(out) == 0) return(out)
        setorder(out, SUBSTANCE_STD, -match_length)
        out <- out[, .SD[1], by = SUBSTANCE_STD]
        out
      }
      
      
      # Deterministic DMT mapper with an explicit fumarate hierarchy.
      #
      # Why this is needed:
      #   Some standardized substance strings can contain both a parent fumarate and
      #   monomethyl fumarate (the active metabolite). A longest-alias-only rule may
      #   then assign a dimethyl- or diroximel-fumarate product to monomethyl
      #   fumarate. The override below gives the parent drug precedence while leaving
      #   true monomethyl-fumarate-only strings mapped to monomethyl fumarate.
      map_dmt_names <- function(values) {
        id_cols <- c(
          "drug_id", "drug_name", "drug_class", "analysis_tier",
          "include_primary", "include_approved_plus_rituximab",
          "include_contemporary_plus_rituximab_mitox",
          "include_extended_historical_DMT", "include_frontiers_2026_universe",
          "ms_product_term", "alias", "alias_key"
        )
        base <- map_unique_names(values, DMT$aliases, id_cols = id_cols)
        if (nrow(base) > 0L) base[, mapping_rule := "alias_longest_match"]
      
        vals <- unique(data.table(SUBSTANCE_STD = std_txt(values)))
        vals <- vals[SUBSTANCE_STD != ""]
        vals[, substance_key := name_key(SUBSTANCE_STD)]
      
        has_any <- function(x, patterns) {
          out <- rep(FALSE, length(x))
          for (pat in patterns) out <- out | grepl(name_key(pat), x, fixed = TRUE)
          out
        }
      
        # Parent-drug precedence: diroximel > dimethyl > monomethyl.
        is_diroximel <- has_any(vals$substance_key, c(
          "DIROXIMEL FUMARATE", "DIROXIMELFUMARATE", "VUMERITY"
        ))
        is_dimethyl <- !is_diroximel & has_any(vals$substance_key, c(
          "DIMETHYL FUMARATE", "DIMETHYLFUMARATE", "TECFIDERA",
          "TECFIDERA DR", "TECFIDERA DELAYED RELEASE",
          "BG 12", "BG12", "FUMARIC ACID DIMETHYL ESTER",
          "DIMETHYL ESTER OF FUMARIC ACID", "SKILARENCE"
        ))
        is_monomethyl <- !is_diroximel & !is_dimethyl & has_any(vals$substance_key, c(
          "MONOMETHYL FUMARATE", "MONOMETHYLFUMARATE", "BAFIERTAM"
        ))
      
        forced_spec <- rbindlist(list(
          vals[is_diroximel, .(SUBSTANCE_STD, drug_id = "DIROXIMEL_FUMARATE", mapping_rule = "fumarate_parent_override")],
          vals[is_dimethyl, .(SUBSTANCE_STD, drug_id = "DIMETHYL_FUMARATE", mapping_rule = "fumarate_parent_override")],
          vals[is_monomethyl, .(SUBSTANCE_STD, drug_id = "MONOMETHYL_FUMARATE", mapping_rule = "fumarate_parent_override")]
        ), use.names = TRUE, fill = TRUE)
      
        if (nrow(forced_spec) > 0L) {
          # Use one canonical active-ingredient alias row to preserve all downstream
          # dictionary columns.
          canonical_keys <- data.table(
            drug_id = c("DIROXIMEL_FUMARATE", "DIMETHYL_FUMARATE", "MONOMETHYL_FUMARATE"),
            alias_key = name_key(c("DIROXIMEL FUMARATE", "DIMETHYL FUMARATE", "MONOMETHYL FUMARATE"))
          )
          canonical_alias <- merge(
            DMT$aliases, canonical_keys,
            by = c("drug_id", "alias_key"), all = FALSE
          )
          canonical_alias <- canonical_alias[, .SD[1], by = drug_id]
          forced <- merge(forced_spec, canonical_alias, by = "drug_id", all.x = TRUE)
      
          # Preserve product-specific MS evidence after the parent-drug override.
          # Generic dimethyl fumarate remains non-specific; Tecfidera/BG-12 strings
          # are treated as MS-specific products.
          forced[drug_id == "DIMETHYL_FUMARATE", ms_product_term := has_any(
            name_key(SUBSTANCE_STD), c("TECFIDERA", "BG 12", "BG12")
          )]
          forced[, match_length := nchar(alias_key)]
          forced <- forced[, unique(c("SUBSTANCE_STD", id_cols, "match_length", "mapping_rule")), with = FALSE]
      
          if (nrow(base) > 0L) base <- base[!SUBSTANCE_STD %chin% forced$SUBSTANCE_STD]
          base <- rbindlist(list(base, forced), use.names = TRUE, fill = TRUE)
        }
      
        if (nrow(base) == 0L) return(base)
        setorder(base, SUBSTANCE_STD, -match_length)
        unique(base, by = "SUBSTANCE_STD")
      }
      
      candidate_cache_path <- function(release = CFG$diana_release) {
        version <- gsub("[^A-Za-z0-9_-]+", "_", as.character(CFG$candidate_cache_version))
        file.path(CFG$cache_dir, paste0("MS_candidate_DiAna_", release, "_", version, ".rds"))
      }
      
      MS_INDICATION_PATTERNS <- c(
        "MULTIPLE SCLEROSIS", "RELAPSING REMITTING MULTIPLE SCLEROSIS",
        "RELAPSING MULTIPLE SCLEROSIS", "PRIMARY PROGRESSIVE MULTIPLE SCLEROSIS",
        "SECONDARY PROGRESSIVE MULTIPLE SCLEROSIS", "PROGRESSIVE MULTIPLE SCLEROSIS",
        "MULTIPLE SCLEROSIS RELAPSE", "MULTIPLE SCLEROSIS EXACERBATION",
        "CLINICALLY ISOLATED SYNDROME"
      )
      
      is_ms_indication <- function(x) {
        x <- std_txt(x)
        out <- rep(FALSE, length(x))
        for (pat in MS_INDICATION_PATTERNS) out <- out | grepl(std_txt(pat), x, fixed = TRUE)
        out
      }
      
      
      classify_ms_subtype <- function(terms) {
        txt <- paste(unique(std_txt(terms)), collapse = " ; ")
        fcase(
          grepl("PRIMARY PROGRESSIVE", txt), "primary_progressive",
          grepl("SECONDARY PROGRESSIVE", txt), "secondary_progressive",
          grepl("RELAPSING REMITTING|RELAPSING-REMITTING", txt), "relapsing_remitting",
          grepl("CLINICALLY ISOLATED", txt), "clinically_isolated_syndrome",
          grepl("RELAPSING|RELAPSE|EXACERBATION", txt), "relapsing_unspecified",
          grepl("PROGRESSIVE", txt), "progressive_unspecified",
          grepl("MULTIPLE SCLEROSIS", txt), "multiple_sclerosis_unspecified",
          default = "unknown"
        )
      }
      
      ###############################################################################
      # 6. MEDDRA ENDPOINT DICTIONARY
      ###############################################################################
      
      read_meddra_asc <- function(path) {
        x <- fread(path, sep = "$", header = FALSE, quote = "", fill = TRUE,
                   colClasses = "character", na.strings = c("", "NA"),
                   encoding = "UTF-8", showProgress = FALSE)
        empty_cols <- vapply(x, function(z) all(is.na(z) | z == ""), logical(1))
        if (any(empty_cols)) x <- x[, which(!empty_cols), with = FALSE]
        x
      }
      
      assign_first_names <- function(dt, nm) {
        n <- min(ncol(dt), length(nm))
        setnames(dt, names(dt)[seq_len(n)], nm[seq_len(n)])
        dt
      }
      
      contains_any <- function(x, patterns) {
        x <- std_txt(x)
        rx <- paste(std_txt(patterns), collapse = "|")
        grepl(rx, x)
      }
      
      resolve_meddra_ascii_files <- function(meddra_dir) {
        if (!dir.exists(meddra_dir)) {
          return(list(ok = FALSE, pt = NA_character_, mdhier = NA_character_, directory = NA_character_))
        }
      
        all_files <- list.files(meddra_dir, recursive = TRUE, full.names = TRUE,
                                include.dirs = FALSE, no.. = TRUE)
        if (length(all_files) == 0L) {
          return(list(ok = FALSE, pt = NA_character_, mdhier = NA_character_, directory = NA_character_))
        }
      
        base_names <- tolower(basename(all_files))
        pt_files <- all_files[base_names == "pt.asc"]
        mh_files <- all_files[base_names == "mdhier.asc"]
        if (length(pt_files) == 0L || length(mh_files) == 0L) {
          return(list(ok = FALSE, pt = NA_character_, mdhier = NA_character_, directory = NA_character_))
        }
      
        pt_dirs <- normalizePath(dirname(pt_files), winslash = "/", mustWork = FALSE)
        mh_dirs <- normalizePath(dirname(mh_files), winslash = "/", mustWork = FALSE)
        shared <- intersect(pt_dirs, mh_dirs)
        if (length(shared) == 0L) {
          return(list(ok = FALSE, pt = NA_character_, mdhier = NA_character_, directory = NA_character_))
        }
      
        # Prefer files placed directly in data/MedDRA, then a conventional MedAscii
        # directory, then the shortest matching path.
        root_norm <- normalizePath(meddra_dir, winslash = "/", mustWork = FALSE)
        rank_dir <- function(x) {
          c(ifelse(x == root_norm, 0L, 1L),
            ifelse(grepl("/MedAscii$", x, ignore.case = TRUE), 0L, 1L),
            nchar(x))
        }
        ranks <- t(vapply(shared, rank_dir, numeric(3)))
        chosen <- shared[do.call(order, as.data.frame(ranks))[1L]]
        pt <- pt_files[pt_dirs == chosen][1L]
        mdhier <- mh_files[mh_dirs == chosen][1L]
        list(ok = TRUE, pt = pt, mdhier = mdhier, directory = chosen)
      }
      
      build_endpoint_dictionary <- function(existing_file, meddra_dir) {
        base <- NULL
        if (file.exists(existing_file)) {
          base <- fread(existing_file)
          setnames(base, names(base), toupper(names(base)))
          if (!all(c("AE_GROUP", "PT") %in% names(base))) {
            stop("Existing endpoint dictionary must contain AE_group and PT columns: ", existing_file)
          }
          base <- unique(base[, .(AE_group = as.character(AE_GROUP), PT = std_txt(PT))])
          log_msg("Loaded prior TKI endpoint dictionary: ", existing_file)
        }
      
        meddra_files <- resolve_meddra_ascii_files(meddra_dir)
        if (!isTRUE(meddra_files$ok)) {
          if (is.null(base)) {
            stop(
              "No endpoint dictionary found and licensed MedDRA files are missing. Provide either:\n",
              "  ", existing_file, "\n",
              "or place MedDRA 29.0 pt.asc and mdhier.asc anywhere under:\n  ", meddra_dir,
              "\nAccepted examples include data/MedDRA/ and data/MedDRA/MEDDRA_29_0_English/MedAscii/."
            )
          }
          warning("MedDRA hierarchy unavailable. Adding a narrow exact-name seed for MS-specific endpoints; hierarchy-expanded MS endpoints require local MedDRA 29.0 files.")
          seed <- rbindlist(list(
            data.table(AE_group="lymphopenia", PT=c("LYMPHOPENIA","LYMPHOCYTE COUNT DECREASED","LYMPHOCYTE PERCENTAGE DECREASED")),
            data.table(AE_group="CD4_lymphocyte_decreased", PT=c("CD4 LYMPHOCYTE COUNT DECREASED","CD4/CD8 RATIO DECREASED")),
            data.table(AE_group="neutropenia", PT=c("NEUTROPENIA","NEUTROPHIL COUNT DECREASED","AGRANULOCYTOSIS","FEBRILE NEUTROPENIA")),
            data.table(AE_group="leukopenia", PT=c("LEUKOPENIA","WHITE BLOOD CELL COUNT DECREASED")),
            data.table(AE_group="progressive_multifocal_leukoencephalopathy", PT="PROGRESSIVE MULTIFOCAL LEUKOENCEPHALOPATHY"),
            data.table(AE_group="JC_virus_infection", PT=c("JC VIRUS INFECTION","POLYOMAVIRUS INFECTION")),
            data.table(AE_group="herpes_zoster", PT=c("HERPES ZOSTER","VARICELLA ZOSTER INFECTION")),
            data.table(AE_group="tuberculosis", PT=c("TUBERCULOSIS","PULMONARY TUBERCULOSIS","DISSEMINATED TUBERCULOSIS")),
            data.table(AE_group="hepatitis_B_reactivation", PT=c("HEPATITIS B REACTIVATION","HEPATITIS B VIRUS REACTIVATION")),
            data.table(AE_group="secondary_immunodeficiency_exploratory", PT=c("SECONDARY IMMUNODEFICIENCY","ACQUIRED IMMUNODEFICIENCY"))
          ), use.names=TRUE, fill=TRUE)
          return(unique(rbindlist(list(base, seed), use.names=TRUE, fill=TRUE)))
        }
      
        pt_path <- meddra_files$pt
        mh_path <- meddra_files$mdhier
        log_msg("Using licensed MedDRA ASCII directory: ", meddra_files$directory)
      
        mdhier <- read_meddra_asc(mh_path)
        mdhier <- assign_first_names(mdhier, c(
          "pt_code", "hlt_code", "hlgt_code", "soc_code", "pt_name", "hlt_name",
          "hlgt_name", "soc_name", "soc_abbrev", "null_field", "pt_soc_code", "primary_soc_fg"
        ))
        hier <- unique(mdhier[, .(
          pt_code = as.character(pt_code),
          PT = std_txt(pt_name),
          hlt = std_txt(hlt_name),
          hlgt = std_txt(hlgt_name),
          soc = std_txt(soc_name),
          pt_soc_code = if ("pt_soc_code" %in% names(mdhier)) as.character(pt_soc_code) else NA_character_,
          primary_soc_fg = if ("primary_soc_fg" %in% names(mdhier)) as.character(primary_soc_fg) else NA_character_
        )])
        hier[, primary_soc := primary_soc_fg %in% c("Y", "1", "TRUE", "T")]
        if (all(!hier$primary_soc, na.rm = TRUE) && any(hier$pt_soc_code %in% c("Y", "N"), na.rm = TRUE)) {
          hier[, primary_soc := pt_soc_code == "Y"]
        }
        primary_hier <- hier[primary_soc == TRUE]
        if (nrow(primary_hier) == 0) primary_hier <- hier
      
        make_group <- function(group, idx) {
          unique(hier[which(!is.na(idx) & idx), .(AE_group = group, PT)])
        }
      
        if (is.null(base)) {
          # Exact reproduction of the prior nine-endpoint architecture.
          humoral <- c("HYPOGAMMAGLOBULINAEMIA","HYPOGAMMAGLOBULINEMIA","IMMUNOGLOBULINS DECREASED",
                        "IMMUNOGLOBULIN DECREASED","BLOOD IMMUNOGLOBULIN G DECREASED",
                        "BLOOD IMMUNOGLOBULIN A DECREASED","BLOOD IMMUNOGLOBULIN M DECREASED",
                        "IMMUNODEFICIENCY COMMON VARIABLE","COMMON VARIABLE IMMUNODEFICIENCY")
          strict_ig <- c("HYPOGAMMAGLOBULINAEMIA","HYPOGAMMAGLOBULINEMIA","IMMUNOGLOBULINS DECREASED",
                         "BLOOD IMMUNOGLOBULIN G DECREASED","BLOOD IMMUNOGLOBULIN A DECREASED","BLOOD IMMUNOGLOBULIN M DECREASED")
          base <- rbindlist(list(
            make_group("hypogammaglobulinemia", contains_any(hier$PT, humoral)),
            make_group("immunoglobulin_decreased_strict", contains_any(hier$PT, strict_ig)),
            unique(primary_hier[soc == "INFECTIONS AND INFESTATIONS", .(AE_group="infection_any", PT)]),
            make_group("severe_infection_like",
                       contains_any(hier$PT, c("PNEUMONIA","BRONCHOPNEUMONIA","LUNG INFECTION","SEPSIS","SEPTIC",
                                               "BACTERAEMIA","BACTEREMIA","FUNGAL INFECTION","ASPERGILL",
                                               "OPPORTUNISTIC INFECTION","PNEUMOCYSTIS","CYTOMEGALOVIRUS",
                                               "MENINGITIS","ENCEPHALITIS","MYCOSIS","FUNGAL")) |
                         contains_any(hier$hlt, c("PNEUMONIA","SEPSIS","FUNGAL","MENINGITIS","ENCEPHALITIS","OPPORTUNISTIC")) |
                         contains_any(hier$hlgt, c("PNEUMONIA","SEPSIS","FUNGAL","CENTRAL NERVOUS SYSTEM INFECTIONS"))),
            make_group("pneumonia", contains_any(hier$PT, c("PNEUMONIA","BRONCHOPNEUMONIA","LUNG INFECTION"))),
            make_group("sepsis", contains_any(hier$PT, c("SEPSIS","SEPTIC SHOCK","UROSEPSIS","SEPTICAEMIA","SEPTICEMIA"))),
            make_group("opportunistic_fungal_pjp",
                       contains_any(hier$PT, c("OPPORTUNISTIC INFECTION","FUNGAL","ASPERGILL","CANDIDA","PNEUMOCYSTIS")) |
                         contains_any(hier$hlt, c("FUNGAL","OPPORTUNISTIC")) |
                         contains_any(hier$hlgt, c("FUNGAL","OPPORTUNISTIC"))),
            make_group("herpesvirus",
                       contains_any(hier$PT, c("HERPES","CYTOMEGALOVIRUS","EPSTEIN-BARR","EPSTEIN BARR","VARICELLA","VZV","CMV")) |
                         contains_any(hier$hlt, c("HERPES","CYTOMEGALOVIRUS","VARICELLA")) |
                         contains_any(hier$hlgt, c("HERPES","CYTOMEGALOVIRUS","VIRAL INFECTIONS"))),
            make_group("cytopenia", contains_any(hier$PT, c(
              "NEUTROPENIA","NEUTROPHIL COUNT DECREASED","AGRANULOCYTOSIS","THROMBOCYTOPENIA",
              "PLATELET COUNT DECREASED","ANAEMIA","ANEMIA","HAEMOGLOBIN DECREASED",
              "HEMOGLOBIN DECREASED","PANCYTOPENIA","LEUKOPENIA","WHITE BLOOD CELL COUNT DECREASED",
              "LYMPHOPENIA","LYMPHOCYTE COUNT DECREASED")))
          ), use.names = TRUE, fill = TRUE)
        }
      
        ms_specific <- rbindlist(list(
          make_group("lymphopenia", contains_any(hier$PT, c("LYMPHOPENIA","LYMPHOCYTE COUNT DECREASED","LYMPHOCYTE PERCENTAGE DECREASED"))),
          make_group("CD4_lymphocyte_decreased", contains_any(hier$PT, c("CD4 LYMPHOCYTE COUNT DECREASED","CD4/CD8 RATIO DECREASED"))),
          make_group("neutropenia", contains_any(hier$PT, c("NEUTROPENIA","NEUTROPHIL COUNT DECREASED","AGRANULOCYTOSIS","FEBRILE NEUTROPENIA"))),
          make_group("leukopenia", contains_any(hier$PT, c("LEUKOPENIA","WHITE BLOOD CELL COUNT DECREASED"))),
          make_group("progressive_multifocal_leukoencephalopathy", contains_any(hier$PT, c("PROGRESSIVE MULTIFOCAL LEUKOENCEPHALOPATHY"))),
          make_group("JC_virus_infection", contains_any(hier$PT, c("JC VIRUS INFECTION","POLYOMAVIRUS INFECTION"))),
          make_group("herpes_zoster", contains_any(hier$PT, c("HERPES ZOSTER","VARICELLA ZOSTER"))),
          make_group("tuberculosis", contains_any(hier$PT, c("TUBERCULOSIS","MYCOBACTERIUM TUBERCULOSIS")) &
                       !contains_any(hier$PT, c("TEST","SCREEN","VACCIN"))),
          make_group("hepatitis_B_reactivation", contains_any(hier$PT, c("HEPATITIS B REACTIVATION","HEPATITIS B VIRUS REACTIVATION"))),
          make_group("secondary_immunodeficiency_exploratory",
                     contains_any(hier$PT, c("SECONDARY IMMUNODEFICIENCY","ACQUIRED IMMUNODEFICIENCY","IMMUNODEFICIENCY")) &
                       !contains_any(hier$PT, c("HIV","CONGENITAL","COMMON VARIABLE","SEVERE COMBINED")))
        ), use.names = TRUE, fill = TRUE)
      
        out <- unique(rbindlist(list(base, ms_specific), use.names = TRUE, fill = TRUE))
        out <- out[PT != "" & !is.na(PT)]
        setorder(out, AE_group, PT)
        out
      }
      
      initialize_endpoint_resources <- function(required = FALSE) {
        generated_file <- file.path(CFG$output_dir, "00_dictionaries", "MS_FAERS_endpoint_dictionary_for_models.csv")
      
        if (file.exists(generated_file)) {
          x <- fread(generated_file)
          setnames(x, names(x), toupper(names(x)))
          if (!all(c("AE_GROUP", "PT") %in% names(x))) {
            stop("Generated endpoint dictionary is malformed: ", generated_file)
          }
          x <- unique(x[, .(AE_group = as.character(AE_GROUP), PT = std_txt(PT))])
        } else if (isTRUE(required)) {
          x <- build_endpoint_dictionary(CFG$endpoint_dictionary_file, CFG$meddra_dir)
          safe_write(x, generated_file)
        } else {
          x <- NULL
        }
      
        if (!is.null(x)) {
          assign("ENDPOINT_DICT", x, envir = .GlobalEnv)
          assign("ENDPOINTS", sort(unique(x$AE_group)), envir = .GlobalEnv)
        } else {
          assign("ENDPOINT_DICT", NULL, envir = .GlobalEnv)
          assign("ENDPOINTS", character(), envir = .GlobalEnv)
        }
        invisible(x)
      }
      
      # Stage 01A does not need MedDRA. It only extracts and caches candidate reports.
      # Stage 01B requests the endpoint resources explicitly; later stages reload the
      # generated project dictionary automatically.
      initialize_endpoint_resources(required = FALSE)
      
      safe_write(data.table(
        diana_release=CFG$diana_release,
        analysis_start_date=as.character(ANALYSIS_START_DATE),
        analysis_end_date=as.character(ANALYSIS_END_DATE),
        project_script_version="25Q3_v4.1_expanded_DMT",
        candidate_cache_version=as.character(CFG$candidate_cache_version),
        generated_at=as.character(Sys.time()),
        diana_package_version=if (requireNamespace("DiAna", quietly=TRUE)) as.character(utils::packageVersion("DiAna")) else NA_character_
      ), file.path(CFG$output_dir, "00_dictionaries", "analysis_data_release_metadata.csv"))
      
      ###############################################################################

###############################################################################
# END ORIGINAL FILE: R/common/00_initialize_25Q3_v4.R
###############################################################################
    }, envir=.GlobalEnv),
    "01_diana_import_helpers_25Q3_v4.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/common/01_diana_import_helpers_25Q3_v4.R
###############################################################################
      # DiAna import and standardization helpers for checkpointed stage 01A.
      
      # 7. DIANA 25Q3 CUMULATIVE-RELEASE IMPORT AND CANDIDATE EXTRACTION
      ###############################################################################
      
      if (toupper(CFG$input_mode) != "DIANA") {
        stop("This version currently supports input_mode='DIANA'.")
      }
      if (!requireNamespace("DiAna", quietly = TRUE)) {
        stop(
          "DiAna is not installed. Install the current GitHub version and run ",
          "00_SETUP_DIANA_25Q3.R before starting the analysis."
        )
      }
      
      if (isTRUE(CFG$auto_setup_diana)) {
        log_msg("Attempting DiAna setup for cumulative release ", CFG$diana_release)
        DiAna::setup_DiAna(quarter = CFG$diana_release)
      }
      
      import_diana <- function(component, pids = NULL, optional = FALSE) {
        args <- list(
          df_name = component,
          quarter = CFG$diana_release,
          save_in_environment = FALSE
        )
        if (!is.null(pids) && length(pids) > 0) {
          args$pids <- unique(pids)
        }
        tryCatch({
          x <- do.call(DiAna::import, args)
          setDT(x)
          x
        }, error = function(e) {
          if (optional) {
            warning(
              "Could not import optional ", component, " from DiAna ",
              CFG$diana_release, ": ", conditionMessage(e)
            )
            return(data.table())
          }
          stop(
            "Could not import ", component, " from DiAna ", CFG$diana_release,
            ": ", conditionMessage(e),
            "\nRun 00_SETUP_DIANA_25Q3.R from the project root and confirm that ",
            "data/", CFG$diana_release, "/", component, ".rds exists."
          )
        })
      }
      
      standardize_drug <- function(x, release) {
        if (nrow(x) == 0) return(data.table())
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="DRUG")
        ds <- find_col(x, c("DRUG_SEQ","DRUGSEQ"), required=FALSE, component="DRUG")
        dn <- find_col(x, c("SUBSTANCE","DRUGNAME","PROD_AI","ACTIVE_INGREDIENT"), component="DRUG")
        role <- find_col(x, c("ROLE_COD","ROLE"), component="DRUG")
        route <- find_col(x, c("ROUTE"), required=FALSE, component="DRUG")
        start <- find_col(x, c("START_DT","START_DATE"), required=FALSE, component="DRUG")
        end <- find_col(x, c("END_DT","END_DATE"), required=FALSE, component="DRUG")
        data.table(
          PRIMARYID = as.character(x[[p]]),
          DRUG_SEQ = as.character(get_col_or(x, ds, NA_character_)),
          SUBSTANCE_RAW = as.character(x[[dn]]),
          SUBSTANCE_STD = std_txt(x[[dn]]),
          ROLE_COD = std_txt(x[[role]]),
          ROUTE_STD = std_txt(get_col_or(x, route, NA_character_)),
          DRUG_START_RAW = as.character(get_col_or(x, start, NA_character_)),
          DRUG_END_RAW = as.character(get_col_or(x, end, NA_character_)),
          DIANA_RELEASE = release
        )
      }
      
      
      
      # DRUG_NAME contains the original FAERS naming fields. DiAna's main DRUG table
      # contains a dictionary-standardized active ingredient, which can occasionally
      # collapse a parent drug to an active moiety/metabolite. We therefore retain
      # DRUG_NAME as an independent identification layer and resolve exposures by the
      # composite key PRIMARYID + DRUG_SEQ.
      standardize_drug_name <- function(x, release) {
        if (nrow(x) == 0) {
          return(data.table(
            PRIMARYID=character(), DRUG_SEQ=character(),
            DRUGNAME_RAW=character(), PROD_AI_RAW=character(), VAL_VBM_RAW=character(),
            NDA_NUM_RAW=character(), DIANA_RELEASE=character()
          ))
        }
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="DRUG_NAME")
        ds <- find_col(x, c("DRUG_SEQ","DRUGSEQ"), component="DRUG_NAME")
        dn <- find_col(x, c("DRUGNAME","DRUG_NAME"), required=FALSE, component="DRUG_NAME")
        pa <- find_col(x, c("PROD_AI","PRODUCT_ACTIVE_INGREDIENT"), required=FALSE, component="DRUG_NAME")
        vv <- find_col(x, c("VAL_VBM","VERBATIM","VERBATIM_NAME"), required=FALSE, component="DRUG_NAME")
        nd <- find_col(x, c("NDA_NUM","NDA"), required=FALSE, component="DRUG_NAME")
        unique(data.table(
          PRIMARYID = as.character(x[[p]]),
          DRUG_SEQ = as.character(x[[ds]]),
          DRUGNAME_RAW = std_txt(get_col_or(x, dn, NA_character_)),
          PROD_AI_RAW = std_txt(get_col_or(x, pa, NA_character_)),
          VAL_VBM_RAW = std_txt(get_col_or(x, vv, NA_character_)),
          NDA_NUM_RAW = std_txt(get_col_or(x, nd, NA_character_)),
          DIANA_RELEASE = release
        ))
      }
      
      # Map original FAERS drug-name fields to the project DMT dictionary. The mapper
      # operates on unique raw strings first, then rejoins them to PRIMARYID+DRUG_SEQ,
      # avoiding millions of repeated text-matching operations.
      map_raw_dmt_names <- function(drug_name_dt) {
        if (nrow(drug_name_dt) == 0L) return(data.table())
      
        fields <- intersect(c("DRUGNAME_RAW", "PROD_AI_RAW", "VAL_VBM_RAW"), names(drug_name_dt))
      
        # Build one lookup from UNIQUE raw strings only. Do not melt the full
        # DRUG_NAME table (which would triple a very large table in memory).
        unique_texts <- unique(unlist(lapply(fields, function(f) {
          z <- drug_name_dt[[f]]
          unique(z[!is.na(z) & z != ""])
        }), use.names=FALSE))
        if (length(unique_texts) == 0L) return(data.table())
        raw_text_map <- map_dmt_names(unique_texts)
        if (nrow(raw_text_map) == 0L) return(data.table())
        setnames(raw_text_map, "SUBSTANCE_STD", "RAW_TEXT_STD")
      
        hits_list <- lapply(fields, function(f) {
          vals <- drug_name_dt[[f]]
          idx <- match(vals, raw_text_map$RAW_TEXT_STD, nomatch=0L)
          keep <- idx > 0L
          if (!any(keep)) return(NULL)
          left <- drug_name_dt[keep, .(PRIMARYID, DRUG_SEQ)]
          right <- raw_text_map[idx[keep]]
          out <- cbind(left, right)
          out[, RAW_MATCH_SOURCE := f]
          out
        })
        raw_hits <- rbindlist(hits_list, use.names=TRUE, fill=TRUE)
        if (nrow(raw_hits) == 0L) return(data.table())
      
        key_txt <- name_key(raw_hits$RAW_TEXT_STD)
        raw_hits[, raw_priority := match_length + fcase(
          drug_id == "DIROXIMEL_FUMARATE" & grepl("DIROXIMEL FUMARATE|DIROXIMELFUMARATE|VUMERITY", key_txt), 10000,
          drug_id == "DIMETHYL_FUMARATE" & grepl("DIMETHYL FUMARATE|DIMETHYLFUMARATE|TECFIDERA|BG 12|BG12|SKILARENCE", key_txt), 9900,
          drug_id == "MONOMETHYL_FUMARATE" & grepl("MONOMETHYL FUMARATE|MONOMETHYLFUMARATE|BAFIERTAM", key_txt), 9800,
          RAW_MATCH_SOURCE == "DRUGNAME_RAW", 500,
          RAW_MATCH_SOURCE == "PROD_AI_RAW", 400,
          default = 300
        )]
        setorder(raw_hits, PRIMARYID, DRUG_SEQ, -raw_priority, -match_length)
        raw_hits <- raw_hits[, .SD[1], by=.(PRIMARYID, DRUG_SEQ)]
        raw_hits[, mapping_rule := paste0("raw_name_", tolower(RAW_MATCH_SOURCE), "_", mapping_rule)]
        raw_hits[, raw_priority := NULL]
        raw_hits
      }
      
      # Combine DiAna's standardized active-ingredient mapping with raw-name mapping.
      # Raw-name evidence has explicit precedence for fumarates so that Tecfidera /
      # dimethyl fumarate cannot be silently reclassified as monomethyl fumarate when
      # the standardized DRUG substance reflects the active moiety. For other DMTs,
      # the standardized DRUG mapping is preferred and raw names are used only to fill
      # unmapped drug rows.
      build_dmt_rows <- function(drug, drug_name_dt) {
        std_map <- map_dmt_names(drug$SUBSTANCE_STD)
        std_rows <- if (nrow(std_map)) {
          merge(drug, std_map, by="SUBSTANCE_STD", all=FALSE, allow.cartesian=TRUE)
        } else data.table()
        if (nrow(std_rows)) {
          std_rows[, `:=`(RAW_TEXT_STD=NA_character_, RAW_MATCH_SOURCE=NA_character_)]
        }
      
        raw_map <- map_raw_dmt_names(drug_name_dt)
        raw_rows <- if (nrow(raw_map)) {
          merge(drug, raw_map, by=c("PRIMARYID","DRUG_SEQ"), all=FALSE, allow.cartesian=TRUE)
        } else data.table()
      
        fumarates <- c("DIMETHYL_FUMARATE", "DIROXIMEL_FUMARATE", "MONOMETHYL_FUMARATE")
        if (nrow(raw_rows)) {
          raw_fum_keys <- unique(raw_rows[drug_id %in% fumarates, .(PRIMARYID, DRUG_SEQ)])
        } else raw_fum_keys <- data.table(PRIMARYID=character(), DRUG_SEQ=character())
      
        if (nrow(raw_fum_keys) && nrow(std_rows)) {
          std_rows <- std_rows[!raw_fum_keys, on=.(PRIMARYID, DRUG_SEQ)]
        }
      
        raw_fum <- if (nrow(raw_rows)) raw_rows[drug_id %in% fumarates] else data.table()
        raw_nonfum <- if (nrow(raw_rows)) raw_rows[!drug_id %in% fumarates] else data.table()
        if (nrow(raw_nonfum) && nrow(std_rows)) {
          std_keys <- unique(std_rows[, .(PRIMARYID, DRUG_SEQ)])
          raw_nonfum <- raw_nonfum[!std_keys, on=.(PRIMARYID, DRUG_SEQ)]
        }
      
        out <- rbindlist(list(std_rows, raw_fum, raw_nonfum), use.names=TRUE, fill=TRUE)
        if (nrow(out) == 0L) return(out)
        # A single FAERS drug row should resolve to one project DMT. If residual
        # conflicts remain, prefer raw-name fumarate evidence, then the longest match.
        out[, resolution_priority := fcase(
          grepl("^raw_name_", mapping_rule) & drug_id %in% fumarates, 3L,
          grepl("^raw_name_", mapping_rule), 1L,
          default = 2L
        )]
        setorder(out, PRIMARYID, DRUG_SEQ, -resolution_priority, -match_length)
        out <- out[, .SD[1], by=.(PRIMARYID, DRUG_SEQ)]
        out[, resolution_priority := NULL]
        out
      }
      
      standardize_drug_supp <- function(x, release) {
        if (nrow(x) == 0) {
          return(data.table(
            PRIMARYID=character(), DRUG_SEQ=character(), ROUTE_SUPP=character(),
            DOSE_FORM_SUPP=character(), DIANA_RELEASE=character()
          ))
        }
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="DRUG_SUPP")
        ds <- find_col(x, c("DRUG_SEQ","DRUGSEQ"), component="DRUG_SUPP")
        route <- find_col(x, c("ROUTE"), required=FALSE, component="DRUG_SUPP")
        form <- find_col(x, c("DOSE_FORM","DOSEFORM"), required=FALSE, component="DRUG_SUPP")
        unique(data.table(
          PRIMARYID=as.character(x[[p]]),
          DRUG_SEQ=as.character(x[[ds]]),
          ROUTE_SUPP=std_txt(get_col_or(x, route, NA_character_)),
          DOSE_FORM_SUPP=std_txt(get_col_or(x, form, NA_character_)),
          DIANA_RELEASE=release
        ))
      }
      
      standardize_indi <- function(x, release) {
        if (nrow(x) == 0) return(data.table(PRIMARYID=character(), DRUG_SEQ=character(), INDI_PT_STD=character(), DIANA_RELEASE=character()))
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="INDI")
        ds <- find_col(x, c("DRUG_SEQ","DRUGSEQ"), required=FALSE, component="INDI")
        ip <- find_col(x, c("INDI_PT","PT"), component="INDI")
        unique(data.table(
          PRIMARYID = as.character(x[[p]]),
          DRUG_SEQ = as.character(get_col_or(x, ds, NA_character_)),
          INDI_PT_STD = std_txt(x[[ip]]),
          DIANA_RELEASE = release
        ))
      }
      
      standardize_demo <- function(x, release) {
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="DEMO")
        case <- find_col(x, c("CASEID","CASE_ID"), required=FALSE, component="DEMO")
        ver <- find_col(x, c("CASEVERSION","CASE_VER","CASEVERSIONNUM"), required=FALSE, component="DEMO")
        init_fda <- find_col(x, c("INIT_FDA_DT","INITIAL_FDA_DT","INIT_FDA_DATE"), required=FALSE, component="DEMO")
        fda <- find_col(x, c("FDA_DT","FDA_DATE"), required=FALSE, component="DEMO")
        evt <- find_col(x, c("EVENT_DT","EVENT_DATE"), required=FALSE, component="DEMO")
        age_days <- find_col(x, c("AGE_IN_DAYS","AGE_DAYS"), required=FALSE, component="DEMO")
        age <- find_col(x, c("AGE"), required=FALSE, component="DEMO")
        ac <- find_col(x, c("AGE_COD","AGECOD"), required=FALSE, component="DEMO")
        sex <- find_col(x, c("SEX","GNDR_COD"), required=FALSE, component="DEMO")
        occ <- find_col(x, c("OCCP_COD","REPORTER_OCCUPATION"), required=FALSE, component="DEMO")
        country <- find_col(x, c("REPORTER_COUNTRY","COUNTRY_CODE","COUNTRY"), required=FALSE, component="DEMO")
        premarket <- find_col(x, c("PREMARKETING"), required=FALSE, component="DEMO")
        literature <- find_col(x, c("LITERATURE"), required=FALSE, component="DEMO")
        rb_dup <- find_col(x, c("RB_DUPLICATES"), required=FALSE, component="DEMO")
        rb_dup_susp <- find_col(x, c("RB_DUPLICATES_ONLY_SUSP"), required=FALSE, component="DEMO")
      
        age_days_raw <- suppressWarnings(as.numeric(get_col_or(x, age_days, NA_real_)))
        age_raw <- suppressWarnings(as.numeric(get_col_or(x, age, NA_real_)))
        age_cod <- std_txt(get_col_or(x, ac, NA_character_))
        age_from_legacy <- fcase(
          is.na(age_raw), NA_real_,
          age_cod %in% c("YR","YEAR","YEARS",""), age_raw,
          age_cod %in% c("MON","MONTH","MONTHS"), age_raw/12,
          age_cod %in% c("WK","WEEK","WEEKS"), age_raw/52.25,
          age_cod %in% c("DY","DAY","DAYS"), age_raw/365.25,
          age_cod %in% c("DEC","DECADE","DECADES"), age_raw*10,
          default = NA_real_
        )
        age_years <- fifelse(!is.na(age_days_raw), age_days_raw/365.25, age_from_legacy)
        sx <- std_txt(get_col_or(x, sex, NA_character_))
        sx <- fifelse(sx %in% c("M","MALE"), "Male", fifelse(sx %in% c("F","FEMALE"), "Female", "Unknown"))
      
        data.table(
          PRIMARYID = as.character(x[[p]]),
          CASEID = as.character(get_col_or(x, case, NA_character_)),
          CASEVERSION = suppressWarnings(as.integer(get_col_or(x, ver, NA_integer_))),
          INIT_FDA_DT_RAW = as.character(get_col_or(x, init_fda, NA_character_)),
          FDA_DT_RAW = as.character(get_col_or(x, fda, NA_character_)),
          EVENT_DT_RAW = as.character(get_col_or(x, evt, NA_character_)),
          AGE_YEARS = age_years,
          SEX = sx,
          REPORTER_OCCUPATION = std_txt(get_col_or(x, occ, NA_character_)),
          REPORTER_COUNTRY = std_txt(get_col_or(x, country, NA_character_)),
          PREMARKETING = std_txt(get_col_or(x, premarket, FALSE)) %in% c("TRUE","T","1","Y","YES"),
          LITERATURE = std_txt(get_col_or(x, literature, FALSE)) %in% c("TRUE","T","1","Y","YES"),
          RB_DUPLICATES = std_txt(get_col_or(x, rb_dup, FALSE)) %in% c("TRUE","T","1","Y","YES"),
          RB_DUPLICATES_ONLY_SUSP = std_txt(get_col_or(x, rb_dup_susp, FALSE)) %in% c("TRUE","T","1","Y","YES"),
          DIANA_RELEASE = release
        )
      }
      
      standardize_reac <- function(x, release) {
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="REAC")
        pt <- find_col(x, c("PT","REAC_PT"), component="REAC")
        unique(data.table(PRIMARYID=as.character(x[[p]]), PT_STD=std_txt(x[[pt]]), DIANA_RELEASE=release))
      }
      
      standardize_outc <- function(x, release) {
        if (nrow(x) == 0) return(data.table(PRIMARYID=character(), OUTC_COD=character(), DIANA_RELEASE=character()))
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="OUTC")
        oc <- find_col(x, c("OUTC_COD","OUTC"), component="OUTC")
        unique(data.table(PRIMARYID=as.character(x[[p]]), OUTC_COD=std_txt(x[[oc]]), DIANA_RELEASE=release))
      }
      
      standardize_ther <- function(x, release) {
        if (nrow(x) == 0) return(data.table(PRIMARYID=character(), DRUG_SEQ=character(), START_DT_RAW=character(), END_DT_RAW=character(), DIANA_TTO_DAYS=numeric(), DIANA_RELEASE=character()))
        p <- find_col(x, c("PRIMARYID","PRIMARY_ID"), component="THER")
        ds <- find_col(x, c("DRUG_SEQ","DRUGSEQ"), component="THER")
        st <- find_col(x, c("START_DT","START_DATE"), required=FALSE, component="THER")
        en <- find_col(x, c("END_DT","END_DATE"), required=FALSE, component="THER")
        tto <- find_col(x, c("TIME_TO_ONSET","TTO_DAYS"), required=FALSE, component="THER")
        unique(data.table(
          PRIMARYID=as.character(x[[p]]), DRUG_SEQ=as.character(x[[ds]]),
          START_DT_RAW=as.character(get_col_or(x, st, NA_character_)),
          END_DT_RAW=as.character(get_col_or(x, en, NA_character_)),
          DIANA_TTO_DAYS=suppressWarnings(as.numeric(get_col_or(x, tto, NA_real_))),
          DIANA_RELEASE=release
        ))
      }
      
      extract_release <- function(release) {
        cache_file <- candidate_cache_path(release)
        if (file.exists(cache_file) && !isTRUE(CFG$force_reextract)) {
          log_msg("Using cached DiAna release ", release)
          return(cache_file)
        }
      
        log_msg("Importing cumulative DiAna release ", release)
        log_msg("Stage 01A v4.2: mapping DMT exposure from DRUG + raw DRUG_NAME before indication restriction")
      
        drug_raw <- import_diana("DRUG")
        drug_name_raw <- import_diana("DRUG_NAME")
        drug <- standardize_drug(drug_raw, release)
        drug_name <- standardize_drug_name(drug_name_raw, release)
        rm(drug_raw, drug_name_raw); gc()
      
        dmt_rows <- build_dmt_rows(drug, drug_name)
        if (nrow(dmt_rows) == 0L) {
          stop("No mapped MS DMT names were found in DiAna ", release,
               ". Check DRUG, DRUG_NAME and the DMT dictionary.")
        }
        dmt_rows <- dmt_rows[ROLE_COD %in% c("PS","SS","C","I")]
      
        # Raw-name crosswalk for the fumarates. This is written BEFORE importing and
        # grouping INDI, so a mapping failure is detected quickly rather than after a
        # many-hour indication pass.
        raw_fum_pattern <- "FUMAR|TECFID|VUMER|BAFIERT|BG 12|BG12|SKILAR"
        dn_fum <- drug_name[
          grepl(raw_fum_pattern, DRUGNAME_RAW) |
          grepl(raw_fum_pattern, PROD_AI_RAW) |
          grepl(raw_fum_pattern, VAL_VBM_RAW)
        ]
        if (nrow(dn_fum)) {
          dn_fum_summary <- dn_fum[, .(
            raw_rows=.N,
            raw_reports=uniqueN(PRIMARYID),
            raw_drugnames=paste(head(sort(unique(DRUGNAME_RAW[DRUGNAME_RAW != ""])), 30), collapse="; "),
            raw_prod_ai=paste(head(sort(unique(PROD_AI_RAW[PROD_AI_RAW != ""])), 30), collapse="; "),
            raw_val_vbm=paste(head(sort(unique(VAL_VBM_RAW[VAL_VBM_RAW != ""])), 30), collapse="; ")
          )]
          safe_write(dn_fum_summary, file.path(CFG$output_dir, "01_extraction", "fumarate_rawname_preflight_summary.csv"))
        }
      
        dn_fum_keys <- unique(drug_name[
          grepl(raw_fum_pattern, DRUGNAME_RAW) |
          grepl(raw_fum_pattern, PROD_AI_RAW) |
          grepl(raw_fum_pattern, VAL_VBM_RAW),
          .(PRIMARYID, DRUG_SEQ)
        ])
        std_fum_keys <- unique(drug[grepl(raw_fum_pattern, SUBSTANCE_STD), .(PRIMARYID, DRUG_SEQ)])
        fum_keys <- unique(rbindlist(list(dn_fum_keys, std_fum_keys), use.names=TRUE, fill=TRUE))
        raw_crosswalk <- merge(
          drug_name[fum_keys, on=.(PRIMARYID, DRUG_SEQ), nomatch=0L,
                    .(PRIMARYID, DRUG_SEQ, DRUGNAME_RAW, PROD_AI_RAW, VAL_VBM_RAW)],
          drug[fum_keys, on=.(PRIMARYID, DRUG_SEQ), nomatch=0L,
               .(PRIMARYID, DRUG_SEQ, SUBSTANCE_STD, ROLE_COD)],
          by=c("PRIMARYID","DRUG_SEQ"), all=FALSE, allow.cartesian=TRUE
        )
        if (nrow(raw_crosswalk)) {
          raw_crosswalk_summary <- raw_crosswalk[, .(
            rows=.N,
            reports=uniqueN(PRIMARYID),
            ps_reports=uniqueN(PRIMARYID[ROLE_COD == "PS"]),
            ps_ss_reports=uniqueN(PRIMARYID[ROLE_COD %in% c("PS","SS")])
          ), by=.(DRUGNAME_RAW, PROD_AI_RAW, VAL_VBM_RAW, SUBSTANCE_STD, ROLE_COD)]
          setorder(raw_crosswalk_summary, -reports)
          safe_write(raw_crosswalk_summary, file.path(CFG$output_dir, "01_extraction", "fumarate_raw_to_standardized_crosswalk.csv"))
        }
      
        # Hard preflight before the expensive indication step.
        if (nrow(dmt_rows[drug_id == "DIMETHYL_FUMARATE"]) == 0L) {
          raw_fumarate_names <- sort(unique(c(
            drug_name[grepl("DIMETHYL|TECFID|BG.?12|SKILAR", DRUGNAME_RAW), DRUGNAME_RAW],
            drug_name[grepl("DIMETHYL|TECFID|BG.?12|SKILAR", PROD_AI_RAW), PROD_AI_RAW],
            drug_name[grepl("DIMETHYL|TECFID|BG.?12|SKILAR", VAL_VBM_RAW), VAL_VBM_RAW]
          )))
          std_fumarate <- sort(unique(drug[grepl("FUMAR|TECFID|BG.?12|SKILAR", SUBSTANCE_STD), SUBSTANCE_STD]))
          stop(
            "Dimethyl fumarate could not be recovered even after raw DRUG_NAME mapping. ",
            "No expensive INDI grouping was performed. Inspect fumarate_raw_to_standardized_crosswalk.csv.\n",
            "Raw dimethyl/Tecfidera-like names: ",
            if (length(raw_fumarate_names)) paste(head(raw_fumarate_names, 50), collapse="; ") else "none",
            "\nStandardized fumarate-like substances: ",
            if (length(std_fumarate)) paste(std_fumarate, collapse="; ") else "none"
          )
        }
      
        # Only DMT-exposed PS/SS reports can enter a disease-restricted DMT cohort.
        # Restrict INDI to these reports BEFORE any by=PRIMARYID aggregation. This is
        # equivalent to the previous logic but avoids grouping the entire cumulative
        # FAERS indication table (~millions of reports).
        potential_dmt_ids <- unique(dmt_rows[ROLE_COD %in% c("PS","SS"), PRIMARYID])
        if (length(potential_dmt_ids) == 0L) stop("No PS/SS DMT exposure rows were identified.")
        prefilter_diag <- dmt_rows[ROLE_COD %in% c("PS","SS"), .(
          mapped_rows=.N,
          mapped_reports=uniqueN(PRIMARYID)
        ), by=.(drug_id, drug_name, drug_class)]
        setorder(prefilter_diag, drug_class, drug_name)
        safe_write(prefilter_diag, file.path(CFG$output_dir, "01_extraction", "DMT_exposure_prefilter_before_MSa_restriction.csv"))
        log_msg("Potential PS/SS DMT-exposed reports before MS restriction: ", length(potential_dmt_ids))
      
        indi_raw <- import_diana("INDI", pids=potential_dmt_ids)
        indi <- standardize_indi(indi_raw, release)
        rm(indi_raw); gc()
      
        report_ms <- indi[, .(
          report_ms_indication = any(is_ms_indication(INDI_PT_STD)),
          ms_indication_terms_report = paste(sort(unique(INDI_PT_STD[is_ms_indication(INDI_PT_STD)])), collapse="; "),
          all_indication_terms_report = paste(sort(unique(INDI_PT_STD[INDI_PT_STD != ""])), collapse="; "),
          ms_subtype = classify_ms_subtype(INDI_PT_STD)
        ), by=PRIMARYID]
        dmt_rows <- merge(dmt_rows, report_ms, by="PRIMARYID", all.x=TRUE)
      
        if (nrow(indi) > 0 && any(!is.na(indi$DRUG_SEQ) & indi$DRUG_SEQ != "")) {
          linked <- indi[is_ms_indication(INDI_PT_STD), .(
            drug_linked_ms_indication=TRUE,
            drug_linked_ms_terms=paste(sort(unique(INDI_PT_STD)), collapse="; ")
          ), by=.(PRIMARYID, DRUG_SEQ)]
          dmt_rows <- merge(dmt_rows, linked, by=c("PRIMARYID","DRUG_SEQ"), all.x=TRUE)
        } else {
          dmt_rows[, `:=`(drug_linked_ms_indication=FALSE, drug_linked_ms_terms="")]
        }
        dmt_rows[is.na(drug_linked_ms_indication), drug_linked_ms_indication := FALSE]
        dmt_rows[is.na(report_ms_indication), report_ms_indication := FALSE]
      
        dmt_rows[, ms_evidence_primary :=
          drug_linked_ms_indication |
          as.logical(ms_product_term) |
          (report_ms_indication & as.logical(include_primary))
        ]
        dmt_rows[, ms_evidence_broad := report_ms_indication | ms_evidence_primary]
      
        mapping_audit <- dmt_rows[, .(
          mapped_rows = .N,
          mapped_reports = uniqueN(PRIMARYID),
          ps_ss_reports = uniqueN(PRIMARYID[ROLE_COD %in% c("PS","SS")]),
          reports_with_report_level_MS = uniqueN(PRIMARYID[report_ms_indication]),
          reports_with_drug_linked_MS = uniqueN(PRIMARYID[drug_linked_ms_indication]),
          reports_with_primary_MS_evidence = uniqueN(PRIMARYID[ms_evidence_primary]),
          reports_with_broad_MS_evidence = uniqueN(PRIMARYID[ms_evidence_broad]),
          mapped_substances = paste(sort(unique(SUBSTANCE_STD)), collapse = "; "),
          mapping_rules = paste(sort(unique(mapping_rule)), collapse = "; "),
          raw_name_examples = paste(head(sort(unique(RAW_TEXT_STD[!is.na(RAW_TEXT_STD) & RAW_TEXT_STD != ""])), 20), collapse="; ")
        ), by=.(drug_id, drug_name, drug_class, analysis_tier, include_primary,
                include_approved_plus_rituximab, include_contemporary_plus_rituximab_mitox,
                include_extended_historical_DMT, include_frontiers_2026_universe)]
        safe_write(mapping_audit, file.path(CFG$output_dir, "01_extraction", "DMT_mapping_audit_before_candidate_restriction.csv"))
      
        fumarate_audit <- dmt_rows[
          drug_id %in% c("DIMETHYL_FUMARATE","DIROXIMEL_FUMARATE","MONOMETHYL_FUMARATE") |
            grepl(raw_fum_pattern, SUBSTANCE_STD) |
            grepl(raw_fum_pattern, fifelse(is.na(RAW_TEXT_STD), "", RAW_TEXT_STD)),
          .(
            rows = .N,
            reports = uniqueN(PRIMARYID),
            ps_reports = uniqueN(PRIMARYID[ROLE_COD == "PS"]),
            ps_ss_reports = uniqueN(PRIMARYID[ROLE_COD %in% c("PS","SS")]),
            report_level_MS_reports = uniqueN(PRIMARYID[report_ms_indication]),
            drug_linked_MS_reports = uniqueN(PRIMARYID[drug_linked_ms_indication]),
            primary_MS_evidence_reports = uniqueN(PRIMARYID[ms_evidence_primary]),
            broad_MS_evidence_reports = uniqueN(PRIMARYID[ms_evidence_broad])
          ), by=.(SUBSTANCE_STD, drug_id, drug_name, alias, mapping_rule, ms_product_term,
                  RAW_MATCH_SOURCE, RAW_TEXT_STD)
        ]
        safe_write(fumarate_audit, file.path(CFG$output_dir, "01_extraction", "fumarate_mapping_audit.csv"))
      
        candidate_ids <- unique(dmt_rows[ROLE_COD %in% c("PS","SS") & ms_evidence_broad == TRUE, PRIMARYID])
        if (length(candidate_ids) == 0) {
          stop("No disease-restricted MS DMT candidate reports were found in DiAna ", release, ".")
        }
      
        # Candidate-level raw-name mapping check, including the three fumarates.
        dmt_candidate_qc <- dmt_rows[PRIMARYID %chin% candidate_ids & ROLE_COD %in% c("PS","SS"), .(
          reports=uniqueN(PRIMARYID),
          rows=.N,
          raw_mapped_reports=uniqueN(PRIMARYID[grepl("^raw_name_", mapping_rule)])
        ), by=.(drug_id, drug_name, drug_class)]
        setorder(dmt_candidate_qc, drug_class, drug_name)
        safe_write(dmt_candidate_qc, file.path(CFG$output_dir, "01_extraction", "DMT_candidate_reports_after_MS_restriction.csv"))
      
        drug_small <- drug[PRIMARYID %chin% candidate_ids]
        indi_small <- indi[PRIMARYID %chin% candidate_ids]
        dmt_small <- dmt_rows[PRIMARYID %chin% candidate_ids]
        rm(drug, drug_name, indi, dmt_rows, report_ms, raw_crosswalk); gc()
      
        drug_supp <- if (isTRUE(CFG$import_drug_supp)) {
          standardize_drug_supp(import_diana("DRUG_SUPP", pids=candidate_ids, optional=TRUE), release)
        } else data.table()
        if (nrow(drug_supp) > 0) {
          route_by_drug <- drug_supp[, .(
            ROUTE_SUPP=paste(sort(unique(ROUTE_SUPP[!is.na(ROUTE_SUPP) & ROUTE_SUPP != ""])), collapse="; "),
            DOSE_FORM_SUPP=paste(sort(unique(DOSE_FORM_SUPP[!is.na(DOSE_FORM_SUPP) & DOSE_FORM_SUPP != ""])), collapse="; ")
          ), by=.(PRIMARYID, DRUG_SEQ)]
          drug_small <- merge(drug_small, route_by_drug, by=c("PRIMARYID","DRUG_SEQ"), all.x=TRUE)
          drug_small[, ROUTE_STD := fifelse(
            is.na(ROUTE_STD) | ROUTE_STD == "", ROUTE_SUPP, ROUTE_STD
          )]
          drug_small[, ROUTE_SUPP := NULL]
        } else {
          drug_small[, DOSE_FORM_SUPP := NA_character_]
        }
      
        demo <- standardize_demo(import_diana("DEMO", pids=candidate_ids), release)
        reac <- standardize_reac(import_diana("REAC", pids=candidate_ids), release)
        outc <- standardize_outc(import_diana("OUTC", pids=candidate_ids, optional=TRUE), release)
        ther <- if (isTRUE(CFG$import_ther)) {
          standardize_ther(import_diana("THER", pids=candidate_ids, optional=TRUE), release)
        } else data.table()
      
        obj <- list(
          release=release, demo=demo, drug=drug_small, reac=reac, indi=indi_small,
          outc=outc, ther=ther, dmt_rows=dmt_small
        )
        saveRDS(obj, cache_file, compress=TRUE)
        diag <- data.table(
          diana_release=release,
          extraction_logic="v4.2_raw_DRUG_NAME_plus_standardized_DRUG_prefilter_INDI",
          potential_dmt_reports_before_MS=length(potential_dmt_ids),
          candidate_reports=length(candidate_ids),
          dmt_rows=nrow(dmt_small), drug_rows=nrow(drug_small),
          drug_supp_rows=nrow(drug_supp), reaction_rows=nrow(reac),
          indication_rows=nrow(indi_small), outcome_rows=nrow(outc),
          therapy_rows=nrow(ther)
        )
        safe_write(diag, file.path(CFG$output_dir, "01_extraction", paste0("diagnostic_DiAna_", release, ".csv")))
        rm(obj, demo, drug_small, drug_supp, reac, indi_small, outc, ther, dmt_small); gc()
        cache_file
      }
      

###############################################################################
# END ORIGINAL FILE: R/common/01_diana_import_helpers_25Q3_v4.R
###############################################################################
    }, envir=.GlobalEnv),
    "02_model_helpers_25Q3_v4.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/common/02_model_helpers_25Q3_v4.R
###############################################################################
      # Logistic and bias-reduced model helpers shared by stages 01E and 01F.
      
      fit_binary_model <- function(data, outcome, exposure_var, model_label, use_steroid=FALSE, interaction=FALSE) {
        d <- copy(data)
        d[, outcome_y := as.integer(get(outcome))]
        d[, exposure_x := as.integer(get(exposure_var))]
        d[, `:=`(
          age_group=factor(age_group), SEX=factor(SEX), report_period=factor(report_period),
          ms_subtype=factor(ms_subtype), reporter_group=factor(reporter_group),
          polypharmacy_group=factor(polypharmacy_group)
        )]
        n_events <- sum(d$outcome_y)
        if (n_events < CFG$minimum_total_events_reduced_model || length(unique(d$exposure_x)) < 2) return(NULL)
        full_covars <- c("age_group","SEX","report_period","ms_subtype","reporter_group","polypharmacy_group")
        reduced_covars <- c("age_group","SEX","report_period")
        covars <- if (n_events >= CFG$minimum_total_events_full_model) full_covars else reduced_covars
        chosen <- if (n_events >= CFG$minimum_total_events_full_model) "full" else "reduced"
        covars <- covars[vapply(covars, function(v) length(unique(d[[v]][!is.na(d[[v]])])) >= 2, logical(1))]
        if (use_steroid) {
          extra <- c("steroid_concomitant_C","other_immunosuppressant_C")
          extra <- extra[vapply(extra, function(v) length(unique(d[[v]][!is.na(d[[v]])])) >= 2, logical(1))]
          covars <- c(covars, extra)
        }
        exposure_term <- if (interaction && length(unique(d$steroid_concomitant_C)) >= 2)
          "exposure_x * steroid_concomitant_C" else "exposure_x"
        rhs <- paste(c(exposure_term, covars), collapse=" + ")
        f <- as.formula(paste("outcome_y ~", rhs))
        use_br <- n_events < CFG$rare_event_threshold && requireNamespace("brglm2", quietly=TRUE)
        warnings <- character(); err <- NA_character_
        fit <- withCallingHandlers(tryCatch({
          if (use_br) glm(f, family=binomial(), data=d, method=brglm2::brglmFit, type="AS_mean")
          else glm(f, family=binomial(), data=d, control=glm.control(maxit=100))
        }, error=function(e){err <<- conditionMessage(e); NULL}),
        warning=function(w){warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
        if (is.null(fit)) return(data.table(model_label=model_label, model_complexity=chosen,
                                           method=ifelse(use_br,"brglm2","glm"), term=NA_character_,
                                           estimate=NA_real_,SE=NA_real_,OR=NA_real_,OR025=NA_real_,OR975=NA_real_,
                                           p_value=NA_real_,n=nrow(d),events=n_events,error=err,warnings=paste(unique(warnings),collapse=" | ")))
        sm <- summary(fit)$coefficients
        terms_keep <- c("exposure_x", "exposure_x:steroid_concomitant_C", "steroid_concomitant_C:exposure_x")
        terms_keep <- intersect(terms_keep, rownames(sm))
        if (length(terms_keep) == 0) return(NULL)
        rbindlist(lapply(terms_keep, function(tt) {
          est <- sm[tt,1]; se <- sm[tt,2]; p <- sm[tt,4]
          data.table(model_label=model_label, model_complexity=chosen,
                     method=ifelse(use_br,"brglm2","glm"), term=tt,
                     estimate=est,SE=se,OR=exp(est),OR025=exp(est-1.96*se),OR975=exp(est+1.96*se),
                     p_value=p,n=nrow(d),events=n_events,error=err,warnings=paste(unique(warnings),collapse=" | "))
        }))
      }
      
      run_adjusted_entity_models <- function(d, scenario, entity=c("drug","class")) {
        entity <- match.arg(entity)
        idcol <- if (entity == "drug") "drug_id" else "drug_class"
        entities <- unique(d[[idcol]])
        all_ids <- unique(d$PRIMARYID)
        # One row per report required for adjusted binary comparison.
        if (uniqueN(d$PRIMARYID) != nrow(d)) {
          d <- d[single_DMT_PS_SS == TRUE]
          d <- unique(d, by="PRIMARYID")
        }
        out <- list()
        for (ent in entities) {
          dd <- copy(d)
          dd[, target_exposure := as.integer(get(idcol) == ent)]
          n_target <- sum(dd$target_exposure)
          if (n_target < CFG$minimum_target_reports_adjusted) next
          for (ep in ENDPOINTS_ANALYSIS) {
            a <- sum(dd[target_exposure==1, get(ep)]); c <- sum(dd[target_exposure==0, get(ep)])
            if (a < CFG$minimum_target_event_cases_adjusted || c < CFG$minimum_target_event_cases_adjusted) next
            m0 <- fit_binary_model(dd, ep, "target_exposure", "core_demographic_calendar", use_steroid=FALSE, interaction=FALSE)
            m1 <- fit_binary_model(dd, ep, "target_exposure", "steroid_immunosuppressant_sensitivity", use_steroid=TRUE, interaction=FALSE)
            res <- rbindlist(list(m0,m1), use.names=TRUE, fill=TRUE)
            if (isTRUE(CFG$run_steroid_interactions) && sum(dd[[ep]]) >= 100 &&
                sum(dd$steroid_concomitant_C) >= 20 && sum(dd$steroid_concomitant_C==0) >= 20) {
              mi <- fit_binary_model(dd, ep, "target_exposure", "steroid_interaction_sensitivity", use_steroid=TRUE, interaction=TRUE)
              res <- rbindlist(list(res,mi), use.names=TRUE, fill=TRUE)
            }
            if (nrow(res)>0) {
              res[, `:=`(scenario=scenario,entity_type=entity,entity=ent,endpoint=ep,
                         target_reports=n_target,target_event_cases=a,comparator_event_cases=c)]
              out[[length(out)+1]] <- res
            }
          }
        }
        ans <- rbindlist(out, use.names=TRUE, fill=TRUE)
        if (nrow(ans)>0) ans[, FDR := p.adjust(p_value, method="BH"), by=.(model_label,term)]
        ans
      }

###############################################################################
# END ORIGINAL FILE: R/common/02_model_helpers_25Q3_v4.R
###############################################################################
    }, envir=.GlobalEnv),
    "03_stage_runtime_25Q3_v4.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/common/03_stage_runtime_25Q3_v4.R
###############################################################################
      # Checkpoint, dependency, and stage execution helpers.
      
      checkpoint_dir <- file.path(CFG$output_dir, "10_logs", "checkpoints")
      dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
      
      stage_script_registry <- c(
        "01A_EXTRACT_DIANA" = "01A_EXTRACT_DIANA_25Q3.R",
        "01B_BUILD_COHORT" = "01B_BUILD_COHORT.R",
        "01C_DESCRIPTIVE_CONMEDS" = "01C_DESCRIPTIVE_AND_CONMEDS.R",
        "01D_DISPROPORTIONALITY" = "01D_DISPROPORTIONALITY.R",
        "01E_ADJUSTED_MODELS" = "01E_ADJUSTED_MODELS.R",
        "01F_SERIOUSNESS" = "01F_SERIOUSNESS.R",
        "01G_TTO_TRENDS" = "01G_TTO_AND_TRENDS.R",
        "01H_FIGURES_FINALIZE" = "01H_FIGURES_AND_FINALIZE.R"
      )
      
      stage_marker_path <- function(stage_id) {
        file.path(checkpoint_dir, paste0(stage_id, "_COMPLETE.rds"))
      }
      
      stage_failed_path <- function(stage_id) {
        file.path(checkpoint_dir, paste0(stage_id, "_FAILED.txt"))
      }
      
      stage_force_requested <- function() {
        args <- commandArgs(trailingOnly = TRUE)
        any(args == "--force") || identical(Sys.getenv("MS_FAERS_FORCE_STAGE", unset = "0"), "1")
      }
      
      file_md5_safe <- function(paths) {
        paths <- unique(normalizePath(paths[file.exists(paths)], winslash = "/", mustWork = FALSE))
        if (length(paths) == 0L) return(character())
        unname(tools::md5sum(paths))
      }
      
      stage_code_fingerprint <- function(script_path) {
        common_files <- list.files(file.path(PROJECT_ROOT, "R", "common"), pattern = "\\.R$", full.names = TRUE)
        tracked <- c(script_path, file.path(PROJECT_ROOT, "config", "project_config.R"), common_files)
        hashes <- file_md5_safe(tracked)
        paste(hashes, collapse = "|")
      }
      
      read_stage_marker <- function(stage_id) {
        p <- stage_marker_path(stage_id)
        if (!file.exists(p)) return(NULL)
        tryCatch(readRDS(p), error = function(e) NULL)
      }
      
      marker_time_numeric <- function(marker) {
        if (is.null(marker) || is.null(marker$completed_at)) return(NA_real_)
        suppressWarnings(as.numeric(as.POSIXct(marker$completed_at, tz = "UTC")))
      }
      
      stage_marker_chain_current <- function(stage_id, visited = character()) {
        if (stage_id %in% visited) return(FALSE)
        marker <- read_stage_marker(stage_id)
        if (is.null(marker)) return(FALSE)
      
        script_name <- unname(stage_script_registry[stage_id])
        if (length(script_name) != 1L || is.na(script_name)) return(FALSE)
        script_path <- file.path(PROJECT_ROOT, script_name)
        if (!file.exists(script_path)) return(FALSE)
        if (!identical(marker$code_fingerprint, stage_code_fingerprint(script_path))) return(FALSE)
      
        expected <- marker$expected_outputs
        if (!is.null(expected) && length(expected) > 0L && any(!file.exists(expected))) return(FALSE)
      
        dependencies <- marker$dependencies
        if (is.null(dependencies) || length(dependencies) == 0L) return(TRUE)
        this_time <- marker_time_numeric(marker)
        if (!is.finite(this_time)) return(FALSE)
        for (dep in dependencies) {
          dep_marker <- read_stage_marker(dep)
          dep_time <- marker_time_numeric(dep_marker)
          if (!is.finite(dep_time) || dep_time > this_time) return(FALSE)
          if (!stage_marker_chain_current(dep, c(visited, stage_id))) return(FALSE)
        }
        TRUE
      }
      
      assert_stage_dependencies <- function(dependencies) {
        if (length(dependencies) == 0L) return(invisible(TRUE))
        missing <- dependencies[!vapply(dependencies, function(x) file.exists(stage_marker_path(x)), logical(1))]
        if (length(missing) > 0L) {
          stop("Required earlier stage(s) are incomplete: ", paste(missing, collapse = ", "),
               ". Run the missing stage scripts first.")
        }
        stale <- dependencies[!vapply(dependencies, stage_marker_chain_current, logical(1))]
        if (length(stale) > 0L) {
          stop("Required earlier stage(s) are stale relative to their code, outputs, or upstream dependencies: ",
               paste(stale, collapse = ", "), ". Rerun those stages before continuing.")
        }
        invisible(TRUE)
      }
      
      assert_required_files <- function(paths) {
        paths <- unique(paths)
        missing <- paths[!file.exists(paths)]
        if (length(missing) > 0L) {
          stop("Required checkpoint/input file(s) are missing:\n", paste0("  - ", missing, collapse = "\n"))
        }
        invisible(TRUE)
      }
      
      stage_is_current <- function(stage_id, script_path, dependencies = character(), expected_outputs = character()) {
        marker <- read_stage_marker(stage_id)
        if (is.null(marker)) return(FALSE)
        if (!identical(marker$code_fingerprint, stage_code_fingerprint(script_path))) return(FALSE)
        if (length(expected_outputs) > 0L && any(!file.exists(expected_outputs))) return(FALSE)
        if (!stage_marker_chain_current(stage_id)) return(FALSE)
        TRUE
      }
      
      run_checkpointed_stage <- function(stage_id, script_path, dependencies = character(),
                                         required_files = character(), expected_outputs = character(), fun) {
        assert_stage_dependencies(dependencies)
        assert_required_files(required_files)
      
        force <- stage_force_requested()
        if (!force && stage_is_current(stage_id, script_path, dependencies, expected_outputs)) {
          log_msg("Skipping completed current stage ", stage_id,
                  ". Use --force to rerun it.")
          return(invisible(read_stage_marker(stage_id)))
        }
      
        started <- Sys.time()
        log_msg("Starting checkpointed stage ", stage_id)
        failed_file <- stage_failed_path(stage_id)
        if (file.exists(failed_file)) unlink(failed_file)
      
        result <- tryCatch(
          fun(),
          error = function(e) {
            msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ",
                          stage_id, " failed: ", conditionMessage(e))
            writeLines(msg, failed_file)
            log_msg(stage_id, " failed: ", conditionMessage(e))
            stop(e)
          }
        )
      
        assert_required_files(expected_outputs)
      
        marker <- list(
          stage_id = stage_id,
          started_at = format(started, tz = "UTC", usetz = TRUE),
          completed_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
          elapsed_minutes = as.numeric(difftime(Sys.time(), started, units = "mins")),
          diana_release = CFG$diana_release,
          code_fingerprint = stage_code_fingerprint(script_path),
          dependencies = dependencies,
          expected_outputs = expected_outputs,
          details = result
        )
        tmp <- paste0(stage_marker_path(stage_id), ".tmp")
        saveRDS(marker, tmp)
        if (file.exists(stage_marker_path(stage_id))) unlink(stage_marker_path(stage_id))
        if (!file.rename(tmp, stage_marker_path(stage_id))) {
          stop("Could not atomically write checkpoint marker for ", stage_id)
        }
        log_msg("Completed checkpointed stage ", stage_id,
                " in ", sprintf("%.2f", marker$elapsed_minutes), " minutes")
        invisible(marker)
      }

###############################################################################
# END ORIGINAL FILE: R/common/03_stage_runtime_25Q3_v4.R
###############################################################################
    }, envir=.GlobalEnv),
    "04_scenario_helpers_25Q3_v4.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/common/04_scenario_helpers_25Q3_v4.R
###############################################################################
      # Cohort-loading and analysis-scenario helpers.
      
      analysis_cohort_path <- function() {
        file.path(CFG$output_dir, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.rds")
      }
      
      analysis_auxiliary_path <- function() {
        file.path(CFG$output_dir, "02_cohort", "MS_FAERS_analysis_auxiliary_objects.rds")
      }
      
      load_analysis_cohort <- function() {
        p <- analysis_cohort_path()
        if (!file.exists(p)) stop("Analysis cohort is missing. Run 01B_BUILD_COHORT.R first: ", p)
        x <- readRDS(p)
        setDT(x)
        x
      }
      
      get_endpoints_analysis <- function(cohort = NULL) {
        eps <- unique(c(ENDPOINTS, "serious_opportunistic_excluding_PML"))
        if (!is.null(cohort)) {
          missing <- setdiff(eps, names(cohort))
          if (length(missing) > 0L) stop("Cohort lacks endpoint column(s): ", paste(missing, collapse = ", "))
        }
        eps
      }
      
      build_analysis_scenarios <- function(cohort, write_summary = FALSE) {
        scenario_definitions <- list(
          PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS = function(d) d[
            ROLE_COD == "PS" & single_DMT_PS_SS & ms_evidence_primary & include_primary &
              report_year >= CFG$primary_start_year
          ],
          SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad & include_primary &
              report_year >= CFG$primary_start_year
          ],
          SENS_PS_SS_SINGLE_CONTEMPORARY_FULL = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad & include_primary
          ],
          SENS_PS_SS_SINGLE_APPROVED_PLUS_RITUXIMAB_FULL = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad &
              include_approved_plus_rituximab
          ],
          SENS_PS_SS_SINGLE_CONTEMPORARY_PLUS_RITUXIMAB_MITOX_FULL = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad &
              include_contemporary_plus_rituximab_mitox
          ],
          SENS_PS_SS_SINGLE_EXTENDED_HISTORICAL_DMT_FULL = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad &
              include_extended_historical_DMT
          ],
          SENS_PS_SS_SINGLE_FRONTIERS_2026_UNIVERSE_FULL = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad &
              include_frontiers_2026_universe
          ],
          EXPLORATORY_PS_SS_SINGLE_ALL_MAPPED = function(d) d[
            ROLE_COD %in% c("PS", "SS") & single_DMT_PS_SS & ms_evidence_broad
          ],
          EXPLORATORY_PS_SS_ALL_DMT_MULTIPLE_ALLOWED = function(d) d[
            ROLE_COD %in% c("PS", "SS") & ms_evidence_broad
          ]
        )
      
        scenarios <- lapply(scenario_definitions, function(f) unique(f(cohort), by = c("PRIMARYID", "drug_id")))
        if (isTRUE(write_summary)) {
          scenario_summary <- rbindlist(lapply(names(scenarios), function(nm) {
            d <- scenarios[[nm]]
            yrs <- d$report_year[is.finite(d$report_year)]
            data.table(
              scenario = nm,
              report_DMT_rows = nrow(d),
              unique_reports = uniqueN(d$PRIMARYID),
              n_drugs = uniqueN(d$drug_id),
              n_classes = uniqueN(d$drug_class),
              first_year = if (length(yrs)) min(yrs) else NA_integer_,
              last_year = if (length(yrs)) max(yrs) else NA_integer_
            )
          }), use.names = TRUE, fill = TRUE)
          safe_write(scenario_summary, file.path(CFG$output_dir, "02_cohort", "analysis_scenario_summary.csv"))
        }
        scenarios
      }

###############################################################################
# END ORIGINAL FILE: R/common/04_scenario_helpers_25Q3_v4.R
###############################################################################
    }, envir=.GlobalEnv),
    "check_prerequisites.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/setup/check_prerequisites.R
###############################################################################
      # Prerequisite checker for the MS FAERS immune-deficiency DiAna 25Q3 project.
      cat("MS FAERS immune-deficiency project check — DiAna 25Q3\n\n")
      
      project_root <- Sys.getenv("MS_FAERS_PROJECT_ROOT", unset = getwd())
      project_root <- normalizePath(project_root, winslash = "/", mustWork = FALSE)
      release <- "25Q3"
      
      required <- c("data.table", "stringr", "ggplot2")
      optional <- c("brglm2", "sandwich", "lmtest", "scales", "patchwork")
      req_ok <- vapply(required, requireNamespace, logical(1), quietly = TRUE)
      opt_ok <- vapply(optional, requireNamespace, logical(1), quietly = TRUE)
      
      diana_ok <- requireNamespace("DiAna", quietly = TRUE)
      diana_version <- if (diana_ok) as.character(utils::packageVersion("DiAna")) else NA_character_
      diana_supports_25q4 <- if (diana_ok) {
        grepl("25Q3", paste(deparse(body(DiAna::setup_DiAna)), collapse = "\n"), fixed = TRUE)
      } else FALSE
      
      required_diana_files <- c("DRUG.rds", "DRUG_NAME.rds", "INDI.rds", "DEMO.rds", "REAC.rds")
      optional_diana_files <- c("OUTC.rds", "THER.rds", "DRUG_SUPP.rds")
      release_dir <- file.path(project_root, "data", release)
      required_diana_ok <- file.exists(file.path(release_dir, required_diana_files))
      optional_diana_ok <- file.exists(file.path(release_dir, optional_diana_files))
      
      endpoint_file <- file.path(project_root, "data", "endpoint_dictionary", "AE_group_dictionary_MedDRA29_for_models.csv")
      meddra_dir <- file.path(project_root, "data", "MedDRA")
      meddra_files <- if (dir.exists(meddra_dir)) list.files(meddra_dir, recursive = TRUE, full.names = TRUE, include.dirs = FALSE) else character()
      meddra_base <- tolower(basename(meddra_files))
      pt_files <- meddra_files[meddra_base == "pt.asc"]
      hierarchy_files <- meddra_files[meddra_base == "mdhier.asc"]
      shared_meddra_dirs <- intersect(
        normalizePath(dirname(pt_files), winslash = "/", mustWork = FALSE),
        normalizePath(dirname(hierarchy_files), winslash = "/", mustWork = FALSE)
      )
      meddra_ok <- length(shared_meddra_dirs) > 0L
      endpoint_ok <- file.exists(endpoint_file)
      
      print_group <- function(title, items, ok) {
        cat(title, "\n", sep = "")
        for (i in seq_along(items)) cat(if (ok[i]) "  [OK] " else "  [MISSING] ", items[i], "\n", sep = "")
        cat("\n")
      }
      
      print_group("Required R packages:", required, req_ok)
      print_group("Optional R packages:", optional, opt_ok)
      cat("FAERS import package:\n")
      if (diana_ok) {
        cat("  [OK] DiAna installed; version ", diana_version, "\n", sep = "")
        cat(if (diana_supports_25q4) "  [OK] " else "  [MISSING] ", "installed DiAna recognizes 25Q3\n\n", sep = "")
      } else cat("  [MISSING] DiAna\n\n")
      
      print_group(paste0("Required cumulative DiAna ", release, " files in data/", release, "/:"), required_diana_files, required_diana_ok)
      print_group(paste0("Optional DiAna ", release, " files used for expanded analyses:"), optional_diana_files, optional_diana_ok)
      
      cat("Endpoint resource:\n")
      if (endpoint_ok) {
        cat("  [OK] Processed endpoint dictionary found:\n      ", endpoint_file, "\n", sep = "")
      } else if (meddra_ok) {
        cat("  [OK] Licensed MedDRA pt.asc and mdhier.asc found in:\n      ", shared_meddra_dirs[1L], "\n", sep = "")
      } else {
        cat("  [MISSING] Provide either the processed endpoint dictionary or licensed MedDRA 29.0 pt.asc and mdhier.asc.\n")
      }
      cat("\n")
      
      stage_scripts <- c(
        "01A_EXTRACT_DIANA_25Q3.R", "01B_BUILD_COHORT.R",
        "01C_DESCRIPTIVE_AND_CONMEDS.R", "01D_DISPROPORTIONALITY.R",
        "01E_ADJUSTED_MODELS.R", "01F_SERIOUSNESS.R",
        "01G_TTO_AND_TRENDS.R", "01H_FIGURES_AND_FINALIZE.R"
      )
      missing_stage_scripts <- stage_scripts[!file.exists(file.path(project_root, stage_scripts))]
      if (length(missing_stage_scripts) > 0L) stop("Missing checkpointed stage script(s): ", paste(missing_stage_scripts, collapse = ", "))
      message("Checkpointed stage scripts: OK (", length(stage_scripts), " stages)")
      
      all_core <- all(req_ok) && diana_ok && diana_supports_25q4 && all(required_diana_ok) && (endpoint_ok || meddra_ok)
      if (all_core) {
        cat("\nCore prerequisites are complete.\n")
        cat("Recommended first run: source('00_PREFLIGHT_DMT_RAWNAME_QC.R')\nThen: source('00_RUN_DMT_MAPPING_QC.R')\n")
        cat("Then: Rscript 01_RUN_ANALYSIS.R --from=01C\n")
        if (!all(optional_diana_ok)) cat("Some optional DiAna tables are absent; route-aware steroid, seriousness, or TTO outputs may be reduced.\n")
      } else {
        cat("\nThe project is not ready to run.\n")
        if (!diana_supports_25q4 || !all(required_diana_ok)) cat("Run source('00_SETUP_DIANA_25Q3.R') from the project root.\n")
        cat("See README.md for installation and file-placement instructions.\n")
      }

###############################################################################
# END ORIGINAL FILE: R/setup/check_prerequisites.R
###############################################################################
    }, envir=.GlobalEnv),
    "JADER_REUSABLE_PIPELINE_v1.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: R/jader/JADER_REUSABLE_PIPELINE_v1.R
###############################################################################
      # ==============================================================================
      # JADER REUSABLE PHARMACOVIGILANCE PIPELINE
      # Version: 1.0
      # Target source: PMDA JADER cumulative CSV release (tested against 202608 schema)
      # Intended use: reusable drug-event disproportionality, stratified analyses,
      #               outcome summaries, time-to-onset, and FAERS-JADER replication.
      #
      # IMPORTANT DESIGN PRINCIPLES
      #   1) The raw PMDA ZIP is treated as immutable.
      #   2) JADER is imported from CP932 / Shift-JIS to UTF-8.
      #   3) All raw dates remain character strings.
      #   4) Exact dates are derived only when day precision is available.
      #   5) Report-level analyses deduplicate exposure and event flags by case.
      #   6) The primary JADER exposure role defaults to "被疑薬" (suspected drug).
      #   7) MedDRA/J terms are NOT machine translated. Optional code-based mapping
      #      to English MedDRA can be supplied through a validated dictionary.
      #
      # Tested raw table schema:
      #   DEMO: 識別番号, 報告回数, 性別, 年齢, 体重, 身長, 報告年度・四半期,
      #         状況, 報告の種類, 報告者の資格, E2B
      #   DRUG: 識別番号, 報告回数, 医薬品連番, 医薬品の関与, 医薬品（一般名）,
      #         医薬品（販売名）, 経路, 投与開始日, 投与終了日, 投与量,
      #         投与単位, 分割投与回数, 使用理由, 医薬品の処置,
      #         再投与による再発の有無, リスク区分等
      #   REAC: 識別番号, 報告回数, 有害事象連番, 有害事象, 転帰,
      #         有害事象の発現日
      #   HIST: 識別番号, 報告回数, 原疾患等連番, 原疾患等
      #
      # ==============================================================================
      
      # ----------------------------- USER CONFIG -------------------------------------
      
      CONFIG <- list(
        # Point this to either:
        #   (A) the PMDA ZIP file, e.g. "data/JADER_202608/raw/pmdacasereport202608.zip"
        #   (B) a directory containing demo*.csv, drug*.csv, reac*.csv, hist*.csv
        jader_source = file.path("data", "JADER_202608", "raw", "pmdacasereport202608.zip"),
      
        # Project/output directory. The raw ZIP itself is never modified.
        project_dir = file.path("data", "JADER_202608"),
      
        # Label only; change for future releases.
        release = "202608",
      
        # Primary exposure definition.
        suspected_role_jp = "被疑薬",
      
        # Default universe. For primary signal detection, spontaneous-only is often
        # useful as a sensitivity analysis; FALSE keeps all JADER reports.
        default_spontaneous_only = FALSE,
      
        # Optional validated MedDRA/J -> English MedDRA mapping CSV.
        # Expected columns are described in write_dictionary_templates().
        meddra_mapping_csv = NA_character_,
      
        # Save cleaned component tables as uncompressed RDS for fast re-use.
        # This uses substantial disk space but avoids re-reading CP932 CSVs.
        save_clean_rds = TRUE,
      
        # Automatically install missing CRAN packages.
        auto_install_packages = TRUE,
      
        # TTO defaults.
        tto_min_days = 0,
        tto_max_days = 3650
      )
      
      # ----------------------------- DEPENDENCIES ------------------------------------
      
      .required_packages <- c("data.table", "readr", "stringi")
      .optional_packages <- c("MASS")
      
      ensure_packages <- function(pkgs, auto_install = TRUE) {
        missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
        if (length(missing) > 0L) {
          if (!isTRUE(auto_install)) {
            stop("Missing required package(s): ", paste(missing, collapse = ", "))
          }
          install.packages(missing, repos = "https://cloud.r-project.org")
        }
        invisible(TRUE)
      }
      
      ensure_packages(.required_packages, CONFIG$auto_install_packages)
      
      suppressPackageStartupMessages({
        library(data.table)
        library(readr)
        library(stringi)
      })
      
      # ----------------------------- UTILITIES ---------------------------------------
      
      `%||%` <- function(x, y) {
        if (is.null(x) || length(x) == 0L || all(is.na(x))) y else x
      }
      
      log_msg <- function(...) {
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
      }
      
      ensure_dir <- function(x) {
        if (!dir.exists(x)) dir.create(x, recursive = TRUE, showWarnings = FALSE)
        normalizePath(x, winslash = "/", mustWork = FALSE)
      }
      
      normalize_text <- function(x) {
        x <- as.character(x)
        x[is.na(x)] <- ""
        x <- stringi::stri_trans_nfkc(x)
        x <- trimws(x)
        x
      }
      
      make_case_key <- function(report_id, report_version) {
        id <- normalize_text(report_id)
        v <- normalize_text(report_version)
        vn <- suppressWarnings(as.integer(v))
        v_std <- ifelse(!is.na(vn), sprintf("%02d", vn), v)
        paste0(id, "|", v_std)
      }
      
      safe_numeric <- function(x) suppressWarnings(as.numeric(gsub(",", "", x, fixed = TRUE)))
      
      # ----------------------------- SOURCE DISCOVERY --------------------------------
      
      extract_jader_if_needed <- function(source, project_dir) {
        if (!file.exists(source) && !dir.exists(source)) {
          stop("JADER source not found: ", source)
        }
      
        if (dir.exists(source)) {
          return(normalizePath(source, winslash = "/", mustWork = TRUE))
        }
      
        if (!grepl("\\.zip$", source, ignore.case = TRUE)) {
          stop("jader_source must be a directory or a .zip file.")
        }
      
        raw_dir <- file.path(project_dir, "raw_extracted")
        ensure_dir(raw_dir)
      
        needed <- c("demo", "drug", "reac", "hist")
        current <- list.files(raw_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
        stems <- tolower(basename(current))
      
        if (!all(vapply(needed, function(z) any(startsWith(stems, z)), logical(1)))) {
          log_msg("Extracting PMDA ZIP into:", raw_dir)
          unzip(source, exdir = raw_dir)
        } else {
          log_msg("Using previously extracted JADER CSV files.")
        }
      
        raw_dir
      }
      
      discover_jader_files <- function(raw_dir) {
        files <- list.files(raw_dir, pattern = "\\.csv$", full.names = TRUE, ignore.case = TRUE)
      
        pick_one <- function(prefix) {
          z <- files[grepl(paste0("^", prefix, ".*\\.csv$"),
                           basename(files), ignore.case = TRUE)]
          if (length(z) != 1L) {
            stop("Expected exactly one ", prefix, "*.csv file; found ", length(z),
                 ". Files: ", paste(basename(z), collapse = ", "))
          }
          z
        }
      
        list(
          demo = pick_one("demo"),
          drug = pick_one("drug"),
          reac = pick_one("reac"),
          hist = pick_one("hist")
        )
      }
      
      # ----------------------------- CP932 IMPORT -------------------------------------
      
      read_jader_csv <- function(path, col_select = NULL, n_max = Inf) {
        log_msg("Reading", basename(path), "as CP932/Shift-JIS ...")
      
        args <- list(
          file = path,
          locale = readr::locale(encoding = "CP932"),
          col_types = readr::cols(.default = readr::col_character()),
          name_repair = "minimal",
          progress = interactive(),
          show_col_types = FALSE,
          n_max = n_max
        )
        if (!is.null(col_select)) args$col_select <- col_select
      
        x <- do.call(readr::read_csv, args)
        setDT(x)
        x[]
      }
      
      rename_exact <- function(DT, mapping) {
        old <- names(mapping)
        new <- unname(mapping)
        missing <- setdiff(old, names(DT))
        if (length(missing)) {
          stop("Required JADER column(s) missing: ", paste(missing, collapse = ", "))
        }
        setnames(DT, old = old, new = new)
        DT
      }
      
      # ----------------------------- DATE HANDLING ------------------------------------
      
      # JADER may contain YYYY, YYYYMM, YYYYMMDD, or YYYYMMDDhhmm-like values.
      # We retain raw strings and only create exact Date values when >= 8 digits exist.
      
      jader_date_digits <- function(x) gsub("[^0-9]", "", normalize_text(x))
      
      jader_date_precision <- function(x) {
        d <- jader_date_digits(x)
        n <- nchar(d)
        fifelse(n >= 8L, "day",
          fifelse(n == 6L, "month",
            fifelse(n == 4L, "year",
              fifelse(n == 0L, "missing", "other"))))
      }
      
      parse_jader_exact_date <- function(x) {
        d <- jader_date_digits(x)
        out <- rep(as.Date(NA), length(d))
        ok <- nchar(d) >= 8L
        if (any(ok)) {
          out[ok] <- suppressWarnings(as.Date(substr(d[ok], 1L, 8L), format = "%Y%m%d"))
        }
        out
      }
      
      # ----------------------------- DEMOGRAPHICS -------------------------------------
      
      parse_age_group <- function(x) {
        x <- normalize_text(x)
      
        out <- rep(NA_character_, length(x))
        out[x == "胎児"] <- "fetal"
        out[x == "新生児"] <- "neonate"
        out[x %chin% c("乳幼児", "小児")] <- "pediatric_unspecified"
        out[x == "青少年"] <- "adolescent_unspecified"
        out[x == "成人"] <- "adult_unspecified"
        out[x == "高齢者"] <- "elderly_unspecified"
        out[x %chin% c("", "不明")] <- NA_character_
      
        decade <- grepl("^[0-9]+歳代$", x)
        out[decade] <- paste0(sub("歳代$", "", x[decade]), "s")
      
        lt10 <- x == "10歳未満"
        out[lt10] <- "0-9"
      
        out
      }
      
      age_midpoint <- function(x) {
        x <- normalize_text(x)
        out <- rep(NA_real_, length(x))
      
        decade <- grepl("^[0-9]+歳代$", x)
        if (any(decade)) {
          lo <- as.numeric(sub("歳代$", "", x[decade]))
          out[decade] <- lo + 5
        }
      
        out[x == "10歳未満"] <- 5
        out[x == "新生児"] <- 0
        out
      }
      
      sex_std <- function(x) {
        x <- normalize_text(x)
        fifelse(x == "男性", "Male",
          fifelse(x == "女性", "Female", NA_character_))
      }
      
      extract_report_year <- function(x) {
        x <- normalize_text(x)
        suppressWarnings(as.integer(substr(x, 1L, 4L)))
      }
      
      is_hcp_reporter <- function(x) {
        x <- normalize_text(x)
        grepl("医師|薬剤師|医療関係者", x)
      }
      
      is_consumer_reporter <- function(x) {
        x <- normalize_text(x)
        grepl("消費者等", x)
      }
      
      # ----------------------------- STANDARDIZATION ----------------------------------
      
      standardize_demo <- function(DT) {
        DT <- copy(DT)
        rename_exact(DT, c(
          "識別番号" = "report_id",
          "報告回数" = "report_version",
          "性別" = "sex_jp",
          "年齢" = "age_jp",
          "体重" = "weight_raw",
          "身長" = "height_raw",
          "報告年度・四半期" = "report_quarter_jp",
          "状況" = "status_jp",
          "報告の種類" = "report_type_jp",
          "報告者の資格" = "reporter_qualification_jp",
          "E2B" = "e2b"
        ))
      
        DT[, case_key := make_case_key(report_id, report_version)]
        DT[, sex := sex_std(sex_jp)]
        DT[, age_group := parse_age_group(age_jp)]
        DT[, age_midpoint := age_midpoint(age_jp)]
        DT[, report_year := extract_report_year(report_quarter_jp)]
        DT[, spontaneous := normalize_text(report_type_jp) == "自発報告"]
        DT[, reporter_hcp := is_hcp_reporter(reporter_qualification_jp)]
        DT[, reporter_consumer := is_consumer_reporter(reporter_qualification_jp)]
      
        setkey(DT, case_key)
        DT[]
      }
      
      standardize_drug <- function(DT, suspected_role_jp = CONFIG$suspected_role_jp) {
        DT <- copy(DT)
        rename_exact(DT, c(
          "識別番号" = "report_id",
          "報告回数" = "report_version",
          "医薬品連番" = "drug_seq",
          "医薬品の関与" = "drug_role_jp",
          "医薬品（一般名）" = "drug_generic_jp",
          "医薬品（販売名）" = "drug_trade_jp",
          "経路" = "route_jp",
          "投与開始日" = "drug_start_raw",
          "投与終了日" = "drug_end_raw",
          "投与量" = "dose_raw",
          "投与単位" = "dose_unit_jp",
          "分割投与回数" = "dose_divisions_raw",
          "使用理由" = "indication_jp",
          "医薬品の処置" = "drug_action_jp",
          "再投与による再発の有無" = "rechallenge_raw",
          "リスク区分等" = "risk_category_jp"
        ))
      
        DT[, case_key := make_case_key(report_id, report_version)]
        for (j in c("drug_role_jp", "drug_generic_jp", "drug_trade_jp",
                    "route_jp", "indication_jp", "drug_action_jp",
                    "rechallenge_raw", "risk_category_jp")) {
          set(DT, j = j, value = normalize_text(DT[[j]]))
        }
      
        DT[, suspected := drug_role_jp == suspected_role_jp]
        DT[, drug_start_precision := jader_date_precision(drug_start_raw)]
        DT[, drug_end_precision := jader_date_precision(drug_end_raw)]
        DT[, drug_start_date := parse_jader_exact_date(drug_start_raw)]
        DT[, drug_end_date := parse_jader_exact_date(drug_end_raw)]
        DT[, dose_numeric := safe_numeric(dose_raw)]
        DT[, dose_divisions_numeric := safe_numeric(dose_divisions_raw)]
      
        setkey(DT, case_key)
        DT[]
      }
      
      standardize_reac <- function(DT) {
        DT <- copy(DT)
        rename_exact(DT, c(
          "識別番号" = "report_id",
          "報告回数" = "report_version",
          "有害事象連番" = "ae_seq",
          "有害事象" = "ae_pt_jp",
          "転帰" = "outcome_jp",
          "有害事象の発現日" = "ae_onset_raw"
        ))
      
        DT[, case_key := make_case_key(report_id, report_version)]
        DT[, ae_pt_jp := normalize_text(ae_pt_jp)]
        DT[, outcome_jp := normalize_text(outcome_jp)]
        DT[, ae_onset_precision := jader_date_precision(ae_onset_raw)]
        DT[, ae_onset_date := parse_jader_exact_date(ae_onset_raw)]
      
        outcome_map <- c(
          "回復" = "Recovered",
          "軽快" = "Recovering",
          "未回復" = "Not recovered",
          "後遺症あり" = "Sequelae",
          "死亡" = "Death",
          "不明" = "Unknown",
          "" = NA_character_
        )
        DT[, outcome := unname(outcome_map[outcome_jp])]
        setkey(DT, case_key)
        DT[]
      }
      
      standardize_hist <- function(DT) {
        DT <- copy(DT)
        rename_exact(DT, c(
          "識別番号" = "report_id",
          "報告回数" = "report_version",
          "原疾患等連番" = "history_seq",
          "原疾患等" = "history_pt_jp"
        ))
      
        DT[, case_key := make_case_key(report_id, report_version)]
        DT[, history_pt_jp := normalize_text(history_pt_jp)]
        setkey(DT, case_key)
        DT[]
      }
      
      # ----------------------------- MEDDRA MAPPING -----------------------------------
      
      # Recommended mapping CSV columns:
      #   pt_jp, pt_code, pt_en, soc_code, soc_en
      # pt_jp must contain the official MedDRA/J Preferred Term exactly.
      # Never populate this mapping using machine translation.
      
      load_meddra_mapping <- function(path) {
        if (is.na(path) || !nzchar(path)) return(NULL)
        if (!file.exists(path)) stop("MedDRA mapping file not found: ", path)
      
        M <- fread(path, encoding = "UTF-8")
        need <- c("pt_jp", "pt_code", "pt_en")
        miss <- setdiff(need, names(M))
        if (length(miss)) {
          stop("MedDRA mapping CSV is missing: ", paste(miss, collapse = ", "))
        }
      
        M[, pt_jp := normalize_text(pt_jp)]
        M[, pt_code := as.character(pt_code)]
        setkey(M, pt_jp)
        unique(M, by = "pt_jp")
      }
      
      attach_meddra <- function(jader, mapping) {
        if (is.null(mapping)) {
          log_msg("No bilingual MedDRA mapping supplied; Japanese PTs remain authoritative.")
          return(jader)
        }
      
        log_msg("Attaching MedDRA mapping to REAC, DRUG indications, and HIST.")
      
        # Reaction PT
        M1 <- copy(mapping)
        setnames(M1,
                 intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M1)),
                 paste0("ae_", intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M1))))
        setkey(M1, pt_jp)
        jader$reac <- M1[jader$reac, on = c(pt_jp = "ae_pt_jp")]
        setnames(jader$reac, "pt_jp", "ae_pt_jp")
        setkey(jader$reac, case_key)
      
        # Indication PT
        M2 <- copy(mapping)
        setnames(M2,
                 intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M2)),
                 paste0("indication_", intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M2))))
        setkey(M2, pt_jp)
        jader$drug <- M2[jader$drug, on = c(pt_jp = "indication_jp")]
        setnames(jader$drug, "pt_jp", "indication_jp")
        setkey(jader$drug, case_key)
      
        # History PT
        M3 <- copy(mapping)
        setnames(M3,
                 intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M3)),
                 paste0("history_", intersect(c("pt_code", "pt_en", "soc_code", "soc_en"), names(M3))))
        setkey(M3, pt_jp)
        jader$hist <- M3[jader$hist, on = c(pt_jp = "history_pt_jp")]
        setnames(jader$hist, "pt_jp", "history_pt_jp")
        setkey(jader$hist, case_key)
      
        jader
      }
      
      # ----------------------------- QC ------------------------------------------------
      
      jader_qc <- function(jader) {
        demo <- jader$demo
        drug <- jader$drug
        reac <- jader$reac
        hist <- jader$hist
      
        data.table(
          metric = c(
            "DEMO rows", "Unique cases",
            "DRUG rows", "Suspected-drug rows", "Unique suspected-drug cases",
            "REAC rows", "Unique reaction cases", "Death reaction rows",
            "HIST rows", "Unique history cases",
            "DEMO duplicated case keys",
            "DRUG orphan case keys", "REAC orphan case keys", "HIST orphan case keys"
          ),
          value = c(
            nrow(demo), uniqueN(demo$case_key),
            nrow(drug), sum(drug$suspected, na.rm = TRUE), uniqueN(drug[suspected == TRUE, case_key]),
            nrow(reac), uniqueN(reac$case_key), sum(reac$outcome_jp == "死亡", na.rm = TRUE),
            nrow(hist), uniqueN(hist$case_key),
            sum(duplicated(demo$case_key)),
            uniqueN(setdiff(drug$case_key, demo$case_key)),
            uniqueN(setdiff(reac$case_key, demo$case_key)),
            uniqueN(setdiff(hist$case_key, demo$case_key))
          )
        )
      }
      
      write_qc_outputs <- function(jader, out_dir) {
        qc_dir <- ensure_dir(file.path(out_dir, "qc"))
      
        fwrite(jader_qc(jader), file.path(qc_dir, "00_jader_qc_summary.csv"), bom = TRUE)
      
        fwrite(jader$demo[, .N, by = .(sex_jp)][order(-N)],
               file.path(qc_dir, "01_sex_distribution.csv"), bom = TRUE)
        fwrite(jader$demo[, .N, by = .(age_jp)][order(-N)],
               file.path(qc_dir, "02_age_distribution.csv"), bom = TRUE)
        fwrite(jader$demo[, .N, by = .(report_type_jp)][order(-N)],
               file.path(qc_dir, "03_report_type_distribution.csv"), bom = TRUE)
        fwrite(jader$demo[, .N, by = .(reporter_qualification_jp)][order(-N)],
               file.path(qc_dir, "04_reporter_distribution.csv"), bom = TRUE)
        fwrite(jader$drug[, .N, by = .(drug_role_jp)][order(-N)],
               file.path(qc_dir, "05_drug_role_distribution.csv"), bom = TRUE)
        fwrite(jader$reac[, .N, by = .(outcome_jp)][order(-N)],
               file.path(qc_dir, "06_reaction_outcome_distribution.csv"), bom = TRUE)
      
        if ("ae_pt_code" %in% names(jader$reac)) {
          coverage <- data.table(
            table = c("REAC", "DRUG indications", "HIST"),
            n = c(nrow(jader$reac), nrow(jader$drug), nrow(jader$hist)),
            mapped = c(
              sum(!is.na(jader$reac$ae_pt_code) & jader$reac$ae_pt_code != ""),
              sum(!is.na(jader$drug$indication_pt_code) & jader$drug$indication_pt_code != ""),
              sum(!is.na(jader$hist$history_pt_code) & jader$hist$history_pt_code != "")
            )
          )
          coverage[, mapped_pct := 100 * mapped / n]
          fwrite(coverage, file.path(qc_dir, "07_meddra_mapping_coverage.csv"), bom = TRUE)
        }
      
        invisible(qc_dir)
      }
      
      # ----------------------------- UNIVERSE BUILDING --------------------------------
      
      make_universe <- function(jader,
                                spontaneous_only = CONFIG$default_spontaneous_only,
                                completed_only = FALSE,
                                years = NULL,
                                sexes = NULL,
                                hcp_only = FALSE,
                                consumer_only = FALSE) {
        D <- jader$demo
      
        keep <- rep(TRUE, nrow(D))
      
        if (isTRUE(spontaneous_only)) keep <- keep & D$spontaneous
        if (isTRUE(completed_only)) keep <- keep & normalize_text(D$status_jp) == "調査完了"
        if (!is.null(years)) keep <- keep & D$report_year %in% years
        if (!is.null(sexes)) keep <- keep & D$sex %in% sexes
        if (isTRUE(hcp_only)) keep <- keep & D$reporter_hcp
        if (isTRUE(consumer_only)) keep <- keep & D$reporter_consumer
      
        unique(D$case_key[keep])
      }
      
      # ----------------------------- EXACT TERM MATCHING -------------------------------
      
      # Exact matching is the reproducible default. Regex matching is supported only
      # when explicitly requested.
      
      match_rows <- function(DT, field, terms, regex = FALSE, ignore_case = TRUE) {
        stopifnot(field %in% names(DT))
        terms <- normalize_text(terms)
        x <- normalize_text(DT[[field]])
      
        if (!regex) {
          x %in% terms
        } else {
          pattern <- paste0("(", paste(terms, collapse = "|"), ")")
          grepl(pattern, x, ignore.case = ignore_case, perl = TRUE)
        }
      }
      
      reports_with_drug <- function(jader,
                                    terms,
                                    fields = c("drug_generic_jp", "drug_trade_jp"),
                                    role = CONFIG$suspected_role_jp,
                                    regex = FALSE,
                                    universe = NULL) {
        D <- jader$drug
        fields <- intersect(fields, names(D))
        if (!length(fields)) stop("None of the requested drug fields exists.")
      
        hit <- rep(FALSE, nrow(D))
        for (f in fields) hit <- hit | match_rows(D, f, terms, regex = regex)
      
        if (!is.null(role)) hit <- hit & D$drug_role_jp %in% role
      
        ids <- unique(D$case_key[hit])
        if (!is.null(universe)) ids <- intersect(ids, universe)
        ids
      }
      
      reports_with_event <- function(jader,
                                     terms,
                                     field = NULL,
                                     regex = FALSE,
                                     universe = NULL) {
        R <- jader$reac
      
        if (is.null(field)) {
          field <- if ("ae_pt_code" %in% names(R) && all(grepl("^[0-9]+$", terms))) {
            "ae_pt_code"
          } else if ("ae_pt_en" %in% names(R) && any(grepl("[A-Za-z]", terms))) {
            "ae_pt_en"
          } else {
            "ae_pt_jp"
          }
        }
      
        ids <- unique(R$case_key[match_rows(R, field, terms, regex = regex)])
        if (!is.null(universe)) ids <- intersect(ids, universe)
        ids
      }
      
      reports_with_indication <- function(jader,
                                          terms,
                                          field = NULL,
                                          role = NULL,
                                          include_history = FALSE,
                                          regex = FALSE,
                                          universe = NULL) {
        D <- jader$drug
      
        if (is.null(field)) {
          field <- if ("indication_pt_code" %in% names(D) && all(grepl("^[0-9]+$", terms))) {
            "indication_pt_code"
          } else if ("indication_pt_en" %in% names(D) && any(grepl("[A-Za-z]", terms))) {
            "indication_pt_en"
          } else {
            "indication_jp"
          }
        }
      
        hit <- match_rows(D, field, terms, regex = regex)
        if (!is.null(role)) hit <- hit & D$drug_role_jp %in% role
        ids <- unique(D$case_key[hit])
      
        if (isTRUE(include_history)) {
          H <- jader$hist
          hfield <- if (field == "indication_pt_code" && "history_pt_code" %in% names(H)) {
            "history_pt_code"
          } else if (field == "indication_pt_en" && "history_pt_en" %in% names(H)) {
            "history_pt_en"
          } else {
            "history_pt_jp"
          }
          ids <- union(ids, unique(H$case_key[match_rows(H, hfield, terms, regex = regex)]))
        }
      
        if (!is.null(universe)) ids <- intersect(ids, universe)
        ids
      }
      
      # ----------------------------- TERM DISCOVERY -----------------------------------
      
      search_jader_terms <- function(jader,
                                     query,
                                     table = c("drug", "reac", "indication", "history"),
                                     top_n = 50L,
                                     fixed = TRUE,
                                     ignore_case = TRUE) {
        table <- match.arg(table)
        q <- normalize_text(query)
      
        if (table == "drug") {
          D <- jader$drug
          G <- D[, .N, by = .(term = drug_generic_jp, trade = drug_trade_jp, role = drug_role_jp)]
          hit <- if (fixed) {
            grepl(q, G$term, fixed = TRUE) | grepl(q, G$trade, fixed = TRUE)
          } else {
            grepl(q, G$term, ignore.case = ignore_case, perl = TRUE) |
              grepl(q, G$trade, ignore.case = ignore_case, perl = TRUE)
          }
          return(G[hit][order(-N)][seq_len(min(.N, top_n))])
        }
      
        if (table == "reac") {
          D <- jader$reac
          G <- D[, .N, by = .(term = ae_pt_jp)]
        } else if (table == "indication") {
          D <- jader$drug
          G <- D[, .N, by = .(term = indication_jp)]
        } else {
          D <- jader$hist
          G <- D[, .N, by = .(term = history_pt_jp)]
        }
      
        hit <- if (fixed) {
          grepl(q, G$term, fixed = TRUE)
        } else {
          grepl(q, G$term, ignore.case = ignore_case, perl = TRUE)
        }
      
        G[hit][order(-N)][seq_len(min(.N, top_n))]
      }
      
      export_term_catalogs <- function(jader, out_dir) {
        d <- ensure_dir(file.path(out_dir, "term_catalogs"))
      
        fwrite(
          jader$drug[, .(rows = .N, cases = uniqueN(case_key)),
                     by = .(drug_generic_jp, drug_trade_jp, drug_role_jp)][order(-rows)],
          file.path(d, "drug_terms.csv"), bom = TRUE
        )
        fwrite(
          jader$reac[, .(rows = .N, cases = uniqueN(case_key)),
                     by = .(ae_pt_jp)][order(-rows)],
          file.path(d, "reaction_terms.csv"), bom = TRUE
        )
        fwrite(
          jader$drug[, .(rows = .N, cases = uniqueN(case_key)),
                     by = .(indication_jp)][order(-rows)],
          file.path(d, "indication_terms.csv"), bom = TRUE
        )
        fwrite(
          jader$hist[, .(rows = .N, cases = uniqueN(case_key)),
                     by = .(history_pt_jp)][order(-rows)],
          file.path(d, "history_terms.csv"), bom = TRUE
        )
      
        invisible(d)
      }
      
      # ----------------------------- DISPROPORTIONALITY --------------------------------
      
      calc_signal_2x2 <- function(exposure_reports,
                                  event_reports,
                                  universe_reports,
                                  continuity_correction = 0.5,
                                  min_exposed_event_n = 3L) {
        U <- unique(universe_reports)
        E <- intersect(unique(exposure_reports), U)
        A <- intersect(unique(event_reports), U)
      
        a <- length(intersect(E, A))
        b <- length(setdiff(E, A))
        c <- length(setdiff(A, E))
        d <- length(setdiff(U, union(E, A)))
        N <- a + b + c + d
      
        # Raw table for reporting
        # a exposed+event, b exposed+no-event, c unexposed+event, d unexposed+no-event
      
        # ROR: apply Haldane-Anscombe correction only when needed.
        aa <- a; bb <- b; cc <- c; dd <- d
        corrected <- any(c(a, b, c, d) == 0)
        if (corrected) {
          aa <- aa + continuity_correction
          bb <- bb + continuity_correction
          cc <- cc + continuity_correction
          dd <- dd + continuity_correction
        }
      
        ror <- (aa * dd) / (bb * cc)
        se_log_ror <- sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
        ror_lcl <- exp(log(ror) - 1.96 * se_log_ror)
        ror_ucl <- exp(log(ror) + 1.96 * se_log_ror)
      
        p_exp <- if ((a + b) > 0) a / (a + b) else NA_real_
        p_unexp <- if ((c + d) > 0) c / (c + d) else NA_real_
        prr <- p_exp / p_unexp
      
        # Approximate PRR CI on the log scale.
        se_log_prr <- if (all(c(a, a + b, c, c + d) > 0)) {
          sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
        } else {
          NA_real_
        }
        prr_lcl <- if (is.finite(prr) && is.finite(se_log_prr)) exp(log(prr) - 1.96 * se_log_prr) else NA_real_
        prr_ucl <- if (is.finite(prr) && is.finite(se_log_prr)) exp(log(prr) + 1.96 * se_log_prr) else NA_real_
      
        # Pearson chi-square without Yates correction; Fisher exact p is also provided.
        tab <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)
        chisq <- suppressWarnings(tryCatch(
          unname(chisq.test(tab, correct = FALSE)$statistic),
          error = function(e) NA_real_
        ))
        chisq_p <- suppressWarnings(tryCatch(
          chisq.test(tab, correct = FALSE)$p.value,
          error = function(e) NA_real_
        ))
        fisher_p <- suppressWarnings(tryCatch(
          fisher.test(tab)$p.value,
          error = function(e) NA_real_
        ))
      
        # Unshrunk observed/expected Information Component.
        # This is NOT a Bayesian BCPNN IC025 and is labeled explicitly as such.
        expected <- if (N > 0) ((a + b) * (a + c)) / N else NA_real_
        ic_unshrunk <- if (a > 0 && is.finite(expected) && expected > 0) log2(a / expected) else NA_real_
      
        data.table(
          a = a, b = b, c = c, d = d, N = N,
          exposed_reports = a + b,
          event_reports = a + c,
          ROR = ror, ROR_LCL95 = ror_lcl, ROR_UCL95 = ror_ucl,
          PRR = prr, PRR_LCL95 = prr_lcl, PRR_UCL95 = prr_ucl,
          chi_square = chisq, chi_square_p = chisq_p,
          fisher_p = fisher_p,
          IC_unshrunk = ic_unshrunk,
          continuity_corrected = corrected,
          passes_min_n = a >= min_exposed_event_n,
          conventional_ROR_signal = a >= min_exposed_event_n & is.finite(ror_lcl) & ror_lcl > 1
        )
      }
      
      run_signal_grid <- function(jader,
                                  drug_definitions,
                                  endpoint_definitions,
                                  universe = NULL,
                                  role = CONFIG$suspected_role_jp,
                                  drug_fields = c("drug_generic_jp", "drug_trade_jp"),
                                  event_field = NULL,
                                  min_n = 3L) {
        if (is.null(universe)) universe <- make_universe(jader)
      
        # drug_definitions: named list, e.g.
        # list(nivolumab = c("ニボルマブ"), pembrolizumab = c("ペムブロリズマブ"))
        # endpoint_definitions: named list of PTs or PT codes.
      
        ans <- list()
        k <- 0L
      
        for (dn in names(drug_definitions)) {
          er <- reports_with_drug(
            jader, drug_definitions[[dn]],
            fields = drug_fields, role = role, universe = universe
          )
      
          for (en in names(endpoint_definitions)) {
            ar <- reports_with_event(
              jader, endpoint_definitions[[en]],
              field = event_field, universe = universe
            )
      
            k <- k + 1L
            z <- calc_signal_2x2(er, ar, universe, min_exposed_event_n = min_n)
            z[, `:=`(drug = dn, endpoint = en)]
            ans[[k]] <- z
          }
        }
      
        rbindlist(ans, fill = TRUE)[
          , .(drug, endpoint, a, b, c, d, N, exposed_reports, event_reports,
              ROR, ROR_LCL95, ROR_UCL95,
              PRR, PRR_LCL95, PRR_UCL95,
              chi_square, chi_square_p, fisher_p,
              IC_unshrunk, continuity_corrected, passes_min_n,
              conventional_ROR_signal)
        ]
      }
      
      # ----------------------------- STRATIFIED SIGNALS --------------------------------
      
      run_stratified_signal <- function(jader,
                                        exposure_reports,
                                        event_reports,
                                        universe,
                                        strata = c("sex", "age_group", "report_year"),
                                        min_stratum_n = 100L,
                                        min_event_n = 3L) {
        D <- jader$demo[case_key %in% universe]
      
        if (!all(strata %in% names(D))) {
          stop("Unknown stratification variable(s): ",
               paste(setdiff(strata, names(D)), collapse = ", "))
        }
      
        # Create a single stratum label from selected columns.
        S <- unique(D[, c("case_key", strata), with = FALSE], by = "case_key")
        S[, stratum := do.call(paste, c(.SD, sep = " | ")), .SDcols = strata]
      
        out <- lapply(split(S$case_key, S$stratum), function(U) {
          if (length(U) < min_stratum_n) return(NULL)
          z <- calc_signal_2x2(
            intersect(exposure_reports, U),
            intersect(event_reports, U),
            U,
            min_exposed_event_n = min_event_n
          )
          z[, stratum_n := length(U)]
          z
        })
      
        if (!length(Filter(Negate(is.null), out))) return(data.table())
      
        res <- rbindlist(out, idcol = "stratum", fill = TRUE)
        setorder(res, stratum)
        res[]
      }
      
      # ----------------------------- CASE-LEVEL MODEL FRAME ----------------------------
      
      build_binary_model_frame <- function(jader,
                                           universe,
                                           outcome_reports,
                                           exposure_reports,
                                           modifier_reports = NULL) {
        D <- unique(
          jader$demo[case_key %in% universe,
                     .(case_key, sex, age_group, age_midpoint, report_year,
                       spontaneous, reporter_hcp, reporter_consumer)],
          by = "case_key"
        )
      
        D[, outcome := as.integer(case_key %in% outcome_reports)]
        D[, exposure := as.integer(case_key %in% exposure_reports)]
        if (!is.null(modifier_reports)) {
          D[, modifier := as.integer(case_key %in% modifier_reports)]
        }
        D[]
      }
      
      fit_logistic_signal <- function(model_frame,
                                      covariates = c("sex", "age_midpoint", "report_year"),
                                      interaction = FALSE) {
        D <- copy(model_frame)
      
        covariates <- covariates[covariates %in% names(D)]
        rhs <- c("exposure", covariates)
      
        if (isTRUE(interaction)) {
          if (!"modifier" %in% names(D)) stop("modifier column absent.")
          rhs <- c("exposure * modifier", covariates)
        }
      
        f <- as.formula(paste("outcome ~", paste(rhs, collapse = " + ")))
        fit <- glm(f, data = D, family = binomial())
      
        co <- summary(fit)$coefficients
        ans <- data.table(
          term = rownames(co),
          beta = co[, "Estimate"],
          SE = co[, "Std. Error"],
          z = co[, "z value"],
          p = co[, "Pr(>|z|)"]
        )
        ans[, OR := exp(beta)]
        ans[, OR_LCL95 := exp(beta - 1.96 * SE)]
        ans[, OR_UCL95 := exp(beta + 1.96 * SE)]
      
        list(model = fit, coefficients = ans, formula = f)
      }
      
      # ----------------------------- OUTCOME SUMMARIES ---------------------------------
      
      summarize_reaction_outcomes <- function(jader,
                                              exposure_reports,
                                              event_terms,
                                              event_field = NULL,
                                              universe = NULL) {
        if (is.null(universe)) universe <- make_universe(jader)
        R <- jader$reac[case_key %in% intersect(exposure_reports, universe)]
      
        if (is.null(event_field)) {
          event_field <- if ("ae_pt_code" %in% names(R) && all(grepl("^[0-9]+$", event_terms))) {
            "ae_pt_code"
          } else if ("ae_pt_en" %in% names(R) && any(grepl("[A-Za-z]", event_terms))) {
            "ae_pt_en"
          } else {
            "ae_pt_jp"
          }
        }
      
        R <- R[match_rows(R, event_field, event_terms)]
        R[, .(
          reaction_rows = .N,
          unique_cases = uniqueN(case_key)
        ), by = .(outcome_jp, outcome)][order(-reaction_rows)]
      }
      
      # ----------------------------- TIME-TO-ONSET -------------------------------------
      
      build_tto_dataset <- function(jader,
                                    drug_terms,
                                    event_terms,
                                    drug_fields = c("drug_generic_jp", "drug_trade_jp"),
                                    event_field = NULL,
                                    role = CONFIG$suspected_role_jp,
                                    universe = NULL,
                                    min_days = CONFIG$tto_min_days,
                                    max_days = CONFIG$tto_max_days) {
        if (is.null(universe)) universe <- make_universe(jader)
      
        D <- jader$drug[case_key %in% universe]
        R <- jader$reac[case_key %in% universe]
      
        hit_d <- rep(FALSE, nrow(D))
        for (f in intersect(drug_fields, names(D))) {
          hit_d <- hit_d | match_rows(D, f, drug_terms)
        }
        hit_d <- hit_d & D$drug_role_jp %in% role
      
        D <- D[hit_d &
                 drug_start_precision == "day" &
                 !is.na(drug_start_date),
               .(case_key, drug_seq, drug_generic_jp, drug_trade_jp,
                 drug_start_raw, drug_start_date)]
      
        if (is.null(event_field)) {
          event_field <- if ("ae_pt_code" %in% names(R) && all(grepl("^[0-9]+$", event_terms))) {
            "ae_pt_code"
          } else if ("ae_pt_en" %in% names(R) && any(grepl("[A-Za-z]", event_terms))) {
            "ae_pt_en"
          } else {
            "ae_pt_jp"
          }
        }
      
        R <- R[
          match_rows(R, event_field, event_terms) &
            ae_onset_precision == "day" &
            !is.na(ae_onset_date)
        ]
      
        keep_cols <- unique(c(
          "case_key", "ae_seq", "ae_pt_jp", "outcome_jp",
          "ae_onset_raw", "ae_onset_date", event_field
        ))
        R <- R[, ..keep_cols]
      
        # Multiple target drug or reaction rows can occur in a report; retain all
        # plausible combinations initially, then select the earliest non-negative
        # TTO per case for case-level summaries.
        X <- merge(D, R, by = "case_key", allow.cartesian = TRUE)
        X[, tto_days := as.integer(ae_onset_date - drug_start_date)]
        X <- X[tto_days >= min_days & tto_days <= max_days]
      
        if (!nrow(X)) return(X)
      
        setorder(X, case_key, tto_days, drug_start_date, ae_onset_date)
        X[, selected_case_tto := seq_len(.N) == 1L, by = case_key]
        X[]
      }
      
      summarize_tto <- function(tto_data, selected_only = TRUE) {
        X <- copy(tto_data)
        if (selected_only && "selected_case_tto" %in% names(X)) {
          X <- X[selected_case_tto == TRUE]
        }
        if (!nrow(X)) {
          return(data.table(
            n = 0L, median_days = NA_real_, q1_days = NA_real_,
            q3_days = NA_real_, min_days = NA_real_, max_days = NA_real_
          ))
        }
      
        data.table(
          n = nrow(X),
          median_days = median(X$tto_days, na.rm = TRUE),
          q1_days = unname(quantile(X$tto_days, 0.25, na.rm = TRUE)),
          q3_days = unname(quantile(X$tto_days, 0.75, na.rm = TRUE)),
          min_days = min(X$tto_days, na.rm = TRUE),
          max_days = max(X$tto_days, na.rm = TRUE)
        )
      }
      
      fit_weibull_tto <- function(tto_data, selected_only = TRUE) {
        if (!requireNamespace("MASS", quietly = TRUE)) {
          install.packages("MASS", repos = "https://cloud.r-project.org")
        }
      
        X <- copy(tto_data)
        if (selected_only && "selected_case_tto" %in% names(X)) {
          X <- X[selected_case_tto == TRUE]
        }
      
        x <- X$tto_days
        x <- x[is.finite(x) & x >= 0]
        if (length(x) < 10L) {
          stop("At least 10 valid exact-day TTO observations are required for Weibull fitting.")
        }
      
        # Weibull support is x > 0. Same-day events (day 0) are shifted to 0.5 day.
        x_fit <- ifelse(x == 0, 0.5, x)
      
        fit <- MASS::fitdistr(x_fit, densfun = "weibull")
        est <- fit$estimate
        se <- fit$sd
      
        beta <- unname(est["shape"])
        beta_se <- unname(se["shape"])
        beta_lcl <- beta - 1.96 * beta_se
        beta_ucl <- beta + 1.96 * beta_se
      
        pattern <- if (beta_ucl < 1) {
          "early-failure"
        } else if (beta_lcl > 1) {
          "wear-out / increasing"
        } else {
          "random / approximately constant"
        }
      
        data.table(
          n = length(x),
          weibull_beta = beta,
          beta_SE = beta_se,
          beta_LCL95 = beta_lcl,
          beta_UCL95 = beta_ucl,
          weibull_scale = unname(est["scale"]),
          pattern = pattern,
          zero_day_shift = "0-day values fitted as 0.5 day"
        )
      }
      
      # ----------------------------- FAERS-JADER REPLICATION ---------------------------
      
      compare_signal_tables <- function(faers,
                                        jader,
                                        by = c("drug", "endpoint"),
                                        faers_prefix = "FAERS",
                                        jader_prefix = "JADER") {
        F <- copy(faers)
        J <- copy(jader)
      
        common_metrics <- intersect(
          c("a", "ROR", "ROR_LCL95", "ROR_UCL95", "PRR", "PRR_LCL95", "PRR_UCL95"),
          intersect(names(F), names(J))
        )
      
        setnames(F, common_metrics, paste0(faers_prefix, "_", common_metrics))
        setnames(J, common_metrics, paste0(jader_prefix, "_", common_metrics))
      
        X <- merge(F, J, by = by, all = TRUE)
      
        fr <- paste0(faers_prefix, "_ROR")
        jr <- paste0(jader_prefix, "_ROR")
        fl <- paste0(faers_prefix, "_ROR_LCL95")
        jl <- paste0(jader_prefix, "_ROR_LCL95")
      
        if (all(c(fr, jr) %in% names(X))) {
          X[, directional_concordance :=
              fifelse(is.na(get(fr)) | is.na(get(jr)), NA,
                (get(fr) > 1 & get(jr) > 1) | (get(fr) < 1 & get(jr) < 1))]
        }
      
        if (all(c(fl, jl) %in% names(X))) {
          X[, replicated_positive_signal :=
              !is.na(get(fl)) & !is.na(get(jl)) &
              get(fl) > 1 & get(jl) > 1]
        }
      
        X[]
      }
      
      # ----------------------------- DICTIONARY TEMPLATES -------------------------------
      
      write_dictionary_templates <- function(project_dir) {
        d <- ensure_dir(file.path(project_dir, "dictionaries"))
      
        if (!file.exists(file.path(d, "meddra_mapping_template.csv"))) {
          fwrite(data.table(
            pt_jp = character(),
            pt_code = character(),
            pt_en = character(),
            soc_code = character(),
            soc_en = character()
          ), file.path(d, "meddra_mapping_template.csv"), bom = TRUE)
        }
      
        if (!file.exists(file.path(d, "drug_alias_template.csv"))) {
          fwrite(data.table(
            canonical_drug = character(),
            alias = character(),
            field = character(),
            notes = character()
          ), file.path(d, "drug_alias_template.csv"), bom = TRUE)
        }
      
        if (!file.exists(file.path(d, "endpoint_template.csv"))) {
          fwrite(data.table(
            endpoint = character(),
            match_field = character(),
            term = character(),
            notes = character()
          ), file.path(d, "endpoint_template.csv"), bom = TRUE)
        }
      
        invisible(d)
      }
      
      # ----------------------------- MAIN IMPORT PIPELINE -------------------------------
      
      prepare_jader <- function(config = CONFIG, force_reimport = FALSE) {
        project_dir <- ensure_dir(config$project_dir)
        out_dir <- ensure_dir(file.path(project_dir, "outputs"))
        clean_dir <- ensure_dir(file.path(project_dir, "clean_rds"))
        write_dictionary_templates(project_dir)
      
        rds_paths <- file.path(
          clean_dir,
          paste0(c("demo", "drug", "reac", "hist"), "_", config$release, ".rds")
        )
        names(rds_paths) <- c("demo", "drug", "reac", "hist")
      
        # Cache contains standardized Japanese-source tables BEFORE optional MedDRA
        # enrichment. This means a bilingual mapping can be added/replaced later
        # without re-importing the large CP932 source files.
        if (!force_reimport &&
            isTRUE(config$save_clean_rds) &&
            all(file.exists(rds_paths))) {
          log_msg("Loading standardized JADER tables from cached RDS.")
          jader_base <- lapply(rds_paths, readRDS)
      
          mapping <- load_meddra_mapping(config$meddra_mapping_csv)
          jader <- attach_meddra(jader_base, mapping)
          write_qc_outputs(jader, out_dir)
          return(jader)
        }
      
        raw_dir <- extract_jader_if_needed(config$jader_source, project_dir)
        files <- discover_jader_files(raw_dir)
      
        demo <- standardize_demo(read_jader_csv(files$demo))
        drug <- standardize_drug(
          read_jader_csv(files$drug),
          suspected_role_jp = config$suspected_role_jp
        )
        reac <- standardize_reac(read_jader_csv(files$reac))
        hist <- standardize_hist(read_jader_csv(files$hist))
      
        # Fundamental integrity checks.
        if (anyDuplicated(demo$case_key)) {
          stop("DEMO contains duplicated case_key values after standardization.")
        }
      
        jader_base <- list(demo = demo, drug = drug, reac = reac, hist = hist)
      
        if (isTRUE(config$save_clean_rds)) {
          log_msg("Saving standardized Japanese-source component tables as uncompressed RDS.")
          for (nm in names(jader_base)) {
            saveRDS(jader_base[[nm]], rds_paths[[nm]], compress = FALSE)
          }
        }
      
        mapping <- load_meddra_mapping(config$meddra_mapping_csv)
        jader <- attach_meddra(jader_base, mapping)
      
        write_qc_outputs(jader, out_dir)
      
        log_msg("JADER preparation completed.")
        jader
      }
      
      # ==============================================================================
      # EXAMPLE ANALYSIS
      # ==============================================================================
      # The lines below are deliberately NOT executed automatically.
      #
      # 1) Load JADER
      #
      # jader <- prepare_jader()
      #
      # 2) Explore exact source terminology before defining aliases/endpoints
      #
      # search_jader_terms(jader, "ニボ", table = "drug")
      # search_jader_terms(jader, "血小板", table = "reac")
      # search_jader_terms(jader, "肺癌", table = "indication")
      #
      # Optional: write complete source-term catalogs once.
      # export_term_catalogs(jader, file.path(CONFIG$project_dir, "outputs"))
      #
      # 3) Primary analysis universe
      #
      # U_all <- make_universe(jader, spontaneous_only = FALSE)
      # U_spont <- make_universe(jader, spontaneous_only = TRUE)
      #
      # 4) Define a drug by exact Japanese generic-name aliases.
      #    Replace these placeholders with validated terms from DRUG.
      #
      # target_drug_aliases <- c("YOUR_VALIDATED_JAPANESE_GENERIC_NAME")
      #
      # exposed <- reports_with_drug(
      #   jader,
      #   terms = target_drug_aliases,
      #   fields = c("drug_generic_jp", "drug_trade_jp"),
      #   role = "被疑薬",
      #   universe = U_all
      # )
      #
      # 5) Define an event.
      #    Preferred: validated MedDRA PT codes after attach_meddra().
      #    Otherwise exact official MedDRA/J PT strings.
      #
      # endpoint_terms <- c("YOUR_MEDDRA_J_PT")
      # event <- reports_with_event(
      #   jader,
      #   terms = endpoint_terms,
      #   field = "ae_pt_jp",
      #   universe = U_all
      # )
      #
      # 6) Disproportionality
      #
      # signal <- calc_signal_2x2(exposed, event, U_all)
      # print(signal)
      #
      # 7) Indication-restricted analysis
      #
      # indication_reports <- reports_with_indication(
      #   jader,
      #   terms = c("YOUR_VALIDATED_INDICATION_PT"),
      #   field = "indication_jp",
      #   include_history = TRUE,
      #   universe = U_all
      # )
      #
      # signal_indication <- calc_signal_2x2(
      #   intersect(exposed, indication_reports),
      #   intersect(event, indication_reports),
      #   indication_reports
      # )
      #
      # 8) Stratified signal
      #
      # stratified <- run_stratified_signal(
      #   jader,
      #   exposure_reports = exposed,
      #   event_reports = event,
      #   universe = U_all,
      #   strata = c("sex")
      # )
      #
      # 9) Adjusted logistic model
      #
      # mf <- build_binary_model_frame(jader, U_all, event, exposed)
      # model <- fit_logistic_signal(
      #   mf,
      #   covariates = c("sex", "age_midpoint", "report_year")
      # )
      # model$coefficients
      #
      # 10) Drug x indication interaction model
      #
      # mf_int <- build_binary_model_frame(
      #   jader, U_all, event, exposed,
      #   modifier_reports = indication_reports
      # )
      # model_int <- fit_logistic_signal(
      #   mf_int,
      #   covariates = c("sex", "age_midpoint", "report_year"),
      #   interaction = TRUE
      # )
      # model_int$coefficients
      #
      # 11) Time-to-onset
      #
      # tto <- build_tto_dataset(
      #   jader,
      #   drug_terms = target_drug_aliases,
      #   event_terms = endpoint_terms,
      #   event_field = "ae_pt_jp",
      #   universe = U_all,
      #   min_days = 0,
      #   max_days = 3650
      # )
      #
      # summarize_tto(tto)
      # fit_weibull_tto(tto)
      #
      # 12) Reaction outcomes
      #
      # summarize_reaction_outcomes(
      #   jader,
      #   exposure_reports = exposed,
      #   event_terms = endpoint_terms,
      #   event_field = "ae_pt_jp",
      #   universe = U_all
      # )
      #
      # ==============================================================================
      # END
      # ==============================================================================

###############################################################################
# END ORIGINAL FILE: R/jader/JADER_REUSABLE_PIPELINE_v1.R
###############################################################################
    }, envir=.GlobalEnv),
    "00_SETUP_DIANA_25Q3.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 00_SETUP_DIANA_25Q3.R
###############################################################################
      # Configure the cumulative DiAna 25Q3 database INSIDE this project.
      # If data/25Q3 already contains the core .rds files, the download is skipped.
      # You may copy an existing DiAna 25Q3 folder from a previous project before running this script.
      # Run once from RStudio with source("00_SETUP_DIANA_25Q3.R").
      # DiAna::setup_DiAna() uses here::here()/data/<quarter>; this launcher anchors
      # here() to this project before calling it.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) {
          return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        }
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      launcher <- find_this_file("00_SETUP_DIANA_25Q3.R")
      project_root <- dirname(launcher)
      setwd(project_root)
      
      if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
      here::i_am("00_SETUP_DIANA_25Q3.R")
      
      if (!requireNamespace("DiAna", quietly = TRUE)) {
        stop(
          "DiAna is not installed. Install the current GitHub version first:\n",
          "  install.packages('remotes')\n",
          "  remotes::install_github('fusarolimichele/DiAna_package', upgrade='never')\n",
          "Then restart R and rerun this setup script."
        )
      }
      
      setup_code <- paste(deparse(body(DiAna::setup_DiAna)), collapse = "\n")
      if (!grepl("25Q3", setup_code, fixed = TRUE)) {
        stop(
          "Your installed DiAna package does not recognize 25Q3. Update DiAna first:\n",
          "  install.packages('remotes')\n",
          "  remotes::install_github('fusarolimichele/DiAna_package', upgrade='never', force=TRUE)\n",
          "Restart R, reopen this project, and rerun source('00_SETUP_DIANA_25Q3.R')."
        )
      }
      
      release <- "25Q3"
      required <- c("DRUG.rds", "DRUG_NAME.rds", "INDI.rds", "DEMO.rds", "REAC.rds")
      release_dir <- file.path(project_root, "data", release)
      required_paths <- file.path(release_dir, required)
      
      cat("Project root: ", project_root, "\n", sep = "")
      cat("Installed DiAna version: ", as.character(utils::packageVersion("DiAna")), "\n", sep = "")
      cat("Target cumulative release: ", release, "\n", sep = "")
      cat("Target data directory: ", release_dir, "\n\n", sep = "")
      
      if (all(file.exists(required_paths))) {
        message("Core DiAna 25Q3 files are already present in this project; download skipped.")
      } else {
        message("Core 25Q3 files are not present. Starting project-local DiAna 25Q3 setup; DiAna will ask for confirmation before downloading.")
        DiAna::setup_DiAna(quarter = release)
      }
      
      missing_after <- required_paths[!file.exists(required_paths)]
      if (length(missing_after) > 0L) {
        stop(
          "DiAna setup returned but required 25Q3 files are still missing:\n  ",
          paste(missing_after, collapse = "\n  ")
        )
      }
      
      optional <- c("OUTC.rds", "THER.rds", "DRUG_SUPP.rds")
      cat("\n25Q3 core files verified in project-local data/25Q3/.\n")
      for (f in optional) {
        cat(if (file.exists(file.path(release_dir, f))) "  [OK] " else "  [OPTIONAL MISSING] ", f, "\n", sep = "")
      }
      message("DiAna 25Q3 setup is ready. Next run source('00_CHECK_PROJECT.R').")

###############################################################################
# END ORIGINAL FILE: 00_SETUP_DIANA_25Q3.R
###############################################################################
    }, envir=.GlobalEnv),
    "00_CHECK_PROJECT.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 00_CHECK_PROJECT.R
###############################################################################
      # Check local prerequisites without starting the FAERS analysis.
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0) {
          return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        }
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      launcher <- find_this_file("00_CHECK_PROJECT.R")
      project_root <- dirname(launcher)
      setwd(project_root)
      if (requireNamespace("here", quietly = TRUE)) here::i_am("00_CHECK_PROJECT.R")
      Sys.setenv(MS_FAERS_PROJECT_ROOT = project_root)
      source(file.path(project_root, "R", "setup", "check_prerequisites.R"), chdir = FALSE)

###############################################################################
# END ORIGINAL FILE: 00_CHECK_PROJECT.R
###############################################################################
    }, envir=.GlobalEnv),
    "00_PREFLIGHT_DMT_RAWNAME_QC.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 00_PREFLIGHT_DMT_RAWNAME_QC.R
###############################################################################
      # Fast DMT raw-name preflight for DiAna 25Q3 v4.2.
      # This script intentionally does NOT import/group INDI, REAC or DEMO and does
      # not create a stage checkpoint. It verifies that parent fumarate products can
      # be reconstructed from DRUG_NAME before the long extraction is started.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash="/", mustWork=TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error=function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash="/", mustWork=TRUE))
        normalizePath(file.path(getwd(), default_name), winslash="/", mustWork=FALSE)
      }
      SCRIPT_PATH <- find_this_file("00_PREFLIGHT_DMT_RAWNAME_QC.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT=PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir=FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "01_diana_import_helpers_25Q3_v4.R"), chdir=FALSE)
      
      cat("\nFast DiAna 25Q3 DMT raw-name preflight (no INDI grouping)\n")
      cat("Reading DRUG and DRUG_NAME...\n")
      drug <- standardize_drug(import_diana("DRUG"), CFG$diana_release)
      drug_name <- standardize_drug_name(import_diana("DRUG_NAME"), CFG$diana_release)
      cat("DRUG rows: ", nrow(drug), "\n", sep="")
      cat("DRUG_NAME rows: ", nrow(drug_name), "\n", sep="")
      
      dmt_rows <- build_dmt_rows(drug, drug_name)
      qc <- dmt_rows[ROLE_COD %in% c("PS","SS"), .(
        mapped_reports=uniqueN(PRIMARYID),
        mapped_rows=.N,
        raw_name_reports=uniqueN(PRIMARYID[grepl("^raw_name_", mapping_rule)]),
        standardized_substances=paste(head(sort(unique(SUBSTANCE_STD)), 20), collapse="; "),
        mapping_rules=paste(sort(unique(mapping_rule)), collapse="; ")
      ), by=.(drug_id, drug_name, drug_class)]
      setorder(qc, drug_class, drug_name)
      safe_write(qc, file.path(CFG$output_dir, "01_extraction", "PREFLIGHT_DMT_mapping_DRUG_plus_DRUG_NAME.csv"))
      
      fum <- dmt_rows[drug_id %in% c("DIMETHYL_FUMARATE","DIROXIMEL_FUMARATE","MONOMETHYL_FUMARATE") & ROLE_COD %in% c("PS","SS"), .(
        reports=uniqueN(PRIMARYID),
        rows=.N,
        raw_name_reports=uniqueN(PRIMARYID[grepl("^raw_name_", mapping_rule)]),
        standardized_substances=paste(sort(unique(SUBSTANCE_STD)), collapse="; "),
        raw_examples=paste(head(sort(unique(RAW_TEXT_STD[!is.na(RAW_TEXT_STD) & RAW_TEXT_STD != ""])), 30), collapse="; "),
        mapping_rules=paste(sort(unique(mapping_rule)), collapse="; ")
      ), by=.(drug_id, drug_name)]
      safe_write(fum, file.path(CFG$output_dir, "01_extraction", "PREFLIGHT_fumarate_mapping.csv"))
      
      pat <- "DIMETHYL|TECFID|BG 12|BG12|SKILAR|DIROXIMEL|VUMER|MONOMETHYL|BAFIERT|FUMAR"
      dn_keys <- unique(drug_name[
        grepl(pat, DRUGNAME_RAW) | grepl(pat, PROD_AI_RAW) | grepl(pat, VAL_VBM_RAW),
        .(PRIMARYID, DRUG_SEQ)
      ])
      std_keys <- unique(drug[grepl("FUMAR", SUBSTANCE_STD), .(PRIMARYID, DRUG_SEQ)])
      fum_keys <- unique(rbindlist(list(dn_keys, std_keys), use.names=TRUE, fill=TRUE))
      cross <- merge(
        drug_name[fum_keys, on=.(PRIMARYID, DRUG_SEQ), nomatch=0L,
                  .(PRIMARYID, DRUG_SEQ, DRUGNAME_RAW, PROD_AI_RAW, VAL_VBM_RAW)],
        drug[fum_keys, on=.(PRIMARYID, DRUG_SEQ), nomatch=0L,
             .(PRIMARYID, DRUG_SEQ, SUBSTANCE_STD, ROLE_COD)],
        by=c("PRIMARYID","DRUG_SEQ"), all=FALSE, allow.cartesian=TRUE
      )
      cross_sum <- cross[, .(
        reports=uniqueN(PRIMARYID), rows=.N,
        ps_ss_reports=uniqueN(PRIMARYID[ROLE_COD %in% c("PS","SS")])
      ), by=.(DRUGNAME_RAW, PROD_AI_RAW, VAL_VBM_RAW, SUBSTANCE_STD, ROLE_COD)]
      setorder(cross_sum, -reports)
      safe_write(cross_sum, file.path(CFG$output_dir, "01_extraction", "PREFLIGHT_fumarate_raw_to_standardized_crosswalk.csv"))
      
      cat("\nFumarate mapping summary:\n")
      print(fum)
      if (nrow(fum[drug_id == "DIMETHYL_FUMARATE"]) == 0L || fum[drug_id == "DIMETHYL_FUMARATE", sum(reports)] == 0L) {
        stop("PRE-FLIGHT FAILED: dimethyl fumarate still has zero PS/SS reports. Do NOT run 01A. Send the preflight CSV files for inspection.")
      }
      cat("\n[OK] Dimethyl fumarate is recoverable from DRUG_NAME.\n")
      cat("[OK] No INDI/REAC/DEMO grouping was performed.\n")
      cat("Next run: source('01A_EXTRACT_DIANA_25Q3.R')\n")

###############################################################################
# END ORIGINAL FILE: 00_PREFLIGHT_DMT_RAWNAME_QC.R
###############################################################################
    }, envir=.GlobalEnv),
    "00_RUN_DMT_MAPPING_QC.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 00_RUN_DMT_MAPPING_QC.R
###############################################################################
      # Run only stages 01A and 01B, then display DMT mapping/presence diagnostics.
      # Recommended after a fresh 25Q3 download and before committing to long models.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      launcher <- find_this_file("00_RUN_DMT_MAPPING_QC.R")
      project_root <- dirname(launcher)
      setwd(project_root)
      
      rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
      if (!file.exists(rscript)) stop("Could not locate Rscript at: ", rscript)
      
      for (script in c("01A_EXTRACT_DIANA_25Q3.R", "01B_BUILD_COHORT.R")) {
        cat("\n================================================================\n")
        cat("Running ", script, " in a fresh R process\n", sep = "")
        cat("================================================================\n")
        status <- system2(rscript, args = shQuote(file.path(project_root, script)), stdout = "", stderr = "")
        if (!identical(status, 0L)) stop("Stage failed with status ", status, ": ", script)
      }
      
      base <- file.path(project_root, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      files <- c(
        DMT_presence = file.path(base, "02_cohort", "DMT_presence_by_scenario_QC.csv"),
        Frontiers_universe = file.path(base, "02_cohort", "Frontiers_2026_DMT_universe_presence_QC.csv"),
        Dimethyl_fumarate = file.path(base, "02_cohort", "dimethyl_fumarate_presence_QC.csv"),
        Fumarate_mapping = file.path(base, "01_extraction", "fumarate_mapping_audit.csv")
      )
      
      cat("\nDMT mapping QC completed.\n")
      for (nm in names(files)) cat(sprintf("  %-20s %s\n", paste0(nm, ":"), files[[nm]]))
      
      if (file.exists(files[["Frontiers_universe"]])) {
        cat("\nFrontiers 2026 comparison universe:\n")
        print(data.table::fread(files[["Frontiers_universe"]]))
      }
      if (file.exists(files[["Dimethyl_fumarate"]])) {
        cat("\nDimethyl-fumarate QC:\n")
        print(data.table::fread(files[["Dimethyl_fumarate"]]))
      }
      
      cat("\nIf mapping QC is satisfactory, continue with:\n")
      cat("  Rscript 01_RUN_ANALYSIS.R --from=01C\n")

###############################################################################
# END ORIGINAL FILE: 00_RUN_DMT_MAPPING_QC.R
###############################################################################
    }, envir=.GlobalEnv),
    "01A_EXTRACT_DIANA_25Q3.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01A_EXTRACT_DIANA_25Q3.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01A_EXTRACT_DIANA_25Q3.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01A_EXTRACT_DIANA_25Q3.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "01_diana_import_helpers_25Q3_v4.R"), chdir = FALSE)
      
      expected_cache_file <- candidate_cache_path(CFG$diana_release)
      run_checkpointed_stage(
        stage_id = "01A_EXTRACT_DIANA",
        script_path = SCRIPT_PATH,
        expected_outputs = expected_cache_file,
        fun = function() {
          cache_file <- extract_release(CFG$diana_release)
          obj <- readRDS(cache_file)
          details <- list(
            cache_file = cache_file,
            candidate_reports = uniqueN(obj$demo$PRIMARYID),
            dmt_rows = nrow(obj$dmt_rows),
            reaction_rows = nrow(obj$reac)
          )
          rm(obj); gc()
          details
        }
      )

###############################################################################
# END ORIGINAL FILE: 01A_EXTRACT_DIANA_25Q3.R
###############################################################################
    }, envir=.GlobalEnv),
    "01B_BUILD_COHORT.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01B_BUILD_COHORT.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01B_BUILD_COHORT.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01B_BUILD_COHORT.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      # Endpoint construction belongs to the cohort-building stage, not the DiAna
      # extraction stage. This also permits stage 01A to complete before licensed
      # MedDRA resources are supplied.
      initialize_endpoint_resources(required = TRUE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      cache_file <- candidate_cache_path(CFG$diana_release)
      run_checkpointed_stage(
        stage_id = "01B_BUILD_COHORT",
        script_path = SCRIPT_PATH,
        dependencies = "01A_EXTRACT_DIANA",
        required_files = cache_file,
        expected_outputs = c(analysis_cohort_path(), analysis_auxiliary_path()),
        fun = function() {
          release_obj <- readRDS(cache_file)
          demo_all <- release_obj$demo
          drug_all <- release_obj$drug
          reac_all <- release_obj$reac
          indi_all <- release_obj$indi
          outc_all <- release_obj$outc
          ther_all <- release_obj$ther
          dmt_all <- release_obj$dmt_rows
          rm(release_obj); gc()
      
          if (nrow(demo_all) == 0 || nrow(dmt_all) == 0) {
            stop("No disease-restricted MS DMT reports were extracted from DiAna ", CFG$diana_release, ".")
          }
      
          demo_all[, INIT_FDA_DATE := parse_faers_date(INIT_FDA_DT_RAW)$date]
          demo_all[, FDA_DATE := parse_faers_date(FDA_DT_RAW)$date]
          demo_all[, REPORT_DATE := fcoalesce(INIT_FDA_DATE, FDA_DATE)]
          window_diag <- data.table(
            diana_release=CFG$diana_release,
            requested_start=as.character(ANALYSIS_START_DATE),
            requested_end=as.character(ANALYSIS_END_DATE),
            candidate_reports_before_window=uniqueN(demo_all$PRIMARYID),
            reports_with_missing_report_date=sum(is.na(demo_all$REPORT_DATE)),
            reports_using_initial_fda_date=sum(!is.na(demo_all$INIT_FDA_DATE)),
            reports_before_start=sum(!is.na(demo_all$REPORT_DATE) & demo_all$REPORT_DATE < ANALYSIS_START_DATE),
            reports_after_end=sum(!is.na(demo_all$REPORT_DATE) & demo_all$REPORT_DATE > ANALYSIS_END_DATE)
          )
          window_keep_ids <- demo_all[
            is.na(REPORT_DATE) | (REPORT_DATE >= ANALYSIS_START_DATE & REPORT_DATE <= ANALYSIS_END_DATE),
            unique(PRIMARYID)
          ]
          demo_all <- demo_all[PRIMARYID %chin% window_keep_ids]
          drug_all <- drug_all[PRIMARYID %chin% window_keep_ids]
          reac_all <- reac_all[PRIMARYID %chin% window_keep_ids]
          indi_all <- indi_all[PRIMARYID %chin% window_keep_ids]
          outc_all <- outc_all[PRIMARYID %chin% window_keep_ids]
          ther_all <- ther_all[PRIMARYID %chin% window_keep_ids]
          dmt_all <- dmt_all[PRIMARYID %chin% window_keep_ids]
          window_diag[, candidate_reports_after_window := uniqueN(demo_all$PRIMARYID)]
          safe_write(window_diag, file.path(CFG$output_dir, "02_cohort", "DiAna_release_and_analysis_window_diagnostics.csv"))
      
          demo_all[, CASEID_CLEAN := fifelse(is.na(CASEID) | CASEID == "", PRIMARYID, CASEID)]
          demo_all[, CASEVERSION_CLEAN := fifelse(is.na(CASEVERSION), -1L, CASEVERSION)]
          setorder(demo_all, CASEID_CLEAN, CASEVERSION_CLEAN, FDA_DATE, PRIMARYID)
          latest_demo <- demo_all[, .SD[.N], by=CASEID_CLEAN]
          keep_ids <- unique(latest_demo$PRIMARYID)
      
          # DiAna provides two rule-based cross-case duplicate flags in DEMO.
          # RB_DUPLICATES is the more conservative rule: reports are grouped using
          # event date, demographic fields, reaction PT set and the complete drug-role
          # profile (PS/SS/C/I), and only the latest report in each group is retained.
          # RB_DUPLICATES_ONLY_SUSP is a more aggressive alternative based on the
          # suspected-drug profile.  The primary project cohort excludes RB_DUPLICATES;
          # the stricter suspected-drug flag is retained for sensitivity analysis.
          rb_complete_n <- sum(latest_demo$RB_DUPLICATES, na.rm=TRUE)
          rb_susp_n <- sum(latest_demo$RB_DUPLICATES_ONLY_SUSP, na.rm=TRUE)
          rb_susp_additional_n <- sum(!latest_demo$RB_DUPLICATES & latest_demo$RB_DUPLICATES_ONLY_SUSP, na.rm=TRUE)
      
          dedup_diag <- data.table(
            diana_release=CFG$diana_release,
            candidate_primaryids_before=uniqueN(demo_all$PRIMARYID),
            unique_caseids=uniqueN(demo_all$CASEID_CLEAN),
            retained_latest_primaryids=length(keep_ids),
            removed_followup_primaryids=uniqueN(demo_all$PRIMARYID)-length(keep_ids),
            diana_RB_duplicates_flagged=sum(demo_all$RB_DUPLICATES, na.rm=TRUE),
            diana_RB_duplicates_only_susp_flagged=sum(demo_all$RB_DUPLICATES_ONLY_SUSP, na.rm=TRUE),
            rb_complete_removed_after_caseversion=rb_complete_n,
            retained_after_rb_complete=sum(!latest_demo$RB_DUPLICATES, na.rm=TRUE),
            rb_susp_total_flagged_after_caseversion=rb_susp_n,
            rb_susp_additional_beyond_complete=rb_susp_additional_n,
            would_retain_after_rb_susp=sum(!latest_demo$RB_DUPLICATES_ONLY_SUSP, na.rm=TRUE),
            primary_rule_based_deduplication="exclude_RB_DUPLICATES"
          )
          safe_write(dedup_diag, file.path(CFG$output_dir, "02_cohort", "case_version_deduplication_diagnostics.csv"))
      
          latest_demo <- unique(latest_demo, by="PRIMARYID")
      
          # Apply the conservative DiAna rule-based deduplication before endpoint,
          # conmedication and scenario construction.  This is essential because
          # cross-case duplicates can have different CASEIDs and therefore are not
          # removed by ordinary case-version deduplication.
          rb_keep_ids <- latest_demo[is.na(RB_DUPLICATES) | RB_DUPLICATES == FALSE, unique(PRIMARYID)]
          latest_demo <- latest_demo[PRIMARYID %chin% rb_keep_ids]
          keep_ids <- rb_keep_ids
          drug_all <- unique(drug_all[PRIMARYID %chin% keep_ids])
          reac_all <- unique(reac_all[PRIMARYID %chin% keep_ids])
          indi_all <- unique(indi_all[PRIMARYID %chin% keep_ids])
          outc_all <- unique(outc_all[PRIMARYID %chin% keep_ids])
          ther_all <- unique(ther_all[PRIMARYID %chin% keep_ids])
          dmt_all <- unique(dmt_all[PRIMARYID %chin% keep_ids])
          rm(demo_all, rb_keep_ids); gc()
      
          ###############################################################################
          # 9. REPORT-LEVEL ENDPOINTS, OUTCOMES, CONMEDS AND EXPOSURES
          ###############################################################################
      
          # Endpoint flags.
          endpoint_long <- merge(reac_all[, .(PRIMARYID, PT_STD)], ENDPOINT_DICT,
                                 by.x="PT_STD", by.y="PT", all=FALSE, allow.cartesian=TRUE)
          endpoint_long <- unique(endpoint_long[, .(PRIMARYID, AE_group, value=1L)])
          endpoint_wide <- if (nrow(endpoint_long) > 0) {
            dcast(endpoint_long, PRIMARYID ~ AE_group, value.var="value", fun.aggregate=max, fill=0L)
          } else data.table(PRIMARYID=character())
          REQUIRED_ENDPOINT_COLUMNS <- unique(c(ENDPOINTS, "opportunistic_fungal_pjp",
            "progressive_multifocal_leukoencephalopathy", "hypogammaglobulinemia",
            "immunoglobulin_decreased_strict", "lymphopenia", "herpes_zoster"))
          for (ep in REQUIRED_ENDPOINT_COLUMNS) if (!ep %in% names(endpoint_wide)) endpoint_wide[, (ep) := 0L]
          endpoint_wide[, serious_opportunistic_excluding_PML := as.integer(
            get("opportunistic_fungal_pjp") == 1L & get("progressive_multifocal_leukoencephalopathy") == 0L
          )]
          ENDPOINTS_ANALYSIS <- c(ENDPOINTS, "serious_opportunistic_excluding_PML")
      
          # OUTC-coded seriousness proxies.
          outcome_wide <- if (nrow(outc_all) > 0) {
            outc_all[, .(
              outc_any = as.integer(.N > 0),
              death = as.integer(any(OUTC_COD %in% c("DE","DEATH"))),
              life_threatening = as.integer(any(OUTC_COD %in% c("LT","LIFE THREATENING"))),
              hospitalization = as.integer(any(OUTC_COD %in% c("HO","HOSPITALIZATION"))),
              disability = as.integer(any(OUTC_COD %in% c("DS","DISABILITY"))),
              congenital_anomaly = as.integer(any(OUTC_COD %in% c("CA","CONGENITAL ANOMALY"))),
              intervention_required = as.integer(any(OUTC_COD %in% c("RI","REQUIRED INTERVENTION")))
            ), by=PRIMARYID]
          } else data.table(PRIMARYID=keep_ids)
          for (nm in c("outc_any","death","life_threatening","hospitalization","disability","congenital_anomaly","intervention_required")) {
            if (!nm %in% names(outcome_wide)) outcome_wide[, (nm) := 0L]
          }
          outcome_wide[, death_or_life_threatening := pmax(death, life_threatening)]
          outcome_wide[, major_serious := pmax(death, life_threatening, hospitalization, disability)]
      
          # DMT mapping for all retained drug rows.
          dmt_name_map_all <- map_dmt_names(drug_all$SUBSTANCE_STD)
          drug_all <- merge(drug_all, dmt_name_map_all[, .(SUBSTANCE_STD, mapped_dmt_id=drug_id)],
                            by="SUBSTANCE_STD", all.x=TRUE)
      
          # Conmed mapping; one drug can belong to more than one category.
          conmed_maps <- vector("list", nrow(CONMED_DICT))
          unique_drug_names <- unique(drug_all$SUBSTANCE_STD)
          for (i in seq_len(nrow(CONMED_DICT))) {
            ak <- CONMED_DICT$alias_key[i]
            hit <- unique_drug_names[grepl(paste0(" ", ak, " "), paste0(" ", name_key(unique_drug_names), " "), fixed=TRUE)]
            if (length(hit) == 0) next
            conmed_maps[[i]] <- data.table(
              SUBSTANCE_STD=hit,
              conmed_category=CONMED_DICT$category[i],
              covariate_eligible=CONMED_DICT$covariate_eligible[i]
            )
          }
          conmed_map_all <- unique(rbindlist(conmed_maps, use.names=TRUE, fill=TRUE))
          if (ncol(conmed_map_all) == 0) {
            conmed_map_all <- data.table(SUBSTANCE_STD=character(), conmed_category=character(), covariate_eligible=logical())
          }
          conmed_long <- merge(drug_all, conmed_map_all, by="SUBSTANCE_STD", all=FALSE, allow.cartesian=TRUE)
      
          # Exclude clearly topical/local corticosteroid formulations from systemic flag.
          local_route_rx <- "TOPICAL|CUTANEOUS|DERMAL|OPHTHALMIC|OTIC|NASAL|INHAL|RECTAL|VAGINAL"
          local_name_rx <- "CREAM|OINTMENT|LOTION|EYE DROP|EAR DROP|NASAL SPRAY|INHALER|SHAMPOO"
          conmed_long[
            conmed_category %in% c("systemic_corticosteroid","high_dose_relapse_steroid_proxy") &
              (grepl(local_route_rx, ROUTE_STD) | grepl(local_name_rx, SUBSTANCE_STD) |
                 grepl(local_name_rx, DOSE_FORM_SUPP)),
            conmed_category := paste0(conmed_category, "_local_excluded")
          ]
      
          conmed_flags <- if (nrow(conmed_long) > 0) {
            any_flags <- conmed_long[!grepl("_local_excluded$", conmed_category), .(value_any=1L),
                                     by=.(PRIMARYID, conmed_category)]
            c_flags <- conmed_long[ROLE_COD == "C" & !grepl("_local_excluded$", conmed_category), .(value_C=1L),
                                   by=.(PRIMARYID, conmed_category)]
            aw <- if (nrow(any_flags) > 0) dcast(any_flags, PRIMARYID ~ conmed_category, value.var="value_any", fun.aggregate=max, fill=0L) else data.table(PRIMARYID=character())
            cw <- if (nrow(c_flags) > 0) dcast(c_flags, PRIMARYID ~ conmed_category, value.var="value_C", fun.aggregate=max, fill=0L) else data.table(PRIMARYID=character())
            setnames(aw, setdiff(names(aw), "PRIMARYID"), paste0("conmed_any_", setdiff(names(aw), "PRIMARYID")))
            setnames(cw, setdiff(names(cw), "PRIMARYID"), paste0("conmed_C_", setdiff(names(cw), "PRIMARYID")))
            merge(aw, cw, by="PRIMARYID", all=TRUE)
          } else data.table(PRIMARYID=keep_ids)
      
          report_drug_counts <- drug_all[, .(
            n_all_drug_rows=.N,
            n_unique_drug_names=uniqueN(SUBSTANCE_STD),
            n_concomitant_role_C=sum(ROLE_COD == "C", na.rm=TRUE),
            n_non_DMT_drug_names=uniqueN(SUBSTANCE_STD[is.na(mapped_dmt_id)])
          ), by=PRIMARYID]
      
          # Report-level indication summary.
          report_indi <- indi_all[, .(
            report_ms_indication=any(is_ms_indication(INDI_PT_STD)),
            all_indication_terms_report=paste(sort(unique(INDI_PT_STD[INDI_PT_STD != ""])), collapse="; "),
            ms_indication_terms_report=paste(sort(unique(INDI_PT_STD[is_ms_indication(INDI_PT_STD)])), collapse="; "),
            ms_subtype=classify_ms_subtype(INDI_PT_STD)
          ), by=PRIMARYID]
      
          # Retained DMT exposure rows and DMT multiplicity.
          exposure <- unique(dmt_all[ROLE_COD %in% c("PS","SS"), .(
            PRIMARYID, DRUG_SEQ, ROLE_COD, SUBSTANCE_STD, alias, ms_product_term,
            drug_id, drug_name, drug_class, analysis_tier, include_primary,
            include_approved_plus_rituximab, include_contemporary_plus_rituximab_mitox,
            include_extended_historical_DMT, include_frontiers_2026_universe,
            drug_linked_ms_indication,
            report_ms_indication, ms_evidence_primary, ms_evidence_broad,
            drug_linked_ms_terms, ms_indication_terms_report, all_indication_terms_report, ms_subtype
          )])
          exposure_counts <- exposure[, .(
            n_DMTs_PS_SS=uniqueN(drug_id),
            DMTs_PS_SS=paste(sort(unique(drug_id)), collapse="; "),
            n_DMTs_PS=uniqueN(drug_id[ROLE_COD == "PS"])
          ), by=PRIMARYID]
          exposure <- merge(exposure, exposure_counts, by="PRIMARYID", all.x=TRUE)
          exposure[, single_DMT_PS_SS := n_DMTs_PS_SS == 1L]
      
          # Demographics and report timing.
          latest_demo[, AGE_YEARS := fifelse(AGE_YEARS < 0 | AGE_YEARS > 120, NA_real_, AGE_YEARS)]
          latest_demo[, age_group := fcase(
            is.na(AGE_YEARS), "Unknown", AGE_YEARS < 18, "<18", AGE_YEARS < 40, "18-39",
            AGE_YEARS < 55, "40-54", AGE_YEARS < 65, "55-64", default="65+"
          )]
          latest_demo[, reporter_group := fcase(
            REPORTER_OCCUPATION %in% c("MD","PHYSICIAN"), "physician",
            REPORTER_OCCUPATION %in% c("PH","PHARMACIST"), "pharmacist",
            REPORTER_OCCUPATION %in% c("RN","NURSE"), "nurse",
            REPORTER_OCCUPATION %in% c("CN","CONSUMER"), "consumer",
            REPORTER_OCCUPATION %in% c("LW","LAWYER"), "lawyer",
            default="other_or_unknown"
          )]
          latest_demo[, report_year := suppressWarnings(as.integer(format(REPORT_DATE, "%Y")))]
          latest_demo[, report_period := period_from_year(report_year)]
      
          # Build analysis-ready report-drug cohort.
          cohort <- Reduce(function(x,y) merge(x,y,by="PRIMARYID",all.x=TRUE), list(
            exposure,
            latest_demo[, .(PRIMARYID, CASEID_CLEAN, CASEVERSION_CLEAN,
                            INIT_FDA_DATE, FDA_DATE, REPORT_DATE, EVENT_DT_RAW,
                            AGE_YEARS, age_group, SEX, reporter_group, REPORTER_COUNTRY,
                            PREMARKETING, LITERATURE, RB_DUPLICATES, RB_DUPLICATES_ONLY_SUSP,
                            DIANA_RELEASE, report_year, report_period)],
            report_indi,
            report_drug_counts,
            conmed_flags,
            endpoint_wide,
            outcome_wide
          ))
      
          # Resolve duplicate indication columns from exposure/report summary merges.
          for (base_nm in c("report_ms_indication","ms_subtype","ms_indication_terms_report","all_indication_terms_report")) {
            xnm <- paste0(base_nm, ".x"); ynm <- paste0(base_nm, ".y")
            if (xnm %in% names(cohort) || ynm %in% names(cohort)) {
              xv <- if (xnm %in% names(cohort)) cohort[[xnm]] else rep(NA, nrow(cohort))
              yv <- if (ynm %in% names(cohort)) cohort[[ynm]] else rep(NA, nrow(cohort))
              if (is.logical(xv) || is.logical(yv)) cohort[, (base_nm) := fifelse(!is.na(yv), yv, xv)]
              else cohort[, (base_nm) := fifelse(!is.na(yv) & yv != "", yv, xv)]
              cohort[, c(intersect(c(xnm,ynm), names(cohort))) := NULL]
            }
          }
      
          # Ensure every prespecified conmed category has both any-role and C-role columns.
          for (cat in unique(CONMED_DICT$category)) {
            for (prefix in c("conmed_any_", "conmed_C_")) {
              nm <- paste0(prefix, cat)
              if (!nm %in% names(cohort)) cohort[, (nm) := 0L]
            }
          }
      
          # Fill missing endpoint/outcome/conmed flags.
          flag_cols <- unique(c(
            ENDPOINTS_ANALYSIS,
            c("outc_any","death","life_threatening","hospitalization","disability",
              "congenital_anomaly","intervention_required","death_or_life_threatening","major_serious"),
            grep("^conmed_(any|C)_", names(cohort), value=TRUE)
          ))
          for (nm in flag_cols) {
            if (!nm %in% names(cohort)) cohort[, (nm) := 0L]
            set(cohort, which(is.na(cohort[[nm]])), nm, 0L)
            cohort[, (nm) := as.integer(get(nm) > 0)]
          }
      
          # Main co-medication covariates.
          cohort[, steroid_any := pmax(
            get("conmed_any_systemic_corticosteroid"),
            get("conmed_any_high_dose_relapse_steroid_proxy"),
            get("conmed_any_ACTH_relapse_therapy")
          )]
          cohort[, steroid_concomitant_C := pmax(
            get("conmed_C_systemic_corticosteroid"),
            get("conmed_C_high_dose_relapse_steroid_proxy"),
            get("conmed_C_ACTH_relapse_therapy")
          )]
          cohort[, other_immunosuppressant_C := pmax(
            get("conmed_C_other_conventional_immunosuppressant"),
            get("conmed_C_other_immunosuppressive_biologic")
          )]
          cohort[, polypharmacy_group := fcase(
            is.na(n_non_DMT_drug_names), "Unknown",
            n_non_DMT_drug_names == 0, "0",
            n_non_DMT_drug_names <= 2, "1-2",
            n_non_DMT_drug_names <= 5, "3-5",
            default="6+"
          )]
          cohort[, SEX := fifelse(is.na(SEX) | SEX == "", "Unknown", SEX)]
          cohort[, ms_subtype := fifelse(is.na(ms_subtype) | ms_subtype == "", "unknown", ms_subtype)]
          cohort[, reporter_group := fifelse(is.na(reporter_group) | reporter_group == "", "other_or_unknown", reporter_group)]
          cohort[, report_period := fifelse(is.na(report_period) | report_period == "", "Unknown", report_period)]
      
          # TTO based on THER linked to DMT sequence, with DRUG start as fallback.
          if (nrow(ther_all) > 0) {
            ther_all[, START_DATE := parse_faers_date(START_DT_RAW)$date]
            ther_all[, START_PRECISION := parse_faers_date(START_DT_RAW)$precision]
            dmt_ther <- merge(exposure[, .(PRIMARYID, DRUG_SEQ, drug_id)],
                              ther_all[, .(PRIMARYID, DRUG_SEQ, START_DATE, START_PRECISION, DIANA_TTO_DAYS)],
                              by=c("PRIMARYID","DRUG_SEQ"), all.x=TRUE)
            dmt_ther <- dmt_ther[, .(
              DMT_START_DATE=if (all(is.na(START_DATE))) as.IDate(NA_character_) else min(START_DATE, na.rm=TRUE),
              DMT_START_PRECISION=paste(sort(unique(START_PRECISION[!is.na(START_PRECISION)])), collapse=";"),
              DIANA_TTO_DAYS=if (all(is.na(DIANA_TTO_DAYS))) NA_real_ else min(DIANA_TTO_DAYS, na.rm=TRUE)
            ), by=.(PRIMARYID, drug_id)]
            cohort <- merge(cohort, dmt_ther, by=c("PRIMARYID","drug_id"), all.x=TRUE)
          } else {
            cohort[, `:=`(DMT_START_DATE=as.IDate(NA_character_), DMT_START_PRECISION=NA_character_, DIANA_TTO_DAYS=NA_real_)]
          }
          cohort[, EVENT_DATE := parse_faers_date(EVENT_DT_RAW)$date]
          cohort[, EVENT_DATE_PRECISION := parse_faers_date(EVENT_DT_RAW)$precision]
          cohort[, TTO_DAYS := as.numeric(EVENT_DATE - DMT_START_DATE)]
          cohort[is.na(TTO_DAYS), TTO_DAYS := DIANA_TTO_DAYS]
          cohort[TTO_DAYS < 0 | TTO_DAYS > 7305, TTO_DAYS := NA_real_]
      
          # Comprehensive DMT-presence QC across all prespecified scenarios.
          scenario_qc <- build_analysis_scenarios(cohort, write_summary = TRUE)
          dmt_presence <- rbindlist(lapply(names(scenario_qc), function(nm) {
            dd <- scenario_qc[[nm]]
            counts <- dd[, .(n_reports = uniqueN(PRIMARYID), n_rows = .N), by = drug_id]
            base <- DMT$master[, .(
              drug_id, drug_name, drug_class, analysis_tier, include_primary,
              include_approved_plus_rituximab, include_contemporary_plus_rituximab_mitox,
              include_extended_historical_DMT, include_frontiers_2026_universe
            )]
            out <- merge(base, counts, by = "drug_id", all.x = TRUE)
            out[is.na(n_reports), `:=`(n_reports = 0L, n_rows = 0L)]
            out[, scenario := nm]
            out[]
          }), use.names = TRUE, fill = TRUE)
          setcolorder(dmt_presence, c("scenario", setdiff(names(dmt_presence), "scenario")))
          safe_write(dmt_presence, file.path(CFG$output_dir, "02_cohort", "DMT_presence_by_scenario_QC.csv"))
      
          frontiers_presence <- dmt_presence[
            scenario == "SENS_PS_SS_SINGLE_FRONTIERS_2026_UNIVERSE_FULL" &
              include_frontiers_2026_universe == TRUE,
            .(drug_id, drug_name, n_reports, present = n_reports > 0L)
          ]
          safe_write(frontiers_presence, file.path(CFG$output_dir, "02_cohort", "Frontiers_2026_DMT_universe_presence_QC.csv"))
          if (any(!frontiers_presence$present)) {
            warning(
              "One or more DMTs in the Frontiers 2026 comparison universe have zero reports after MS/PS-SS/single-DMT restrictions: ",
              paste(frontiers_presence[!present, drug_name], collapse = ", "),
              ". This is reported as QC and is not automatically treated as a mapping failure."
            )
          }
      
          # Explicit dimethyl-fumarate presence QC before saving the cohort. The
          # sensitivity scenario is used as the required check because it accepts
          # report-level MS indication evidence and PS/SS attribution.
          dmf_qc <- rbindlist(lapply(names(scenario_qc), function(nm) {
            d <- scenario_qc[[nm]][drug_id == "DIMETHYL_FUMARATE"]
            data.table(
              scenario = nm,
              dimethyl_fumarate_reports = uniqueN(d$PRIMARYID),
              dimethyl_fumarate_rows = nrow(d)
            )
          }), use.names = TRUE, fill = TRUE)
          safe_write(dmf_qc, file.path(CFG$output_dir, "02_cohort", "dimethyl_fumarate_presence_QC.csv"))
          required_dmf <- dmf_qc[
            scenario == "SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS",
            dimethyl_fumarate_reports
          ]
          if (length(required_dmf) != 1L || is.na(required_dmf) || required_dmf == 0L) {
            stop(
              "Dimethyl fumarate is still absent from the contemporary PS/SS sensitivity cohort. ",
              "Inspect 01_extraction/fumarate_mapping_audit.csv and ",
              "02_cohort/dimethyl_fumarate_presence_QC.csv before continuing."
            )
          }
          rm(scenario_qc); gc()
      
          safe_write(cohort, file.path(CFG$output_dir, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.csv"))
          saveRDS(cohort, file.path(CFG$output_dir, "02_cohort", "MS_FAERS_analysis_ready_report_DMT_cohort.rds"), compress=TRUE)
      
      
          auxiliary <- list(
            drug_all = drug_all,
            ther_all = ther_all,
            conmed_long = conmed_long
          )
          saveRDS(auxiliary, analysis_auxiliary_path(), compress = TRUE)
          list(
            cohort_rds = analysis_cohort_path(),
            auxiliary_rds = analysis_auxiliary_path(),
            report_DMT_rows = nrow(cohort),
            unique_reports = uniqueN(cohort$PRIMARYID),
            n_DMTs = uniqueN(cohort$drug_id)
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01B_BUILD_COHORT.R
###############################################################################
    }, envir=.GlobalEnv),
    "01C_DESCRIPTIVE_AND_CONMEDS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01C_DESCRIPTIVE_AND_CONMEDS.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01C_DESCRIPTIVE_AND_CONMEDS.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01C_DESCRIPTIVE_AND_CONMEDS.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01C_DESCRIPTIVE_CONMEDS",
        script_path = SCRIPT_PATH,
        dependencies = "01B_BUILD_COHORT",
        required_files = c(analysis_cohort_path(), analysis_auxiliary_path()),
        expected_outputs = c(
          file.path(CFG$output_dir, "03_descriptive", "reports_and_conmeds_by_drug_and_scenario.csv"),
          file.path(CFG$output_dir, "06_conmeds", "conmedication_category_prevalence_by_DMT.csv"),
          file.path(CFG$output_dir, "06_conmeds", "systemic_steroid_ACTH_detailed_rows_with_timing.csv")
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = TRUE)
          auxiliary <- readRDS(analysis_auxiliary_path())
          drug_all <- auxiliary$drug_all
          ther_all <- auxiliary$ther_all
          conmed_long <- auxiliary$conmed_long
      
          primary_data <- SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]]
      
          # Small helpers used in this stage. Recent data.table versions require
          # every item in `by` to have either one value per row or to be an actual
          # grouping column. Therefore scenario/variable labels are appended after
          # aggregation rather than supplied as length-one constants inside `by`.
          pct_mean <- function(x) {
            x <- suppressWarnings(as.numeric(x))
            if (length(x) == 0L || all(is.na(x))) return(NA_real_)
            100 * mean(x, na.rm = TRUE)
          }
          baseline_component <- function(x, variable_name) {
            ans <- data.table(level = as.character(x))[, .(n = .N), by = level]
            ans[, variable := variable_name]
            setcolorder(ans, c("variable", "level", "n"))
            ans[]
          }
      
          # Drug/class exposure counts.
          drug_counts <- rbindlist(lapply(names(SCENARIOS), function(nm) {
            d <- SCENARIOS[[nm]]
            ans <- d[, .(
              n_reports = uniqueN(PRIMARYID),
              steroid_any_pct = pct_mean(steroid_any),
              steroid_C_pct = pct_mean(steroid_concomitant_C),
              other_immunosuppressant_C_pct = pct_mean(other_immunosuppressant_C)
            ), by = .(drug_id, drug_name, drug_class, analysis_tier)]
            ans[, scenario := nm]
            setcolorder(ans, c("scenario", "drug_id", "drug_name", "drug_class",
                               "analysis_tier", "n_reports", "steroid_any_pct",
                               "steroid_C_pct", "other_immunosuppressant_C_pct"))
            ans[]
          }), use.names = TRUE, fill = TRUE)
      
          class_counts <- rbindlist(lapply(names(SCENARIOS), function(nm) {
            d <- SCENARIOS[[nm]]
            ans <- d[, .(
              n_reports = uniqueN(PRIMARYID),
              n_drugs = uniqueN(drug_id),
              steroid_any_pct = pct_mean(steroid_any),
              steroid_C_pct = pct_mean(steroid_concomitant_C)
            ), by = .(drug_class)]
            ans[, scenario := nm]
            setcolorder(ans, c("scenario", "drug_class", "n_reports", "n_drugs",
                               "steroid_any_pct", "steroid_C_pct"))
            ans[]
          }), use.names = TRUE, fill = TRUE)
      
          safe_write(drug_counts, file.path(CFG$output_dir, "03_descriptive", "reports_and_conmeds_by_drug_and_scenario.csv"))
          safe_write(class_counts, file.path(CFG$output_dir, "03_descriptive", "reports_and_conmeds_by_class_and_scenario.csv"))
      
          # Baseline characteristics for primary scenario.
          baseline_long <- rbindlist(list(
            baseline_component(primary_data$age_group, "age_group"),
            baseline_component(primary_data$SEX, "sex"),
            baseline_component(primary_data$ms_subtype, "ms_subtype"),
            baseline_component(primary_data$report_period, "report_period"),
            baseline_component(primary_data$reporter_group, "reporter_group"),
            baseline_component(primary_data$polypharmacy_group, "polypharmacy_group"),
            baseline_component(primary_data$steroid_concomitant_C, "steroid_concomitant_C")
          ), use.names = TRUE, fill = TRUE)
          baseline_long[, percent := 100 * n / sum(n), by = variable]
          safe_write(baseline_long, file.path(CFG$output_dir, "03_descriptive", "primary_scenario_baseline_characteristics.csv"))
      
          # Top non-DMT medications co-reported with each index DMT.
          non_dmt_drugs <- unique(drug_all[is.na(mapped_dmt_id) & SUBSTANCE_STD != "", .(PRIMARYID, SUBSTANCE_STD, ROLE_COD)])
          index_for_conmed <- unique(primary_data[, .(PRIMARYID, drug_id, drug_name, drug_class)])
          top_conmeds <- merge(index_for_conmed, non_dmt_drugs, by="PRIMARYID", allow.cartesian=TRUE)
          top_conmeds <- top_conmeds[, .(n_reports=uniqueN(PRIMARYID)),
                                     by=.(drug_id, drug_name, drug_class, conmed=SUBSTANCE_STD, conmed_role=ROLE_COD)]
          top_conmeds[, rank := frank(-n_reports, ties.method="first"), by=.(drug_id, conmed_role)]
          safe_write(top_conmeds[rank <= 50], file.path(CFG$output_dir, "06_conmeds", "top_50_conmedications_by_index_DMT_and_role.csv"))
      
          # Conmed categories by DMT and by endpoint.
          conmed_category_long <- melt(primary_data,
            id.vars=c("PRIMARYID","drug_id","drug_name","drug_class"),
            measure.vars=grep("^conmed_(any|C)_", names(primary_data), value=TRUE),
            variable.name="conmed_flag", value.name="present")
          conmed_category_summary <- conmed_category_long[, .(
            n_reports = uniqueN(PRIMARYID),
            n_present = sum(as.integer(present), na.rm = TRUE),
            pct = pct_mean(present)
          ), by = .(drug_id, drug_name, drug_class, conmed_flag)]
          safe_write(conmed_category_summary, file.path(CFG$output_dir, "06_conmeds", "conmedication_category_prevalence_by_DMT.csv"))
      
          conmed_endpoint_summary <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
            primary_data[, {
              endpoint_flag <- get(ep)
              positive <- !is.na(endpoint_flag) & endpoint_flag == 1L
              .(
                endpoint = ep,
                endpoint_positive_reports = sum(positive),
                steroid_any_pct_endpoint_positive = pct_mean(steroid_any[positive]),
                steroid_C_pct_endpoint_positive = pct_mean(steroid_concomitant_C[positive]),
                other_immunosuppressant_C_pct_endpoint_positive = pct_mean(other_immunosuppressant_C[positive]),
                IVIG_pct_endpoint_positive = pct_mean(conmed_any_immunoglobulin_replacement[positive])
              )
            }, by = .(drug_id, drug_name, drug_class)]
          }), use.names = TRUE, fill = TRUE)
          safe_write(conmed_endpoint_summary, file.path(CFG$output_dir, "06_conmeds", "conmedication_prevalence_within_endpoint_positive_reports.csv"))
      
      
          # Detailed systemic steroid/ACTH rows, including role, route and available timing.
          steroid_detail <- unique(conmed_long[
            conmed_category %in% c("systemic_corticosteroid", "ACTH_relapse_therapy"),
            .(PRIMARYID, DRUG_SEQ, steroid_name=SUBSTANCE_STD, steroid_role=ROLE_COD,
              steroid_route=ROUTE_STD, steroid_dose_form=DOSE_FORM_SUPP,
              steroid_category=conmed_category,
              steroid_start_raw=DRUG_START_RAW, steroid_end_raw=DRUG_END_RAW)
          ])
          if (nrow(steroid_detail) > 0 && nrow(ther_all) > 0) {
            steroid_detail <- merge(
              steroid_detail,
              ther_all[, .(PRIMARYID, DRUG_SEQ, ther_start_raw=START_DT_RAW, ther_end_raw=END_DT_RAW)],
              by=c("PRIMARYID","DRUG_SEQ"), all.x=TRUE
            )
          } else {
            steroid_detail[, `:=`(ther_start_raw=NA_character_, ther_end_raw=NA_character_)]
          }
          steroid_detail[, steroid_start_source := fifelse(!is.na(ther_start_raw) & ther_start_raw != "", ther_start_raw, steroid_start_raw)]
          steroid_detail[, steroid_end_source := fifelse(!is.na(ther_end_raw) & ther_end_raw != "", ther_end_raw, steroid_end_raw)]
          steroid_detail[, steroid_start_date := parse_faers_date(steroid_start_source)$date]
          steroid_detail[, steroid_start_precision := parse_faers_date(steroid_start_source)$precision]
          steroid_detail[, steroid_end_date := parse_faers_date(steroid_end_source)$date]
      
          steroid_detail_indexed <- merge(
            primary_data[, unique(c("PRIMARYID","drug_id","drug_name","drug_class","EVENT_DATE","EVENT_DATE_PRECISION", ENDPOINTS_ANALYSIS)), with=FALSE],
            steroid_detail, by="PRIMARYID", all=FALSE, allow.cartesian=TRUE
          )
          if (nrow(steroid_detail_indexed) > 0) {
            steroid_detail_indexed[, steroid_start_to_event_days := as.numeric(EVENT_DATE - steroid_start_date)]
            steroid_detail_indexed[, steroid_started_before_or_on_event := as.integer(
              !is.na(steroid_start_date) & !is.na(EVENT_DATE) & steroid_start_date <= EVENT_DATE
            )]
            steroid_detail_indexed[, steroid_active_at_event_proxy := as.integer(
              !is.na(steroid_start_date) & !is.na(EVENT_DATE) & steroid_start_date <= EVENT_DATE &
                (is.na(steroid_end_date) | steroid_end_date >= EVENT_DATE)
            )]
          }
          safe_write(steroid_detail_indexed, file.path(CFG$output_dir, "06_conmeds", "systemic_steroid_ACTH_detailed_rows_with_timing.csv"))
      
          steroid_endpoint_strata <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
            primary_data[, .(
              endpoint = ep,
              n_reports = .N,
              endpoint_events = sum(get(ep), na.rm = TRUE),
              endpoint_pct = pct_mean(get(ep))
            ), by = .(drug_id, drug_name, drug_class, steroid_concomitant_C)]
          }), use.names = TRUE, fill = TRUE)
          safe_write(steroid_endpoint_strata, file.path(CFG$output_dir, "06_conmeds", "endpoint_rates_stratified_by_concomitant_steroid_and_DMT.csv"))
      
      
          list(
            primary_reports = uniqueN(primary_data$PRIMARYID),
            drug_count_rows = nrow(drug_counts),
            detailed_steroid_rows = nrow(steroid_detail_indexed)
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01C_DESCRIPTIVE_AND_CONMEDS.R
###############################################################################
    }, envir=.GlobalEnv),
    "01D_DISPROPORTIONALITY.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01D_DISPROPORTIONALITY.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01D_DISPROPORTIONALITY.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01D_DISPROPORTIONALITY.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01D_DISPROPORTIONALITY",
        script_path = SCRIPT_PATH,
        dependencies = "01B_BUILD_COHORT",
        required_files = analysis_cohort_path(),
        expected_outputs = file.path(
          CFG$output_dir, "04_disproportionality", "all_scenarios_drug_class_disproportionality.csv"
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
      
          # Additional deduplication sensitivity.  Stage 01B has already excluded
          # DiAna RB_DUPLICATES.  RB_DUPLICATES_ONLY_SUSP is a strict superset in the
          # 25Q3 data and removes additional reports whose suspected-drug profiles,
          # demographics, event date and reactions identify them as likely duplicates.
          # These sensitivity scenarios are intentionally limited to disproportionality
          # analysis so they do not materially extend the expensive adjusted-model run.
          if ("PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" %in% names(SCENARIOS)) {
            SCENARIOS[["SENS_DEDUP_RB_SUSP_PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]] <-
              SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]][is.na(RB_DUPLICATES_ONLY_SUSP) | RB_DUPLICATES_ONLY_SUSP == FALSE]
          }
          if ("SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS" %in% names(SCENARIOS)) {
            SCENARIOS[["SENS_DEDUP_RB_SUSP_PS_SS_SINGLE_CONTEMPORARY_2012PLUS"]] <-
              SCENARIOS[["SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS"]][is.na(RB_DUPLICATES_ONLY_SUSP) | RB_DUPLICATES_ONLY_SUSP == FALSE]
          }
      
          calc_signal_metrics <- function(a,b,c,d) {
            cc <- if (any(c(a,b,c,d) == 0)) 0.5 else 0
            a2 <- a+cc; b2 <- b+cc; c2 <- c+cc; d2 <- d+cc
            ror <- (a2*d2)/(b2*c2)
            se <- sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
            prr <- (a2/(a2+b2))/(c2/(c2+d2))
            chisq <- (a2+b2+c2+d2)*(a2*d2-b2*c2)^2/((a2+b2)*(c2+d2)*(a2+c2)*(b2+d2))
            N <- a2+b2+c2+d2
            ic <- log2((a2/N)/(((a2+b2)/N)*((a2+c2)/N)))
            # The delta-method variance used for the IC can become slightly negative
            # for a small number of very sparse/extreme 2x2 tables.  A negative
            # variance is not interpretable; do not clamp it to zero because that
            # would create an artificially narrow confidence interval.  Instead,
            # retain the IC point estimate and mark its CI as unavailable for that cell.
            var_ic <- 1/a2 - 1/(a2+b2) - 1/(a2+c2) + 1/N
            seic <- if (is.finite(var_ic) && var_ic >= 0) sqrt(var_ic)/(log(2)) else NA_real_
            list(ROR=ror, ROR025=exp(log(ror)-1.96*se), ROR975=exp(log(ror)+1.96*se),
                 PRR=prr, CHISQ=chisq, IC=ic, IC025=if (is.finite(seic)) ic-1.96*seic else NA_real_,
                 IC975=if (is.finite(seic)) ic+1.96*seic else NA_real_)
          }
      
          run_disproportionality <- function(d, scenario, entity=c("drug","class"), comparator_mode="all_other") {
            entity <- match.arg(entity)
            idcol <- if (entity == "drug") "drug_id" else "drug_class"
            entities <- unique(d[[idcol]])
            all_ids <- unique(d$PRIMARYID)
            out <- list()
            for (ent in entities) {
              target_ids <- unique(d[get(idcol) == ent, PRIMARYID])
              if (length(target_ids) < CFG$minimum_target_reports_signal) next
              if (comparator_mode == "platform_reference") {
                platform_ids <- unique(d[drug_class %in% c("interferon","glatiramer"), PRIMARYID])
                comparator_ids <- setdiff(platform_ids, target_ids)
              } else {
                comparator_ids <- setdiff(all_ids, target_ids)
              }
              if (length(comparator_ids) < CFG$minimum_target_reports_signal) next
              for (ep in ENDPOINTS_ANALYSIS) {
                event_ids <- unique(d[get(ep) == 1L, PRIMARYID])
                a <- sum(target_ids %chin% event_ids); b <- length(target_ids)-a
                c <- sum(comparator_ids %chin% event_ids); dd <- length(comparator_ids)-c
                m <- calc_signal_metrics(a,b,c,dd)
                ror_flag <- isTRUE(a >= CFG$minimum_event_cases_signal && is.finite(m$ROR025) && m$ROR025 > 1)
                prr_flag <- isTRUE(a >= CFG$minimum_event_cases_signal && is.finite(m$PRR) && is.finite(m$CHISQ) && m$PRR >= 2 && m$CHISQ >= 4)
                # If the IC confidence interval is undefined, treat the IC algorithm as
                # unavailable (FALSE), while preserving the ROR and PRR evidence.
                ic_flag <- isTRUE(a >= CFG$minimum_event_cases_signal && is.finite(m$IC025) && m$IC025 > 0)
                pos <- sum(c(ror_flag, prr_flag, ic_flag), na.rm = TRUE)
                out[[length(out)+1]] <- data.table(
                  scenario=scenario, entity_type=entity, entity=ent, comparator_mode=comparator_mode,
                  target_reports=length(target_ids), comparator_reports=length(comparator_ids),
                  endpoint=ep, a=a,b=b,c=c,d=dd,
                  ROR=m$ROR,ROR025=m$ROR025,ROR975=m$ROR975,PRR=m$PRR,CHISQ=m$CHISQ,
                  IC=m$IC,IC025=m$IC025,IC975=m$IC975,
                  ROR_signal=ror_flag,PRR_signal=prr_flag,IC_signal=ic_flag,
                  positive_algorithms=pos,
                  strict_project_signal=(a >= CFG$minimum_event_cases_signal) & (ror_flag | pos >= 2),
                  very_strict_signal=(a >= CFG$minimum_event_cases_signal) & ror_flag & pos >= 2
                )
              }
            }
            ans <- rbindlist(out, use.names=TRUE, fill=TRUE)
            if (nrow(ans) > 0) ans[, FDR_ROR := p.adjust(2*pnorm(-abs(log(ROR)/((log(ROR975)-log(ROR025))/(2*1.96)))), method="BH"), by=endpoint]
            ans
          }
      
          signal_results <- list()
          for (nm in names(SCENARIOS)) {
            d <- SCENARIOS[[nm]]
            if (nrow(d) == 0) next
            signal_results[[paste(nm,"drug",sep="__")]] <- run_disproportionality(d,nm,"drug","all_other")
            signal_results[[paste(nm,"class",sep="__")]] <- run_disproportionality(d,nm,"class","all_other")
            signal_results[[paste(nm,"drug_platform",sep="__")]] <- run_disproportionality(d,nm,"drug","platform_reference")
          }
          signal_all <- rbindlist(signal_results, use.names=TRUE, fill=TRUE)
          safe_write(signal_all, file.path(CFG$output_dir, "04_disproportionality", "all_scenarios_drug_class_disproportionality.csv"))
      
      
          list(
            result_rows = nrow(signal_all),
            strict_signals = if (nrow(signal_all)) sum(signal_all$strict_project_signal, na.rm = TRUE) else 0L
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01D_DISPROPORTIONALITY.R
###############################################################################
    }, envir=.GlobalEnv),
    "01E_ADJUSTED_MODELS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01E_ADJUSTED_MODELS.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01E_ADJUSTED_MODELS.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01E_ADJUSTED_MODELS.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01E_ADJUSTED_MODELS",
        script_path = SCRIPT_PATH,
        dependencies = "01B_BUILD_COHORT",
        required_files = analysis_cohort_path(),
        expected_outputs = file.path(
          CFG$output_dir, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv"
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          sys.source(file.path(PROJECT_ROOT, "R", "common", "02_model_helpers_25Q3_v4.R"), envir = environment())
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
      
          adjusted_all <- data.table()
          if (isTRUE(CFG$run_adjusted_models)) {
            adj_list <- list()
            for (nm in intersect(names(SCENARIOS), CFG$adjusted_scenarios)) {
              d <- SCENARIOS[[nm]]
              if (nrow(d)==0) next
              log_msg("Adjusted models: ", nm)
              adj_list[[paste0(nm,"_drug")]] <- run_adjusted_entity_models(d,nm,"drug")
              adj_list[[paste0(nm,"_class")]] <- run_adjusted_entity_models(d,nm,"class")
            }
            adjusted_all <- rbindlist(adj_list, use.names=TRUE, fill=TRUE)
          }
          safe_write(adjusted_all, file.path(CFG$output_dir, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv"))
      
          list(
            models_enabled = isTRUE(CFG$run_adjusted_models),
            result_rows = nrow(adjusted_all),
            model_errors = if (nrow(adjusted_all) && "error" %in% names(adjusted_all)) sum(!is.na(adjusted_all$error) & adjusted_all$error != "") else 0L
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01E_ADJUSTED_MODELS.R
###############################################################################
    }, envir=.GlobalEnv),
    "01F_SERIOUSNESS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01F_SERIOUSNESS.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01F_SERIOUSNESS.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01F_SERIOUSNESS.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01F_SERIOUSNESS",
        script_path = SCRIPT_PATH,
        dependencies = "01B_BUILD_COHORT",
        required_files = analysis_cohort_path(),
        expected_outputs = c(
          file.path(CFG$output_dir, "07_seriousness", "OUTC_seriousness_proportions_by_DMT_and_endpoint.csv"),
          file.path(CFG$output_dir, "07_seriousness", "conditional_endpoint_positive_seriousness_models.csv")
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          sys.source(file.path(PROJECT_ROOT, "R", "common", "02_model_helpers_25Q3_v4.R"), envir = environment())
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
          primary_data <- SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]]
      
          seriousness_desc <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
            primary_data[get(ep)==1, .(
              endpoint=ep, n_endpoint_reports=.N,
              any_OUTC_pct=100*mean(outc_any), hospitalization_pct=100*mean(hospitalization),
              major_serious_pct=100*mean(major_serious), death_LT_pct=100*mean(death_or_life_threatening)
            ), by=.(drug_id,drug_name,drug_class)]
          }), use.names=TRUE, fill=TRUE)
          safe_write(seriousness_desc, file.path(CFG$output_dir, "07_seriousness", "OUTC_seriousness_proportions_by_DMT_and_endpoint.csv"))
      
          seriousness_models <- data.table()
          if (isTRUE(CFG$run_seriousness_models) && nrow(primary_data)>0) {
            s_list <- list()
            for (ep in ENDPOINTS_ANALYSIS) {
              d_ep <- primary_data[get(ep)==1 & outc_any==1]
              if (nrow(d_ep)<50) next
              for (outcome in c("hospitalization","major_serious","death_or_life_threatening")) {
                if (sum(d_ep[[outcome]])<20 || sum(d_ep[[outcome]]==0)<20) next
                for (ent in unique(d_ep$drug_class)) {
                  dd <- copy(d_ep); dd[, target_exposure := as.integer(drug_class==ent)]
                  if (sum(dd$target_exposure)<20) next
                  rr <- fit_binary_model(dd,outcome,"target_exposure","conditional_endpoint_positive_seriousness",use_steroid=TRUE,interaction=FALSE)
                  if (!is.null(rr)) {
                    rr[, `:=`(endpoint=ep,seriousness_outcome=outcome,entity_type="class",entity=ent,
                              endpoint_positive_reports=nrow(dd))]
                    s_list[[length(s_list)+1]] <- rr
                  }
                }
              }
            }
            seriousness_models <- rbindlist(s_list,use.names=TRUE,fill=TRUE)
            if (nrow(seriousness_models)>0) seriousness_models[, FDR:=p.adjust(p_value,"BH"),by=seriousness_outcome]
          }
          safe_write(seriousness_models, file.path(CFG$output_dir, "07_seriousness", "conditional_endpoint_positive_seriousness_models.csv"))
      
          list(
            seriousness_models_enabled = isTRUE(CFG$run_seriousness_models),
            descriptive_rows = nrow(seriousness_desc),
            model_rows = nrow(seriousness_models)
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01F_SERIOUSNESS.R
###############################################################################
    }, envir=.GlobalEnv),
    "01G_TTO_AND_TRENDS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01G_TTO_AND_TRENDS.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01G_TTO_AND_TRENDS.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01G_TTO_AND_TRENDS.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01G_TTO_TRENDS",
        script_path = SCRIPT_PATH,
        dependencies = "01B_BUILD_COHORT",
        required_files = analysis_cohort_path(),
        expected_outputs = c(
          file.path(CFG$output_dir, "08_time_to_onset", "TTO_summary_by_DMT_and_endpoint.csv"),
          file.path(CFG$output_dir, "03_descriptive", "annual_report_counts_by_DMT.csv"),
          file.path(CFG$output_dir, "03_descriptive", "annual_endpoint_reporting_by_DMT_class.csv")
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
          primary_data <- SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]]
      
          tto_summary <- data.table()
          if (isTRUE(CFG$run_tto_analysis)) {
            tto_summary <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
              primary_data[get(ep)==1 & is.finite(TTO_DAYS), .(
                endpoint=ep, n_TTO=.N, median_days=median(TTO_DAYS),
                Q1_days=quantile(TTO_DAYS,0.25), Q3_days=quantile(TTO_DAYS,0.75),
                min_days=min(TTO_DAYS), max_days=max(TTO_DAYS),
                percent_with_day_precision=100*mean(EVENT_DATE_PRECISION=="day" & grepl("day",DMT_START_PRECISION))
              ), by=.(drug_id,drug_name,drug_class)]
            }), use.names=TRUE, fill=TRUE)
            safe_write(tto_summary, file.path(CFG$output_dir, "08_time_to_onset", "TTO_summary_by_DMT_and_endpoint.csv"))
      
            tto_class_tests <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
              dd <- primary_data[get(ep)==1 & is.finite(TTO_DAYS)]
              if (nrow(dd)<20 || uniqueN(dd$drug_class)<2) return(NULL)
              kt <- tryCatch(kruskal.test(TTO_DAYS ~ drug_class, data=dd), error=function(e) NULL)
              if (is.null(kt)) return(NULL)
              data.table(endpoint=ep,n=nrow(dd),n_classes=uniqueN(dd$drug_class),
                         kruskal_chisq=unname(kt$statistic),df=unname(kt$parameter),p_value=kt$p.value)
            }), use.names=TRUE, fill=TRUE)
            if (nrow(tto_class_tests)>0) tto_class_tests[,FDR:=p.adjust(p_value,"BH")]
            safe_write(tto_class_tests, file.path(CFG$output_dir, "08_time_to_onset", "TTO_class_kruskal_tests.csv"))
          } else {
            stale_test_file <- file.path(CFG$output_dir, "08_time_to_onset", "TTO_class_kruskal_tests.csv")
            if (file.exists(stale_test_file)) unlink(stale_test_file)
          }
          safe_write(tto_summary, file.path(CFG$output_dir, "08_time_to_onset", "TTO_summary_by_DMT_and_endpoint.csv"))
      
          ###############################################################################
          # 16. CALENDAR-TIME AND REPORTING-TREND OUTPUTS
          ###############################################################################
      
          trend_counts <- primary_data[, .(n_reports=uniqueN(PRIMARYID),
                                           steroid_C_pct=100*mean(steroid_concomitant_C)),
                                       by=.(report_year,drug_id,drug_name,drug_class)]
          safe_write(trend_counts, file.path(CFG$output_dir, "03_descriptive", "annual_report_counts_by_DMT.csv"))
          trend_endpoints <- rbindlist(lapply(ENDPOINTS_ANALYSIS, function(ep) {
            primary_data[, .(endpoint=ep,n_reports=.N,n_events=sum(get(ep)),event_pct=100*mean(get(ep))),
                         by=.(report_year,drug_class)]
          }), use.names=TRUE, fill=TRUE)
          safe_write(trend_endpoints, file.path(CFG$output_dir, "03_descriptive", "annual_endpoint_reporting_by_DMT_class.csv"))
      
      
          list(
            TTO_enabled = isTRUE(CFG$run_tto_analysis),
            TTO_summary_rows = nrow(tto_summary),
            annual_trend_rows = nrow(trend_counts)
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01G_TTO_AND_TRENDS.R
###############################################################################
    }, envir=.GlobalEnv),
    "01H_FIGURES_AND_FINALIZE.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01H_FIGURES_AND_FINALIZE.R
###############################################################################
      # Checkpointed MS FAERS analysis stage: 01H_FIGURES_AND_FINALIZE.R
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("01H_FIGURES_AND_FINALIZE.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "03_stage_runtime_25Q3_v4.R"), chdir = FALSE)
      
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      run_checkpointed_stage(
        stage_id = "01H_FIGURES_FINALIZE",
        script_path = SCRIPT_PATH,
        dependencies = c(
          "01B_BUILD_COHORT", "01C_DESCRIPTIVE_CONMEDS", "01D_DISPROPORTIONALITY", "01E_ADJUSTED_MODELS",
          "01F_SERIOUSNESS", "01G_TTO_TRENDS"
        ),
        required_files = analysis_cohort_path(),
        expected_outputs = c(
          file.path(CFG$output_dir, "OUTPUT_INDEX.csv"),
          file.path(CFG$output_dir, "10_logs", "sessionInfo.txt")
        ),
        fun = function() {
          cohort <- load_analysis_cohort()
          ENDPOINTS_ANALYSIS <- get_endpoints_analysis(cohort)
          SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
          primary_data <- SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]]
      
          read_optional_csv <- function(path) {
            if (!file.exists(path) || file.info(path)$size == 0) return(data.table())
            tryCatch(fread(path), error = function(e) data.table())
          }
          signal_all <- read_optional_csv(file.path(CFG$output_dir, "04_disproportionality", "all_scenarios_drug_class_disproportionality.csv"))
          adjusted_all <- read_optional_csv(file.path(CFG$output_dir, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv"))
          drug_counts <- read_optional_csv(file.path(CFG$output_dir, "03_descriptive", "reports_and_conmeds_by_drug_and_scenario.csv"))
      
          # Preserve safe zero-row schemas when optional analyses are disabled or yield no rows.
          ensure_columns <- function(dt, columns) {
            for (nm in columns) if (!nm %in% names(dt)) dt[, (nm) := vector("logical", .N)]
            dt
          }
          signal_all <- ensure_columns(signal_all, c(
            "scenario", "entity_type", "comparator_mode", "entity", "endpoint",
            "ROR", "strict_project_signal"
          ))
          adjusted_all <- ensure_columns(adjusted_all, c(
            "scenario", "entity_type", "model_label", "term", "OR", "OR025",
            "OR975", "target_event_cases", "p_value", "entity", "endpoint"
          ))
          drug_counts <- ensure_columns(drug_counts, c(
            "scenario", "n_reports", "drug_name", "steroid_C_pct"
          ))
      
          save_plot <- function(p, name, w=10, h=7) {
            ggsave(file.path(CFG$output_dir,"09_figures",paste0(name,".pdf")),p,width=w,height=h,units="in")
            ggsave(file.path(CFG$output_dir,"09_figures",paste0(name,".png")),p,width=w,height=h,units="in",dpi=300)
          }
      
          if (isTRUE(CFG$make_figures)) {
            # Drug x endpoint ROR heatmap, primary scenario.
            heat <- signal_all[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" &
                               entity_type=="drug" & comparator_mode=="all_other"]
            if (nrow(heat)>0) {
              heat[, log2_ROR_capped := pmax(-4,pmin(4,log2(ROR)))]
              heat <- merge(heat,DMT$master[,.(drug_id,drug_name,drug_class)],by.x="entity",by.y="drug_id",all.x=TRUE)
              heat[, drug_label := factor(drug_name, levels=unique(heat[order(drug_class, drug_name), drug_name]))]
              p <- ggplot(heat,aes(x=endpoint,y=drug_label,fill=log2_ROR_capped))+
                geom_tile()+
                geom_point(data=heat[strict_project_signal==TRUE],shape=21,size=1.5,fill="black")+
                scale_fill_gradient2(midpoint=0,limits=c(-4,4),name="Capped log2(ROR)")+
                labs(x=NULL,y=NULL,title="MS DMT immune-deficiency and infection reporting landscape",
                     subtitle="Primary PS-only, single-DMT, contemporary-treatment scenario; dots indicate project strict signals")+
                theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())
              save_plot(p,"Figure_signal_heatmap_primary",13,10)
            }
      
            # Steroid co-reporting prevalence.
            sd <- drug_counts[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" & n_reports>=20]
            if (nrow(sd)>0) {
              p <- ggplot(sd,aes(x=reorder(drug_name,steroid_C_pct),y=steroid_C_pct))+
                geom_col()+coord_flip()+
                labs(x=NULL,y="Reports with concomitant-role systemic steroid/ACTH (%)",
                     title="Concomitant corticosteroid reporting across MS DMTs")+
                theme_minimal(base_size=11)
              save_plot(p,"Figure_concomitant_steroid_prevalence",9,8)
            }
      
            # Adjusted forest plot for core models.
            if (nrow(adjusted_all)>0) {
              fp <- adjusted_all[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" &
                                 entity_type=="drug" & model_label=="core_demographic_calendar" &
                                 term=="exposure_x" & is.finite(OR) & target_event_cases>=3]
              fp <- head(fp[order(p_value)], 40)
              if (nrow(fp)>0) {
                fp[, label:=paste(entity,endpoint,sep=" | ")]
                p <- ggplot(fp,aes(x=OR,y=reorder(label,OR)))+geom_point()+
                  geom_errorbarh(aes(xmin=OR025,xmax=OR975),height=0.15)+
                  geom_vline(xintercept=1,linetype=2)+scale_x_log10()+
                  labs(x="Adjusted reporting OR (log scale)",y=NULL,
                       title="Top adjusted drug–endpoint associations",
                       subtitle="Core demographic and calendar-time model")+
                  theme_minimal(base_size=9)
                save_plot(p,"Figure_adjusted_forest_top40",10,11)
              }
            }
      
            # Endpoint-positive TTO.
            if (isTRUE(CFG$run_tto_analysis)) {
              td <- primary_data[is.finite(TTO_DAYS) & (hypogammaglobulinemia==1 | immunoglobulin_decreased_strict==1 |
                                                        lymphopenia==1 | progressive_multifocal_leukoencephalopathy==1 |
                                                        herpes_zoster==1)]
              if (nrow(td)>20) {
                td[, endpoint_display := fcase(
                  progressive_multifocal_leukoencephalopathy==1,"PML",
                  hypogammaglobulinemia==1,"Hypogammaglobulinemia",
                  immunoglobulin_decreased_strict==1,"Strict Ig decrease",
                  lymphopenia==1,"Lymphopenia",
                  herpes_zoster==1,"Herpes zoster",
                  default="Other")]
                p <- ggplot(td,aes(x=endpoint_display,y=TTO_DAYS))+geom_boxplot(outlier.shape=NA)+
                  coord_cartesian(ylim=c(0,quantile(td$TTO_DAYS,0.95,na.rm=TRUE)))+
                  labs(x=NULL,y="Time to onset (days)",title="Time-to-onset distributions for selected immune endpoints")+
                  theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=30,hjust=1))
                save_plot(p,"Figure_selected_endpoint_TTO",10,6)
              }
            }
          }
      
      
      
          writeLines(capture.output(sessionInfo()), file.path(CFG$output_dir, "10_logs", "sessionInfo.txt"))
          saveRDS(CFG, file.path(CFG$output_dir, "10_logs", "analysis_configuration.rds"))
      
          final_index <- data.table(
            output_group = c(
              "cohort", "dictionaries", "descriptive", "conmedications", "disproportionality",
              "adjusted_models", "seriousness", "time_to_onset", "figures", "checkpoints"
            ),
            directory = c(
              "02_cohort", "00_dictionaries", "03_descriptive", "06_conmeds", "04_disproportionality",
              "05_adjusted_models", "07_seriousness", "08_time_to_onset", "09_figures", "10_logs/checkpoints"
            )
          )
          safe_write(final_index, file.path(CFG$output_dir, "OUTPUT_INDEX.csv"))
          log_msg("MS FAERS immune-deficiency analysis completed. Output directory: ", CFG$output_dir)
          log_msg("Primary cohort reports: ", uniqueN(primary_data$PRIMARYID), "; DMTs: ", uniqueN(primary_data$drug_id))
          log_msg("Endpoints analyzed: ", paste(ENDPOINTS_ANALYSIS, collapse = ", "))
      
          list(
            figures_enabled = isTRUE(CFG$make_figures),
            primary_reports = uniqueN(primary_data$PRIMARYID),
            primary_DMTs = uniqueN(primary_data$drug_id),
            output_index = file.path(CFG$output_dir, "OUTPUT_INDEX.csv")
          )
        }
      )

###############################################################################
# END ORIGINAL FILE: 01H_FIGURES_AND_FINALIZE.R
###############################################################################
    }, envir=.GlobalEnv),
    "01_RUN_ANALYSIS.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 01_RUN_ANALYSIS.R
###############################################################################
      # Checkpointed master runner.
      # Each analytical stage is launched in a fresh R process. Completed stages are
      # skipped when their code/configuration and dependencies are unchanged.
      #
      # Examples:
      #   source("01_RUN_ANALYSIS.R")
      #   Rscript 01_RUN_ANALYSIS.R
      #   Rscript 01_RUN_ANALYSIS.R --from=01E
      #   Rscript 01_RUN_ANALYSIS.R --from=01D --to=01F --force
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      launcher <- find_this_file("01_RUN_ANALYSIS.R")
      project_root <- dirname(launcher)
      setwd(project_root)
      
      steps <- c(
        "01A_EXTRACT_DIANA_25Q3.R",
        "01B_BUILD_COHORT.R",
        "01C_DESCRIPTIVE_AND_CONMEDS.R",
        "01D_DISPROPORTIONALITY.R",
        "01E_ADJUSTED_MODELS.R",
        "01F_SERIOUSNESS.R",
        "01G_TTO_AND_TRENDS.R",
        "01H_FIGURES_AND_FINALIZE.R"
      )
      
      args <- commandArgs(trailingOnly = TRUE)
      get_opt <- function(prefix) {
        x <- grep(paste0("^", prefix, "="), args, value = TRUE)
        if (length(x)) sub(paste0("^", prefix, "="), "", x[1]) else NA_character_
      }
      from <- toupper(get_opt("--from"))
      to <- toupper(get_opt("--to"))
      force <- any(args == "--force")
      list_only <- any(args == "--list")
      step_keys <- toupper(sub("_.*$", "", steps))
      
      if (list_only) {
        cat(paste(sprintf("%s  %s", step_keys, steps), collapse = "\n"), "\n")
      } else {
        start_idx <- if (is.na(from)) 1L else match(from, step_keys)
        end_idx <- if (is.na(to)) length(steps) else match(to, step_keys)
        if (is.na(start_idx)) stop("Unknown --from stage: ", from, ". Use --list.")
        if (is.na(end_idx)) stop("Unknown --to stage: ", to, ". Use --list.")
        if (start_idx > end_idx) stop("--from must not occur after --to.")
      
        rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
        if (!file.exists(rscript)) stop("Could not locate Rscript at: ", rscript)
      
        selected <- steps[start_idx:end_idx]
        for (script in selected) {
          cat("\n================================================================\n")
          cat("Running ", script, " in a fresh R process\n", sep = "")
          cat("================================================================\n")
          child_args <- c(file.path(project_root, script), if (force) "--force")
          status <- system2(rscript, args = shQuote(child_args), stdout = "", stderr = "")
          if (!identical(status, 0L)) stop("Stage failed with status ", status, ": ", script)
        }
        cat("\nAll selected stages completed successfully.\n")
      }

###############################################################################
# END ORIGINAL FILE: 01_RUN_ANALYSIS.R
###############################################################################
    }, envir=.GlobalEnv),
    "02A_REPORTER_TYPE_SENSITIVITY.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 02A_REPORTER_TYPE_SENSITIVITY.R
###############################################################################
      # 02A_REPORTER_TYPE_SENSITIVITY.R
      # Targeted post-hoc reporter-type sensitivity analyses for headline MS DMT immune-safety signals.
      # This script does NOT rerun the full 01E model universe.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("02A_REPORTER_TYPE_SENSITIVITY.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      suppressPackageStartupMessages({
        library(data.table)
        library(ggplot2)
      })
      
      OUT_MINOR <- file.path(CFG$output_dir, "11_minor_analyses")
      OUT_FIG   <- file.path(CFG$output_dir, "12_publication_figures")
      dir.create(OUT_MINOR, recursive = TRUE, showWarnings = FALSE)
      dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)
      
      cat("Loading final analysis cohort...\n")
      cohort <- load_analysis_cohort()
      SCENARIOS <- build_analysis_scenarios(cohort, write_summary = FALSE)
      primary <- copy(SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]])
      if (uniqueN(primary$PRIMARYID) != nrow(primary)) primary <- unique(primary, by = "PRIMARYID")
      
      # Headline associations only. These were chosen to represent the principal mechanism-aligned findings,
      # not by ranking p-values or effect sizes.
      HEADLINE <- data.table::rbindlist(list(
        data.table(entity_type="class", entity="anti_CD20", endpoint=c(
          "hypogammaglobulinemia","immunoglobulin_decreased_strict","infection_any",
          "herpes_zoster","pneumonia","opportunistic_fungal_pjp","sepsis")),
        data.table(entity_type="drug", entity="OCRELIZUMAB", endpoint=c(
          "hypogammaglobulinemia","immunoglobulin_decreased_strict","infection_any",
          "herpes_zoster","pneumonia","opportunistic_fungal_pjp","sepsis")),
        data.table(entity_type="drug", entity="OFATUMUMAB", endpoint=c(
          "hypogammaglobulinemia","immunoglobulin_decreased_strict")),
        data.table(entity_type="class", entity="S1P_modulator", endpoint=c(
          "lymphopenia","leukopenia","JC_virus_infection")),
        data.table(entity_type="drug", entity="FINGOLIMOD", endpoint=c(
          "lymphopenia","leukopenia","JC_virus_infection")),
        data.table(entity_type="class", entity="immune_reconstitution", endpoint=c(
          "lymphopenia","leukopenia","neutropenia","cytopenia",
          "herpes_zoster","opportunistic_fungal_pjp","sepsis")),
        data.table(entity_type="drug", entity="ALEMTUZUMAB", endpoint=c(
          "neutropenia","herpes_zoster","opportunistic_fungal_pjp","sepsis","tuberculosis")),
        data.table(entity_type="drug", entity="CLADRIBINE", endpoint="lymphopenia"),
        data.table(entity_type="class", entity="alpha4_integrin_inhibitor", endpoint="progressive_multifocal_leukoencephalopathy"),
        data.table(entity_type="drug", entity="NATALIZUMAB", endpoint="progressive_multifocal_leukoencephalopathy")
      ), use.names = TRUE)
      
      ENTITY_LABEL <- c(
        anti_CD20 = "Anti-CD20 class",
        OCRELIZUMAB = "Ocrelizumab",
        OFATUMUMAB = "Ofatumumab",
        S1P_modulator = "S1P modulator class",
        FINGOLIMOD = "Fingolimod",
        immune_reconstitution = "Immune reconstitution class",
        ALEMTUZUMAB = "Alemtuzumab",
        CLADRIBINE = "Cladribine",
        alpha4_integrin_inhibitor = "α4-integrin inhibitor class",
        NATALIZUMAB = "Natalizumab"
      )
      
      ENDPOINT_LABEL <- c(
        hypogammaglobulinemia = "Hypogammaglobulinemia",
        immunoglobulin_decreased_strict = "Strict Ig decrease",
        infection_any = "Any infection",
        herpes_zoster = "Herpes zoster",
        pneumonia = "Pneumonia",
        opportunistic_fungal_pjp = "Opportunistic/fungal/PJP infection",
        sepsis = "Sepsis",
        lymphopenia = "Lymphopenia",
        leukopenia = "Leukopenia",
        JC_virus_infection = "JC-virus infection",
        neutropenia = "Neutropenia",
        cytopenia = "Cytopenia",
        tuberculosis = "Tuberculosis",
        progressive_multifocal_leukoencephalopathy = "PML"
      )
      
      DOMAIN_MAP <- c(
        hypogammaglobulinemia="Humoral deficiency",
        immunoglobulin_decreased_strict="Humoral deficiency",
        lymphopenia="Cellular/cytopenic deficiency",
        leukopenia="Cellular/cytopenic deficiency",
        neutropenia="Cellular/cytopenic deficiency",
        cytopenia="Cellular/cytopenic deficiency",
        infection_any="Infectious consequences",
        herpes_zoster="Infectious consequences",
        pneumonia="Infectious consequences",
        opportunistic_fungal_pjp="Infectious consequences",
        sepsis="Infectious consequences",
        tuberculosis="Infectious consequences",
        JC_virus_infection="Viral/PML positive-control axis",
        progressive_multifocal_leukoencephalopathy="Viral/PML positive-control axis"
      )
      
      HEADLINE[, `:=`(
        entity_label = unname(ENTITY_LABEL[entity]),
        endpoint_label = unname(ENDPOINT_LABEL[endpoint]),
        domain = unname(DOMAIN_MAP[endpoint])
      )]
      HEADLINE[, association_label := paste(entity_label, endpoint_label, sep = " — ")]
      
      # Reporter strata. HCP is intentionally restricted to medically trained reporter types.
      REPORTER_STRATA <- list(
        HCP_only = c("physician", "pharmacist", "nurse"),
        consumer_only = "consumer"
      )
      
      fit_targeted <- function(d, entity_type, entity, endpoint, reporter_stratum, allowed_reporters) {
        z <- copy(d[reporter_group %chin% allowed_reporters])
        if (!endpoint %in% names(z) || nrow(z) == 0L) return(NULL)
      
        z[, outcome_y := as.integer(get(endpoint))]
        z[, exposure_x := if (entity_type == "drug") as.integer(drug_id == entity) else as.integer(drug_class == entity)]
      
        n_target <- sum(z$exposure_x == 1L, na.rm = TRUE)
        n_comp <- sum(z$exposure_x == 0L, na.rm = TRUE)
        a <- sum(z$exposure_x == 1L & z$outcome_y == 1L, na.rm = TRUE)
        c0 <- sum(z$exposure_x == 0L & z$outcome_y == 1L, na.rm = TRUE)
        total_events <- a + c0
      
        if (n_target < 20L || n_comp < 20L || a < 3L || c0 < 3L) {
          return(data.table(
            reporter_stratum=reporter_stratum, entity_type=entity_type, entity=entity, endpoint=endpoint,
            n=nrow(z), target_reports=n_target, target_event_cases=a, comparator_event_cases=c0,
            method=NA_character_, OR=NA_real_, OR025=NA_real_, OR975=NA_real_, p_value=NA_real_,
            status="insufficient_cases", warnings=""
          ))
        }
      
        # Mirror the full 01E covariate structure as closely as possible within each reporter stratum.
        candidate_covars <- c("age_group", "SEX", "report_period", "ms_subtype", "reporter_group", "polypharmacy_group")
        for (v in intersect(candidate_covars, names(z))) z[, (v) := factor(get(v))]
        covars <- candidate_covars[candidate_covars %in% names(z)]
        covars <- covars[vapply(covars, function(v) uniqueN(z[[v]][!is.na(z[[v]])]) >= 2L, logical(1))]
      
        f <- as.formula(paste("outcome_y ~ exposure_x", if (length(covars)) paste("+", paste(covars, collapse=" + ")) else ""))
      
        # Bias reduction for sparse reporter-stratum cells; conventional glm otherwise.
        use_br <- (total_events < 100L || min(a, c0) < 10L) && requireNamespace("brglm2", quietly = TRUE)
        warn <- character(); err <- NA_character_
        fit <- withCallingHandlers(
          tryCatch({
            if (use_br) glm(f, family=binomial(), data=z, method=brglm2::brglmFit, type="AS_mean")
            else glm(f, family=binomial(), data=z, control=glm.control(maxit=100))
          }, error=function(e) { err <<- conditionMessage(e); NULL }),
          warning=function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }
        )
      
        if (is.null(fit)) {
          return(data.table(
            reporter_stratum=reporter_stratum, entity_type=entity_type, entity=entity, endpoint=endpoint,
            n=nrow(z), target_reports=n_target, target_event_cases=a, comparator_event_cases=c0,
            method=ifelse(use_br,"brglm2","glm"), OR=NA_real_, OR025=NA_real_, OR975=NA_real_, p_value=NA_real_,
            status=paste0("model_error: ", err), warnings=paste(unique(warn), collapse=" | ")
          ))
        }
      
        sm <- summary(fit)$coefficients
        if (!"exposure_x" %in% rownames(sm)) return(NULL)
        est <- sm["exposure_x",1]; se <- sm["exposure_x",2]; p <- sm["exposure_x",4]
      
        data.table(
          reporter_stratum=reporter_stratum, entity_type=entity_type, entity=entity, endpoint=endpoint,
          n=nrow(z), target_reports=n_target, target_event_cases=a, comparator_event_cases=c0,
          method=ifelse(use_br,"brglm2","glm"), OR=exp(est), OR025=exp(est-1.96*se), OR975=exp(est+1.96*se), p_value=p,
          status="ok", warnings=paste(unique(warn), collapse=" | ")
        )
      }
      
      cat("Running targeted reporter-stratum models (headline associations only)...\n")
      res <- list(); k <- 0L
      for (s in names(REPORTER_STRATA)) {
        cat("  Reporter stratum:", s, "\n")
        for (i in seq_len(nrow(HEADLINE))) {
          k <- k + 1L
          res[[k]] <- fit_targeted(
            primary,
            HEADLINE$entity_type[i], HEADLINE$entity[i], HEADLINE$endpoint[i],
            s, REPORTER_STRATA[[s]]
          )
        }
      }
      reporter_models <- rbindlist(res, use.names=TRUE, fill=TRUE)
      reporter_models[, FDR := p.adjust(p_value, method="BH"), by=reporter_stratum]
      reporter_models <- merge(reporter_models, HEADLINE, by=c("entity_type","entity","endpoint"), all.x=TRUE)
      fwrite(reporter_models, file.path(OUT_MINOR, "reporter_type_sensitivity_headline_models.csv"))
      
      # Bring in the existing primary all-reporter core model as the reference estimate.
      adj_path <- file.path(CFG$output_dir, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv")
      adj <- fread(adj_path)
      full_ref <- adj[
        scenario == "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" &
        model_label == "core_demographic_calendar" & term == "exposure_x",
        .(entity_type, entity, endpoint, full_OR=OR, full_OR025=OR025, full_OR975=OR975,
          full_p=p_value, full_FDR=FDR, full_model_complexity=model_complexity, full_method=method)
      ]
      comp <- merge(reporter_models, full_ref, by=c("entity_type","entity","endpoint"), all.x=TRUE)
      comp[, `:=`(
        direction_concordant = fifelse(is.finite(OR) & is.finite(full_OR), (OR > 1) == (full_OR > 1), NA),
        reporter_to_full_OR_ratio = fifelse(is.finite(OR) & is.finite(full_OR) & full_OR > 0, OR/full_OR, NA_real_),
        log_OR_difference = fifelse(is.finite(OR) & is.finite(full_OR) & OR > 0 & full_OR > 0, log(OR)-log(full_OR), NA_real_)
      )]
      fwrite(comp, file.path(OUT_MINOR, "reporter_type_sensitivity_vs_primary_full_model.csv"))
      
      summary_dt <- comp[status=="ok", .(
        n_models=.N,
        n_direction_concordant=sum(direction_concordant %in% TRUE, na.rm=TRUE),
        pct_direction_concordant=100*mean(direction_concordant %in% TRUE, na.rm=TRUE),
        n_FDR_positive=sum(FDR < 0.05 & OR > 1, na.rm=TRUE),
        median_OR_ratio=median(reporter_to_full_OR_ratio, na.rm=TRUE),
        median_abs_log_OR_difference=median(abs(log_OR_difference), na.rm=TRUE)
      ), by=reporter_stratum]
      fwrite(summary_dt, file.path(OUT_MINOR, "reporter_type_sensitivity_summary.csv"))
      
      # Supplementary reporter-sensitivity forest plot.
      plot_dt <- rbindlist(list(
        full_ref[HEADLINE, on=.(entity_type,entity,endpoint), nomatch=0][,
          .(entity_type,entity,endpoint,OR=full_OR,OR025=full_OR025,OR975=full_OR975,
            reporter_stratum="All reports (primary adjusted)")],
        reporter_models[status=="ok", .(entity_type,entity,endpoint,OR,OR025,OR975,reporter_stratum)]
      ), use.names=TRUE, fill=TRUE)
      plot_dt <- merge(plot_dt, HEADLINE, by=c("entity_type","entity","endpoint"), all.x=TRUE)
      plot_dt[, reporter_stratum := factor(reporter_stratum,
        levels=c("All reports (primary adjusted)","HCP_only","consumer_only"),
        labels=c("All reports","HCP only","Consumer only"))]
      plot_dt[, association_label := factor(association_label, levels=rev(unique(HEADLINE$association_label)))]
      
      if (nrow(plot_dt[is.finite(OR)]) > 0L) {
        pd <- position_dodge(width=0.65)
        p <- ggplot(plot_dt[is.finite(OR)], aes(x=OR, y=association_label, shape=reporter_stratum)) +
          geom_vline(xintercept=1, linetype=2) +
          geom_errorbar(aes(xmin=OR025, xmax=OR975), orientation="y", width=0.18, position=pd) +
          geom_point(position=pd, size=2) +
          scale_x_log10() +
          facet_grid(domain ~ ., scales="free_y", space="free_y") +
          labs(x="Adjusted reporting odds ratio (log scale)", y=NULL, shape="Reporter stratum",
               title="Reporter-type sensitivity of prespecified headline associations",
               subtitle="HCP-only and consumer-only models compared with the primary all-reporter adjusted model") +
          theme_minimal(base_size=10) +
          theme(panel.grid.minor=element_blank(), legend.position="bottom", strip.text.y=element_text(angle=0))
      
        ggsave(file.path(OUT_FIG,"Supplementary_Figure_reporter_type_sensitivity.pdf"), p, width=11, height=13, units="in")
        ggsave(file.path(OUT_FIG,"Supplementary_Figure_reporter_type_sensitivity.tiff"), p, width=11, height=13,
               units="in", dpi=600, compression="lzw")
      }
      
      cat("\nReporter sensitivity completed.\n")
      cat("Outputs:", OUT_MINOR, "\n")
      print(summary_dt)

###############################################################################
# END ORIGINAL FILE: 02A_REPORTER_TYPE_SENSITIVITY.R
###############################################################################
    }, envir=.GlobalEnv),
    "02B_MINOR_ROBUSTNESS_SUMMARIES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 02B_MINOR_ROBUSTNESS_SUMMARIES.R
###############################################################################
      # 02B_MINOR_ROBUSTNESS_SUMMARIES.R
      # Lightweight robustness summaries from already-completed 01D/01E outputs.
      # No model refitting is performed.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("02B_MINOR_ROBUSTNESS_SUMMARIES.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      
      suppressPackageStartupMessages(library(data.table))
      OUT_MINOR <- file.path(CFG$output_dir, "11_minor_analyses")
      dir.create(OUT_MINOR, recursive=TRUE, showWarnings=FALSE)
      
      adj <- fread(file.path(CFG$output_dir,"05_adjusted_models","adjusted_drug_class_models_all_scenarios.csv"))
      disp <- fread(file.path(CFG$output_dir,"04_disproportionality","all_scenarios_drug_class_disproportionality.csv"))
      
      PRIMARY <- "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
      ADJ_SCEN <- c(
        "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS",
        "SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS",
        "SENS_PS_SS_SINGLE_APPROVED_PLUS_RITUXIMAB_FULL",
        "SENS_PS_SS_SINGLE_CONTEMPORARY_PLUS_RITUXIMAB_MITOX_FULL"
      )
      
      # 1) Cross-scenario stability of positive primary core associations.
      core <- adj[model_label=="core_demographic_calendar" & term=="exposure_x" & scenario %chin% ADJ_SCEN]
      primary_positive <- core[
        scenario==PRIMARY & target_event_cases>=3 & is.finite(OR) & OR>1 & is.finite(FDR) & FDR<0.05,
        .(entity_type,entity,endpoint,primary_OR=OR,primary_OR025=OR025,primary_OR975=OR975,primary_FDR=FDR)
      ]
      stab <- merge(
        core[, .(entity_type,entity,endpoint,scenario,OR,OR025,OR975,FDR,target_event_cases,model_complexity,method)],
        primary_positive,
        by=c("entity_type","entity","endpoint"), all.y=TRUE, allow.cartesian=TRUE
      )
      stab[, positive_same_direction := is.finite(OR) & OR>1 & is.finite(FDR) & FDR<0.05]
      stab_summary <- stab[, .(
        n_scenarios_observed=uniqueN(scenario),
        n_positive_same_direction=sum(positive_same_direction,na.rm=TRUE),
        all_four_positive=(uniqueN(scenario)==4L && sum(positive_same_direction,na.rm=TRUE)==4L),
        min_OR=min(OR,na.rm=TRUE), max_OR=max(OR,na.rm=TRUE)
      ), by=.(entity_type,entity,endpoint,primary_OR,primary_OR025,primary_OR975,primary_FDR)]
      setorder(stab_summary, -all_four_positive, entity_type, entity, endpoint)
      fwrite(stab, file.path(OUT_MINOR,"adjusted_cross_scenario_stability_long.csv"))
      fwrite(stab_summary, file.path(OUT_MINOR,"adjusted_cross_scenario_stability_summary.csv"))
      fwrite(stab_summary[all_four_positive==FALSE], file.path(OUT_MINOR,"adjusted_cross_scenario_nonuniversal_primary_positive_associations.csv"))
      
      cross_summary <- data.table(
        metric=c("Primary positive FDR-significant associations with >=3 target cases",
                 "Reproduced as OR>1 and FDR<0.05 in all four adjusted scenarios",
                 "Percent reproduced in all four adjusted scenarios"),
        value=c(nrow(stab_summary), sum(stab_summary$all_four_positive), 100*mean(stab_summary$all_four_positive))
      )
      fwrite(cross_summary, file.path(OUT_MINOR,"adjusted_cross_scenario_overall_summary.csv"))
      
      # 2) Effect of adding concomitant steroids and other immunosuppressants.
      base <- adj[scenario==PRIMARY & model_label=="core_demographic_calendar" & term=="exposure_x",
                  .(entity_type,entity,endpoint,core_OR=OR,core_OR025=OR025,core_OR975=OR975,core_FDR=FDR,
                    core_target_cases=target_event_cases)]
      st <- adj[scenario==PRIMARY & model_label=="steroid_immunosuppressant_sensitivity" & term=="exposure_x",
                .(entity_type,entity,endpoint,steroid_OR=OR,steroid_OR025=OR025,steroid_OR975=OR975,steroid_FDR=FDR,
                  warnings,error)]
      st_cmp <- merge(base,st,by=c("entity_type","entity","endpoint"),all=FALSE)
      st_cmp[, `:=`(
        OR_ratio=steroid_OR/core_OR,
        percent_OR_change=100*(steroid_OR/core_OR-1),
        absolute_percent_OR_change=abs(100*(steroid_OR/core_OR-1)),
        absolute_log_OR_change=abs(log(steroid_OR)-log(core_OR)),
        direction_concordant=(core_OR>1)==(steroid_OR>1),
        stable_estimable=is.finite(core_OR)&core_OR>0&is.finite(steroid_OR)&steroid_OR>0 &
          (is.na(error)|error=="") & (is.na(warnings)|warnings=="")
      )]
      fwrite(st_cmp, file.path(OUT_MINOR,"steroid_immunosuppressant_adjustment_comparison.csv"))
      
      st_stable <- st_cmp[stable_estimable==TRUE]
      st_summary <- data.table(
        n_stable_estimable=nrow(st_stable),
        median_absolute_percent_OR_change=median(st_stable$absolute_percent_OR_change,na.rm=TRUE),
        p95_absolute_percent_OR_change=as.numeric(quantile(st_stable$absolute_percent_OR_change,0.95,na.rm=TRUE)),
        maximum_absolute_percent_OR_change=max(st_stable$absolute_percent_OR_change,na.rm=TRUE),
        percent_direction_concordant=100*mean(st_stable$direction_concordant,na.rm=TRUE)
      )
      fwrite(st_summary, file.path(OUT_MINOR,"steroid_immunosuppressant_adjustment_summary.csv"))
      
      # 3) Rule-based deduplication sensitivity of disproportionality signal classification.
      DEDUP_SENS <- "SENS_DEDUP_RB_SUSP_PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
      d0 <- disp[scenario==PRIMARY & comparator_mode=="all_other",
                 .(entity_type,entity,endpoint,ROR_primary=ROR,ROR025_primary=ROR025,ROR975_primary=ROR975,
                   strict_primary=strict_project_signal,very_strict_primary=very_strict_signal,FDR_ROR_primary=FDR_ROR)]
      d1 <- disp[scenario==DEDUP_SENS & comparator_mode=="all_other",
                 .(entity_type,entity,endpoint,ROR_strict_dedup=ROR,ROR025_strict_dedup=ROR025,ROR975_strict_dedup=ROR975,
                   strict_strict_dedup=strict_project_signal,very_strict_strict_dedup=very_strict_signal,FDR_ROR_strict_dedup=FDR_ROR)]
      dedup <- merge(d0,d1,by=c("entity_type","entity","endpoint"),all=FALSE)
      dedup[, `:=`(
        strict_signal_same = strict_primary == strict_strict_dedup,
        very_strict_signal_same = very_strict_primary == very_strict_strict_dedup,
        ROR_ratio = ROR_strict_dedup/ROR_primary
      )]
      fwrite(dedup, file.path(OUT_MINOR,"deduplication_sensitivity_all_cells.csv"))
      fwrite(dedup[strict_signal_same==FALSE], file.path(OUT_MINOR,"deduplication_sensitivity_changed_strict_signal_cells.csv"))
      
      dedup_summary <- data.table(
        n_cells=nrow(dedup),
        n_strict_same=sum(dedup$strict_signal_same,na.rm=TRUE),
        pct_strict_same=100*mean(dedup$strict_signal_same,na.rm=TRUE),
        n_strict_changed=sum(!dedup$strict_signal_same,na.rm=TRUE),
        n_very_strict_same=sum(dedup$very_strict_signal_same,na.rm=TRUE),
        pct_very_strict_same=100*mean(dedup$very_strict_signal_same,na.rm=TRUE),
        median_ROR_ratio=median(dedup$ROR_ratio[is.finite(dedup$ROR_ratio)],na.rm=TRUE)
      )
      fwrite(dedup_summary, file.path(OUT_MINOR,"deduplication_sensitivity_summary.csv"))
      
      cat("Minor robustness summaries completed.\n")
      cat("\nCross-scenario stability:\n"); print(cross_summary)
      cat("\nSteroid/immunosuppressant adjustment:\n"); print(st_summary)
      cat("\nDeduplication sensitivity:\n"); print(dedup_summary)

###############################################################################
# END ORIGINAL FILE: 02B_MINOR_ROBUSTNESS_SUMMARIES.R
###############################################################################
    }, envir=.GlobalEnv),
    "02C_PUBLICATION_FIGURES.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 02C_PUBLICATION_FIGURES.R
###############################################################################
      # 02C_PUBLICATION_FIGURES.R
      # v1.2 — final lightweight figure/post-processing correction.
      # Changes from v1.1:
      # (1) Figure 1C uses a log10-scaled lollipop/count display with exact report-count labels,
      #     so rare endpoints remain visible without implying a linear magnitude scale.
      # (2) Figure 4 is replaced by three within-class adjusted forest panels (anti-CD20, S1P,
      #     immune reconstitution), eliminating ambiguous blank heatmap tiles.
      # (3) Reporter-type sensitivity outputs are post-processed WITHOUT refitting models:
      #     non-finite or non-converged HCP JC-virus models are classified as non-estimable,
      #     reporter-stratum FDR is recomputed among estimable models, and the supplementary
      #     forest plot is regenerated with an explicit non-estimable note.
      # (4) Existing v1.1 log-OR and pseudo-log TTO safeguards are retained.
      # Produces Figures 1-5 plus corrected reporter-sensitivity supplement as PDF + 600-dpi TIFF.
      
      find_this_file <- function(default_name) {
        args <- commandArgs(trailingOnly = FALSE)
        file_arg <- grep("^--file=", args, value = TRUE)
        if (length(file_arg) > 0L) return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = TRUE))
        ofile <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
        if (!is.null(ofile)) return(normalizePath(ofile, winslash = "/", mustWork = TRUE))
        normalizePath(file.path(getwd(), default_name), winslash = "/", mustWork = FALSE)
      }
      
      SCRIPT_PATH <- find_this_file("02C_PUBLICATION_FIGURES.R")
      PROJECT_ROOT <- dirname(SCRIPT_PATH)
      setwd(PROJECT_ROOT)
      Sys.setenv(MS_FAERS_PROJECT_ROOT = PROJECT_ROOT)
      source(file.path(PROJECT_ROOT, "R", "common", "00_initialize_25Q3_v4.R"), chdir = FALSE)
      source(file.path(PROJECT_ROOT, "R", "common", "04_scenario_helpers_25Q3_v4.R"), chdir = FALSE)
      
      suppressPackageStartupMessages({
        library(data.table)
        library(ggplot2)
      })
      if (!requireNamespace("patchwork", quietly=TRUE)) stop("Package 'patchwork' is required. Install with install.packages('patchwork').")
      
      OUT_FIG <- file.path(CFG$output_dir, "12_publication_figures")
      OUT_MINOR <- file.path(CFG$output_dir, "11_minor_analyses")
      dir.create(OUT_FIG, recursive=TRUE, showWarnings=FALSE)
      dir.create(OUT_MINOR, recursive=TRUE, showWarnings=FALSE)
      
      save_pub <- function(p, stem, width, height) {
        ggsave(file.path(OUT_FIG,paste0(stem,".pdf")), p, width=width, height=height, units="in")
        ggsave(file.path(OUT_FIG,paste0(stem,".tiff")), p, width=width, height=height, units="in", dpi=600, compression="lzw")
      }
      read_if <- function(path) if (file.exists(path) && file.info(path)$size>0) fread(path) else data.table()
      
      cohort <- load_analysis_cohort()
      SCENARIOS <- build_analysis_scenarios(cohort, write_summary=FALSE)
      primary <- copy(SCENARIOS[["PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]])
      if (uniqueN(primary$PRIMARYID) != nrow(primary)) primary <- unique(primary,by="PRIMARYID")
      
      adj <- fread(file.path(CFG$output_dir,"05_adjusted_models","adjusted_drug_class_models_all_scenarios.csv"))
      disp <- fread(file.path(CFG$output_dir,"04_disproportionality","all_scenarios_drug_class_disproportionality.csv"))
      drug_counts <- fread(file.path(CFG$output_dir,"03_descriptive","reports_and_conmeds_by_drug_and_scenario.csv"))
      tto <- read_if(file.path(CFG$output_dir,"08_time_to_onset","TTO_summary_by_DMT_and_endpoint.csv"))
      scens <- fread(file.path(CFG$output_dir,"02_cohort","analysis_scenario_summary.csv"))
      dedup_diag <- fread(file.path(CFG$output_dir,"02_cohort","case_version_deduplication_diagnostics.csv"))
      
      ENDPOINT_META <- data.table(
        endpoint=c(
          "hypogammaglobulinemia","immunoglobulin_decreased_strict","lymphopenia","leukopenia","neutropenia",
          "CD4_lymphocyte_decreased","cytopenia","secondary_immunodeficiency_exploratory",
          "herpes_zoster","herpesvirus","JC_virus_infection","progressive_multifocal_leukoencephalopathy",
          "opportunistic_fungal_pjp","serious_opportunistic_excluding_PML","tuberculosis","hepatitis_B_reactivation",
          "infection_any","pneumonia","sepsis","severe_infection_like"
        ),
        endpoint_label=c(
          "Hypogammaglobulinemia","Strict Ig decrease","Lymphopenia","Leukopenia","Neutropenia",
          "CD4 lymphocytes decreased","Cytopenia","Secondary immunodeficiency*",
          "Herpes zoster","Herpesvirus","JC-virus infection","PML",
          "Opportunistic/fungal/PJP","Serious opportunistic excl. PML","Tuberculosis","HBV reactivation",
          "Any infection","Pneumonia","Sepsis","Severe infection-like"
        ),
        domain=c(
          rep("Direct immune deficiency",8), rep("Viral/opportunistic infection",8), rep("Broad/serious infection",4)
        ),
        order=1:20
      )
      
      CLASS_LABEL <- c(
        anti_CD20="Anti-CD20",
        anti_CD20_off_label="Anti-CD20 (off-label)",
        S1P_modulator="S1P modulators",
        immune_reconstitution="Immune reconstitution",
        alpha4_integrin_inhibitor="α4-integrin inhibitor",
        fumarate="Fumarates",
        interferon="Interferons",
        glatiramer="Glatiramer acetate",
        DHODH_inhibitor="DHODH inhibitor",
        legacy_cytotoxic="Legacy cytotoxic"
      )
      
      # ---------------- Figure 1: cohort + treatment + endpoint architecture ----------------
      primary_summary <- scens[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"]
      flow_counts <- c(
        dedup_diag$candidate_primaryids_before[1],
        dedup_diag$retained_after_rb_complete[1],
        primary_summary$unique_reports[1]
      )
      flow_labels <- c(
        paste0("MS/DMT candidate reports\n", format(flow_counts[1],big.mark=",")),
        paste0("After DiAna rule-based deduplication\n", format(flow_counts[2],big.mark=",")),
        paste0("Primary PS, single contemporary DMT, 2012+\n", format(flow_counts[3],big.mark=","), " reports")
      )
      flow <- data.table(x=c(1,2,3),y=1,label=flow_labels)
      p1a <- ggplot(flow,aes(x=x,y=y))+
        geom_label(aes(label=label), size=3.4, linewidth=0.35, label.padding=grid::unit(0.5,"lines"))+
        geom_segment(data=data.table(x=c(1.32,2.32),xend=c(1.68,2.68),y=1,yend=1),
                     aes(x=x,xend=xend,y=y,yend=yend), arrow=grid::arrow(length=grid::unit(0.12,"in")), inherit.aes=FALSE)+
        annotate("text",x=2,y=0.55,label=paste0(primary_summary$n_drugs," DMTs | ",primary_summary$n_classes," classes | 20 endpoints"),size=3.5)+
        coord_cartesian(xlim=c(0.55,3.45),ylim=c(0.35,1.45),clip="off")+
        labs(title="A. Analytical cohort")+theme_void(base_size=11)+theme(plot.title=element_text(face="bold"))
      
      class_counts <- primary[,.(reports=uniqueN(PRIMARYID)),by=drug_class]
      class_counts[, class_label:=fifelse(drug_class %in% names(CLASS_LABEL),unname(CLASS_LABEL[drug_class]),drug_class)]
      p1b <- ggplot(class_counts,aes(x=reorder(class_label,reports),y=reports))+
        geom_col()+coord_flip()+
        scale_y_continuous(labels=scales::comma)+
        labs(x=NULL,y="Primary reports",title="B. Treatment-class representation")+
        theme_minimal(base_size=10)+theme(panel.grid.major.y=element_blank(),plot.title=element_text(face="bold"))
      
      endpoint_counts <- ENDPOINT_META[,.(endpoint,endpoint_label,domain,order)]
      endpoint_counts[, reports:=vapply(endpoint,function(ep) sum(primary[[ep]]==1,na.rm=TRUE),numeric(1))]
      endpoint_counts[, endpoint_label:=factor(endpoint_label,levels=rev(endpoint_label[order(order)]))]
      # A conventional bar starts at zero, which is undefined on a log10 scale. Use a
      # bar-like lollipop from 1 report to the observed count instead; exact counts are printed.
      endpoint_counts[, label_x := pmax(reports * 1.10, reports + 1)]
      p1c <- ggplot(endpoint_counts,aes(y=endpoint_label))+
        geom_segment(aes(x=1,xend=reports,yend=endpoint_label),linewidth=3.2,lineend="butt")+
        geom_point(aes(x=reports),size=1.7)+
        geom_text(aes(x=label_x,label=scales::comma(reports)),hjust=0,size=2.6)+
        facet_grid(domain~.,scales="free_y",space="free_y")+
        scale_x_log10(labels=scales::comma,expand=expansion(mult=c(0.01,0.26)))+
        labs(x="Endpoint-positive reports (log10 scale)",y=NULL,title="C. Prespecified immune/infectious endpoint architecture")+
        theme_minimal(base_size=9)+
        theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
              strip.text.y=element_text(angle=0),plot.title=element_text(face="bold"))
      
      fig1 <- p1a / (p1b | p1c) + patchwork::plot_layout(heights=c(0.34,0.66))
      save_pub(fig1,"Figure_1_Cohort_DMT_endpoint_architecture",14,10)
      
      # ---------------- Figure 2: biologically grouped full drug x endpoint heatmap ----------------
      heat <- disp[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" & entity_type=="drug" & comparator_mode=="all_other"]
      heat <- merge(heat,ENDPOINT_META,by="endpoint",all.x=TRUE)
      heat <- merge(heat,DMT$master[,.(drug_id,drug_name,drug_class)],by.x="entity",by.y="drug_id",all.x=TRUE)
      heat[, class_label:=fifelse(drug_class %in% names(CLASS_LABEL),unname(CLASS_LABEL[drug_class]),drug_class)]
      heat[, log2_ROR_capped:=pmax(-4,pmin(4,log2(ROR)))]
      # Global row order while preserving class blocks.
      drug_order <- unique(heat[order(class_label,drug_name),drug_name])
      heat[, drug_name:=factor(drug_name,levels=rev(drug_order))]
      heat[, endpoint_label:=factor(endpoint_label,levels=ENDPOINT_META[order(order),endpoint_label])]
      heat[, domain:=factor(domain,levels=c("Direct immune deficiency","Viral/opportunistic infection","Broad/serious infection"))]
      
      p2 <- ggplot(heat,aes(x=endpoint_label,y=drug_name,fill=log2_ROR_capped))+
        geom_tile()+
        geom_point(data=heat[strict_project_signal==TRUE],shape=16,size=0.8)+
        scale_fill_gradient2(midpoint=0,limits=c(-4,4),name="Capped\nlog2(ROR)")+
        facet_grid(class_label~domain,scales="free",space="free",switch="y")+
        labs(x=NULL,y=NULL,title="Immune-deficiency and infection reporting landscape across contemporary MS DMTs",
             subtitle="Primary PS-only, single-DMT cohort; dots denote strict project signals")+
        theme_minimal(base_size=9)+
        theme(panel.grid=element_blank(),axis.text.x=element_text(angle=55,hjust=1),strip.text=element_text(face="bold"),strip.text.y.left=element_text(angle=0),legend.position="right")
      save_pub(p2,"Figure_2_Biologically_grouped_signal_heatmap",15,10)
      
      # ---------------- Figure 3: adjusted class-level phenotype forest ----------------
      CLASS_FOREST <- rbindlist(list(
        data.table(entity="anti_CD20",endpoint=c("hypogammaglobulinemia","immunoglobulin_decreased_strict","infection_any","herpes_zoster","pneumonia","opportunistic_fungal_pjp","sepsis")),
        data.table(entity="S1P_modulator",endpoint=c("lymphopenia","leukopenia","JC_virus_infection","herpes_zoster")),
        data.table(entity="immune_reconstitution",endpoint=c("lymphopenia","leukopenia","neutropenia","cytopenia","herpes_zoster","opportunistic_fungal_pjp","sepsis","tuberculosis")),
        data.table(entity="alpha4_integrin_inhibitor",endpoint="progressive_multifocal_leukoencephalopathy")
      ))
      cf <- adj[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" & entity_type=="class" &
                model_label=="core_demographic_calendar" & term=="exposure_x"]
      cf <- cf[CLASS_FOREST,on=.(entity,endpoint),nomatch=0]
      cf <- merge(cf,ENDPOINT_META[,.(endpoint,endpoint_label,domain)],by="endpoint",all.x=TRUE)
      cf[, class_label:=fifelse(entity %in% names(CLASS_LABEL),unname(CLASS_LABEL[entity]),entity)]
      cf[, label:=paste(class_label,endpoint_label,sep=" — ")]
      cf[, label:=factor(label,levels=rev(unique(label)))]
      
      # Log-scale forest plots require strictly positive point estimates and CI bounds.
      # Export any invalid rows for audit rather than allowing ggplot2 to silently drop them.
      cf_invalid <- cf[!(is.finite(OR) & OR > 0 & is.finite(OR025) & OR025 > 0 & is.finite(OR975) & OR975 > 0)]
      if (nrow(cf_invalid)) {
        fwrite(cf_invalid, file.path(OUT_MINOR,"Figure3_invalid_nonpositive_OR_or_CI.csv"))
      }
      cf_plot <- cf[is.finite(OR) & OR > 0 & is.finite(OR025) & OR025 > 0 & is.finite(OR975) & OR975 > 0]
      
      p3 <- ggplot(cf_plot,aes(x=OR,y=label))+
        geom_vline(xintercept=1,linetype=2)+
        geom_errorbar(aes(xmin=OR025,xmax=OR975),orientation="y",width=0.18)+geom_point(size=2)+
        scale_x_log10()+facet_grid(domain~.,scales="free_y",space="free_y")+
        labs(x="Adjusted reporting odds ratio (log scale)",y=NULL,
             title="Mechanism-aligned class-level immune-deficiency phenotypes",
             subtitle="Primary adjusted models; associations prespecified for biological interpretability")+
        theme_minimal(base_size=10)+theme(panel.grid.minor=element_blank(),strip.text.y=element_text(angle=0))
      save_pub(p3,"Figure_3_Adjusted_class_level_phenotypes",11,11)
      
      # ---------------- Figure 4: individual-drug within-class heterogeneity ----------------
      # Forest-panel redesign: every displayed cell is an actual adjusted estimate, so there
      # are no blank heatmap tiles that could be mistaken for missing or null data.
      DRUG_HET <- rbindlist(list(
        CJ(entity=c("OCRELIZUMAB","OFATUMUMAB","UBLITUXIMAB"),
           endpoint=c("hypogammaglobulinemia","immunoglobulin_decreased_strict","infection_any",
                      "herpes_zoster","pneumonia","opportunistic_fungal_pjp","sepsis"))[,mechanism:="Anti-CD20"],
        CJ(entity=c("FINGOLIMOD","SIPONIMOD","OZANIMOD","PONESIMOD"),
           endpoint=c("lymphopenia","leukopenia","JC_virus_infection","herpes_zoster"))[,mechanism:="S1P modulators"],
        CJ(entity=c("ALEMTUZUMAB","CLADRIBINE"),
           endpoint=c("lymphopenia","leukopenia","neutropenia","cytopenia",
                      "herpes_zoster","opportunistic_fungal_pjp","sepsis","tuberculosis"))[,mechanism:="Immune reconstitution"]
      ),use.names=TRUE)
      
      df4 <- adj[scenario=="PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS" & entity_type=="drug" &
                 model_label=="core_demographic_calendar" & term=="exposure_x"]
      df4 <- df4[DRUG_HET,on=.(entity,endpoint),nomatch=0]
      df4 <- merge(df4,ENDPOINT_META[,.(endpoint,endpoint_label,order)],by="endpoint",all.x=TRUE)
      df4 <- merge(df4,DMT$master[,.(drug_id,drug_name)],by.x="entity",by.y="drug_id",all.x=TRUE)
      df4[, estimable := is.finite(OR) & OR>0 & is.finite(OR025) & OR025>0 & is.finite(OR975) & OR975>0]
      if (nrow(df4[estimable==FALSE])) {
        fwrite(df4[estimable==FALSE], file.path(OUT_MINOR,"Figure4_nonestimable_or_invalid_rows.csv"))
      }
      
      make_heterogeneity_panel <- function(mech, endpoint_order, title_text) {
        z <- copy(df4[mechanism==mech & estimable==TRUE])
        z[, endpoint_label := factor(endpoint_label,
            levels=rev(ENDPOINT_META[endpoint %in% endpoint_order][order(match(endpoint,endpoint_order)), endpoint_label]))]
        # Stable drug order is defined explicitly below for clinical readability.
        drug_levels <- switch(mech,
          "Anti-CD20" = c("Ocrelizumab","Ofatumumab","Ublituximab"),
          "S1P modulators" = c("Fingolimod","Siponimod","Ozanimod","Ponesimod"),
          "Immune reconstitution" = c("Alemtuzumab","Cladribine"),
          unique(z$drug_name))
        z[, drug_name := factor(drug_name, levels=drug_levels)]
        pd <- position_dodge(width=0.55)
        ggplot(z,aes(x=OR,y=endpoint_label,shape=drug_name))+
          geom_vline(xintercept=1,linetype=2)+
          geom_errorbar(aes(xmin=OR025,xmax=OR975),orientation="y",width=0.16,position=pd)+
          geom_point(position=pd,size=2.1)+
          scale_x_log10()+
          labs(x="Adjusted reporting odds ratio (log scale)",y=NULL,shape=NULL,title=title_text)+
          theme_minimal(base_size=9)+
          theme(panel.grid.minor=element_blank(),legend.position="bottom",plot.title=element_text(face="bold"))
      }
      
      p4a <- make_heterogeneity_panel(
        "Anti-CD20",
        c("hypogammaglobulinemia","immunoglobulin_decreased_strict","infection_any",
          "herpes_zoster","pneumonia","opportunistic_fungal_pjp","sepsis"),
        "A. Anti-CD20 therapies")
      p4b <- make_heterogeneity_panel(
        "S1P modulators",
        c("lymphopenia","leukopenia","JC_virus_infection","herpes_zoster"),
        "B. S1P receptor modulators")
      p4c <- make_heterogeneity_panel(
        "Immune reconstitution",
        c("lymphopenia","leukopenia","neutropenia","cytopenia","herpes_zoster",
          "opportunistic_fungal_pjp","sepsis","tuberculosis"),
        "C. Immune-reconstitution therapies")
      
      fig4 <- p4a / p4b / p4c + patchwork::plot_annotation(
        title="Within-class heterogeneity of adjusted immune-safety phenotypes",
        subtitle="Primary adjusted models; points show adjusted ORs with 95% confidence intervals")
      save_pub(fig4,"Figure_4_Individual_drug_heterogeneity",11.5,14)
      
      # ---------------- Figure 5: robustness + clinical context ----------------
      # Generate robustness tables if the user has not yet run 02B.
      robust_stab <- read_if(file.path(OUT_MINOR,"adjusted_cross_scenario_stability_long.csv"))
      st_cmp <- read_if(file.path(OUT_MINOR,"steroid_immunosuppressant_adjustment_comparison.csv"))
      dedup_sum <- read_if(file.path(OUT_MINOR,"deduplication_sensitivity_summary.csv"))
      if (!nrow(robust_stab) || !nrow(st_cmp) || !nrow(dedup_sum)) {
        warning("Run 02B_MINOR_ROBUSTNESS_SUMMARIES.R before 02C for a complete Figure 5. Panels with missing inputs will be placeholders.")
      }
      
      # A: Four-scenario stability for a compact set of headline associations.
      HEAD8 <- data.table(
        entity_type=c("class","drug","class","drug","class","drug","class","drug"),
        entity=c("anti_CD20","OCRELIZUMAB","S1P_modulator","FINGOLIMOD","immune_reconstitution","ALEMTUZUMAB","alpha4_integrin_inhibitor","NATALIZUMAB"),
        endpoint=c("hypogammaglobulinemia","immunoglobulin_decreased_strict","lymphopenia","lymphopenia","neutropenia","opportunistic_fungal_pjp","progressive_multifocal_leukoencephalopathy","progressive_multifocal_leukoencephalopathy"),
        label=c("Anti-CD20 — hypogammaglobulinemia","Ocrelizumab — strict Ig decrease","S1P class — lymphopenia","Fingolimod — lymphopenia",
                "Immune reconstitution — neutropenia","Alemtuzumab — opportunistic infection","α4-integrin class — PML","Natalizumab — PML")
      )
      if (nrow(robust_stab)) {
        a5 <- merge(robust_stab, HEAD8, by=c("entity_type","entity","endpoint"), all=FALSE)
        scen_lab <- c(
          PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS="Primary PS 2012+",
          SENS_PS_SS_SINGLE_CONTEMPORARY_2012PLUS="PS/SS 2012+",
          SENS_PS_SS_SINGLE_APPROVED_PLUS_RITUXIMAB_FULL="Approved + rituximab",
          SENS_PS_SS_SINGLE_CONTEMPORARY_PLUS_RITUXIMAB_MITOX_FULL="+ rituximab + mitoxantrone"
        )
        a5[, scenario_label:=fifelse(scenario %in% names(scen_lab),unname(scen_lab[scenario]),scenario)]
        a5[, label:=factor(label,levels=rev(HEAD8$label))]
        a5_invalid <- a5[!(is.finite(OR) & OR > 0)]
        if (nrow(a5_invalid)) {
          fwrite(a5_invalid, file.path(OUT_MINOR,"Figure5A_invalid_nonpositive_OR.csv"))
        }
        a5_plot <- a5[is.finite(OR) & OR > 0]
        p5a <- ggplot(a5_plot,aes(x=OR,y=label,shape=scenario_label))+
          geom_vline(xintercept=1,linetype=2)+geom_point(position=position_dodge(width=.45),size=1.8)+
          scale_x_log10()+labs(x="Adjusted OR",y=NULL,shape=NULL,title="A. Cross-scenario stability")+
          theme_minimal(base_size=8)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
      } else p5a <- ggplot()+annotate("text",x=0,y=0,label="Run 02B for cross-scenario panel")+theme_void()+labs(title="A. Cross-scenario stability")
      
      # B: Steroid/immunosuppressant adjustment effect.
      if (nrow(st_cmp)) {
        b5 <- st_cmp[stable_estimable==TRUE & is.finite(core_OR) & is.finite(steroid_OR) & core_OR>0 & steroid_OR>0]
        p5b <- ggplot(b5,aes(x=core_OR,y=steroid_OR))+
          geom_abline(intercept=0,slope=1,linetype=2)+geom_point(alpha=.45,size=1)+
          scale_x_log10()+scale_y_log10()+coord_equal()+
          labs(x="Core adjusted OR",y="Steroid/immunosuppressant-adjusted OR",title="B. Concomitant-treatment robustness")+
          theme_minimal(base_size=8)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
      } else p5b <- ggplot()+annotate("text",x=0,y=0,label="Run 02B for steroid panel")+theme_void()+labs(title="B. Concomitant-treatment robustness")
      
      # C: Deduplication classification agreement.
      if (nrow(dedup_sum)) {
        dd <- data.table(category=c("Unchanged strict-signal status","Changed strict-signal status"),
                         n=c(dedup_sum$n_strict_same[1],dedup_sum$n_strict_changed[1]))
        dd[, pct:=100*n/sum(n)]
        p5c <- ggplot(dd,aes(x=category,y=n))+
          geom_col()+geom_text(aes(label=sprintf("%d (%.1f%%)",n,pct)),vjust=-0.25,size=3)+
          labs(x=NULL,y="Drug/class–endpoint cells",title="C. Rule-based deduplication sensitivity")+
          theme_minimal(base_size=8)+theme(axis.text.x=element_text(angle=20,hjust=1),panel.grid.major.x=element_blank(),plot.title=element_text(face="bold"))
      } else p5c <- ggplot()+annotate("text",x=0,y=0,label="Run 02B for deduplication panel")+theme_void()+labs(title="C. Deduplication sensitivity")
      
      # D: Selected TTO medians/IQRs.
      TTO_SEL <- data.table(
        drug_id=c("OCRELIZUMAB","OFATUMUMAB","FINGOLIMOD","SIPONIMOD","ALEMTUZUMAB","CLADRIBINE","ALEMTUZUMAB","NATALIZUMAB"),
        endpoint=c("hypogammaglobulinemia","hypogammaglobulinemia","lymphopenia","lymphopenia","lymphopenia","lymphopenia","opportunistic_fungal_pjp","progressive_multifocal_leukoencephalopathy"),
        label=c("Ocrelizumab — hypogammaglobulinemia","Ofatumumab — hypogammaglobulinemia","Fingolimod — lymphopenia","Siponimod — lymphopenia",
                "Alemtuzumab — lymphopenia","Cladribine — lymphopenia","Alemtuzumab — opportunistic infection","Natalizumab — PML")
      )
      if (nrow(tto)) {
        d5 <- tto[TTO_SEL,on=.(drug_id,endpoint),nomatch=0]
        d5[, label:=factor(label,levels=rev(TTO_SEL$label))]
      
        # TTO can legitimately be reported as 0 days. A conventional log10 scale maps
        # zero to -Inf and drops it. pseudo_log_trans preserves zero while retaining
        # approximately logarithmic spacing for longer onset times.
        tto_cols <- intersect(c("median_days","Q1_days","Q3_days"), names(d5))
        for (cc in tto_cols) d5[get(cc) < 0, (cc) := NA_real_]
        d5_invalid <- d5[!is.finite(median_days) | !is.finite(Q1_days) | !is.finite(Q3_days)]
        if (nrow(d5_invalid)) {
          fwrite(d5_invalid, file.path(OUT_MINOR,"Figure5D_invalid_TTO_rows.csv"))
        }
        d5_plot <- d5[is.finite(median_days) & is.finite(Q1_days) & is.finite(Q3_days)]
      
        p5d <- ggplot(d5_plot,aes(x=median_days,y=label))+
          geom_errorbar(aes(xmin=Q1_days,xmax=Q3_days),orientation="y",width=.18)+geom_point(size=1.8)+
          scale_x_continuous(
            trans=scales::pseudo_log_trans(base=10,sigma=1),
            breaks=c(0,1,7,30,90,365,1000,3000),
            labels=c("0","1","7","30","90","365","1,000","3,000")
          )+
          labs(x="Median time to onset, days (IQR; pseudo-log scale)",y=NULL,title="D. Selected time-to-onset context")+
          theme_minimal(base_size=8)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
      } else p5d <- ggplot()+annotate("text",x=0,y=0,label="TTO output unavailable")+theme_void()+labs(title="D. Selected time-to-onset context")
      
      fig5 <- (p5a | p5b) / (p5c | p5d) + patchwork::plot_annotation(
        title="Robustness and clinical context of the principal immune-safety phenotypes")
      save_pub(fig5,"Figure_5_Robustness_and_clinical_context",14,10)
      
      # ---------------- Corrected supplementary reporter-type sensitivity figure ----------------
      # Reuses 02A model outputs. No models are refitted here. Non-finite estimates and models
      # explicitly warning of non-convergence are classified as non-estimable.
      reporter_path <- file.path(OUT_MINOR,"reporter_type_sensitivity_headline_models.csv")
      reporter_vs_path <- file.path(OUT_MINOR,"reporter_type_sensitivity_vs_primary_full_model.csv")
      if (file.exists(reporter_path) && file.exists(reporter_vs_path)) {
        repm <- fread(reporter_path)
        repv <- fread(reporter_vs_path)
      
        repm[, nonconverged := grepl("did not converge|model_error", paste(status,warnings), ignore.case=TRUE)]
        repm[, estimable := status=="ok" & !nonconverged &
             is.finite(OR) & OR>0 & is.finite(OR025) & OR025>0 & is.finite(OR975) & OR975>0 & is.finite(p_value)]
        # Recompute BH FDR within reporter stratum using only estimable models.
        repm[, FDR_corrected := NA_real_]
        repm[estimable==TRUE, FDR_corrected := p.adjust(p_value,method="BH"), by=reporter_stratum]
        repm[, analysis_status := fifelse(estimable,"estimable","non-estimable")]
        fwrite(repm,file.path(OUT_MINOR,"reporter_type_sensitivity_headline_models_postprocessed.csv"))
        fwrite(repm[estimable==FALSE],file.path(OUT_MINOR,"reporter_type_sensitivity_nonestimable_models.csv"))
      
        # Corrected reporter-stratum summary.
        # Use the all-reporter primary estimate already merged into the 02A comparison output
        # for direction concordance.
        refcols <- unique(repv[,.(entity_type,entity,endpoint,full_OR)])
        reps <- merge(repm,refcols,by=c("entity_type","entity","endpoint"),all.x=TRUE)
        reps[, direction_concordant := estimable & is.finite(full_OR) & ((OR>1)==(full_OR>1))]
        reps[, reporter_to_full_OR_ratio := fifelse(estimable & is.finite(full_OR) & full_OR>0,OR/full_OR,NA_real_)]
        reps[, log_OR_difference := fifelse(estimable & is.finite(full_OR) & full_OR>0,log(OR)-log(full_OR),NA_real_)]
        rep_summary <- reps[,.(
          n_total_models=.N,
          n_estimable=sum(estimable),
          n_nonestimable=sum(!estimable),
          n_direction_concordant=sum(direction_concordant,na.rm=TRUE),
          pct_direction_concordant=100*sum(direction_concordant,na.rm=TRUE)/max(1,sum(estimable)),
          n_FDR_positive=sum(estimable & FDR_corrected<0.05 & OR>1,na.rm=TRUE),
          median_OR_ratio=median(reporter_to_full_OR_ratio,na.rm=TRUE),
          median_abs_log_OR_difference=median(abs(log_OR_difference),na.rm=TRUE)
        ),by=reporter_stratum]
        fwrite(rep_summary,file.path(OUT_MINOR,"reporter_type_sensitivity_summary_postprocessed.csv"))
      
        # Plot all-report primary estimates plus estimable reporter-stratum estimates only.
        meta <- unique(repm[,.(entity_type,entity,endpoint,association_label,domain)])
        full_ref <- unique(repv[,.(entity_type,entity,endpoint,OR=full_OR,OR025=full_OR025,OR975=full_OR975)])
        full_ref[, reporter_stratum := "All reports"]
        rep_plot <- repm[estimable==TRUE,
          .(entity_type,entity,endpoint,OR,OR025,OR975,reporter_stratum)]
        rep_plot[, reporter_stratum := fifelse(reporter_stratum=="HCP_only","HCP only",
                                        fifelse(reporter_stratum=="consumer_only","Consumer only",reporter_stratum))]
        rplot <- rbindlist(list(full_ref,rep_plot),use.names=TRUE,fill=TRUE)
        rplot <- merge(rplot,meta,by=c("entity_type","entity","endpoint"),all.x=TRUE)
        rplot <- rplot[is.finite(OR)&OR>0&is.finite(OR025)&OR025>0&is.finite(OR975)&OR975>0]
        rplot[, reporter_stratum := factor(reporter_stratum,levels=c("All reports","HCP only","Consumer only"))]
        # Preserve the association order from 02A rather than alphabetizing.
        assoc_levels <- unique(repm$association_label)
        rplot[, association_label := factor(association_label,levels=rev(assoc_levels))]
        rplot[, domain := factor(domain,levels=c("Humoral deficiency","Cellular/cytopenic deficiency",
                                                 "Infectious consequences","Viral/PML positive-control axis"))]
        pd <- position_dodge(width=0.65)
        nonest_n <- nrow(repm[estimable==FALSE])
        nonest_note <- if (nonest_n>0) {
          paste0(nonest_n," reporter-stratum model",ifelse(nonest_n==1," was","s were"),
                 " non-estimable because of non-convergence/separation and are not plotted.")
        } else "All reporter-stratum models were estimable."
        ps <- ggplot(rplot,aes(x=OR,y=association_label,shape=reporter_stratum))+
          geom_vline(xintercept=1,linetype=2)+
          geom_errorbar(aes(xmin=OR025,xmax=OR975),orientation="y",width=0.18,position=pd)+
          geom_point(position=pd,size=2)+
          scale_x_log10()+
          facet_grid(domain~.,scales="free_y",space="free_y")+
          labs(x="Adjusted reporting odds ratio (log scale)",y=NULL,shape="Reporter stratum",
               title="Reporter-type sensitivity of prespecified headline associations",
               subtitle=nonest_note)+
          theme_minimal(base_size=10)+
          theme(panel.grid.minor=element_blank(),legend.position="bottom",strip.text.y=element_text(angle=0))
        ggsave(file.path(OUT_FIG,"Supplementary_Figure_reporter_type_sensitivity.pdf"),ps,width=11,height=13,units="in")
        ggsave(file.path(OUT_FIG,"Supplementary_Figure_reporter_type_sensitivity.tiff"),ps,width=11,height=13,units="in",dpi=600,compression="lzw")
      }
      
      cat("Publication figure generation completed (v1.2 final figure corrections).\n")
      cat("Figures saved to:", OUT_FIG, "\n")
      cat("Figure/QC post-processing outputs saved to:", OUT_MINOR, "\n")

###############################################################################
# END ORIGINAL FILE: 02C_PUBLICATION_FIGURES.R
###############################################################################
    }, envir=.GlobalEnv),
    "10_CHECK_JADER_LINK.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 10_CHECK_JADER_LINK.R
###############################################################################
      # ==============================================================================
      # 10_CHECK_AND_PREPARE_LOCAL_JADER.R
      # MS DMT immune-deficiency project
      # Local JADER 202608 setup/checker
      #
      # Assumes the JADER ZIP is stored INSIDE the existing MS FAERS project:
      #   data/JADER_202608/raw/pmdacasereport202608.zip
      #
      # No external JADER project and no path configuration file are required.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      JADER_LOCAL_DIR <- file.path(PROJECT_ROOT, "data", "JADER_202608")
      JADER_RAW_DIR <- file.path(JADER_LOCAL_DIR, "raw")
      JADER_RAW_ZIP <- file.path(JADER_RAW_DIR, "pmdacasereport202608.zip")
      JADER_ENGINE <- file.path(PROJECT_ROOT, "R", "jader", "JADER_REUSABLE_PIPELINE_v1.R")
      JADER_MAPPING <- file.path(
        JADER_LOCAL_DIR, "dictionaries", "generated", "meddra29_jader_mapping.csv"
      )
      
      DMT_PATTERN_FILE <- file.path(
        PROJECT_ROOT, "config", "jader_validation", "JADER_MS_DMT_SEARCH_PATTERNS.csv"
      )
      CLASS_FILE <- file.path(
        PROJECT_ROOT, "config", "jader_validation", "JADER_MS_CLASS_DEFINITIONS.csv"
      )
      
      # Create local folders if they do not yet exist.
      dirs <- c(
        JADER_LOCAL_DIR,
        JADER_RAW_DIR,
        file.path(JADER_LOCAL_DIR, "dictionaries", "generated"),
        file.path(JADER_LOCAL_DIR, "clean_rds"),
        file.path(JADER_LOCAL_DIR, "raw_extracted"),
        file.path(JADER_LOCAL_DIR, "outputs"),
        file.path(PROJECT_ROOT, "R", "jader"),
        file.path(PROJECT_ROOT, "config", "jader_validation")
      )
      for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
      
      cat("\nMS project root:\n  ", PROJECT_ROOT, "\n", sep = "")
      cat("\nLocal JADER workspace:\n  ", JADER_LOCAL_DIR, "\n", sep = "")
      
      resources <- data.frame(
        resource = c(
          "JADER reusable engine",
          "PMDA JADER 202608 ZIP",
          "MedDRA/J 29.0 mapping",
          "MS DMT search patterns",
          "MS class definitions"
        ),
        path = c(
          JADER_ENGINE,
          JADER_RAW_ZIP,
          JADER_MAPPING,
          DMT_PATTERN_FILE,
          CLASS_FILE
        ),
        exists = c(
          file.exists(JADER_ENGINE),
          file.exists(JADER_RAW_ZIP),
          file.exists(JADER_MAPPING),
          file.exists(DMT_PATTERN_FILE),
          file.exists(CLASS_FILE)
        ),
        stringsAsFactors = FALSE
      )
      
      cat("\nRequired resources:\n")
      for (i in seq_len(nrow(resources))) {
        cat(
          ifelse(resources$exists[i], "  [OK] ", "  [MISSING] "),
          resources$resource[i], "\n      ", resources$path[i], "\n",
          sep = ""
        )
      }
      
      release <- "202608"
      clean_expected <- file.path(
        JADER_LOCAL_DIR,
        "clean_rds",
        paste0(c("demo", "drug", "reac", "hist"), "_", release, ".rds")
      )
      clean_ok <- file.exists(clean_expected)
      
      cat("\nCached standardized JADER tables:\n")
      for (i in seq_along(clean_expected)) {
        cat(
          ifelse(clean_ok[i], "  [OK] ", "  [not created yet] "),
          basename(clean_expected[i]), "\n",
          sep = ""
        )
      }
      
      core_ok <- all(resources$exists)
      import_possible <- file.exists(JADER_RAW_ZIP) || all(clean_ok)
      ready <- file.exists(JADER_ENGINE) &&
               file.exists(JADER_MAPPING) &&
               file.exists(DMT_PATTERN_FILE) &&
               file.exists(CLASS_FILE) &&
               import_possible
      
      cat("\n")
      if (ready) {
        if (all(clean_ok)) {
          cat("[READY] Cached JADER tables are present.\n")
          cat("The preflight should load directly from clean_rds.\n")
        } else {
          cat("[READY FOR FIRST IMPORT] The raw ZIP is present but clean_rds are absent.\n")
          cat("The first preflight will extract/import the JADER CSV files and create\n")
          cat("cached RDS tables under data/JADER_202608/clean_rds/.\n")
          cat("This first import will take substantially longer than later runs.\n")
        }
        cat("\nNext command:\n")
        cat("  source('11_MS_JADER_PREFLIGHT_LOCAL.R')\n")
      } else {
        cat("[NOT READY]\n")
        if (!file.exists(JADER_RAW_ZIP) && !all(clean_ok)) {
          cat("\nCopy the raw JADER ZIP to:\n  ", JADER_RAW_ZIP, "\n", sep = "")
        }
        if (!file.exists(JADER_MAPPING)) {
          cat("\nCopy the validated MedDRA/J mapping to:\n  ", JADER_MAPPING, "\n", sep = "")
        }
        if (!file.exists(JADER_ENGINE)) {
          cat("\nCopy the supplied JADER_REUSABLE_PIPELINE_v1.R to:\n  ", JADER_ENGINE, "\n", sep = "")
        }
      }
      
      invisible(ready)

###############################################################################
# END ORIGINAL FILE: 10_CHECK_JADER_LINK.R
###############################################################################
    }, envir=.GlobalEnv),
    "11_MS_JADER_PREFLIGHT.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 11_MS_JADER_PREFLIGHT.R
###############################################################################
      # ==============================================================================
      # 11_MS_JADER_PREFLIGHT_LOCAL.R
      # MS DMT immune-deficiency project — JADER 202608 external-validation preflight
      #
      # LOCAL LAYOUT
      #   The raw PMDA JADER ZIP is kept inside this MS project:
      #     data/JADER_202608/raw/pmdacasereport202608.zip
      #
      #   The reusable JADER engine is:
      #     R/jader/JADER_REUSABLE_PIPELINE_v1.R
      #
      #   The validated MedDRA/J 29.0 mapping is:
      #     data/JADER_202608/dictionaries/generated/meddra29_jader_mapping.csv
      #
      # PURPOSE
      #   Feasibility/QC only. This script deliberately does NOT calculate final ROR,
      #   PRR, adjusted OR, or cross-database replication statistics.
      #
      # IMPORTANT
      #   Review exported alias candidates and feasibility tables BEFORE building the
      #   definitive JADER replication models.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      # ------------------------- Local JADER configuration ---------------------------
      JADER_RELEASE <- "202608"
      JADER_SUSPECTED_ROLE <- "被疑薬"
      
      # First feasibility run: FALSE is recommended.
      # Turn TRUE later if exact-day TTO feasibility is specifically required.
      RUN_TTO_PREFLIGHT <- FALSE
      JADER_TTO_MIN_DAYS <- 0L
      JADER_TTO_MAX_DAYS <- 3650L
      
      JADER_MS_INDICATION_PATTERNS <- c("多発性硬化症")
      
      JADER_HEADLINE_ENDPOINTS <- c(
        "hypogammaglobulinemia",
        "immunoglobulin_decreased_strict",
        "lymphopenia",
        "leukopenia",
        "neutropenia",
        "herpes_zoster",
        "herpesvirus",
        "opportunistic_fungal_pjp",
        "serious_opportunistic_excluding_PML",
        "pneumonia",
        "sepsis",
        "severe_infection_like",
        "progressive_multifocal_leukoencephalopathy",
        "JC_virus_infection",
        "infection_any"
      )
      
      JADER_LOCAL_DIR <- file.path(PROJECT_ROOT, "data", "JADER_202608")
      JADER_SOURCE <- file.path(
        JADER_LOCAL_DIR, "raw", "pmdacasereport202608.zip"
      )
      JADER_ENGINE <- file.path(
        PROJECT_ROOT, "R", "jader", "JADER_REUSABLE_PIPELINE_v1.R"
      )
      JADER_MAPPING <- file.path(
        JADER_LOCAL_DIR, "dictionaries", "generated", "meddra29_jader_mapping.csv"
      )
      
      CFG_DIR <- file.path(PROJECT_ROOT, "config", "jader_validation")
      DMT_PATTERN_FILE <- file.path(CFG_DIR, "JADER_MS_DMT_SEARCH_PATTERNS.csv")
      CLASS_FILE <- file.path(CFG_DIR, "JADER_MS_CLASS_DEFINITIONS.csv")
      
      required_small <- c(JADER_ENGINE, JADER_MAPPING, DMT_PATTERN_FILE, CLASS_FILE)
      missing_small <- required_small[!file.exists(required_small)]
      if (length(missing_small)) {
        stop(
          "Required local JADER resource(s) missing:\n  ",
          paste(missing_small, collapse = "\n  "),
          "\nRun source('10_CHECK_AND_PREPARE_LOCAL_JADER.R') first."
        )
      }
      
      if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
      suppressPackageStartupMessages(library(data.table))
      
      log_msg_ms <- function(...) {
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
      }
      
      # The local JADER workspace is created inside data/JADER_202608/.
      dir.create(JADER_LOCAL_DIR, recursive = TRUE, showWarnings = FALSE)
      
      log_msg_ms("Sourcing local reusable JADER engine:", JADER_ENGINE)
      source(JADER_ENGINE, local = FALSE)
      
      # Override the generic engine defaults so every JADER artifact stays inside the
      # current MS project. No external JADER project is required.
      CONFIG$project_dir <- JADER_LOCAL_DIR
      CONFIG$jader_source <- JADER_SOURCE
      CONFIG$release <- JADER_RELEASE
      CONFIG$meddra_mapping_csv <- JADER_MAPPING
      CONFIG$save_clean_rds <- TRUE
      CONFIG$default_spontaneous_only <- FALSE
      CONFIG$tto_min_days <- JADER_TTO_MIN_DAYS
      CONFIG$tto_max_days <- JADER_TTO_MAX_DAYS
      
      clean_expected <- file.path(
        JADER_LOCAL_DIR,
        "clean_rds",
        paste0(c("demo", "drug", "reac", "hist"), "_", JADER_RELEASE, ".rds")
      )
      
      if (!all(file.exists(clean_expected)) && !file.exists(JADER_SOURCE)) {
        stop(
          "No complete local JADER clean_rds cache and raw ZIP is missing.\n",
          "Expected raw ZIP:\n  ", JADER_SOURCE
        )
      }
      
      # Output location is deliberately isolated from the validated FAERS outputs.
      FAERS_OUT <- file.path(PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3")
      OUT_ROOT <- file.path(FAERS_OUT, "13_JADER_validation")
      OUT <- file.path(OUT_ROOT, "00_preflight")
      dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
      
      log_msg_ms("Loading JADER from the local MS-project workspace...")
      jader <- prepare_jader(CONFIG, force_reimport = FALSE)
      
      # --------------------------- Basic source QC -----------------------------------
      source_qc <- data.table(
        metric = c("DEMO rows", "DRUG rows", "REAC rows", "HIST rows",
                   "Unique JADER case keys", "Release"),
        value = c(nrow(jader$demo), nrow(jader$drug), nrow(jader$reac), nrow(jader$hist),
                  uniqueN(jader$demo$case_key), JADER_RELEASE)
      )
      fwrite(source_qc, file.path(OUT, "00_JADER_source_QC.csv"), bom = TRUE)
      
      # --------------------------- Load FAERS specifications -------------------------
      faers_dmt_file <- file.path(FAERS_OUT, "00_dictionaries", "MS_DMT_master_dictionary.csv")
      faers_ep_file <- file.path(FAERS_OUT, "00_dictionaries", "MS_FAERS_endpoint_dictionary_for_models.csv")
      if (!file.exists(faers_dmt_file)) stop("FAERS DMT dictionary not found: ", faers_dmt_file)
      if (!file.exists(faers_ep_file)) stop("FAERS endpoint dictionary not found: ", faers_ep_file)
      
      FAERS_DMT <- fread(faers_dmt_file)
      FAERS_EP <- fread(faers_ep_file)
      DMT_PAT <- fread(DMT_PATTERN_FILE)
      CLASS_DEF <- fread(CLASS_FILE)
      
      need_pat <- c("drug_id", "regex_pattern")
      if (length(setdiff(need_pat, names(DMT_PAT)))) stop("DMT search-pattern CSV is missing required columns.")
      
      # Keep the final FAERS contemporary DMTs plus rituximab as the external/off-label
      # anti-CD20 comparator. Additional rows in the pattern file are allowed.
      keep_ids <- unique(c(
        FAERS_DMT[include_primary == TRUE, drug_id],
        "RITUXIMAB"
      ))
      DMT_PAT <- DMT_PAT[drug_id %in% keep_ids]
      DMT_PAT <- merge(
        DMT_PAT,
        unique(FAERS_DMT[, .(drug_id, faers_drug_name = drug_name, faers_drug_class = drug_class)]),
        by = "drug_id", all.x = TRUE
      )
      
      # --------------------------- Drug-term discovery -------------------------------
      log_msg_ms("Building JADER drug-term catalog and discovering DMT aliases...")
      D <- jader$drug
      DRUG_CATALOG <- D[, .(
        rows = .N,
        cases = uniqueN(case_key),
        suspected_rows = sum(drug_role_jp == JADER_SUSPECTED_ROLE, na.rm = TRUE),
        suspected_cases = uniqueN(case_key[drug_role_jp == JADER_SUSPECTED_ROLE])
      ), by = .(drug_generic_jp, drug_trade_jp)]
      
      alias_hits <- vector("list", nrow(DMT_PAT))
      exposure_sets <- list()
      exposure_rows <- list()
      
      U_all <- make_universe(jader, spontaneous_only = FALSE)
      U_spont <- make_universe(jader, spontaneous_only = TRUE)
      
      for (i in seq_len(nrow(DMT_PAT))) {
        id <- DMT_PAT$drug_id[i]
        pat <- DMT_PAT$regex_pattern[i]
      
        hit_cat <- grepl(pat, DRUG_CATALOG$drug_generic_jp, ignore.case = TRUE, perl = TRUE) |
                   grepl(pat, DRUG_CATALOG$drug_trade_jp, ignore.case = TRUE, perl = TRUE)
        A <- copy(DRUG_CATALOG[hit_cat])
        if (nrow(A)) {
          A[, `:=`(drug_id = id, regex_pattern = pat)]
          setcolorder(A, c("drug_id", "regex_pattern", "drug_generic_jp", "drug_trade_jp",
                          "rows", "cases", "suspected_rows", "suspected_cases"))
        } else {
          A <- data.table(
            drug_id = id, regex_pattern = pat,
            drug_generic_jp = NA_character_, drug_trade_jp = NA_character_,
            rows = 0L, cases = 0L, suspected_rows = 0L, suspected_cases = 0L
          )
        }
        alias_hits[[i]] <- A
      
        # For preflight counts only, use all exact generic/trade strings discovered by
        # the prespecified drug-specific regex. These exact strings must be reviewed
        # before definitive replication models are frozen.
        generic_terms <- unique(A[!is.na(drug_generic_jp) & nzchar(drug_generic_jp), drug_generic_jp])
        trade_terms <- unique(A[!is.na(drug_trade_jp) & nzchar(drug_trade_jp), drug_trade_jp])
      
        hit_d <- rep(FALSE, nrow(D))
        if (length(generic_terms)) hit_d <- hit_d | D$drug_generic_jp %in% generic_terms
        if (length(trade_terms)) hit_d <- hit_d | D$drug_trade_jp %in% trade_terms
        hit_d <- hit_d & D$drug_role_jp == JADER_SUSPECTED_ROLE
      
        exposure_sets[[id]] <- unique(D$case_key[hit_d])
        exposure_rows[[id]] <- D[hit_d]
      }
      
      ALIAS <- rbindlist(alias_hits, fill = TRUE)
      setorder(ALIAS, drug_id, -suspected_cases, -rows)
      fwrite(ALIAS, file.path(OUT, "01_DMT_alias_candidates_REVIEW_REQUIRED.csv"), bom = TRUE)
      
      # Flag exact generic/trade pairs caught by more than one drug-specific regex.
      # Any non-empty overlap must be reviewed before definitive modeling.
      ALIAS_OVERLAP <- ALIAS[suspected_cases > 0,
        .(n_drug_ids = uniqueN(drug_id), drug_ids = paste(sort(unique(drug_id)), collapse = ";"),
          suspected_cases = max(suspected_cases, na.rm = TRUE)),
        by = .(drug_generic_jp, drug_trade_jp)
      ][n_drug_ids > 1]
      fwrite(ALIAS_OVERLAP, file.path(OUT, "01b_DMT_alias_overlap_QC.csv"), bom = TRUE)
      if (nrow(ALIAS_OVERLAP)) {
        log_msg_ms("WARNING:", nrow(ALIAS_OVERLAP), "JADER exact drug-term pairs matched >1 DMT regex. Review 01b_DMT_alias_overlap_QC.csv.")
      }
      
      # --------------------------- Canonical MS indication universe ------------------
      log_msg_ms("Discovering canonical Japanese MS indication/history strings...")
      ms_patterns <- JADER_MS_INDICATION_PATTERNS
      if (!length(ms_patterns)) stop("No JADER_MS_INDICATION_PATTERNS configured.")
      
      contains_any <- function(x, patterns) {
        ans <- rep(FALSE, length(x))
        for (p in patterns) ans <- ans | grepl(p, x, fixed = TRUE)
        ans
      }
      
      ind_hit <- contains_any(D$indication_jp, ms_patterns)
      hist_hit <- contains_any(jader$hist$history_pt_jp, ms_patterns)
      
      MS_IND_TERMS <- D[ind_hit, .(rows = .N, cases = uniqueN(case_key)), by = indication_jp][order(-cases, -rows)]
      MS_HIST_TERMS <- jader$hist[hist_hit, .(rows = .N, cases = uniqueN(case_key)), by = history_pt_jp][order(-cases, -rows)]
      fwrite(MS_IND_TERMS, file.path(OUT, "02a_MS_indication_raw_terms.csv"), bom = TRUE)
      fwrite(MS_HIST_TERMS, file.path(OUT, "02b_MS_history_raw_terms.csv"), bom = TRUE)
      
      MS_reports_indication <- unique(D$case_key[ind_hit])
      MS_reports_history <- unique(jader$hist$case_key[hist_hit])
      MS_reports <- union(MS_reports_indication, MS_reports_history)
      MS_reports_spont <- intersect(MS_reports, U_spont)
      
      all_dmt_reports <- unique(unlist(exposure_sets, use.names = FALSE))
      MS_DMT_universe <- intersect(MS_reports, all_dmt_reports)
      MS_DMT_universe_spont <- intersect(MS_DMT_universe, U_spont)
      
      MS_SUM <- data.table(
        metric = c(
          "MS reports from DRUG indication patterns",
          "MS reports from HIST patterns",
          "MS reports union",
          "MS reports union, spontaneous-only",
          "MS reports with >=1 prespecified suspected DMT",
          "MS reports with >=1 prespecified suspected DMT, spontaneous-only"
        ),
        n_reports = c(
          length(MS_reports_indication), length(MS_reports_history), length(MS_reports),
          length(MS_reports_spont), length(MS_DMT_universe), length(MS_DMT_universe_spont)
        )
      )
      fwrite(MS_SUM, file.path(OUT, "03_MS_universe_summary.csv"), bom = TRUE)
      
      # --------------------------- DMT exposure feasibility ---------------------------
      EXPOSURE_SUM <- rbindlist(lapply(names(exposure_sets), function(id) {
        E <- exposure_sets[[id]]
        meta <- DMT_PAT[drug_id == id][1]
        data.table(
          drug_id = id,
          drug_name = meta$faers_drug_name,
          drug_class = meta$faers_drug_class,
          JADER_suspected_reports = length(E),
          JADER_suspected_spontaneous_reports = length(intersect(E, U_spont)),
          JADER_MS_suspected_reports = length(intersect(E, MS_reports)),
          JADER_MS_DMT_active_comparator_reports = length(intersect(E, MS_DMT_universe)),
          JADER_MS_suspected_spontaneous_reports = length(intersect(E, MS_reports_spont)),
          n_exact_alias_pairs_discovered = ALIAS[drug_id == id & suspected_cases > 0, .N]
        )
      }), fill = TRUE)
      setorder(EXPOSURE_SUM, -JADER_MS_suspected_reports, -JADER_suspected_reports)
      fwrite(EXPOSURE_SUM, file.path(OUT, "04_DMT_exposure_feasibility.csv"), bom = TRUE)
      
      # --------------------------- Endpoint harmonization by PT code -----------------
      log_msg_ms("Harmonizing selected FAERS endpoint dictionaries to JADER by MedDRA PT code...")
      headline_endpoints <- JADER_HEADLINE_ENDPOINTS
      EP <- FAERS_EP[AE_group %in% headline_endpoints]
      EP[, PT_norm := toupper(trimws(as.character(PT)))]
      
      MAP <- fread(JADER_MAPPING)
      required_map <- c("pt_code", "pt_en")
      if (length(setdiff(required_map, names(MAP)))) stop("JADER mapping lacks pt_code and/or pt_en.")
      MAP[, pt_en_norm := toupper(trimws(as.character(pt_en)))]
      MAP[, pt_code := as.character(pt_code)]
      MAP <- unique(MAP[, .(pt_code, pt_en, pt_en_norm)])
      
      EP_MAP <- merge(EP, MAP, by.x = "PT_norm", by.y = "pt_en_norm", all.x = TRUE, allow.cartesian = TRUE)
      EP_MAP[, mapped := !is.na(pt_code) & nzchar(pt_code)]
      
      EP_COV <- EP_MAP[, .(
        FAERS_dictionary_PT_rows = uniqueN(PT),
        mapped_PT_rows = uniqueN(PT[mapped == TRUE]),
        mapped_pct = 100 * uniqueN(PT[mapped == TRUE]) / max(1, uniqueN(PT)),
        JADER_PT_codes = uniqueN(pt_code[mapped == TRUE])
      ), by = AE_group]
      EP_COV[, endpoint_order__ := match(AE_group, headline_endpoints)]
      setorder(EP_COV, endpoint_order__)
      EP_COV[, endpoint_order__ := NULL]
      fwrite(EP_COV, file.path(OUT, "05_endpoint_MedDRA_mapping_coverage.csv"), bom = TRUE)
      fwrite(EP_MAP[mapped == FALSE, .(AE_group, PT)], file.path(OUT, "06_endpoint_unmapped_FAERS_PT.csv"), bom = TRUE)
      
      endpoint_code_sets <- lapply(headline_endpoints, function(ep) unique(EP_MAP[AE_group == ep & mapped == TRUE, pt_code]))
      names(endpoint_code_sets) <- headline_endpoints
      
      R <- jader$reac
      if (!"ae_pt_code" %in% names(R)) stop("JADER REAC lacks ae_pt_code after MedDRA/J mapping.")
      R[, ae_pt_code := as.character(ae_pt_code)]
      
      event_sets <- lapply(endpoint_code_sets, function(codes) unique(R$case_key[R$ae_pt_code %in% codes]))
      
      # --------------------------- TTO counting helper --------------------------------
      # Precompute exact-day reaction rows once per endpoint to avoid repeatedly
      # scanning the complete REAC table for every DMT.
      event_exact_rows <- lapply(endpoint_code_sets, function(codes) {
        if (!length(codes)) return(R[0, .(case_key, ae_onset_date)])
        unique(R[
          ae_pt_code %in% codes & ae_onset_precision == "day" & !is.na(ae_onset_date),
          .(case_key, ae_onset_date)
        ])
      })
      
      exact_drug_rows <- lapply(exposure_rows, function(dr) {
        unique(dr[
          drug_start_precision == "day" & !is.na(drug_start_date),
          .(case_key, drug_start_date)
        ])
      })
      
      count_exact_tto <- function(dd, rr, universe = NULL,
                                  min_days = JADER_TTO_MIN_DAYS,
                                  max_days = JADER_TTO_MAX_DAYS) {
        if (!nrow(dd) || !nrow(rr)) return(0L)
        if (!is.null(universe)) {
          dd <- dd[case_key %in% universe]
          rr <- rr[case_key %in% universe]
        }
        if (!nrow(dd) || !nrow(rr)) return(0L)
        x <- merge(dd, rr, by = "case_key", allow.cartesian = TRUE)
        if (!nrow(x)) return(0L)
        x[, tto_days := as.integer(ae_onset_date - drug_start_date)]
        uniqueN(x[tto_days >= min_days & tto_days <= max_days, case_key])
      }
      
      # --------------------------- Drug x endpoint feasibility ------------------------
      log_msg_ms("Counting JADER drug-endpoint feasibility cells...")
      rows <- vector("list", length(exposure_sets) * length(headline_endpoints))
      k <- 0L
      for (id in names(exposure_sets)) {
        E <- exposure_sets[[id]]
        drows <- exposure_rows[[id]]
        meta <- DMT_PAT[drug_id == id][1]
        for (ep in headline_endpoints) {
          k <- k + 1L
          A <- event_sets[[ep]]
          codes <- endpoint_code_sets[[ep]]
          a_all <- length(intersect(E, A))
          a_ms <- length(intersect(intersect(E, MS_reports), A))
          a_ms_dmt <- length(intersect(intersect(E, MS_DMT_universe), A))
          a_spont <- length(intersect(intersect(E, U_spont), A))
          tto_all <- if (RUN_TTO_PREFLIGHT) count_exact_tto(exact_drug_rows[[id]], event_exact_rows[[ep]], NULL) else NA_integer_
          tto_ms <- if (RUN_TTO_PREFLIGHT) count_exact_tto(exact_drug_rows[[id]], event_exact_rows[[ep]], MS_reports) else NA_integer_
      
          rows[[k]] <- data.table(
            drug_id = id,
            drug_name = meta$faers_drug_name,
            drug_class = meta$faers_drug_class,
            endpoint = ep,
            JADER_exposed_reports = length(E),
            JADER_exposed_event_reports = a_all,
            JADER_exposed_event_spontaneous_reports = a_spont,
            JADER_MS_exposed_reports = length(intersect(E, MS_reports)),
            JADER_MS_exposed_event_reports = a_ms,
            JADER_MS_DMT_active_comparator_exposed_event_reports = a_ms_dmt,
            exact_day_TTO_all_n = tto_all,
            exact_day_TTO_MS_n = tto_ms,
            passes_ROR_min3_all = a_all >= 3,
            interpretable_replication_min5_all = a_all >= 5,
            preferable_drug_specific_min10_all = a_all >= 10,
            passes_ROR_min3_MS = a_ms >= 3,
            interpretable_replication_min5_MS = a_ms >= 5,
            preferable_drug_specific_min10_MS = a_ms >= 10,
            Weibull_permitted_all = !is.na(tto_all) & tto_all >= 10,
            Weibull_preferable_all = !is.na(tto_all) & tto_all >= 20,
            Weibull_permitted_MS = !is.na(tto_ms) & tto_ms >= 10,
            Weibull_preferable_MS = !is.na(tto_ms) & tto_ms >= 20
          )
        }
      }
      FEAS <- rbindlist(rows, fill = TRUE)
      setorder(FEAS, endpoint, -JADER_MS_exposed_event_reports, -JADER_exposed_event_reports)
      fwrite(FEAS, file.path(OUT, "07_DMT_endpoint_feasibility_matrix.csv"), bom = TRUE)
      
      # --------------------------- Class-level feasibility ----------------------------
      log_msg_ms("Building class-level feasibility matrix...")
      CLASS_DEF[, member_ids := strsplit(member_drug_ids, ";", fixed = TRUE)]
      class_sets <- list()
      class_rows <- list()
      for (i in seq_len(nrow(CLASS_DEF))) {
        cid <- CLASS_DEF$class_id[i]
        members <- unlist(CLASS_DEF$member_ids[i], use.names = FALSE)
        members <- members[members %in% names(exposure_sets)]
        class_sets[[cid]] <- unique(unlist(exposure_sets[members], use.names = FALSE))
        class_rows[[cid]] <- if (length(members)) rbindlist(exposure_rows[members], fill = TRUE) else D[0]
      }
      
      class_res <- list(); kk <- 0L
      for (cid in names(class_sets)) {
        E <- class_sets[[cid]]
        drows <- class_rows[[cid]]
        label <- CLASS_DEF[class_id == cid, class_label][1]
      
        # Exact-day drug-start rows for the complete mechanistic class.
        # This must be constructed from the class rows, rather than reusing the
        # last individual-drug object from the preceding loop.
        class_exact_drug_rows <- unique(drows[
          drug_start_precision == "day" & !is.na(drug_start_date),
          .(case_key, drug_start_date)
        ])
      
        for (ep in headline_endpoints) {
          kk <- kk + 1L
          A <- event_sets[[ep]]
          codes <- endpoint_code_sets[[ep]]
          a_all <- length(intersect(E, A))
          a_ms <- length(intersect(intersect(E, MS_reports), A))
          tto_all <- if (RUN_TTO_PREFLIGHT) count_exact_tto(class_exact_drug_rows, event_exact_rows[[ep]], NULL) else NA_integer_
          tto_ms <- if (RUN_TTO_PREFLIGHT) count_exact_tto(class_exact_drug_rows, event_exact_rows[[ep]], MS_reports) else NA_integer_
          class_res[[kk]] <- data.table(
            class_id = cid, class_label = label, endpoint = ep,
            JADER_exposed_reports = length(E),
            JADER_exposed_event_reports = a_all,
            JADER_MS_exposed_reports = length(intersect(E, MS_reports)),
            JADER_MS_exposed_event_reports = a_ms,
            exact_day_TTO_all_n = tto_all,
            exact_day_TTO_MS_n = tto_ms,
            interpretable_replication_min5_all = a_all >= 5,
            preferable_class_min10_all = a_all >= 10,
            interpretable_replication_min5_MS = a_ms >= 5,
            preferable_class_min10_MS = a_ms >= 10
          )
        }
      }
      CLASS_FEAS <- rbindlist(class_res, fill = TRUE)
      fwrite(CLASS_FEAS, file.path(OUT, "08_class_endpoint_feasibility_matrix.csv"), bom = TRUE)
      
      # --------------------------- Suggested panel for review -------------------------
      # This is an algorithmic feasibility recommendation only. It is NOT a final
      # hypothesis panel and should be reviewed against the already prespecified FAERS
      # biological findings before model fitting.
      PANEL <- copy(FEAS)
      PANEL[, feasibility_tier := fifelse(
        JADER_MS_exposed_event_reports >= 10, "A_MS_restricted_individual_strong",
        fifelse(JADER_MS_exposed_event_reports >= 5, "B_MS_restricted_individual_possible",
          fifelse(JADER_exposed_event_reports >= 10, "C_all_JADER_individual_strong",
            fifelse(JADER_exposed_event_reports >= 5, "D_all_JADER_individual_possible",
              fifelse(JADER_exposed_event_reports >= 3, "E_signal_only_sparse", "F_too_sparse")))))
      ]
      fwrite(PANEL, file.path(OUT, "09_preliminary_replication_panel_for_review.csv"), bom = TRUE)
      
      # --------------------------- Human-readable summary -----------------------------
      summary_lines <- c(
        "MS DMT JADER external-validation preflight completed.",
        paste0("JADER release: ", JADER_RELEASE),
        paste0("JADER suspected-drug role: ", JADER_SUSPECTED_ROLE),
        paste0("JADER unique case keys: ", format(uniqueN(jader$demo$case_key), big.mark = ",")),
        paste0("Canonical MS reports: ", format(length(MS_reports), big.mark = ",")),
        paste0("Canonical MS reports with >=1 prespecified suspected DMT: ", format(length(MS_DMT_universe), big.mark = ",")),
        paste0("DMTs screened: ", length(exposure_sets)),
        paste0("Headline endpoints screened: ", length(headline_endpoints)),
        "",
        "IMPORTANT: No final disproportionality or adjusted replication models were run.",
        "Review 01_DMT_alias_candidates_REVIEW_REQUIRED.csv first.",
        "Then review 04_DMT_exposure_feasibility.csv and 07_DMT_endpoint_feasibility_matrix.csv.",
        "Freeze the definitive JADER drug/endpoint panel before writing the replication script."
      )
      writeLines(summary_lines, file.path(OUT, "README_PREFLIGHT_RESULTS.txt"), useBytes = TRUE)
      
      log_msg_ms("JADER MS preflight completed.")
      log_msg_ms("Outputs:", OUT)
      print(EXPOSURE_SUM[, .(
        drug_id, JADER_suspected_reports, JADER_MS_suspected_reports,
        n_exact_alias_pairs_discovered
      )])
      
      invisible(list(
        exposure_summary = EXPOSURE_SUM,
        endpoint_coverage = EP_COV,
        drug_endpoint_feasibility = FEAS,
        class_endpoint_feasibility = CLASS_FEAS
      ))

###############################################################################
# END ORIGINAL FILE: 11_MS_JADER_PREFLIGHT.R
###############################################################################
    }, envir=.GlobalEnv),
    "12_MS_JADER_REPLICATION.R" = evalq({

###############################################################################
# BEGIN ORIGINAL FILE: 12_MS_JADER_REPLICATION.R
###############################################################################
      # ==============================================================================
      # 12_MS_JADER_REPLICATION.R
      # External replication of selected FAERS MS DMT immune-deficiency phenotypes
      # in JADER 202608
      #
      # VERSION: 1.1
      # Adjustment convergence fix: parsimonious centered covariates + brglm2 retries
      #
      # DESIGN PRINCIPLES
      #   - JADER is used as an independent external pharmacovigilance database.
      #   - Primary JADER universe: canonical MS reports, latest report version,
      #     >=2012, exactly one prespecified suspected MS DMT.
      #   - Primary comparator: all other prespecified MS DMTs in that universe.
      #   - Sensitivity: spontaneous-only reports.
      #   - Core replication panel is frozen below BEFORE any JADER effect estimate
      #     is calculated; it is based on the FAERS biological findings and the
      #     count-only JADER preflight.
      #   - Humoral anti-CD20 replication is explicitly classified as non-evaluable
      #     in MS-restricted JADER because the preflight found only 2 ofatumumab
      #     hypogammaglobulinemia / strict Ig-decrease cases.
      #   - All-JADER rituximab/alemtuzumab/cladribine analyses are NOT used as MS
      #     external replication because their Japanese reports predominantly arise
      #     from non-MS indications/products.
      #   - RORs are reporting associations, not incidence or causal risk estimates.
      # ==============================================================================
      
      options(stringsAsFactors = FALSE)
      
      PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
      
      FAERS_OUT <- file.path(
        PROJECT_ROOT, "outputs", "MS_FAERS_immune_deficiency_25Q3"
      )
      JADER_DIR <- file.path(PROJECT_ROOT, "data", "JADER_202608")
      JADER_ENGINE <- file.path(
        PROJECT_ROOT, "R", "jader", "JADER_REUSABLE_PIPELINE_v1.R"
      )
      JADER_MAPPING <- file.path(
        JADER_DIR, "dictionaries", "generated", "meddra29_jader_mapping.csv"
      )
      DMT_PATTERN_FILE <- file.path(
        PROJECT_ROOT, "config", "jader_validation", "JADER_MS_DMT_SEARCH_PATTERNS.csv"
      )
      CLASS_FILE <- file.path(
        PROJECT_ROOT, "config", "jader_validation", "JADER_MS_CLASS_DEFINITIONS.csv"
      )
      PREFLIGHT_DIR <- file.path(
        FAERS_OUT, "13_JADER_validation", "00_preflight"
      )
      OUT <- file.path(
        FAERS_OUT, "13_JADER_validation", "01_replication"
      )
      dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
      
      required <- c(
        JADER_ENGINE, JADER_MAPPING, DMT_PATTERN_FILE, CLASS_FILE,
        file.path(PREFLIGHT_DIR, "01_DMT_alias_candidates_REVIEW_REQUIRED.csv"),
        file.path(PREFLIGHT_DIR, "01b_DMT_alias_overlap_QC.csv"),
        file.path(FAERS_OUT, "00_dictionaries", "MS_FAERS_endpoint_dictionary_for_models.csv"),
        file.path(FAERS_OUT, "00_dictionaries", "MS_DMT_master_dictionary.csv"),
        file.path(FAERS_OUT, "04_disproportionality", "all_scenarios_drug_class_disproportionality.csv"),
        file.path(FAERS_OUT, "05_adjusted_models", "adjusted_drug_class_models_all_scenarios.csv")
      )
      missing <- required[!file.exists(required)]
      if (length(missing)) {
        stop("Required file(s) missing:\n  ", paste(missing, collapse = "\n  "))
      }
      
      if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
      if (!requireNamespace("brglm2", quietly = TRUE)) install.packages("brglm2")
      suppressPackageStartupMessages(library(data.table))
      
      log_ms <- function(...) {
        cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "|", ..., "\n")
      }
      
      # ------------------------------------------------------------------------------
      # 1. Load JADER through the validated local engine
      # ------------------------------------------------------------------------------
      
      log_ms("Sourcing validated local JADER engine...")
      source(JADER_ENGINE, local = FALSE)
      
      CONFIG$project_dir <- JADER_DIR
      CONFIG$jader_source <- file.path(JADER_DIR, "raw", "pmdacasereport202608.zip")
      CONFIG$release <- "202608"
      CONFIG$meddra_mapping_csv <- JADER_MAPPING
      CONFIG$save_clean_rds <- TRUE
      CONFIG$default_spontaneous_only <- FALSE
      
      log_ms("Loading cached JADER tables and attaching MedDRA/J mapping...")
      jader <- prepare_jader(CONFIG, force_reimport = FALSE)
      
      D <- jader$drug
      R <- jader$reac
      H <- jader$hist
      DEMO <- copy(jader$demo)
      
      # ------------------------------------------------------------------------------
      # 2. Latest-version restriction
      # ------------------------------------------------------------------------------
      
      # JADER case_key includes report ID + report version. Keep the latest available
      # report version per report_id for the definitive replication analysis.
      DEMO[, report_version_num__ := suppressWarnings(as.integer(report_version))]
      DEMO[, report_version_rank__ := fifelse(
        is.na(report_version_num__), -1e9, as.numeric(report_version_num__)
      )]
      setorder(DEMO, report_id, report_version_rank__)
      LATEST_DEMO <- unique(DEMO, by = "report_id", fromLast = TRUE)
      LATEST_KEYS <- LATEST_DEMO$case_key
      
      # ------------------------------------------------------------------------------
      # 3. Rebuild exact DMT exposure sets from the reviewed preflight aliases
      # ------------------------------------------------------------------------------
      
      ALIAS <- fread(
        file.path(PREFLIGHT_DIR, "01_DMT_alias_candidates_REVIEW_REQUIRED.csv"),
        encoding = "UTF-8"
      )
      ALIAS_OVERLAP <- fread(
        file.path(PREFLIGHT_DIR, "01b_DMT_alias_overlap_QC.csv"),
        encoding = "UTF-8"
      )
      if (nrow(ALIAS_OVERLAP)) {
        stop(
          "Alias overlap QC is not empty. Review aliases before definitive modeling:\n",
          file.path(PREFLIGHT_DIR, "01b_DMT_alias_overlap_QC.csv")
        )
      }
      
      DMT_PAT <- fread(DMT_PATTERN_FILE, encoding = "UTF-8")
      FAERS_DMT <- fread(
        file.path(FAERS_OUT, "00_dictionaries", "MS_DMT_master_dictionary.csv")
      )
      CLASS_DEF <- fread(CLASS_FILE, encoding = "UTF-8")
      
      keep_ids <- unique(c(
        FAERS_DMT[include_primary == TRUE, drug_id],
        "RITUXIMAB"
      ))
      DMT_PAT <- DMT_PAT[drug_id %in% keep_ids]
      
      exposure_sets <- list()
      for (id in unique(DMT_PAT$drug_id)) {
        A <- ALIAS[drug_id == id & suspected_cases > 0]
      
        generic_terms <- unique(
          A[!is.na(drug_generic_jp) & nzchar(drug_generic_jp), drug_generic_jp]
        )
        trade_terms <- unique(
          A[!is.na(drug_trade_jp) & nzchar(drug_trade_jp), drug_trade_jp]
        )
      
        hit <- rep(FALSE, nrow(D))
        if (length(generic_terms)) hit <- hit | D$drug_generic_jp %in% generic_terms
        if (length(trade_terms)) hit <- hit | D$drug_trade_jp %in% trade_terms
        hit <- hit & D$drug_role_jp == "被疑薬"
      
        exposure_sets[[id]] <- intersect(unique(D$case_key[hit]), LATEST_KEYS)
      }
      
      # ------------------------------------------------------------------------------
      # 4. Canonical MS universe
      # ------------------------------------------------------------------------------
      
      contains_ms <- function(x) {
        x <- as.character(x)
        x[is.na(x)] <- ""
        grepl("多発性硬化症", x, fixed = TRUE)
      }
      
      # Exclude maternal-exposure wording that contains "multiple sclerosis" only as
      # context for the mother rather than the treated patient.
      ind_hit <- contains_ms(D$indication_jp) &
        !grepl("母体の曝露|母親", D$indication_jp, perl = TRUE)
      
      hist_hit <- contains_ms(H$history_pt_jp)
      
      MS_KEYS <- union(
        unique(D$case_key[ind_hit]),
        unique(H$case_key[hist_hit])
      )
      MS_KEYS <- intersect(MS_KEYS, LATEST_KEYS)
      
      # Long case -> DMT map.
      CASE_DMT <- rbindlist(
        lapply(names(exposure_sets), function(id) {
          data.table(case_key = exposure_sets[[id]], drug_id = id)
        }),
        use.names = TRUE, fill = TRUE
      )
      CASE_DMT <- unique(CASE_DMT)
      
      # Only contemporary primary FAERS DMTs define the active-comparator universe.
      PRIMARY_DMT_IDS <- FAERS_DMT[include_primary == TRUE, drug_id]
      CASE_DMT_PRIMARY <- CASE_DMT[drug_id %in% PRIMARY_DMT_IDS & case_key %in% MS_KEYS]
      
      CASE_COUNTS <- CASE_DMT_PRIMARY[, .(n_distinct_DMT = uniqueN(drug_id)), by = case_key]
      
      DEMO_LATEST <- unique(
        LATEST_DEMO[, .(
          case_key, report_id, report_version, report_year,
          sex, age_group, age_midpoint, spontaneous,
          reporter_hcp, reporter_consumer
        )],
        by = "case_key"
      )
      
      U_MS_ANY_DMT <- intersect(MS_KEYS, CASE_COUNTS$case_key)
      U_MS_SINGLE <- CASE_COUNTS[n_distinct_DMT == 1, case_key]
      
      # Match the FAERS contemporary analysis window.
      YEAR_KEYS <- DEMO_LATEST[!is.na(report_year) & report_year >= 2012, case_key]
      SPONT_KEYS <- DEMO_LATEST[spontaneous == TRUE, case_key]
      
      U_PRIMARY <- intersect(U_MS_SINGLE, YEAR_KEYS)
      U_SPONT <- intersect(U_PRIMARY, SPONT_KEYS)
      U_ANY_DMT <- intersect(U_MS_ANY_DMT, YEAR_KEYS)
      
      # Case -> unique primary DMT among primary single-DMT reports.
      SINGLE_CASE_DMT <- CASE_DMT_PRIMARY[case_key %in% U_PRIMARY]
      SINGLE_CASE_DMT <- SINGLE_CASE_DMT[
        , .(drug_id = unique(drug_id)[1]), by = case_key
      ]
      
      UNIVERSE_QC <- data.table(
        metric = c(
          "Latest-version JADER reports",
          "Canonical MS reports after latest-version restriction",
          "MS reports with >=1 contemporary suspected DMT",
          "MS reports with exactly 1 contemporary suspected DMT",
          "Primary MS single-DMT reports, 2012+",
          "Primary MS single-DMT reports, 2012+, spontaneous-only",
          "MS any-DMT reports, 2012+"
        ),
        n_reports = c(
          length(LATEST_KEYS),
          length(MS_KEYS),
          length(U_MS_ANY_DMT),
          length(U_MS_SINGLE),
          length(U_PRIMARY),
          length(U_SPONT),
          length(U_ANY_DMT)
        )
      )
      fwrite(UNIVERSE_QC, file.path(OUT, "00_JADER_replication_universe_QC.csv"), bom = TRUE)
      
      # ------------------------------------------------------------------------------
      # 5. Harmonized endpoint sets by MedDRA PT code
      # ------------------------------------------------------------------------------
      
      FAERS_EP <- fread(
        file.path(FAERS_OUT, "00_dictionaries", "MS_FAERS_endpoint_dictionary_for_models.csv")
      )
      MAP <- fread(JADER_MAPPING, encoding = "UTF-8")
      
      FAERS_EP[, PT_norm__ := toupper(trimws(as.character(PT)))]
      MAP[, pt_en_norm__ := toupper(trimws(as.character(pt_en)))]
      MAP[, pt_code := as.character(pt_code)]
      MAP2 <- unique(MAP[, .(pt_code, pt_en_norm__)])
      
      EP_MAP <- merge(
        FAERS_EP, MAP2,
        by.x = "PT_norm__", by.y = "pt_en_norm__",
        all.x = TRUE, allow.cartesian = TRUE
      )
      
      R[, ae_pt_code := as.character(ae_pt_code)]
      
      make_event_set <- function(endpoint) {
        codes <- unique(EP_MAP[AE_group == endpoint & !is.na(pt_code), pt_code])
        if (!length(codes)) return(character())
        intersect(unique(R$case_key[R$ae_pt_code %in% codes]), LATEST_KEYS)
      }
      
      # ------------------------------------------------------------------------------
      # 6. Frozen core replication panel
      # ------------------------------------------------------------------------------
      
      # The panel below was frozen from:
      #   (a) the biological FAERS findings; and
      #   (b) JADER PRE-FLIGHT COUNTS ONLY.
      # It does not use JADER ROR direction or significance.
      
      CORE_PANEL <- data.table(
        entity_type = c(
          rep("class", 5),
          rep("drug", 6),
          rep("drug", 2),
          rep("drug", 2)
        ),
        entity = c(
          rep("S1P_modulator", 5),
          rep("FINGOLIMOD", 6),
          rep("SIPONIMOD", 2),
          "NATALIZUMAB", "OFATUMUMAB"
        ),
        endpoint = c(
          # S1P class
          "lymphopenia", "leukopenia", "herpes_zoster", "herpesvirus",
          "opportunistic_fungal_pjp",
          # Fingolimod
          "lymphopenia", "leukopenia", "herpes_zoster", "herpesvirus",
          "opportunistic_fungal_pjp", "neutropenia",
          # Siponimod
          "lymphopenia", "leukopenia",
          # Positive-control / additional mechanism-specific anchors
          "progressive_multifocal_leukoencephalopathy",
          "neutropenia"
        ),
        domain = c(
          rep("S1P cellular/viral phenotype", 5),
          rep("Fingolimod cellular/viral phenotype", 6),
          rep("Siponimod cellular phenotype", 2),
          "Positive control",
          "Anti-CD20 hematologic phenotype"
        ),
        expected_FAERS_direction = "positive"
      )
      
      # Secondary context panel: useful for heterogeneity, but not counted as core
      # external replication success.
      SECONDARY_PANEL <- data.table(
        entity_type = c(
          "drug", "drug", "drug", "drug", "drug", "drug", "drug", "drug",
          "drug", "class"
        ),
        entity = c(
          "DIMETHYL_FUMARATE", "DIMETHYL_FUMARATE",
          "DIMETHYL_FUMARATE", "DIMETHYL_FUMARATE",
          "NATALIZUMAB", "NATALIZUMAB",
          "OFATUMUMAB", "OFATUMUMAB",
          "FINGOLIMOD", "S1P_modulator"
        ),
        endpoint = c(
          "lymphopenia", "herpes_zoster", "herpesvirus", "pneumonia",
          "herpesvirus", "pneumonia",
          "lymphopenia", "pneumonia",
          "progressive_multifocal_leukoencephalopathy",
          "progressive_multifocal_leukoencephalopathy"
        ),
        domain = c(
          rep("Fumarate context", 4),
          rep("Natalizumab context", 2),
          rep("Ofatumumab context", 2),
          "PML context", "PML context"
        )
      )
      
      fwrite(CORE_PANEL, file.path(OUT, "01_frozen_core_replication_panel.csv"), bom = TRUE)
      fwrite(SECONDARY_PANEL, file.path(OUT, "02_secondary_context_panel.csv"), bom = TRUE)
      
      # Explicitly document the major FAERS hypothesis that JADER cannot adequately
      # evaluate within MS.
      NON_EVALUABLE <- data.table(
        entity_type = c("drug", "drug", "class", "class"),
        entity = c(
          "OFATUMUMAB", "OFATUMAB",
          "anti_CD20_approved", "anti_CD20_approved"
        ),
        endpoint = c(
          "hypogammaglobulinemia", "immunoglobulin_decreased_strict",
          "hypogammaglobulinemia", "immunoglobulin_decreased_strict"
        ),
        reason = c(
          "Only 2 MS-restricted JADER exposed-event reports in preflight",
          "Only 2 MS-restricted JADER exposed-event reports in preflight",
          "Approved anti-CD20 class in MS-restricted JADER is essentially ofatumumab; only 2 exposed-event reports",
          "Approved anti-CD20 class in MS-restricted JADER is essentially ofatumumab; only 2 exposed-event reports"
        )
      )
      # Correct a harmless spelling label before writing.
      NON_EVALUABLE[entity == "OFATUMAB", entity := "OFATUMUMAB"]
      fwrite(NON_EVALUABLE, file.path(OUT, "03_core_hypotheses_not_evaluable_in_JADER.csv"), bom = TRUE)
      
      # ------------------------------------------------------------------------------
      # 7. Entity exposure helper
      # ------------------------------------------------------------------------------
      
      split_members <- function(x) {
        unique(trimws(unlist(strsplit(as.character(x), ";", fixed = TRUE))))
      }
      
      entity_reports <- function(entity_type, entity, universe) {
        if (entity_type == "drug") {
          return(intersect(exposure_sets[[entity]] %||% character(), universe))
        }
      
        if (entity_type == "class") {
          row <- CLASS_DEF[class_id == entity]
          if (!nrow(row)) stop("Unknown class_id: ", entity)
          members <- split_members(row$member_drug_ids[1])
          ids <- unique(unlist(exposure_sets[members], use.names = FALSE))
          return(intersect(ids, universe))
        }
      
        stop("Unknown entity_type: ", entity_type)
      }
      
      # ------------------------------------------------------------------------------
      # 8. ROR analysis
      # ------------------------------------------------------------------------------
      
      run_panel_ror <- function(panel, universe, scenario_label, panel_label) {
        ans <- vector("list", nrow(panel))
      
        for (i in seq_len(nrow(panel))) {
          et <- panel$entity_type[i]
          en <- panel$entity[i]
          ep <- panel$endpoint[i]
      
          E <- entity_reports(et, en, universe)
          A <- intersect(make_event_set(ep), universe)
      
          z <- calc_signal_2x2(
            exposure_reports = E,
            event_reports = A,
            universe_reports = universe,
            min_exposed_event_n = 3L
          )
      
          z[, `:=`(
            scenario = scenario_label,
            panel = panel_label,
            entity_type = et,
            entity = en,
            endpoint = ep,
            domain = panel$domain[i]
          )]
          ans[[i]] <- z
        }
      
        X <- rbindlist(ans, fill = TRUE)
      
        # BH correction over the frozen panel within this scenario.
        X[, FDR_fisher := p.adjust(fisher_p, method = "BH")]
        X[, direction := fifelse(ROR > 1, "positive",
                           fifelse(ROR < 1, "negative", "null"))]
        X[]
      }
      
      log_ms("Running JADER primary ROR panel...")
      ROR_CORE_PRIMARY <- run_panel_ror(
        CORE_PANEL, U_PRIMARY,
        "JADER_MS_SINGLE_DMT_2012PLUS", "core"
      )
      
      log_ms("Running JADER spontaneous-only ROR sensitivity...")
      ROR_CORE_SPONT <- run_panel_ror(
        CORE_PANEL, U_SPONT,
        "JADER_MS_SINGLE_DMT_2012PLUS_SPONTANEOUS", "core"
      )
      
      log_ms("Running secondary context ROR panel...")
      ROR_SECONDARY <- run_panel_ror(
        SECONDARY_PANEL, U_PRIMARY,
        "JADER_MS_SINGLE_DMT_2012PLUS", "secondary"
      )
      
      fwrite(
        ROR_CORE_PRIMARY,
        file.path(OUT, "04_JADER_core_replication_ROR_primary.csv"),
        bom = TRUE
      )
      fwrite(
        ROR_CORE_SPONT,
        file.path(OUT, "05_JADER_core_replication_ROR_spontaneous_sensitivity.csv"),
        bom = TRUE
      )
      fwrite(
        ROR_SECONDARY,
        file.path(OUT, "06_JADER_secondary_context_ROR.csv"),
        bom = TRUE
      )
      
      # ------------------------------------------------------------------------------
      # 9. Bias-reduced adjusted reporting models
      # ------------------------------------------------------------------------------
      
      fit_adjusted_pair <- function(entity_type, entity, endpoint, universe) {
        E <- entity_reports(entity_type, entity, universe)
        A <- intersect(make_event_set(endpoint), universe)
      
        dat <- DEMO_LATEST[case_key %in% universe, .(
          case_key, sex, age_midpoint, report_year
        )]
        dat <- unique(dat, by = "case_key")
        dat[, outcome := as.integer(case_key %in% A)]
        dat[, exposure_x := as.integer(case_key %in% E)]
      
        a <- sum(dat$outcome == 1L & dat$exposure_x == 1L)
        total_events <- sum(dat$outcome == 1L)
      
        if (a < 3L || total_events < 5L || uniqueN(dat$exposure_x) < 2L) {
          return(data.table(
            entity_type = entity_type, entity = entity, endpoint = endpoint,
            n = nrow(dat), events = total_events, target_event_cases = a,
            method = NA_character_, OR = NA_real_, OR025 = NA_real_,
            OR975 = NA_real_, p_value = NA_real_,
            converged = FALSE, warning = "Insufficient events/variation"
          ))
        }
      
        # --------------------------------------------------------------------------
        # Parsimonious JADER adjustment
        #
        # The original v1 model used the full age-group factor plus uncentered
        # calendar year. In this small, sparse JADER MS universe that caused all
        # 15 bias-reduced fits to fail to converge.
        #
        # v1.1 uses a deliberately parsimonious demographic/calendar specification:
        #   exposure + sex + centered age (per 10 y) + age-missing indicator
        #            + centered calendar year + year-missing indicator.
        #
        # Continuous predictors are centered/scaled to improve numerical stability.
        # Missingness indicators preserve the full reporting universe.
        # --------------------------------------------------------------------------
      
        dat[, sex_model := fifelse(
          sex %chin% c("Male", "Female"), as.character(sex), "Unknown"
        )]
      
        age_med <- suppressWarnings(median(dat$age_midpoint, na.rm = TRUE))
        if (!is.finite(age_med)) age_med <- 50
        dat[, age_missing := as.integer(is.na(age_midpoint))]
        dat[, age10_centered := (
          fifelse(is.na(age_midpoint), age_med, as.numeric(age_midpoint)) - age_med
        ) / 10]
      
        yr_med <- suppressWarnings(median(dat$report_year, na.rm = TRUE))
        if (!is.finite(yr_med)) yr_med <- 2020
        dat[, year_missing := as.integer(is.na(report_year))]
        dat[, year_centered := fifelse(
          is.na(report_year), yr_med, as.numeric(report_year)
        ) - yr_med]
      
        rhs <- c("exposure_x")
      
        if (uniqueN(dat$sex_model) > 1L) {
          rhs <- c(rhs, "factor(sex_model)")
        }
        if (uniqueN(dat$age10_centered) > 1L) {
          rhs <- c(rhs, "age10_centered")
        }
        if (uniqueN(dat$age_missing) > 1L) {
          rhs <- c(rhs, "age_missing")
        }
        if (uniqueN(dat$year_centered) > 1L) {
          rhs <- c(rhs, "year_centered")
        }
        if (uniqueN(dat$year_missing) > 1L) {
          rhs <- c(rhs, "year_missing")
        }
      
        f <- as.formula(paste("outcome ~", paste(rhs, collapse = " + ")))
      
        # Try increasingly conservative bias-reduction variants. Jeffreys-prior
        # penalization is attempted first because it is particularly stable under
        # separation; mean/median bias reduction are retained as fallbacks.
        fit_types <- c("MPL_Jeffreys", "AS_mean", "AS_median")
        fit <- NULL
        chosen_type <- NA_character_
        all_warns <- character()
        all_errors <- character()
      
        for (tp in fit_types) {
          warns <- character()
      
          candidate <- withCallingHandlers(
            tryCatch(
              glm(
                f,
                data = dat,
                family = binomial(),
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
      
          all_warns <- c(all_warns, warns)
      
          if (inherits(candidate, "error")) {
            all_errors <- c(all_errors, paste0(tp, ": ", conditionMessage(candidate)))
            next
          }
      
          co_try <- suppressWarnings(summary(candidate)$coefficients)
          if (!"exposure_x" %in% rownames(co_try)) {
            all_errors <- c(all_errors, paste0(tp, ": exposure_x coefficient absent"))
            next
          }
      
          b_try <- unname(co_try["exposure_x", "Estimate"])
          se_try <- unname(co_try["exposure_x", "Std. Error"])
      
          if (isTRUE(candidate$converged) &&
              is.finite(b_try) && is.finite(se_try) &&
              is.finite(exp(b_try))) {
            fit <- candidate
            chosen_type <- tp
            break
          }
      
          all_errors <- c(
            all_errors,
            paste0(tp, ": non-converged or non-finite exposure estimate")
          )
        }
      
        if (is.null(fit)) {
          return(data.table(
            entity_type = entity_type, entity = entity, endpoint = endpoint,
            n = nrow(dat), events = total_events, target_event_cases = a,
            method = "brglm2_retry_failed",
            OR = NA_real_, OR025 = NA_real_, OR975 = NA_real_,
            p_value = NA_real_, converged = FALSE,
            warning = paste(
              unique(c(all_errors, all_warns)),
              collapse = " | "
            )
          ))
        }
      
        co <- summary(fit)$coefficients
        b <- unname(co["exposure_x", "Estimate"])
        se <- unname(co["exposure_x", "Std. Error"])
        pcol <- grep("^Pr\\(", colnames(co), value = TRUE)
        pv <- if (length(pcol)) unname(co["exposure_x", pcol[1]]) else NA_real_
      
        data.table(
          entity_type = entity_type, entity = entity, endpoint = endpoint,
          n = nrow(dat), events = total_events, target_event_cases = a,
          method = paste0("brglm2_", chosen_type),
          OR = exp(b),
          OR025 = exp(b - 1.96 * se),
          OR975 = exp(b + 1.96 * se),
          p_value = pv,
          converged = TRUE,
          warning = if (length(all_warns)) {
            paste(unique(all_warns), collapse = " | ")
          } else {
            NA_character_
          }
        )
      }
      
      
      log_ms("Running bias-reduced adjusted models for frozen core panel...")
      ADJ_CORE <- rbindlist(lapply(seq_len(nrow(CORE_PANEL)), function(i) {
        fit_adjusted_pair(
          CORE_PANEL$entity_type[i],
          CORE_PANEL$entity[i],
          CORE_PANEL$endpoint[i],
          U_PRIMARY
        )
      }), fill = TRUE)
      ADJ_CORE[, FDR := p.adjust(p_value, method = "BH")]
      
      fwrite(
        ADJ_CORE,
        file.path(OUT, "07_JADER_core_replication_adjusted_models.csv"),
        bom = TRUE
      )
      
      # ------------------------------------------------------------------------------
      # 10. S1P class versus platform-reference sensitivity
      # ------------------------------------------------------------------------------
      
      platform_members <- split_members(
        CLASS_DEF[class_id == "platform_reference", member_drug_ids][1]
      )
      s1p_members <- split_members(
        CLASS_DEF[class_id == "S1P_modulator", member_drug_ids][1]
      )
      
      platform_cases <- SINGLE_CASE_DMT[
        drug_id %in% platform_members, case_key
      ]
      s1p_cases <- SINGLE_CASE_DMT[
        drug_id %in% s1p_members, case_key
      ]
      U_S1P_PLATFORM <- unique(c(platform_cases, s1p_cases))
      
      S1P_PLATFORM_PANEL <- CORE_PANEL[
        entity_type == "class" & entity == "S1P_modulator"
      ]
      
      ROR_S1P_PLATFORM <- run_panel_ror(
        S1P_PLATFORM_PANEL,
        U_S1P_PLATFORM,
        "JADER_S1P_VS_PLATFORM_REFERENCE_2012PLUS",
        "sensitivity"
      )
      fwrite(
        ROR_S1P_PLATFORM,
        file.path(OUT, "08_JADER_S1P_vs_platform_reference_ROR.csv"),
        bom = TRUE
      )
      
      # ------------------------------------------------------------------------------
      # 11. Match the JADER core panel back to the final FAERS primary results
      # ------------------------------------------------------------------------------
      
      FAERS_DIS <- fread(
        file.path(
          FAERS_OUT, "04_disproportionality",
          "all_scenarios_drug_class_disproportionality.csv"
        )
      )
      FAERS_ADJ <- fread(
        file.path(
          FAERS_OUT, "05_adjusted_models",
          "adjusted_drug_class_models_all_scenarios.csv"
        )
      )
      
      FAERS_SCENARIO <- "PRIMARY_PS_SINGLE_CONTEMPORARY_2012PLUS"
      
      F_ROR <- FAERS_DIS[
        scenario == FAERS_SCENARIO &
        comparator_mode == "all_other",
        .(
          entity_type, entity, endpoint,
          FAERS_a = a,
          FAERS_ROR = ROR,
          FAERS_ROR025 = ROR025,
          FAERS_ROR975 = ROR975,
          FAERS_FDR_ROR = FDR_ROR,
          FAERS_strict_signal = strict_project_signal
        )
      ]
      
      F_ADJ <- FAERS_ADJ[
        scenario == FAERS_SCENARIO &
        model_label == "core_demographic_calendar",
        .(
          entity_type, entity, endpoint,
          FAERS_aOR = OR,
          FAERS_aOR025 = OR025,
          FAERS_aOR975 = OR975,
          FAERS_adjusted_FDR = FDR
        )
      ]
      
      J_ROR <- ROR_CORE_PRIMARY[, .(
        entity_type, entity, endpoint, domain,
        JADER_a = a,
        JADER_ROR = ROR,
        JADER_ROR025 = ROR_LCL95,
        JADER_ROR975 = ROR_UCL95,
        JADER_FDR = FDR_fisher
      )]
      
      J_SP <- ROR_CORE_SPONT[, .(
        entity_type, entity, endpoint,
        JADER_spont_a = a,
        JADER_spont_ROR = ROR,
        JADER_spont_ROR025 = ROR_LCL95,
        JADER_spont_ROR975 = ROR_UCL95,
        JADER_spont_FDR = FDR_fisher
      )]
      
      J_ADJ <- ADJ_CORE[, .(
        entity_type, entity, endpoint,
        JADER_aOR = OR,
        JADER_aOR025 = OR025,
        JADER_aOR975 = OR975,
        JADER_adjusted_FDR = FDR,
        JADER_adjusted_converged = converged
      )]
      
      MATCHED <- Reduce(
        function(x, y) merge(
          x, y,
          by = c("entity_type", "entity", "endpoint"),
          all.x = TRUE
        ),
        list(J_ROR, J_SP, J_ADJ, F_ROR, F_ADJ)
      )
      
      MATCHED[, direction_concordant_ROR :=
        is.finite(FAERS_ROR) & is.finite(JADER_ROR) &
        sign(log(FAERS_ROR)) == sign(log(JADER_ROR))
      ]
      MATCHED[, replicated_positive_ROR :=
        is.finite(FAERS_ROR025) & is.finite(JADER_ROR025) &
        FAERS_ROR025 > 1 & JADER_ROR025 > 1
      ]
      MATCHED[, spontaneous_direction_concordant :=
        is.finite(JADER_ROR) & is.finite(JADER_spont_ROR) &
        sign(log(JADER_ROR)) == sign(log(JADER_spont_ROR))
      ]
      MATCHED[, adjusted_direction_concordant :=
        is.finite(FAERS_aOR) & is.finite(JADER_aOR) &
        sign(log(FAERS_aOR)) == sign(log(JADER_aOR))
      ]
      
      fwrite(
        MATCHED,
        file.path(OUT, "09_FAERS_JADER_core_replication_matched.csv"),
        bom = TRUE
      )
      
      # ------------------------------------------------------------------------------
      # 12. Replication summary
      # ------------------------------------------------------------------------------
      
      finite_ror <- MATCHED[is.finite(FAERS_ROR) & is.finite(JADER_ROR)]
      finite_adj <- MATCHED[is.finite(FAERS_aOR) & is.finite(JADER_aOR)]
      
      spearman_ror <- if (nrow(finite_ror) >= 3L) {
        suppressWarnings(cor(
          log(finite_ror$FAERS_ROR),
          log(finite_ror$JADER_ROR),
          method = "spearman"
        ))
      } else NA_real_
      
      spearman_adj <- if (nrow(finite_adj) >= 3L) {
        suppressWarnings(cor(
          log(finite_adj$FAERS_aOR),
          log(finite_adj$JADER_aOR),
          method = "spearman"
        ))
      } else NA_real_
      
      SUMMARY <- data.table(
        metric = c(
          "Frozen core pairs",
          "Pairs with finite FAERS and JADER ROR",
          "ROR direction-concordant pairs",
          "ROR direction concordance (%)",
          "Positive ROR replicated with lower 95% CI >1 in both databases",
          "JADER primary/spontaneous direction-concordant pairs",
          "Spearman correlation of FAERS vs JADER log(ROR)",
          "Pairs with finite adjusted OR in both databases",
          "Adjusted-OR direction-concordant pairs",
          "Adjusted-OR direction concordance (%)",
          "Spearman correlation of FAERS vs JADER log(adjusted OR)"
        ),
        value = c(
          nrow(CORE_PANEL),
          nrow(finite_ror),
          sum(finite_ror$direction_concordant_ROR, na.rm = TRUE),
          if (nrow(finite_ror)) 100 * mean(finite_ror$direction_concordant_ROR, na.rm = TRUE) else NA_real_,
          sum(finite_ror$replicated_positive_ROR, na.rm = TRUE),
          sum(MATCHED$spontaneous_direction_concordant, na.rm = TRUE),
          spearman_ror,
          nrow(finite_adj),
          sum(finite_adj$adjusted_direction_concordant, na.rm = TRUE),
          if (nrow(finite_adj)) 100 * mean(finite_adj$adjusted_direction_concordant, na.rm = TRUE) else NA_real_,
          spearman_adj
        )
      )
      
      fwrite(
        SUMMARY,
        file.path(OUT, "10_FAERS_JADER_replication_summary.csv"),
        bom = TRUE
      )
      
      # ------------------------------------------------------------------------------
      # 13. Simple publication-QC figures
      # ------------------------------------------------------------------------------
      
      if (!requireNamespace("ggplot2", quietly = TRUE)) {
        install.packages("ggplot2", repos = "https://cloud.r-project.org")
      }
      suppressPackageStartupMessages(library(ggplot2))
      
      PLOT <- MATCHED[
        is.finite(FAERS_ROR) & FAERS_ROR > 0 &
        is.finite(JADER_ROR) & JADER_ROR > 0
      ]
      if (nrow(PLOT)) {
        PLOT[, label := paste(entity, endpoint, sep = " | ")]
      
        p1 <- ggplot(PLOT, aes(x = log2(FAERS_ROR), y = log2(JADER_ROR))) +
          geom_hline(yintercept = 0, linewidth = 0.35) +
          geom_vline(xintercept = 0, linewidth = 0.35) +
          geom_point(size = 2.8) +
          geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.5) +
          labs(
            x = "FAERS log2(ROR)",
            y = "JADER log2(ROR)"
          ) +
          theme_classic(base_size = 11)
      
        ggsave(
          file.path(OUT, "Figure_FAERS_JADER_core_logROR_scatter.pdf"),
          p1, width = 6.3, height = 5.4
        )
        ggsave(
          file.path(OUT, "Figure_FAERS_JADER_core_logROR_scatter.tiff"),
          p1, width = 6.3, height = 5.4, dpi = 600, compression = "lzw"
        )
      
        PAIR <- rbindlist(list(
          PLOT[, .(
            entity, endpoint, domain,
            database = "FAERS",
            ROR = FAERS_ROR, LCL = FAERS_ROR025, UCL = FAERS_ROR975
          )],
          PLOT[, .(
            entity, endpoint, domain,
            database = "JADER",
            ROR = JADER_ROR, LCL = JADER_ROR025, UCL = JADER_ROR975
          )]
        ))
        PAIR[, pair_label := paste(entity, endpoint, sep = " — ")]
        PAIR[, pair_label := factor(pair_label, levels = rev(unique(pair_label)))]
      
        p2 <- ggplot(PAIR, aes(x = ROR, y = pair_label, shape = database)) +
          geom_vline(xintercept = 1, linewidth = 0.4) +
          geom_errorbar(
            aes(xmin = LCL, xmax = UCL),
            width = 0.15,
            position = position_dodge(width = 0.45),
            orientation = "y"
          ) +
          geom_point(size = 2.3, position = position_dodge(width = 0.45)) +
          scale_x_log10() +
          labs(
            x = "Reporting odds ratio (log scale)",
            y = NULL,
            shape = NULL
          ) +
          theme_classic(base_size = 10)
      
        ggsave(
          file.path(OUT, "Figure_FAERS_JADER_core_paired_forest.pdf"),
          p2, width = 8.4, height = 6.6
        )
        ggsave(
          file.path(OUT, "Figure_FAERS_JADER_core_paired_forest.tiff"),
          p2, width = 8.4, height = 6.6, dpi = 600, compression = "lzw"
        )
      }
      
      # ------------------------------------------------------------------------------
      # 14. Final audit note
      # ------------------------------------------------------------------------------
      
      AUDIT <- c(
        "JADER external replication analysis completed.",
        "Primary universe: canonical MS, latest report version, >=2012, exactly one contemporary suspected DMT.",
        "Primary comparator: all other contemporary MS DMTs.",
        "Sensitivity: spontaneous-only reports.",
        paste0("Primary universe n=", format(length(U_PRIMARY), big.mark = ",")),
        paste0("Spontaneous sensitivity universe n=", format(length(U_SPONT), big.mark = ",")),
        paste0("Frozen core pairs=", nrow(CORE_PANEL)),
        "Anti-CD20 humoral-deficiency replication was not forced because MS-restricted JADER event counts were below the prespecified feasibility threshold.",
        "All-JADER rituximab/alemtuzumab/cladribine results were deliberately excluded from MS replication because they predominantly represent non-MS indications/products.",
        "Interpret all RORs/aORs as reporting associations, not incidence or causal risk."
      )
      writeLines(AUDIT, file.path(OUT, "README_REPLICATION_RESULTS.txt"))
      
      log_ms("JADER replication completed.")
      log_ms("Outputs:", OUT)
      print(SUMMARY)

###############################################################################
# END ORIGINAL FILE: 12_MS_JADER_REPLICATION.R
###############################################################################
    }, envir=.GlobalEnv)
  )
}

ms_core_run_list <- function() .ms_core_run_scripts
