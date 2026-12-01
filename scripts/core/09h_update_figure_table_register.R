
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09h: UPDATE FIGURE AND TABLE REGISTER
#
# Register:
#   Supplementary Figures S10-S11
#   Ten panel-level source-data files
#   Supplementary Tables S26-S29
#
# Preserve all previously registered outputs.
# Replace only the specified Module 09 identifiers.
# Validate all registered scripts and output paths.
#
# No biological analyses or hypothesis tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
FIGURE_DIR <- file.path(BASE_DIR, "figures")
DATA_DIR <- file.path(BASE_DIR, "figure_data")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

REGISTER_PATH <- file.path(
  "manuscript",
  "figure_table_register.csv"
)

FIGURE_CACHE <- file.path(
  CACHE_DIR,
  "09_nmd_figure_generation.rds"
)

COMPARISON_CACHE <- file.path(
  CACHE_DIR,
  "09_gene_level_nmd_comparisons.rds"
)

OPPORTUNITY_CACHE <- file.path(
  CACHE_DIR,
  "09_opportunity_adjusted_nmd_escape.rds"
)

FIGURE_SCRIPT <-
  "scripts/core/09f_make_nmd_figures.R"

GENE_COMPARISON_SCRIPT <-
  "scripts/core/09d_compare_gene_level_nmd_escape.R"

OPPORTUNITY_SCRIPT <-
  "scripts/core/09e_opportunity_adjusted_nmd_escape.R"

REGISTER_SCRIPT <-
  "scripts/core/09h_update_figure_table_register.R"

EXPECTED_PREVIOUS_ENTRIES <- 76L
EXPECTED_NEW_ENTRIES <- 16L
EXPECTED_FINAL_ENTRIES <- 92L

required_paths <- c(
  REGISTER_PATH,
  FIGURE_CACHE,
  COMPARISON_CACHE,
  OPPORTUNITY_CACHE,
  FIGURE_SCRIPT,
  GENE_COMPARISON_SCRIPT,
  OPPORTUNITY_SCRIPT,
  REGISTER_SCRIPT
)

stopifnot(
  all(file.exists(required_paths))
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Validate authoritative analytical caches
# ------------------------------------------------------------

figure_results <- readRDS(FIGURE_CACHE)

gene_results <- readRDS(COMPARISON_CACHE)

opportunity_results <- readRDS(
  OPPORTUNITY_CACHE
)

stopifnot(
  isTRUE(
    figure_results$validation_summary$
      nmd_figure_generation_complete
  ),
  isTRUE(
    gene_results$validation_summary$
      gene_level_nmd_comparison_complete
  ),
  isTRUE(
    opportunity_results$validation_summary$
      opportunity_adjusted_nmd_complete
  ),
  figure_results$validation_summary$
    n_reconciled_supplementary_tables == 4L,
  figure_results$validation_summary$
    n_source_data_files == 10L,
  figure_results$validation_summary$
    n_figures == 2L,
  figure_results$validation_summary$
    n_figure_files == 4L,
  figure_results$validation_summary$
    n_matched_pairs == 51L,
  figure_results$validation_summary$
    n_observed_variants == 2912L,
  figure_results$validation_summary$
    n_observed_evaluable_genes == 324L,
  figure_results$validation_summary$
    n_theoretical_opportunities == 180577L
)

cat("\nCHECK 1: AUTHORITATIVE CACHES VERIFIED\n")

cat("Gene-level NMD comparisons: PASS\n")
cat("Opportunity-adjusted NMD comparisons: PASS\n")
cat("Figure-generation validation: PASS\n")
cat("Supplementary tables reconciled: 4/4\n")
cat("Panel source-data files: 10/10\n")

# ------------------------------------------------------------
# 3. Read existing register
#
# Force character columns to preserve the existing
# register schema and prevent type inference errors.
# ------------------------------------------------------------

register <- readr::read_csv(
  REGISTER_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

required_columns <- c(
  "identifier",
  "title",
  "module",
  "manuscript_location",
  "script",
  "output_file",
  "analytical_population",
  "status"
)

stopifnot(
  identical(
    names(register),
    required_columns
  ),
  !anyNA(register$identifier),
  !anyDuplicated(register$identifier)
)

original_register_md5 <- unname(
  tools::md5sum(REGISTER_PATH)
)

cat("\nCHECK 2: EXISTING REGISTER\n")

cat(
  "Existing register entries:",
  nrow(register),
  "\n"
)

cat(
  "Duplicate identifiers:",
  sum(duplicated(register$identifier)),
  "\n"
)

# ------------------------------------------------------------
# 4. Define analytical population descriptions
# ------------------------------------------------------------

POP_OBSERVED <- paste(
  "324 representative genes;",
  "32 discordant and 292 background;",
  "2912 validated stop-gained SNVs"
)

POP_ALL_GENES <- paste(
  "360 representative genes;",
  "32 discordant and 328 background;",
  "324 genes with observed stop-gained SNVs"
)

POP_OPPORTUNITIES <- paste(
  "360 representative transcripts;",
  "180577 theoretical stop-generating SNV opportunities"
)

POP_OBSERVED_OPPORTUNITIES <- paste(
  "324 observed variant-bearing genes;",
  "2912 observed stop-gained SNVs;",
  "174528 corresponding theoretical stop-SNV opportunities"
)

POP_MATCHED <- paste(
  "Frozen matched populations;",
  "31 LOEUF-matched pairs and",
  "20 LOEUF-and-CDS-length-matched pairs"
)

POP_SENSITIVITY <- paste(
  "Full observed population;",
  "minimum 3, 5 and 10 stop-gained SNV subsets;",
  "31 matched design A pairs;",
  "20 matched design B pairs"
)

MODULE_NAME <- "09"

STATUS <- "Validated"

# ------------------------------------------------------------
# 5. Register supplementary figures
# ------------------------------------------------------------

figure_entries <- tibble::tibble(
  identifier = c(
    "Figure S10",
    "Figure S11"
  ),
  
  title = c(
    paste(
      "Predicted nonsense-mediated decay escape",
      "and transcript-specific stop-SNV opportunities"
    ),
    
    paste(
      "Sensitivity of predicted nonsense-mediated decay",
      "escape comparisons to classification rules",
      "and analytical population"
    )
  ),
  
  module = MODULE_NAME,
  
  manuscript_location = c(
    "Supplementary Figures; NMD escape Results",
    "Supplementary Figures; NMD sensitivity Results"
  ),
  
  script = FIGURE_SCRIPT,
  
  output_file = file.path(
    FIGURE_DIR,
    c(
      "Figure_S10_nmd_escape.pdf",
      "Figure_S11_nmd_sensitivity.pdf"
    )
  ),
  
  analytical_population = c(
    POP_OBSERVED_OPPORTUNITIES,
    POP_SENSITIVITY
  ),
  
  status = STATUS
)

# ------------------------------------------------------------
# 6. Register Figure S10 panel-level source data
# ------------------------------------------------------------

s10_panel_entries <- tibble::tibble(
  identifier = paste0(
    "Figure S10",
    letters[1:6],
    " data"
  ),
  
  title = c(
    "Observed gene-level predicted NMD escape proportions",
    "Gene-weighted empirical cumulative escape distributions",
    "Expected NMD escape proportions from stop-SNV opportunities",
    "Observed versus expected NMD escape proportions",
    "Opportunity-centred gene-level NMD escape proportions",
    "Decomposition of the observed mean NMD escape contrast"
  ),
  
  module = MODULE_NAME,
  
  manuscript_location = paste0(
    "Supplementary Figure S10",
    LETTERS[1:6],
    " source data"
  ),
  
  script = FIGURE_SCRIPT,
  
  output_file = file.path(
    DATA_DIR,
    paste0(
      "Figure_S10",
      letters[1:6],
      "_data.csv"
    )
  ),
  
  analytical_population = c(
    POP_OBSERVED,
    POP_OBSERVED,
    POP_OBSERVED_OPPORTUNITIES,
    POP_OBSERVED_OPPORTUNITIES,
    POP_OBSERVED_OPPORTUNITIES,
    POP_OBSERVED_OPPORTUNITIES
  ),
  
  status = STATUS
)

# ------------------------------------------------------------
# 7. Register Figure S11 panel-level source data
# ------------------------------------------------------------

s11_panel_entries <- tibble::tibble(
  identifier = paste0(
    "Figure S11",
    letters[1:4],
    " data"
  ),
  
  title = c(
    "Sensitivity to NMD classification definitions",
    "Population-specific NMD contrast decomposition",
    "Observed opportunity-centred contrasts and simulated reference intervals",
    "Opportunity-centred NMD escape proportions in frozen matched pairs"
  ),
  
  module = MODULE_NAME,
  
  manuscript_location = paste0(
    "Supplementary Figure S11",
    LETTERS[1:4],
    " source data"
  ),
  
  script = FIGURE_SCRIPT,
  
  output_file = file.path(
    DATA_DIR,
    paste0(
      "Figure_S11",
      letters[1:4],
      "_data.csv"
    )
  ),
  
  analytical_population = c(
    POP_OBSERVED,
    POP_SENSITIVITY,
    POP_SENSITIVITY,
    POP_MATCHED
  ),
  
  status = STATUS
)

# ------------------------------------------------------------
# 8. Register supplementary tables
# ------------------------------------------------------------

table_entries <- tibble::tibble(
  identifier = c(
    "Table S26",
    "Table S27",
    "Table S28",
    "Table S29"
  ),
  
  title = c(
    paste(
      "Transcript architecture and gene-level",
      "predicted nonsense-mediated decay escape"
    ),
    
    paste(
      "Primary gene-level comparison of",
      "predicted nonsense-mediated decay escape"
    ),
    
    paste(
      "Gene-specific theoretical stop-SNV opportunities",
      "and opportunity-centred NMD escape proportions"
    ),
    
    paste(
      "Opportunity-centred nonsense-mediated decay",
      "escape comparisons across analytical populations"
    )
  ),
  
  module = MODULE_NAME,
  
  manuscript_location = c(
    "Supplementary Tables; NMD architecture and annotation",
    "Supplementary Tables; primary NMD comparison",
    "Supplementary Tables; theoretical NMD opportunity reference",
    "Supplementary Tables; NMD population sensitivity analyses"
  ),
  
  script = c(
    GENE_COMPARISON_SCRIPT,
    GENE_COMPARISON_SCRIPT,
    OPPORTUNITY_SCRIPT,
    OPPORTUNITY_SCRIPT
  ),
  
  output_file = file.path(
    TABLE_DIR,
    c(
      "Table_S26_gene_level_nmd_escape.csv",
      "Table_S27_gene_level_nmd_comparisons.csv",
      "Table_S28_nmd_opportunity_reference.csv",
      "Table_S29_nmd_opportunity_comparisons.csv"
    )
  ),
  
  analytical_population = c(
    POP_ALL_GENES,
    POP_OBSERVED,
    POP_OPPORTUNITIES,
    POP_SENSITIVITY
  ),
  
  status = STATUS
)

# ------------------------------------------------------------
# 9. Combine and validate new entries
# ------------------------------------------------------------

new_entries <- dplyr::bind_rows(
  figure_entries,
  s10_panel_entries,
  s11_panel_entries,
  table_entries
) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      as.character
    )
  )

stopifnot(
  identical(
    names(new_entries),
    required_columns
  ),
  nrow(new_entries) ==
    EXPECTED_NEW_ENTRIES,
  !anyDuplicated(new_entries$identifier),
  !anyDuplicated(new_entries$output_file),
  !anyNA(new_entries),
  all(
    vapply(
      new_entries,
      function(x) all(nzchar(x)),
      logical(1)
    )
  ),
  nrow(figure_entries) == 2L,
  nrow(s10_panel_entries) == 6L,
  nrow(s11_panel_entries) == 4L,
  nrow(table_entries) == 4L
)

cat("\nCHECK 3: NEW MODULE 09 REGISTER ENTRIES\n")

print(
  new_entries %>%
    dplyr::select(
      identifier,
      module,
      script,
      output_file,
      status
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Validate registered paths
# ------------------------------------------------------------

path_qc <- new_entries %>%
  dplyr::transmute(
    identifier,
    script,
    output_file,
    script_exists =
      file.exists(script),
    output_exists =
      file.exists(output_file),
    output_size_bytes =
      as.numeric(file.info(output_file)$size),
    output_md5 =
      unname(tools::md5sum(output_file))
  ) %>%
  dplyr::mutate(
    path_validated =
      script_exists &
      output_exists &
      !is.na(output_size_bytes) &
      output_size_bytes > 0 &
      !is.na(output_md5)
  )

stopifnot(
  nrow(path_qc) ==
    EXPECTED_NEW_ENTRIES,
  all(path_qc$path_validated)
)

cat("\nCHECK 4: SCRIPT AND OUTPUT PATH VALIDATION\n")

print(
  path_qc %>%
    dplyr::select(
      identifier,
      script_exists,
      output_exists,
      output_size_bytes,
      path_validated
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Validate accompanying PNG exports
#
# Register the canonical PDF figure outputs.
# Verify the equivalent 600 dpi PNG files separately.
# ------------------------------------------------------------

png_paths <- file.path(
  FIGURE_DIR,
  c(
    "Figure_S10_nmd_escape.png",
    "Figure_S11_nmd_sensitivity.png"
  )
)

png_qc <- tibble::tibble(
  identifier = c(
    "Figure S10 PNG",
    "Figure S11 PNG"
  ),
  path = png_paths,
  exists = file.exists(png_paths),
  size_bytes = as.numeric(
    file.info(png_paths)$size
  ),
  md5 = unname(
    tools::md5sum(png_paths)
  )
) %>%
  dplyr::mutate(
    validated =
      exists &
      !is.na(size_bytes) &
      size_bytes > 0 &
      !is.na(md5)
  )

stopifnot(
  nrow(png_qc) == 2L,
  all(png_qc$validated)
)

cat("\nCHECK 5: ACCOMPANYING PNG VALIDATION\n")

print(
  png_qc,
  width = Inf
)

# ------------------------------------------------------------
# 12. Reconcile registered outputs with figure cache
# ------------------------------------------------------------

registered_figure_paths <-
  figure_entries$output_file

cached_pdf_paths <- unname(
  figure_results$figure_paths[
    grepl(
      "\\.pdf$",
      figure_results$figure_paths
    )
  ]
)

registered_data_paths <- c(
  s10_panel_entries$output_file,
  s11_panel_entries$output_file
)

cached_data_paths <- unname(
  figure_results$data_paths
)

stopifnot(
  setequal(
    registered_figure_paths,
    cached_pdf_paths
  ),
  setequal(
    registered_data_paths,
    cached_data_paths
  ),
  setequal(
    png_paths,
    unname(
      figure_results$figure_paths[
        grepl(
          "\\.png$",
          figure_results$figure_paths
        )
      ]
    )
  ),
  setequal(
    table_entries$output_file,
    c(
      unname(gene_results$table_paths),
      unname(opportunity_results$table_paths)
    )
  )
)

cat("\nCHECK 6: AUTHORITATIVE OUTPUT RECONCILIATION\n")

cat("PDF figure paths: 2/2\n")
cat("PNG figure paths: 2/2\n")
cat("Panel source-data paths: 10/10\n")
cat("Supplementary table paths: 4/4\n")

# ------------------------------------------------------------
# 13. Preserve previous register entries
#
# Remove only the identifiers explicitly being
# registered by this module.
#
# This permits safe, idempotent rerunning.
# ------------------------------------------------------------

previous_module09_entries <- register %>%
  dplyr::filter(
    identifier %in% new_entries$identifier
  )

preserved_entries <- register %>%
  dplyr::filter(
    !identifier %in% new_entries$identifier
  )

# Protect against accidental reuse of an existing
# identifier assigned to a different output.

if (nrow(previous_module09_entries) > 0L) {
  
  collision_qc <- previous_module09_entries %>%
    dplyr::select(
      identifier,
      existing_output_file = output_file
    ) %>%
    dplyr::left_join(
      new_entries %>%
        dplyr::select(
          identifier,
          replacement_output_file = output_file
        ),
      by = "identifier"
    )
  
  stopifnot(
    all(
      collision_qc$existing_output_file ==
        collision_qc$replacement_output_file
    )
  )
}

stopifnot(
  nrow(preserved_entries) ==
    EXPECTED_PREVIOUS_ENTRIES
)

updated_register <- dplyr::bind_rows(
  preserved_entries,
  new_entries
)

stopifnot(
  nrow(updated_register) ==
    EXPECTED_FINAL_ENTRIES,
  identical(
    names(updated_register),
    required_columns
  ),
  !anyDuplicated(
    updated_register$identifier
  ),
  !anyNA(
    updated_register$identifier
  ),
  sum(
    updated_register$identifier %in%
      new_entries$identifier
  ) == EXPECTED_NEW_ENTRIES
)

# Confirm that all non-Module-09 entries are retained
# without modification or reordering.

preservation_check <- updated_register %>%
  dplyr::filter(
    !identifier %in% new_entries$identifier
  )

previous_entries_preserved <- identical(
  preserved_entries,
  preservation_check
)

stopifnot(previous_entries_preserved)

cat("\nCHECK 7: REGISTER UPDATE RECONCILIATION\n")

print(
  tibble::tibble(
    original_register_entries =
      nrow(register),
    previous_module09_entries_replaced =
      nrow(previous_module09_entries),
    previous_entries_preserved =
      nrow(preserved_entries),
    new_module09_entries =
      nrow(new_entries),
    final_register_entries =
      nrow(updated_register),
    duplicate_identifiers =
      sum(
        duplicated(
          updated_register$identifier
        )
      ),
    previous_entries_unchanged =
      previous_entries_preserved
  ),
  width = Inf
)

# ------------------------------------------------------------
# 14. Final pre-write validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_previous_entries_preserved =
    nrow(preserved_entries),
  n_module09_entries =
    nrow(new_entries),
  n_new_figure_entries =
    nrow(figure_entries),
  n_new_panel_data_entries =
    nrow(s10_panel_entries) +
    nrow(s11_panel_entries),
  n_new_table_entries =
    nrow(table_entries),
  n_final_register_entries =
    nrow(updated_register),
  n_duplicate_identifiers =
    sum(
      duplicated(
        updated_register$identifier
      )
    ),
  n_registered_scripts_verified =
    sum(path_qc$script_exists),
  n_registered_outputs_verified =
    sum(path_qc$path_validated),
  n_png_exports_verified =
    sum(png_qc$validated),
  previous_entries_unchanged =
    previous_entries_preserved,
  authoritative_output_paths_reconciled =
    TRUE,
  new_analyses_performed =
    FALSE,
  new_hypothesis_tests_performed =
    FALSE
)

validation_summary$
  module09_register_update_complete <-
  validation_summary$
  n_previous_entries_preserved == 76L &
  validation_summary$
  n_module09_entries == 16L &
  validation_summary$
  n_new_figure_entries == 2L &
  validation_summary$
  n_new_panel_data_entries == 10L &
  validation_summary$
  n_new_table_entries == 4L &
  validation_summary$
  n_final_register_entries == 92L &
  validation_summary$
  n_duplicate_identifiers == 0L &
  validation_summary$
  n_registered_scripts_verified == 16L &
  validation_summary$
  n_registered_outputs_verified == 16L &
  validation_summary$
  n_png_exports_verified == 2L &
  validation_summary$
  previous_entries_unchanged &
  validation_summary$
  authoritative_output_paths_reconciled

stopifnot(
  isTRUE(
    validation_summary$
      module09_register_update_complete
  )
)

# ------------------------------------------------------------
# 15. Write and independently reread updated register
#
# Validate temporary file before replacing register.
# ------------------------------------------------------------

temporary_register <- tempfile(
  pattern = "figure_table_register_",
  tmpdir = dirname(REGISTER_PATH),
  fileext = ".csv"
)

readr::write_csv(
  updated_register,
  temporary_register
)

temporary_check <- readr::read_csv(
  temporary_register,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

stopifnot(
  identical(
    as.data.frame(temporary_check),
    as.data.frame(updated_register)
  )
)

stopifnot(
  identical(
    unname(tools::md5sum(REGISTER_PATH)),
    original_register_md5
  )
)

stopifnot(
  file.rename(
    temporary_register,
    REGISTER_PATH
  )
)

final_register <- readr::read_csv(
  REGISTER_PATH,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

stopifnot(
  identical(
    as.data.frame(final_register),
    as.data.frame(updated_register)
  ),
  nrow(final_register) == 92L,
  !anyDuplicated(final_register$identifier)
)

validation_summary$
  register_write_verified <- TRUE

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 16. Export validation evidence
# ------------------------------------------------------------

readr::write_csv(
  path_qc,
  file.path(
    QC_DIR,
    "09h_register_path_validation.csv"
  )
)

readr::write_csv(
  png_qc,
  file.path(
    QC_DIR,
    "09h_register_png_validation.csv"
  )
)

readr::write_csv(
  validation_summary,
  file.path(
    QC_DIR,
    "09h_validation_summary.csv"
  )
)

# ------------------------------------------------------------
# 17. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MODULE 09 FIGURE/TABLE REGISTER COMPLETE\n")
cat("============================================\n")

cat("\nPrevious register entries preserved: 76\n")
cat("Module 09 entries registered: 16\n")
cat("Supplementary figures: 2\n")
cat("Panel source-data entries: 10\n")
cat("Supplementary tables: 4\n")
cat("Total register entries: 92\n")
cat("Duplicate identifiers: 0\n")
cat("Registered script paths verified: 16/16\n")
cat("Registered output paths verified: 16/16\n")
cat("Accompanying PNG exports verified: 2/2\n")
cat("Previous register entries unchanged: TRUE\n")
cat("Register write independently verified: TRUE\n")
cat("New biological analyses performed: FALSE\n")

cat("\nUpdated register:\n")
cat(REGISTER_PATH, "\n")

cat("\nRegister MD5:\n")
print(tools::md5sum(REGISTER_PATH))

cat("\nModule 09 register entries:\n")

print(
  final_register %>%
    dplyr::filter(
      identifier %in% new_entries$identifier
    ) %>%
    dplyr::select(
      identifier,
      output_file,
      status
    ),
  n = Inf,
  width = Inf
)

# ============================================================
# END OF SCRIPT
# ============================================================
