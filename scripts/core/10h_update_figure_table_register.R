
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10h: UPDATE FIGURE/TABLE REGISTER
#
# Register validated Module 10 outputs.
# Preserve all previous register entries.
# No new analyses, tests or simulations.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"

CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

REGISTER <- "manuscript/figure_table_register.csv"

FIGURE_CACHE <- file.path(
  CACHE, "10_pext_figure_generation.rds"
)

FIGURE_SCRIPT <- "scripts/core/10f_make_pext_figures.R"

GENE_SCRIPT <- "scripts/core/10d_compare_gene_level_pext.R"

OPPORTUNITY_SCRIPT <- "scripts/core/10e_opportunity_adjusted_pext.R"

# ------------------------------------------------------------
# 1. Verify authoritative inputs
# ------------------------------------------------------------

stopifnot(
  all(file.exists(c(
    REGISTER,
    FIGURE_CACHE,
    FIGURE_SCRIPT,
    GENE_SCRIPT,
    OPPORTUNITY_SCRIPT
  )))
)

cache_md5 <- unname(tools::md5sum(FIGURE_CACHE))

f <- readRDS(FIGURE_CACHE)

v <- f$validation_summary

stopifnot(
  isTRUE(v$pext_figure_generation_complete),
  v$n_reconciled_supplementary_tables == 4L,
  v$n_source_data_files == 10L,
  v$n_figures == 2L,
  v$n_figure_files == 4L,
  v$n_matched_pairs == 51L,
  v$n_observed_variants == 2912L,
  v$n_observed_evaluable_genes == 324L,
  v$n_theoretical_opportunities == 180577L,
  v$n_usable_all_stop_opportunities == 180393L,
  isTRUE(v$matched_contrasts_reconciled),
  !v$new_hypothesis_tests_performed,
  !v$new_simulations_performed
)

cat("\nCHECK 1: AUTHORITATIVE FIGURE CACHE VERIFIED\n")

# ------------------------------------------------------------
# 2. Read existing register
# ------------------------------------------------------------

register_columns <- c(
  "identifier",
  "title",
  "module",
  "manuscript_location",
  "script",
  "output_file",
  "analytical_population",
  "status"
)

existing <- readr::read_csv(
  REGISTER,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  )
)

stopifnot(
  identical(names(existing), register_columns),
  !anyDuplicated(existing$identifier)
)

new_identifiers <- c(
  "Figure S12",
  "Figure S13",
  paste0("Figure S12", letters[1:6], " data"),
  paste0("Figure S13", letters[1:4], " data"),
  paste0("Table S", 30:33)
)

stopifnot(
  length(new_identifiers) == 16L,
  !anyDuplicated(new_identifiers)
)

# Permit a safe rerun, replacing only these 16 entries.

previous <- existing %>%
  dplyr::filter(
    !identifier %in% new_identifiers
  )

stopifnot(nrow(previous) == 92L)

cat("\nCHECK 2: EXISTING REGISTER\n")

cat("Existing entries:", nrow(existing), "\n")
cat("Previous entries to preserve:", nrow(previous), "\n")

# ------------------------------------------------------------
# 3. Define analytical populations
# ------------------------------------------------------------

POP_OBSERVED <- paste(
  "2912 observed stop-gained SNVs;",
  "324 genes (32 discordant, 292 background)."
)

POP_REFERENCE <- paste(
  "180577 theoretical stop-SNV opportunities;",
  "180393 usable all-stop pext annotations;",
  "179905 usable HC-stop annotations;",
  "360 representative genes."
)

POP_COMPARISON <- paste(
  POP_OBSERVED,
  POP_REFERENCE
)

POP_SENSITIVITY <- paste(
  POP_COMPARISON,
  "Minimum variant-count subsets;",
  "31 LOEUF-matched pairs;",
  "20 LOEUF-and-CDS-length-matched pairs."
)

# ------------------------------------------------------------
# 4. Helper to construct register entries
# ------------------------------------------------------------

entry <- function(
    identifier,
    title,
    location,
    script,
    output_file,
    population
) {
  
  tibble::tibble(
    identifier = identifier,
    title = title,
    module = "10",
    manuscript_location = location,
    script = script,
    output_file = unname(output_file),
    analytical_population = population,
    status = "Validated"
  )
}

# ------------------------------------------------------------
# 5. Register supplementary figures
# ------------------------------------------------------------

figure_entries <- dplyr::bind_rows(
  
  entry(
    "Figure S12",
    paste(
      "Transcript-expression context of observed",
      "stop-gained variants and opportunity-adjusted",
      "low-pext comparisons"
    ),
    "Supplementary Figures",
    FIGURE_SCRIPT,
    f$figure_paths[["S12_pdf"]],
    POP_COMPARISON
  ),
  
  entry(
    "Figure S13",
    paste(
      "Sensitivity of transcript-expression",
      "associations to endpoint definition,",
      "observed variant count and gene matching"
    ),
    "Supplementary Figures",
    FIGURE_SCRIPT,
    f$figure_paths[["S13_pdf"]],
    POP_SENSITIVITY
  )
)

# ------------------------------------------------------------
# 6. Register panel source data
# ------------------------------------------------------------

panel_spec <- tibble::tribble(
  ~panel, ~title, ~population,
  
  "S12a",
  "Equal-gene-weighted observed pext ECDF",
  POP_OBSERVED,
  
  "S12b",
  "Observed per-gene low-pext proportions",
  POP_OBSERVED,
  
  "S12c",
  "Expected low-pext proportions in observed genes",
  POP_COMPARISON,
  
  "S12d",
  "Observed versus expected low-pext proportions",
  POP_COMPARISON,
  
  "S12e",
  "Opportunity-centred low-pext proportions",
  POP_COMPARISON,
  
  "S12f",
  "Decomposition of the mean low-pext contrast",
  POP_COMPARISON,
  
  "S13a",
  "Continuous gene-level pext endpoints",
  POP_OBSERVED,
  
  "S13b",
  "Contrast decomposition across analytical designs",
  POP_SENSITIVITY,
  
  "S13c",
  "All-stop and HC-stop opportunity-adjusted contrasts",
  POP_SENSITIVITY,
  
  "S13d",
  "Opportunity-centred proportions in frozen matched pairs",
  "51 frozen matched pairs across designs A and B."
)

panel_entries <- dplyr::bind_rows(
  lapply(seq_len(nrow(panel_spec)), function(i) {
    
    panel <- panel_spec$panel[i]
    
    entry(
      paste0("Figure ", panel, " data"),
      panel_spec$title[i],
      "Supplementary Figure source data",
      FIGURE_SCRIPT,
      f$data_paths[[panel]],
      panel_spec$population[i]
    )
  })
)

# ------------------------------------------------------------
# 7. Register supplementary tables
# ------------------------------------------------------------

table_entries <- dplyr::bind_rows(
  
  entry(
    "Table S30",
    paste(
      "Gene-level transcript-expression summaries",
      "for observed stop-gained SNVs"
    ),
    "Supplementary Tables",
    GENE_SCRIPT,
    f$table_paths[["S30"]],
    paste(
      "360 representative genes;",
      POP_OBSERVED
    )
  ),
  
  entry(
    "Table S31",
    paste(
      "Gene-level comparisons of observed",
      "transcript-expression endpoints"
    ),
    "Supplementary Tables",
    GENE_SCRIPT,
    f$table_paths[["S31"]],
    POP_OBSERVED
  ),
  
  entry(
    "Table S32",
    "Gene-specific theoretical low-pext opportunity references",
    "Supplementary Tables",
    OPPORTUNITY_SCRIPT,
    f$table_paths[["S32"]],
    paste(
      POP_REFERENCE,
      "720 gene-definition records."
    )
  ),
  
  entry(
    "Table S33",
    paste(
      "Opportunity-adjusted transcript-expression",
      "comparisons and sensitivity analyses"
    ),
    "Supplementary Tables",
    OPPORTUNITY_SCRIPT,
    f$table_paths[["S33"]],
    POP_SENSITIVITY
  )
)

# ------------------------------------------------------------
# 8. Combine new entries
# ------------------------------------------------------------

new_entries <- dplyr::bind_rows(
  figure_entries,
  panel_entries,
  table_entries
)

stopifnot(
  nrow(figure_entries) == 2L,
  nrow(panel_entries) == 10L,
  nrow(table_entries) == 4L,
  nrow(new_entries) == 16L,
  identical(names(new_entries), register_columns),
  !anyNA(new_entries),
  !anyDuplicated(new_entries$identifier),
  setequal(
    new_entries$identifier,
    new_identifiers
  )
)

cat("\nCHECK 3: NEW REGISTER ENTRIES\n")

print(
  new_entries %>%
    dplyr::select(
      identifier, output_file, status
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Validate all new script and output paths
# ------------------------------------------------------------

path_qc <- new_entries %>%
  dplyr::transmute(
    identifier,
    script,
    output_file,
    script_exists = file.exists(script),
    output_exists = file.exists(output_file),
    output_size_bytes = file.info(output_file)$size
  )

stopifnot(
  all(path_qc$script_exists),
  all(path_qc$output_exists),
  all(path_qc$output_size_bytes > 0)
)

cat("\nCHECK 4: REGISTERED PATH VALIDATION\n")

print(
  path_qc %>%
    dplyr::select(
      identifier,
      script_exists,
      output_exists,
      output_size_bytes
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Validate accompanying PNG exports
# ------------------------------------------------------------

png_paths <- unname(
  f$figure_paths[c("S12_png", "S13_png")]
)

png_qc <- tibble::tibble(
  path = png_paths,
  exists = file.exists(png_paths),
  size_bytes = file.info(png_paths)$size
)

stopifnot(
  nrow(png_qc) == 2L,
  all(png_qc$exists),
  all(png_qc$size_bytes > 0)
)

cat("\nCHECK 5: PNG EXPORT VALIDATION\n")

print(png_qc, width = Inf)

# ------------------------------------------------------------
# 11. Reconcile registered paths against figure cache
# ------------------------------------------------------------

expected_outputs <- c(
  unname(f$figure_paths[c("S12_pdf", "S13_pdf")]),
  unname(f$data_paths),
  unname(f$table_paths)
)

paths_reconciled <- setequal(
  new_entries$output_file,
  expected_outputs
)

stopifnot(
  length(expected_outputs) == 16L,
  paths_reconciled
)

# Verify figure checksums against the export inventory.

current_figure_md5 <- unname(
  tools::md5sum(f$figure_inventory$path)
)

stopifnot(
  identical(
    current_figure_md5,
    f$figure_inventory$md5
  )
)

cat("\nCHECK 6: AUTHORITATIVE OUTPUT RECONCILIATION\n")

cat("Registered output paths reconciled: TRUE\n")
cat("Figure export checksums reconciled: TRUE\n")

# ------------------------------------------------------------
# 12. Construct updated register
# ------------------------------------------------------------

updated <- dplyr::bind_rows(
  previous,
  new_entries
)

previous_recovered <- updated %>%
  dplyr::filter(
    !identifier %in% new_identifiers
  )

previous_unchanged <- identical(
  as.data.frame(previous),
  as.data.frame(previous_recovered)
)

stopifnot(
  nrow(updated) == 108L,
  !anyDuplicated(updated$identifier),
  previous_unchanged,
  identical(names(updated), register_columns)
)

cat("\nCHECK 7: REGISTER CARDINALITY\n")

print(
  tibble::tibble(
    n_previous_entries = nrow(previous),
    n_new_entries = nrow(new_entries),
    n_final_entries = nrow(updated),
    n_duplicates = sum(
      duplicated(updated$identifier)
    ),
    previous_entries_unchanged = previous_unchanged
  ),
  width = Inf
)

# ------------------------------------------------------------
# 13. Write and independently verify register
# ------------------------------------------------------------

temporary_register <- tempfile(
  pattern = "figure_table_register_",
  tmpdir = dirname(REGISTER),
  fileext = ".csv"
)

readr::write_csv(
  updated,
  temporary_register
)

read_register <- function(path) {
  
  readr::read_csv(
    path,
    show_col_types = FALSE,
    col_types = readr::cols(
      .default = readr::col_character()
    )
  )
}

temporary_check <- read_register(
  temporary_register
)

stopifnot(
  identical(
    as.data.frame(updated),
    as.data.frame(temporary_check)
  )
)

stopifnot(
  file.rename(
    temporary_register,
    REGISTER
  )
)

final_register <- read_register(REGISTER)

register_write_verified <- identical(
  as.data.frame(updated),
  as.data.frame(final_register)
)

stopifnot(register_write_verified)

# ------------------------------------------------------------
# 14. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_previous_entries_preserved = 92L,
  n_module10_entries = nrow(new_entries),
  n_new_figure_entries = nrow(figure_entries),
  n_new_panel_data_entries = nrow(panel_entries),
  n_new_table_entries = nrow(table_entries),
  n_final_register_entries = nrow(final_register),
  
  n_duplicate_identifiers = sum(
    duplicated(final_register$identifier)
  ),
  
  n_registered_scripts_verified =
    sum(path_qc$script_exists),
  
  n_registered_outputs_verified =
    sum(path_qc$output_exists),
  
  n_png_exports_verified =
    sum(png_qc$exists),
  
  previous_entries_unchanged =
    previous_unchanged,
  
  authoritative_output_paths_reconciled =
    paths_reconciled,
  
  figure_cache_unchanged = identical(
    unname(tools::md5sum(FIGURE_CACHE)),
    cache_md5
  ),
  
  register_write_verified =
    register_write_verified,
  
  new_analyses_performed = FALSE,
  new_hypothesis_tests_performed = FALSE
)

validation_summary$module10_register_update_complete <-
  validation_summary$n_final_register_entries == 108L &
  validation_summary$n_module10_entries == 16L &
  validation_summary$n_duplicate_identifiers == 0L &
  validation_summary$n_registered_scripts_verified == 16L &
  validation_summary$n_registered_outputs_verified == 16L &
  validation_summary$n_png_exports_verified == 2L &
  validation_summary$previous_entries_unchanged &
  validation_summary$authoritative_output_paths_reconciled &
  validation_summary$figure_cache_unchanged &
  validation_summary$register_write_verified

stopifnot(
  isTRUE(
    validation_summary$module10_register_update_complete
  )
)

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 15. Save QC evidence
# ------------------------------------------------------------

dir.create(
  QC,
  recursive = TRUE,
  showWarnings = FALSE
)

readr::write_csv(
  path_qc,
  file.path(
    QC, "10h_register_path_validation.csv"
  )
)

readr::write_csv(
  png_qc,
  file.path(
    QC, "10h_register_png_validation.csv"
  )
)

readr::write_csv(
  validation_summary,
  file.path(
    QC, "10h_validation_summary.csv"
  )
)

cat("\n============================================\n")
cat("MODULE 10 FIGURE/TABLE REGISTER COMPLETE\n")
cat("============================================\n")

cat("\nPrevious register entries preserved: 92\n")
cat("Module 10 entries registered: 16\n")
cat("Supplementary figures: 2\n")
cat("Panel source-data entries: 10\n")
cat("Supplementary tables: 4\n")
cat("Total register entries: 108\n")
cat("Duplicate identifiers: 0\n")
cat("Registered script paths verified: 16/16\n")
cat("Registered output paths verified: 16/16\n")
cat("Accompanying PNG exports verified: 2/2\n")
cat("Previous register entries unchanged: TRUE\n")
cat("Register write independently verified: TRUE\n")
cat("New biological analyses performed: FALSE\n")

cat("\nUpdated register:\n")
cat(REGISTER, "\n")

cat("\nRegister MD5:\n")
print(tools::md5sum(REGISTER))
