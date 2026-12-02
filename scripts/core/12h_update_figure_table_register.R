
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12h: FIGURE/TABLE REGISTER UPDATE
#
# Register Figure S17, panel data S17a-d and Tables S49-S55.
# Preserve all 140 previously registered entries.
# No new biological or statistical analyses.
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

INPUT <- file.path(
  CACHE,
  "12_clinical_enrichment_figure_generation.rds"
)

stopifnot(
  file.exists(REGISTER),
  file.exists(INPUT)
)

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$clinical_enrichment_figure_complete
  ),
  all(x$table_qc$reconciled),
  all(x$panel_qc$reconciled),
  all(x$figure_qc$exists)
)

# ------------------------------------------------------------
# 1. Read existing register using fixed character types
# ------------------------------------------------------------

read_register <- function(path) {
  
  readr::read_csv(
    path,
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    show_col_types = FALSE
  )
}

existing <- read_register(REGISTER)

expected_columns <- c(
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
  identical(names(existing), expected_columns),
  !anyDuplicated(existing$identifier)
)

cat("\nCHECK 1: EXISTING REGISTER\n")

cat("Existing entries:", nrow(existing), "\n")

# ------------------------------------------------------------
# 2. Define new register entries
# ------------------------------------------------------------

figure_script <-
  "scripts/core/12f_make_clinical_enrichment_figure.R"

clinical_script <-
  "scripts/core/12c2_construct_clinical_evidence_dataset.R"

enrichment_script <-
  "scripts/core/12d_disease_dosage_enrichment.R"

matched_script <-
  "scripts/core/12e_matched_clinical_enrichment.R"

module_name <- "12"

location <- paste(
  "Established disease and haploinsufficiency",
  "evidence is retained among discordant genes"
)

population_full <-
  "360 genes: 32 discordant and 328 background"

population_matched <-
  "Design A: 31 pairs; Design B: 20 pairs"

population_combined <- paste(
  population_full,
  population_matched,
  sep = "; "
)

new_entries <- tibble::tribble(
  ~identifier, ~title, ~script,
  ~output_file, ~analytical_population,
  
  "Figure S17",
  "Curated disease associations and dosage-sensitivity evidence",
  figure_script,
  unname(x$figure_paths["S17_pdf"]),
  population_combined,
  
  "Figure S17a",
  "Clinical evidence prevalence",
  figure_script,
  unname(x$data_paths["S17a"]),
  population_full,
  
  "Figure S17b",
  "Unpaired clinical enrichment estimates",
  figure_script,
  unname(x$data_paths["S17b"]),
  population_full,
  
  "Figure S17c",
  "Sensitivity to gene matching",
  figure_script,
  unname(x$data_paths["S17c"]),
  population_combined,
  
  "Figure S17d",
  "Clinical annotation availability",
  figure_script,
  unname(x$data_paths["S17d"]),
  population_full,
  
  "Table S49",
  "Primary gene-level clinical evidence",
  clinical_script,
  unname(x$table_paths["S49"]),
  population_full,
  
  "Table S50",
  "Clinical disease and dosage-sensitivity enrichment",
  enrichment_script,
  unname(x$table_paths["S50"]),
  population_full,
  
  "Table S51",
  "Conditional clinical curation comparisons",
  enrichment_script,
  unname(x$table_paths["S51"]),
  "Endpoint-specific annotated or established disease-gene subsets",
  
  "Table S52",
  "Clinical annotation coverage by gene group",
  enrichment_script,
  unname(x$table_paths["S52"]),
  population_full,
  
  "Table S53",
  "ClinGen dosage-sensitivity classification inventory",
  enrichment_script,
  unname(x$table_paths["S53"]),
  population_full,
  
  "Table S54",
  "Overlap between clinical evidence sets",
  enrichment_script,
  unname(x$table_paths["S54"]),
  population_full,
  
  "Table S55",
  "Matched clinical evidence comparisons",
  matched_script,
  unname(x$table_paths["S55"]),
  population_matched
) %>%
  dplyr::mutate(
    module = module_name,
    manuscript_location = location,
    status = "Validated"
  ) %>%
  dplyr::select(
    dplyr::all_of(expected_columns)
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      as.character
    )
  )

stopifnot(
  nrow(new_entries) == 12L,
  !anyDuplicated(new_entries$identifier),
  !anyNA(new_entries)
)

cat("\nCHECK 2: NEW REGISTER ENTRIES\n")

print(
  new_entries %>%
    dplyr::select(
      identifier, title, output_file
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 3. Verify script and output paths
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

cat("\nCHECK 3: REGISTERED PATH VALIDATION\n")

print(path_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 4. Reconcile authoritative output paths
# ------------------------------------------------------------

authoritative_paths <- unname(c(
  x$figure_paths["S17_pdf"],
  x$data_paths,
  x$table_paths
))

stopifnot(
  length(authoritative_paths) == 12L,
  !anyDuplicated(authoritative_paths),
  setequal(
    new_entries$output_file,
    authoritative_paths
  )
)

cat("\nCHECK 4: AUTHORITATIVE OUTPUT RECONCILIATION\n")

cat("Output paths reconciled: 12/12\n")

# ------------------------------------------------------------
# 5. Verify accompanying PNG export
# ------------------------------------------------------------

png_qc <- tibble::tibble(
  path = unname(x$figure_paths["S17_png"]),
  exists = file.exists(path),
  size_bytes = file.info(path)$size
)

stopifnot(
  all(png_qc$exists),
  all(png_qc$size_bytes > 0)
)

cat("\nCHECK 5: ACCOMPANYING PNG EXPORT\n")

print(png_qc, width = Inf)

# ------------------------------------------------------------
# 6. Preserve previous register entries
#
# Remove only our 12 identifiers to allow safe reruns.
# ------------------------------------------------------------

previous <- existing %>%
  dplyr::filter(
    !identifier %in% new_entries$identifier
  )

stopifnot(nrow(previous) == 140L)

updated <- dplyr::bind_rows(
  previous,
  new_entries
)

# Compare column values, not tibble attributes.

same_values <- function(a, b) {
  
  identical(names(a), names(b)) &&
    nrow(a) == nrow(b) &&
    all(vapply(
      names(a),
      function(f) {
        identical(
          as.character(a[[f]]),
          as.character(b[[f]])
        )
      },
      logical(1)
    ))
}

previous_unchanged <- same_values(
  updated[seq_len(nrow(previous)), ],
  previous
)

stopifnot(previous_unchanged)

cat("\nCHECK 6: PREVIOUS REGISTER PRESERVATION\n")

cat("Previous entries preserved:", nrow(previous), "\n")
cat("Previous entries unchanged:", previous_unchanged, "\n")

# ------------------------------------------------------------
# 7. Validate final cardinality
# ------------------------------------------------------------

stopifnot(
  nrow(updated) == 152L,
  !anyDuplicated(updated$identifier)
)

register_qc <- tibble::tibble(
  n_previous_entries = nrow(previous),
  n_new_entries = nrow(new_entries),
  n_final_entries = nrow(updated),
  n_duplicates = sum(duplicated(updated$identifier)),
  previous_entries_unchanged = previous_unchanged
)

cat("\nCHECK 7: REGISTER CARDINALITY\n")

print(register_qc, width = Inf)

# ------------------------------------------------------------
# 8. Write and independently verify register
# ------------------------------------------------------------

tmp <- tempfile(
  tmpdir = dirname(REGISTER),
  fileext = ".csv"
)

readr::write_csv(updated, tmp)

recovered <- read_register(tmp)

stopifnot(
  same_values(updated, recovered),
  !anyDuplicated(recovered$identifier)
)

stopifnot(file.rename(tmp, REGISTER))

final_register <- read_register(REGISTER)

register_write_verified <- same_values(
  updated,
  final_register
)

stopifnot(
  register_write_verified,
  same_values(
    final_register[seq_len(140L), ],
    previous
  )
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_previous_entries_preserved = nrow(previous),
  n_module12_entries = nrow(new_entries),
  n_new_figure_entries = 1L,
  n_new_panel_data_entries = 4L,
  n_new_table_entries = 7L,
  
  n_final_register_entries =
    nrow(final_register),
  
  n_duplicate_identifiers =
    sum(duplicated(final_register$identifier)),
  
  n_registered_scripts_verified =
    sum(path_qc$script_exists),
  
  n_registered_outputs_verified =
    sum(path_qc$output_exists),
  
  n_png_exports_verified =
    sum(png_qc$exists),
  
  previous_entries_unchanged =
    previous_unchanged,
  
  authoritative_output_paths_reconciled =
    TRUE,
  
  figure_cache_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUT))
  ),
  
  register_write_verified =
    register_write_verified,
  
  new_analyses_performed = FALSE,
  new_hypothesis_tests_performed = FALSE
)

validation_summary$module12_register_update_complete <-
  validation_summary$n_previous_entries_preserved == 140L &
  validation_summary$n_module12_entries == 12L &
  validation_summary$n_final_register_entries == 152L &
  validation_summary$n_duplicate_identifiers == 0L &
  validation_summary$n_registered_scripts_verified == 12L &
  validation_summary$n_registered_outputs_verified == 12L &
  validation_summary$n_png_exports_verified == 1L &
  validation_summary$previous_entries_unchanged &
  validation_summary$figure_cache_unchanged &
  validation_summary$register_write_verified

stopifnot(
  isTRUE(
    validation_summary$module12_register_update_complete
  )
)

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

readr::write_csv(
  new_entries,
  file.path(QC, "12h_register_entries.csv")
)

readr::write_csv(
  path_qc,
  file.path(QC, "12h_registered_path_validation.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "12h_validation_summary.csv")
)

cat("\n============================================\n")
cat("MODULE 12 FIGURE/TABLE REGISTER COMPLETE\n")
cat("============================================\n")

cat("Previous register entries preserved: 140\n")
cat("Module 12 entries registered: 12\n")
cat("Supplementary figures: 1\n")
cat("Panel source-data entries: 4\n")
cat("Supplementary tables: 7\n")
cat("Total register entries: 152\n")
cat("Duplicate identifiers: 0\n")
cat("Registered script paths verified: 12/12\n")
cat("Registered output paths verified: 12/12\n")
cat("Accompanying PNG exports verified: 1/1\n")
cat("Previous register entries unchanged: TRUE\n")
cat("Register write independently verified: TRUE\n")
cat("New biological analyses performed: FALSE\n")

cat("\nUpdated register:\n")
cat(REGISTER, "\n")

cat("\nRegister MD5:\n")
print(tools::md5sum(REGISTER))
