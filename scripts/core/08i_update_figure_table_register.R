#!/usr/bin/env Rscript

# ============================================================
# MODULE 08i: UPDATE FIGURE AND TABLE REGISTER
#
# Register:
#   Figure S8 and panels S8a-f
#   Figure S9 and panels S9a-d
#   Tables S20-S25
#
# Preserve all existing entries from earlier modules.
# Validate output files before updating the register.
# No new analyses or simulations.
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
FIGURE_DATA_DIR <- file.path(BASE_DIR, "figure_data")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

REGISTER_PATH <- "manuscript/figure_table_register.csv"

VALIDATION_PATH <- file.path(
  CACHE_DIR,
  "08_domain_figure_generation.rds"
)

stopifnot(
  file.exists(REGISTER_PATH),
  file.exists(VALIDATION_PATH)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Confirm Module 08 analytical and figure completion
# ------------------------------------------------------------

figure_validation <- readRDS(VALIDATION_PATH)

stopifnot(
  isTRUE(
    figure_validation$validation_summary$
      domain_figure_generation_complete
  ),
  figure_validation$validation_summary$
    n_existing_tables_reconciled == 5L,
  figure_validation$validation_summary$
    n_figure_panels == 10L,
  figure_validation$validation_summary$
    n_table_s25_genes == 360L,
  isTRUE(
    figure_validation$validation_summary$
      original_inputs_unchanged
  )
)

cat("\nCHECK 1: MODULE 08 OUTPUTS VALIDATED\n")

# ------------------------------------------------------------
# 3. Read existing register
# ------------------------------------------------------------

register <- readr::read_csv(
  REGISTER_PATH,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE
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

cat("\nExisting register entries:", nrow(register), "\n")

# ------------------------------------------------------------
# 4. Helper for constructing register entries
# ------------------------------------------------------------

make_entry <- function(
    identifier,
    title,
    script,
    output_file,
    population
) {
  
  tibble::tibble(
    identifier = identifier,
    title = title,
    module = "08",
    manuscript_location = "Supplementary",
    script = file.path("scripts/core", script),
    output_file = output_file,
    analytical_population = population,
    status = "Complete"
  )
}

FIGURE_SCRIPT <- "08h_make_domain_figures.R"

POP_ARCH <- paste(
  "330 domain-annotated representative proteins;",
  "31 discordant and 299 background genes"
)

POP_OBS <- paste(
  "301 domain-evaluable genes;",
  "31 discordant and 270 background;",
  "2780 stop-gained SNVs"
)

POP_COMMON <- paste(
  "292 genes with InterPro and Pfam annotations;",
  "30 discordant and 262 background;",
  "2714 stop-gained SNVs"
)

POP_SENSITIVITY <- paste(
  "Full domain-evaluable population;",
  "minimum 5 and 10 variant subsets;",
  "25 LOEUF-matched pairs and",
  "19 LOEUF-CDS-length-matched pairs"
)

POP_ALL <- paste(
  "360 representative genes;",
  "32 discordant and 328 background;",
  "2912 primary stop-gained SNVs"
)

# ------------------------------------------------------------
# 5. Register Figure S8 and individual panels
# ------------------------------------------------------------

figure_s8_entries <- dplyr::bind_rows(
  
  make_entry(
    "Figure S8",
    paste(
      "Protein architecture and localisation",
      "of stop-gained variants"
    ),
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DIR,
      "Figure_S08_domain_architecture.pdf"
    ),
    paste(
      POP_ARCH,
      POP_OBS,
      sep = "; "
    )
  ),
  
  make_entry(
    "Figure S8a",
    "Annotated domain coverage",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08a_data.csv"
    ),
    POP_ARCH
  ),
  
  make_entry(
    "Figure S8b",
    "Consolidated domain-boundary density",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08b_data.csv"
    ),
    POP_ARCH
  ),
  
  make_entry(
    "Figure S8c",
    "Observed absolute boundary distance",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08c_data.csv"
    ),
    POP_OBS
  ),
  
  make_entry(
    "Figure S8d",
    "Observed relative boundary distance",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08d_data.csv"
    ),
    POP_OBS
  ),
  
  make_entry(
    "Figure S8e",
    "Observed versus uniform-residue reference distance",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08e_data.csv"
    ),
    POP_OBS
  ),
  
  make_entry(
    "Figure S8f",
    "Reference-centred boundary-distance contrasts",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S08f_data.csv"
    ),
    paste(
      POP_OBS,
      "Three positional reference models;",
      "10000 Monte Carlo replicates per model"
    )
  )
)

# ------------------------------------------------------------
# 6. Register Figure S9 and individual panels
# ------------------------------------------------------------

figure_s9_entries <- dplyr::bind_rows(
  
  make_entry(
    "Figure S9",
    paste(
      "Sensitivity of variant-domain localisation",
      "to population and annotation definition"
    ),
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DIR,
      "Figure_S09_domain_sensitivity.pdf"
    ),
    paste(
      POP_SENSITIVITY,
      POP_COMMON,
      sep = "; "
    )
  ),
  
  make_entry(
    "Figure S9a",
    "Boundary-distance population sensitivity",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S09a_data.csv"
    ),
    POP_SENSITIVITY
  ),
  
  make_entry(
    "Figure S9b",
    "Terminal-position population sensitivity",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S09b_data.csv"
    ),
    POP_SENSITIVITY
  ),
  
  make_entry(
    "Figure S9c",
    "InterPro and Pfam boundary-distance comparisons",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S09c_data.csv"
    ),
    POP_COMMON
  ),
  
  make_entry(
    "Figure S9d",
    "InterPro and Pfam terminal-position comparisons",
    FIGURE_SCRIPT,
    file.path(
      FIGURE_DATA_DIR,
      "Figure_S09d_data.csv"
    ),
    POP_COMMON
  )
)

# ------------------------------------------------------------
# 7. Register supplementary tables S20-S25
# ------------------------------------------------------------

table_entries <- dplyr::bind_rows(
  
  make_entry(
    "Table S20",
    "Uniform-residue architecture-centred comparisons",
    "08f1_uniform_residue_architecture_null.R",
    file.path(
      TABLE_DIR,
      "Table_S20_uniform_residue_architecture_comparisons.csv"
    ),
    paste(
      POP_OBS,
      "Four endpoints;",
      "10000 simulations"
    )
  ),
  
  make_entry(
    "Table S21",
    "Stop-generating SNV opportunity-centred comparisons",
    "08f2b_stop_snv_opportunity_null.R",
    file.path(
      TABLE_DIR,
      "Table_S21_stop_snv_opportunity_comparisons.csv"
    ),
    paste(
      POP_OBS,
      "166093 theoretical stop-SNV opportunities;",
      "Five endpoints; 10000 simulations"
    )
  ),
  
  make_entry(
    "Table S22",
    "Empirical synonymous variant reference comparisons",
    "08f3_synonymous_domain_reference.R",
    file.path(
      TABLE_DIR,
      "Table_S22_synonymous_domain_reference.csv"
    ),
    paste(
      POP_OBS,
      "196679 synonymous reference SNVs;",
      "Five endpoints; 10000 simulations"
    )
  ),
  
  make_entry(
    "Table S23",
    "Matched-population and variant-count sensitivity analyses",
    "08g1_matched_domain_sensitivity.R",
    file.path(
      TABLE_DIR,
      "Table_S23_matched_domain_sensitivity.csv"
    ),
    paste(
      POP_SENSITIVITY,
      "Three reference models; two endpoints;",
      "30 comparison records"
    )
  ),
  
  make_entry(
    "Table S24",
    "Pfam annotation sensitivity analyses",
    "08g2_pfam_domain_sensitivity.R",
    file.path(
      TABLE_DIR,
      "Table_S24_pfam_domain_sensitivity.csv"
    ),
    paste(
      POP_COMMON,
      "Two annotation resources;",
      "Three reference models; two endpoints;",
      "12 comparison records"
    )
  ),
  
  make_entry(
    "Table S25",
    "Gene-level protein architecture and observed variant-domain context",
    FIGURE_SCRIPT,
    file.path(
      TABLE_DIR,
      "Table_S25_gene_level_domain_architecture.csv"
    ),
    POP_ALL
  )
)

# ------------------------------------------------------------
# 8. Combine and validate new entries
# ------------------------------------------------------------

new_entries <- dplyr::bind_rows(
  figure_s8_entries,
  figure_s9_entries,
  table_entries
)

stopifnot(
  nrow(figure_s8_entries) == 7L,
  nrow(figure_s9_entries) == 5L,
  nrow(table_entries) == 6L,
  nrow(new_entries) == 18L,
  identical(
    names(new_entries),
    required_columns
  ),
  !anyDuplicated(new_entries$identifier),
  all(new_entries$module == "08"),
  all(new_entries$status == "Complete")
)

output_qc <- new_entries %>%
  dplyr::mutate(
    script_exists =
      file.exists(script),
    output_exists =
      file.exists(output_file),
    output_size_bytes =
      file.info(output_file)$size
  )

cat("\nCHECK 2: NEW REGISTER OUTPUTS\n")

print(
  output_qc %>%
    dplyr::select(
      identifier,
      script_exists,
      output_exists,
      output_size_bytes
    ),
  n = Inf,
  width = Inf
)

stopifnot(
  all(output_qc$script_exists),
  all(output_qc$output_exists),
  all(output_qc$output_size_bytes > 0)
)

# Check the companion PNG files separately.

companion_pngs <- file.path(
  FIGURE_DIR,
  c(
    "Figure_S08_domain_architecture.png",
    "Figure_S09_domain_sensitivity.png"
  )
)

stopifnot(
  all(file.exists(companion_pngs)),
  all(file.info(companion_pngs)$size > 0)
)

# ------------------------------------------------------------
# 9. Preserve existing entries
#
# Remove only identifiers that are explicitly
# being registered in this script.
# ------------------------------------------------------------

existing_entries <- register %>%
  dplyr::filter(
    !identifier %in% new_entries$identifier
  )

replaced_entries <- register %>%
  dplyr::filter(
    identifier %in% new_entries$identifier
  )

# Prevent accidental overwriting of an earlier
# module's figure or table identifier.

stopifnot(
  nrow(replaced_entries) == 0L ||
    all(replaced_entries$module == "08")
)

updated_register <- dplyr::bind_rows(
  existing_entries,
  new_entries
)

stopifnot(
  !anyDuplicated(updated_register$identifier),
  nrow(updated_register) ==
    nrow(existing_entries) + 18L,
  identical(
    updated_register %>%
      dplyr::filter(
        !identifier %in% new_entries$identifier
      ),
    existing_entries
  )
)

cat("\nCHECK 3: EXISTING REGISTER PRESERVATION\n")

cat(
  "Existing entries preserved:",
  nrow(existing_entries),
  "\n"
)

cat(
  "Previous Module 08 entries replaced:",
  nrow(replaced_entries),
  "\n"
)

cat(
  "Module 08 entries registered:",
  nrow(new_entries),
  "\n"
)

# ------------------------------------------------------------
# 10. Back up and update register
# ------------------------------------------------------------

BACKUP_PATH <- file.path(
  QC_DIR,
  "figure_table_register_pre08i.csv"
)

if (!file.exists(BACKUP_PATH)) {
  
  stopifnot(
    file.copy(
      REGISTER_PATH,
      BACKUP_PATH
    )
  )
}

temporary_register <- tempfile(
  tmpdir = dirname(REGISTER_PATH),
  fileext = ".csv"
)

readr::write_csv(
  updated_register,
  temporary_register
)

# Re-read temporary file before replacement.

temporary_check <- readr::read_csv(
  temporary_register,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE
)

stopifnot(
  isTRUE(
    all.equal(
      updated_register,
      temporary_check,
      check.attributes = FALSE
    )
  )
)

stopifnot(
  file.rename(
    temporary_register,
    REGISTER_PATH
  )
)

# ------------------------------------------------------------
# 11. Verify saved register
# ------------------------------------------------------------

verified_register <- readr::read_csv(
  REGISTER_PATH,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE
)

verified_module08 <- verified_register %>%
  dplyr::filter(
    identifier %in% new_entries$identifier
  )

verified_existing <- verified_register %>%
  dplyr::filter(
    !identifier %in% new_entries$identifier
  )

stopifnot(
  nrow(verified_module08) == 18L,
  !anyDuplicated(verified_register$identifier),
  isTRUE(
    all.equal(
      verified_module08,
      new_entries,
      check.attributes = FALSE
    )
  ),
  isTRUE(
    all.equal(
      verified_existing,
      existing_entries,
      check.attributes = FALSE
    )
  )
)

# ------------------------------------------------------------
# 12. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_previous_register_entries =
    nrow(register),
  n_existing_entries_preserved =
    nrow(existing_entries),
  n_module08_entries_replaced =
    nrow(replaced_entries),
  n_module08_entries_registered =
    nrow(verified_module08),
  n_new_figures = 2L,
  n_new_figure_panels = 10L,
  n_new_tables = 6L,
  n_verified_scripts =
    sum(output_qc$script_exists),
  n_verified_registered_outputs =
    sum(output_qc$output_exists),
  n_verified_companion_pngs = 2L,
  n_final_register_entries =
    nrow(verified_register),
  duplicate_identifiers =
    anyDuplicated(
      verified_register$identifier
    ),
  previous_entries_preserved = TRUE,
  new_analyses_performed = FALSE,
  register_update_complete = TRUE
)

cat("\nCHECK 4: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

readr::write_csv(
  output_qc,
  file.path(
    QC_DIR,
    "08i_register_output_qc.csv"
  )
)

readr::write_csv(
  validation_summary,
  file.path(
    QC_DIR,
    "08i_register_validation_summary.csv"
  )
)

saveRDS(
  list(
    new_entries = new_entries,
    output_qc = output_qc,
    validation_summary = validation_summary
  ),
  file.path(
    CACHE_DIR,
    "08_figure_table_register_update.rds"
  )
)

cat("\n============================================\n")
cat("MODULE 08 REGISTER UPDATE COMPLETE\n")
cat("============================================\n")

cat("\nSupplementary figures registered: 2\n")
cat("Figure panels registered: 10\n")
cat("Supplementary tables registered: 6\n")
cat("Total Module 08 entries: 18\n")
cat("Registered output files verified: 18/18\n")
cat("Companion PNG files verified: 2/2\n")
cat("Duplicate identifiers: 0\n")
cat("Previous register entries preserved: TRUE\n")

cat("\nUpdated register:\n")
cat(REGISTER_PATH, "\n")