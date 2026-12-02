
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11h: FIGURE AND TABLE REGISTER UPDATE
#
# Register validated Module 11 outputs.
# Preserve all 108 previous entries.
# Add 32 new entries.
# No new analyses or hypothesis tests.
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
  "11_technical_population_figure_generation.rds"
)

MODULE <- "11"

stopifnot(
  file.exists(REGISTER),
  file.exists(INPUT)
)

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$technical_population_figures_complete
  ),
  nrow(x$table_qc) == 15L,
  all(x$table_qc$reconciled),
  nrow(x$panel_qc) == 14L,
  all(x$panel_qc$reconciled),
  length(x$figure_paths) == 6L,
  length(x$data_paths) == 14L,
  length(x$table_paths) == 15L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Read existing register
# ------------------------------------------------------------

register <- readr::read_csv(
  REGISTER,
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
  identical(names(register), required_columns),
  !anyDuplicated(register$identifier)
)

new_ids <- c(
  paste0("Table S", 34:48),
  paste0("Figure S", 14:16),
  paste0("Figure ", names(x$data_paths))
)

stopifnot(
  length(new_ids) == 32L,
  !anyDuplicated(new_ids)
)

# Permit safe rerunning of this script.
# Remove only entries belonging to this update.

previous <- register %>%
  dplyr::filter(!identifier %in% new_ids)

stopifnot(
  nrow(previous) == 108L
)

cat("\nCHECK 2: PREVIOUS REGISTER INVENTORY\n")

print(
  tibble::tibble(
    n_existing_entries = nrow(register),
    n_previous_entries_to_preserve = nrow(previous),
    n_existing_module11_entries =
      sum(register$identifier %in% new_ids),
    n_new_entries = length(new_ids)
  ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Define supplementary table entries
# ------------------------------------------------------------

table_entries <- tibble::tribble(
  ~identifier, ~title, ~script, ~analytical_population,
  
  "Table S34",
  "Gene-level technical sensitivity counts and regression scores",
  "11c_technical_burden_sensitivity.R",
  "360 genes and common 354-gene subset; six exclusion designs; 4284 gene-model records",
  
  "Table S35",
  "Technical and annotation-confidence burden comparisons",
  "11c_technical_burden_sensitivity.R",
  "32 discordant genes; 328 or 322 background genes; six designs and four burden endpoints",
  
  "Table S36",
  "Matched technical burden sensitivity comparisons",
  "11c_technical_burden_sensitivity.R",
  "31 LOEUF-matched and 20 LOEUF-plus-CDS-length-matched pairs",
  
  "Table S37",
  "Matched sensitivity to the regression reference population",
  "11c2_matched_model_influence_sensitivity.R",
  "51 frozen matched pairs; full 360-gene and common 354-gene regression scores",
  
  "Table S38",
  "Gene-level singleton ancestry composition and synonymous references",
  "11e1_compare_ancestry_representation.R",
  "97348 singleton SNVs; nine ancestry categories; gene-level reference availability recorded",
  
  "Table S39",
  "Gene-level singleton ancestry comparisons",
  "11e1_compare_ancestry_representation.R",
  "32 discordant and 303 background genes; nine ancestry categories and two endpoint definitions",
  
  "Table S40",
  "Gene-level allele-count-conditioned ancestry breadth summaries",
  "11e1_compare_ancestry_representation.R",
  "360 representative genes; 869 non-singleton pLoF SNVs; reference availability recorded",
  
  "Table S41",
  "Gene-level ancestry breadth comparisons",
  "11e1_compare_ancestry_representation.R",
  "Endpoint-specific evaluable genes; four ancestry breadth reference definitions",
  
  "Table S42",
  "Gene-level population sensitivity counts and regression scores",
  "11e2_population_burden_sensitivity.R",
  "360 representative genes; five population definitions; 1800 gene-model records",
  
  "Table S43",
  "Population-frequency burden sensitivity comparisons",
  "11e2_population_burden_sensitivity.R",
  "32 discordant and 328 background genes; five designs and four burden endpoints",
  
  "Table S44",
  "Matched population-frequency burden sensitivity comparisons",
  "11e2_population_burden_sensitivity.R",
  "31 LOEUF-matched and 20 LOEUF-plus-CDS-length-matched pairs",
  
  "Table S45",
  "Variant retention after technical-region and annotation-confidence exclusions",
  "11e3_make_population_summary_tables.R",
  "4394 pLoF and 213775 synonymous SNVs; six exclusion definitions",
  
  "Table S46",
  "Variant retention after population-frequency restrictions",
  "11e3_make_population_summary_tables.R",
  "4394 pLoF and 213775 synonymous SNVs; five population definitions",
  
  "Table S47",
  "Ancestry-specific annotations for frequency-excluded pLoF variants",
  "11e3_make_population_summary_tables.R",
  "Four background-gene pLoF SNVs; nine ancestry categories per variant",
  
  "Table S48",
  "Ancestry-specific annotations for pLoF variants with reported alternate homozygotes",
  "11e3_make_population_summary_tables.R",
  "Three background-gene pLoF SNVs; nine ancestry categories per variant"
) %>%
  dplyr::mutate(
    module = MODULE,
    manuscript_location = "Supplementary Tables",
    script = file.path("scripts/core", script),
    output_file = unname(
      x$table_paths[sub("^Table ", "", identifier)]
    ),
    status = "Validated"
  ) %>%
  dplyr::select(
    dplyr::all_of(required_columns)
  )

# ------------------------------------------------------------
# 3. Define supplementary figure entries
# ------------------------------------------------------------

FIGURE_SCRIPT <- file.path(
  "scripts/core",
  "11f_make_technical_population_figures.R"
)

figure_entries <- tibble::tribble(
  ~identifier, ~title, ~analytical_population,
  
  "Figure S14",
  "Sensitivity of relative pLoF burden to technical-region and annotation-confidence exclusions",
  "4394 pLoF and 213775 synonymous SNVs; 360 and 354 gene regression populations; 51 frozen matched pairs",
  
  "Figure S15",
  "Genetic ancestry representation and allele-count-conditioned ancestry breadth among observed variants",
  "97348 singleton SNVs and 869 non-singleton pLoF SNVs; endpoint-specific evaluable genes",
  
  "Figure S16",
  "Sensitivity of relative pLoF burden to ancestry-specific rarity and non-UK Biobank restrictions",
  "360 representative genes; five population definitions; 51 frozen matched pairs; four frequency-excluded pLoF SNVs"
) %>%
  dplyr::mutate(
    module = MODULE,
    manuscript_location = "Supplementary Figures",
    script = FIGURE_SCRIPT,
    output_file = unname(
      x$figure_paths[
        paste0(
          sub("^Figure ", "", identifier),
          "_pdf"
        )
      ]
    ),
    status = "Validated"
  ) %>%
  dplyr::select(
    dplyr::all_of(required_columns)
  )

# ------------------------------------------------------------
# 4. Define panel source-data entries
# ------------------------------------------------------------

panel_entries <- tibble::tribble(
  ~panel, ~title, ~analytical_population,
  
  "S14a",
  "Technical-region annotation prevalence",
  "4394 pLoF and 213775 synonymous SNVs",
  
  "S14b",
  "Variant retention after technical exclusions",
  "Two variant classes; two gene groups; six exclusion designs",
  
  "S14c",
  "Technical sensitivity regression slopes",
  "12 regression models; full 360-gene and common 354-gene populations",
  
  "S14d",
  "Technical sensitivity residual burden contrasts",
  "Six exclusion designs; two regression reference populations",
  
  "S14e",
  "Matched regression influence sensitivity: design A",
  "31 frozen LOEUF-matched pairs; two regression reference populations",
  
  "S14f",
  "Matched regression influence sensitivity: design B",
  "20 frozen LOEUF-plus-CDS-length-matched pairs; two regression reference populations",
  
  "S15a",
  "Singleton ancestry representation relative to allele-number expectations",
  "97348 singleton SNVs; nine ancestry categories; two variant classes",
  
  "S15b",
  "Gene-level singleton ancestry comparisons",
  "32 discordant and 303 background genes; 18 ancestry endpoint comparisons",
  
  "S15c",
  "Exact-AC synonymous reference coverage",
  "214 discordant and 655 background non-singleton pLoF SNVs",
  
  "S15d",
  "Gene-level ancestry breadth effect sizes",
  "Four reference definitions; endpoint-specific evaluable genes",
  
  "S16a",
  "Population-related variant retention",
  "Two variant classes; two gene groups; five population definitions",
  
  "S16b",
  "Full-population residual burden sensitivity",
  "32 discordant and 328 background genes; five population definitions",
  
  "S16c",
  "Frozen matched population burden comparisons",
  "31 design A and 20 design B pairs; five population definitions",
  
  "S16d",
  "Frequency definitions for ancestry-frequency-excluded pLoF variants",
  "Four background-gene pLoF SNVs; four frequency definitions"
) %>%
  dplyr::mutate(
    identifier = paste0("Figure ", panel),
    module = MODULE,
    manuscript_location = "Figure source data",
    script = FIGURE_SCRIPT,
    output_file = unname(x$data_paths[panel]),
    status = "Validated"
  ) %>%
  dplyr::select(
    dplyr::all_of(required_columns)
  )

# ------------------------------------------------------------
# 5. Assemble and validate new entries
# ------------------------------------------------------------

new_entries <- dplyr::bind_rows(
  table_entries,
  figure_entries,
  panel_entries
)

stopifnot(
  nrow(table_entries) == 15L,
  nrow(figure_entries) == 3L,
  nrow(panel_entries) == 14L,
  nrow(new_entries) == 32L,
  setequal(new_entries$identifier, new_ids),
  !anyDuplicated(new_entries$identifier),
  !anyNA(new_entries),
  all(file.exists(new_entries$script)),
  all(file.exists(new_entries$output_file))
)

cat("\nCHECK 3: NEW REGISTER ENTRIES\n")

print(
  new_entries %>%
    dplyr::select(
      identifier,
      title,
      output_file
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Verify authoritative output paths
# ------------------------------------------------------------

expected_paths <- c(
  unname(x$table_paths),
  unname(
    x$figure_paths[
      grepl("_pdf$", names(x$figure_paths))
    ]
  ),
  unname(x$data_paths)
)

stopifnot(
  length(expected_paths) == 32L,
  setequal(
    new_entries$output_file,
    expected_paths
  ),
  !anyDuplicated(new_entries$output_file)
)

png_paths <- x$figure_paths[
  grepl("_png$", names(x$figure_paths))
]

stopifnot(
  length(png_paths) == 3L,
  all(file.exists(png_paths)),
  all(file.info(png_paths)$size > 0)
)

path_qc <- new_entries %>%
  dplyr::transmute(
    identifier,
    script,
    output_file,
    script_exists = file.exists(script),
    output_exists = file.exists(output_file),
    output_size_bytes =
      file.info(output_file)$size,
    output_md5 =
      unname(tools::md5sum(output_file))
  )

stopifnot(
  all(path_qc$script_exists),
  all(path_qc$output_exists),
  all(path_qc$output_size_bytes > 0),
  !anyNA(path_qc$output_md5)
)

cat("\nCHECK 4: REGISTERED PATH VALIDATION\n")

print(
  path_qc,
  n = Inf,
  width = Inf
)

cat("\nCHECK 5: ACCOMPANYING PNG EXPORTS\n")

print(
  tibble::tibble(
    path = unname(png_paths),
    exists = file.exists(png_paths),
    size_bytes = file.info(png_paths)$size
  ),
  width = Inf
)

# ------------------------------------------------------------
# 7. Append entries and preserve previous register
# ------------------------------------------------------------

updated <- dplyr::bind_rows(
  previous,
  new_entries
)

previous_recovered <- updated[
  seq_len(nrow(previous)), ,
  drop = FALSE
]

previous_preserved <- identical(
  as.data.frame(previous_recovered),
  as.data.frame(previous)
)

if (!previous_preserved) {
  print(
    all.equal(
      as.data.frame(previous_recovered),
      as.data.frame(previous)
    )
  )
}

stopifnot(
  nrow(updated) == 140L,
  !anyDuplicated(updated$identifier),
  identical(names(updated), names(previous)),
  previous_preserved
)

cat("\nCHECK 6: PREVIOUS REGISTER PRESERVATION\n")

cat("Previous entries preserved:", nrow(previous), "\n")
cat("Previous entries unchanged: TRUE\n")

# ------------------------------------------------------------
# 8. Write and independently verify register
# ------------------------------------------------------------

tmp <- tempfile(
  tmpdir = dirname(REGISTER),
  fileext = ".csv"
)

readr::write_csv(updated, tmp)

recovered <- readr::read_csv(
  tmp,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE
)

stopifnot(
  identical(
    as.data.frame(updated),
    as.data.frame(recovered)
  )
)

stopifnot(file.rename(tmp, REGISTER))

written <- readr::read_csv(
  REGISTER,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE
)

register_write_verified <- identical(
  as.data.frame(updated),
  as.data.frame(written)
)

stopifnot(register_write_verified)

previous_entries_unchanged <- identical(
  as.data.frame(previous),
  as.data.frame(
    written[
      seq_len(nrow(previous)), ,
      drop = FALSE
    ]
  )
)

cardinality <- tibble::tibble(
  n_previous_entries = nrow(previous),
  n_new_entries = nrow(new_entries),
  n_final_entries = nrow(written),
  n_duplicates = sum(
    duplicated(written$identifier)
  ),
  previous_entries_unchanged =
    previous_entries_unchanged
)

cat("\nCHECK 7: REGISTER CARDINALITY\n")

print(cardinality, width = Inf)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_previous_entries_preserved =
    nrow(previous),
  
  n_module11_entries =
    nrow(new_entries),
  
  n_new_figure_entries =
    nrow(figure_entries),
  
  n_new_panel_data_entries =
    nrow(panel_entries),
  
  n_new_table_entries =
    nrow(table_entries),
  
  n_final_register_entries =
    nrow(written),
  
  n_duplicate_identifiers =
    sum(duplicated(written$identifier)),
  
  n_registered_scripts_verified =
    sum(path_qc$script_exists),
  
  n_registered_outputs_verified =
    sum(path_qc$output_exists),
  
  n_png_exports_verified =
    sum(file.exists(png_paths)),
  
  previous_entries_unchanged =
    previous_entries_unchanged,
  
  authoritative_output_paths_reconciled =
    setequal(
      new_entries$output_file,
      expected_paths
    ),
  
  figure_cache_unchanged = identical(
    unname(tools::md5sum(INPUT)),
    input_md5
  ),
  
  register_write_verified =
    register_write_verified,
  
  new_analyses_performed = FALSE,
  
  new_hypothesis_tests_performed = FALSE
)

validation_summary$module11_register_update_complete <-
  validation_summary$n_previous_entries_preserved == 108L &
  validation_summary$n_module11_entries == 32L &
  validation_summary$n_new_figure_entries == 3L &
  validation_summary$n_new_panel_data_entries == 14L &
  validation_summary$n_new_table_entries == 15L &
  validation_summary$n_final_register_entries == 140L &
  validation_summary$n_duplicate_identifiers == 0L &
  validation_summary$n_registered_scripts_verified == 32L &
  validation_summary$n_registered_outputs_verified == 32L &
  validation_summary$n_png_exports_verified == 3L &
  validation_summary$previous_entries_unchanged &
  validation_summary$authoritative_output_paths_reconciled &
  validation_summary$figure_cache_unchanged &
  validation_summary$register_write_verified

stopifnot(
  isTRUE(
    validation_summary$module11_register_update_complete
  )
)

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

dir.create(
  QC,
  recursive = TRUE,
  showWarnings = FALSE
)

readr::write_csv(
  path_qc,
  file.path(QC, "11h_registered_output_paths.csv")
)

readr::write_csv(
  cardinality,
  file.path(QC, "11h_register_cardinality.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "11h_validation_summary.csv")
)

cat("\n============================================\n")
cat("MODULE 11 FIGURE/TABLE REGISTER COMPLETE\n")
cat("============================================\n")

cat("Previous register entries preserved: 108\n")
cat("Module 11 entries registered: 32\n")
cat("Supplementary figures: 3\n")
cat("Panel source-data entries: 14\n")
cat("Supplementary tables: 15\n")
cat("Total register entries: 140\n")
cat("Duplicate identifiers: 0\n")
cat("Registered script paths verified: 32/32\n")
cat("Registered output paths verified: 32/32\n")
cat("Accompanying PNG exports verified: 3/3\n")
cat("Previous register entries unchanged: TRUE\n")
cat("Register write independently verified: TRUE\n")
cat("New biological analyses performed: FALSE\n")

cat("\nUpdated register:\n")
cat(REGISTER, "\n")

cat("\nRegister MD5:\n")
print(tools::md5sum(REGISTER))
