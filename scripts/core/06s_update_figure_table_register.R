
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06s: UPDATE FIGURE AND TABLE REGISTER
#
# Update:
#   Table 1
#
# Add:
#   Supplementary Tables S10-S12
#   Supplementary Figures S4 and S5
#   Individual figure panels
#
# Preserve all entries from previous modules.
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

REGISTER_PATH <- "manuscript/figure_table_register.csv"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

stopifnot(
  file.exists(REGISTER_PATH)
)

# ------------------------------------------------------------
# 2. Verify completed analytical modules
# ------------------------------------------------------------

final <- readRDS(
  file.path(
    CACHE_DIR,
    "06_constraint_aligned_variants_final.rds"
  )
)

characterisation <- readRDS(
  file.path(
    CACHE_DIR,
    "06_primary_variant_characterisation.rds"
  )
)

table1_qc <- readr::read_csv(
  file.path(
    QC_DIR,
    "06q_table1_validation.csv"
  ),
  show_col_types = FALSE
)

figure_qc <- readr::read_csv(
  file.path(
    QC_DIR,
    "06r_validation_summary.csv"
  ),
  show_col_types = FALSE
)

stopifnot(
  
  isTRUE(
    final$validation_summary$
      full_constraint_reconciliation_signed_off
  ),
  
  final$validation_summary$
    n_exact_gene_count_comparisons == 720L,
  
  final$validation_summary$
    n_zero_plof_genes == 19L,
  
  isTRUE(
    characterisation$validation_summary$
      baseline_characterisation_complete
  ),
  
  isTRUE(
    table1_qc$table1_update_complete
  ),
  
  isTRUE(
    figure_qc$figure_generation_complete
  ),
  
  figure_qc$
    n_supplementary_tables_validated == 3L
)

cat("\nCHECK 1: MODULE 06 VALIDATION PASSED\n")

# ------------------------------------------------------------
# 3. Load existing register
# ------------------------------------------------------------

register <- readr::read_csv(
  
  REGISTER_PATH,
  
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  
  show_col_types = FALSE
)

EXPECTED_COLUMNS <- c(
  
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
    EXPECTED_COLUMNS
  ),
  
  !anyDuplicated(register$identifier),
  
  sum(register$identifier == "Table 1") == 1L
)

cat("\nCHECK 2: EXISTING REGISTER VERIFIED\n")

cat(
  "Existing entries:",
  nrow(register),
  "\n"
)

# ------------------------------------------------------------
# 4. Define updated and new register entries
# ------------------------------------------------------------

entries <- tibble::tribble(
  
  ~identifier,
  ~title,
  ~module,
  ~manuscript_location,
  ~script,
  ~output_file,
  ~analytical_population,
  ~status,
  
  "Table 1",
  "Constraint characteristics and representative-transcript pLoF variation in the 15 highest-ranked discordant genes",
  "02 / 06",
  "Results: Identification of discordant ultra-constrained genes",
  "scripts/core/06q_update_discordant_gene_table.R",
  file.path(
    BASE_DIR,
    "tables/Table_01_discordant_genes.csv"
  ),
  "Top 15 discordant genes; driving and representative transcripts distinguished",
  "Complete",
  
  "Supplementary Table S10",
  "Gene-level reconciliation of reconstructed and reported gnomAD constraint variant counts",
  "06",
  "Results: Reconstruction of variant populations underlying gene constraint",
  "scripts/core/06p_characterise_primary_variants.R",
  file.path(
    BASE_DIR,
    "tables/Table_S10_constraint_count_reconciliation.csv"
  ),
  "360 genes; 32 discordant and 328 background; 720 exact count comparisons",
  "Complete",
  
  "Supplementary Table S11",
  "Pooled characteristics of constraint-aligned high-confidence pLoF SNVs",
  "06",
  "Results: Baseline characteristics of constraint-aligned pLoF variants",
  "scripts/core/06p_characterise_primary_variants.R",
  file.path(
    BASE_DIR,
    "tables/Table_S11_primary_variant_characteristics.csv"
  ),
  "4394 HC pLoF SNVs; 1052 discordant and 3342 background",
  "Complete",
  
  "Supplementary Table S12",
  "Gene-level comparisons of baseline pLoF variant characteristics",
  "06",
  "Results: Baseline characteristics of constraint-aligned pLoF variants",
  "scripts/core/06p_characterise_primary_variants.R",
  file.path(
    BASE_DIR,
    "tables/Table_S12_gene_level_variant_comparisons.csv"
  ),
  "341 evaluable genes; 32 discordant and 309 background",
  "Complete",
  
  "Supplementary Figure S4",
  "Reconstruction and validation of constraint-aligned variant populations",
  "06",
  "Results: Reconstruction of variant populations underlying gene constraint",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figures/Figure_S04_variant_reconstruction.png"
  ),
  "360 genes; 305960 candidate records; 218169 primary SNVs",
  "Complete",
  
  "Supplementary Figure S4a",
  "Variant extraction and eligibility workflow",
  "06",
  "Supplementary Figure S4, panel a",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S04a_eligibility_flow.csv"
  ),
  "305960 archived candidate records; 236559 provisional SNVs",
  "Complete",
  
  "Supplementary Figure S4b",
  "Exact reconciliation of HC pLoF counts",
  "06",
  "Supplementary Figure S4, panel b",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S04b_plof_reconciliation.csv"
  ),
  "360 genes; 4394 HC pLoF SNVs; 360 exact count matches",
  "Complete",
  
  "Supplementary Figure S4c",
  "Exact reconciliation of synonymous counts",
  "06",
  "Supplementary Figure S4, panel c",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S04c_synonymous_reconciliation.csv"
  ),
  "360 genes; 213775 synonymous SNVs; 360 exact count matches",
  "Complete",
  
  "Supplementary Figure S5",
  "Baseline characteristics of constraint-aligned pLoF variants",
  "06",
  "Results: Baseline characteristics of constraint-aligned pLoF variants",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figures/Figure_S05_variant_characteristics.png"
  ),
  "341 evaluable genes and 4394 HC pLoF SNVs",
  "Complete",
  
  "Supplementary Figure S5a",
  "Gene-level stop-gained variant proportions",
  "06",
  "Supplementary Figure S5, panel a",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05a_e_gene_characteristics.csv"
  ),
  "32 discordant and 309 background genes",
  "Complete",
  
  "Supplementary Figure S5b",
  "Gene-level singleton proportions",
  "06",
  "Supplementary Figure S5, panel b",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05a_e_gene_characteristics.csv"
  ),
  "32 discordant and 309 background genes",
  "Complete",
  
  "Supplementary Figure S5c",
  "Gene-level LOFTEE-flagged variant proportions",
  "06",
  "Supplementary Figure S5, panel c",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05a_e_gene_characteristics.csv"
  ),
  "32 discordant and 309 background genes",
  "Complete",
  
  "Supplementary Figure S5d",
  "Gene-level mean allele count",
  "06",
  "Supplementary Figure S5, panel d",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05a_e_gene_characteristics.csv"
  ),
  "32 discordant and 309 background genes",
  "Complete",
  
  "Supplementary Figure S5e",
  "Gene-level median allele frequency",
  "06",
  "Supplementary Figure S5, panel e",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05a_e_gene_characteristics.csv"
  ),
  "32 discordant and 309 background genes",
  "Complete",
  
  "Supplementary Figure S5f",
  "Pooled allele-count distribution",
  "06",
  "Supplementary Figure S5, panel f",
  "scripts/core/06r_make_variant_characterisation_figures.R",
  file.path(
    BASE_DIR,
    "figure_data/Figure_S05f_allele_count_distribution.csv"
  ),
  "1052 discordant and 3342 background HC pLoF SNVs",
  "Complete"
)

stopifnot(
  
  nrow(entries) == 15L,
  
  identical(
    names(entries),
    EXPECTED_COLUMNS
  ),
  
  !anyDuplicated(entries$identifier),
  
  !anyNA(entries)
)

# ------------------------------------------------------------
# 5. Verify referenced outputs and scripts
# ------------------------------------------------------------

output_qc <- entries %>%
  
  dplyr::transmute(
    
    identifier,
    
    script,
    
    script_exists =
      file.exists(script),
    
    output_file,
    
    output_exists =
      file.exists(output_file),
    
    output_bytes =
      as.numeric(
        file.info(output_file)$size
      )
  )

cat("\nCHECK 3: REGISTER OUTPUT FILES\n")

print(
  output_qc %>%
    dplyr::select(
      identifier,
      script_exists,
      output_exists,
      output_bytes
    ),
  n = Inf,
  width = Inf
)

stopifnot(
  
  all(output_qc$script_exists),
  
  all(output_qc$output_exists),
  
  all(output_qc$output_bytes > 0)
)

# ------------------------------------------------------------
# 6. Verify additional figure resources
#
# The register references the manuscript-facing PNG
# and panel source data. Verify the associated PDF,
# saved plot objects and statistics files separately.
# ------------------------------------------------------------

additional_outputs <- file.path(
  
  BASE_DIR,
  
  c(
    
    "figures/Figure_S04_variant_reconstruction.pdf",
    
    "figures/Figure_S05_variant_characteristics.pdf",
    
    "cache/Figure_S04_plot.rds",
    
    "cache/Figure_S05_plot.rds",
    
    "figure_data/Figure_S05a_e_comparison_statistics.csv"
  )
)

stopifnot(
  
  all(file.exists(additional_outputs)),
  
  all(file.info(additional_outputs)$size > 0)
)

# ------------------------------------------------------------
# 7. Replace only the intended entries
#
# Preserve every other register entry.
# Safe to rerun without creating duplicate entries.
# ------------------------------------------------------------

preserved <- register %>%
  
  dplyr::filter(
    
    !identifier %in% entries$identifier
  )

updated <- dplyr::bind_rows(
  
  preserved,
  
  entries
)

stopifnot(
  
  !anyDuplicated(updated$identifier),
  
  nrow(updated) ==
    nrow(preserved) + nrow(entries),
  
  all(entries$identifier %in% updated$identifier)
)

preservation_check <- updated %>%
  
  dplyr::filter(
    
    identifier %in% preserved$identifier
  )

stopifnot(
  
  identical(
    
    as.data.frame(preservation_check),
    
    as.data.frame(preserved)
  )
)

# ------------------------------------------------------------
# 8. Write updated register
# ------------------------------------------------------------

temporary_register <- tempfile(
  
  pattern = "figure_table_register_",
  
  tmpdir = dirname(REGISTER_PATH),
  
  fileext = ".csv"
)

readr::write_csv(
  
  updated,
  
  temporary_register
)

stopifnot(
  
  file.exists(temporary_register),
  
  file.rename(
    
    temporary_register,
    
    REGISTER_PATH
  )
)

# ------------------------------------------------------------
# 9. Independently verify saved register
# ------------------------------------------------------------

saved <- readr::read_csv(
  
  REGISTER_PATH,
  
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  
  show_col_types = FALSE
)

stopifnot(
  
  identical(
    names(saved),
    EXPECTED_COLUMNS
  ),
  
  !anyDuplicated(saved$identifier),
  
  nrow(saved) == nrow(updated),
  
  identical(
    
    as.data.frame(saved),
    
    as.data.frame(updated)
  )
)

# ------------------------------------------------------------
# 10. Validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_previous_register_entries =
    nrow(register),
  
  n_preserved_entries =
    nrow(preserved),
  
  n_module06_entries =
    nrow(entries),
  
  n_new_identifiers =
    
    sum(
      
      !entries$identifier %in%
        register$identifier
    ),
  
  n_updated_identifiers =
    
    sum(
      
      entries$identifier %in%
        register$identifier
    ),
  
  n_final_register_entries =
    nrow(saved),
  
  n_duplicate_identifiers =
    sum(duplicated(saved$identifier)),
  
  all_previous_unrelated_entries_preserved =
    TRUE,
  
  all_module06_scripts_verified =
    all(output_qc$script_exists),
  
  all_module06_outputs_verified =
    all(output_qc$output_exists),
  
  register_update_complete =
    TRUE
)

readr::write_csv(
  
  output_qc,
  
  file.path(
    QC_DIR,
    "06s_register_output_validation.csv"
  )
)

readr::write_csv(
  
  validation_summary,
  
  file.path(
    QC_DIR,
    "06s_register_validation_summary.csv"
  )
)

cat("\nCHECK 4: REGISTER VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

cat("\nCHECK 5: FINAL MODULE 06 REGISTER ENTRIES\n")

print(
  
  saved %>%
    
    dplyr::filter(
      
      identifier %in% entries$identifier
    ) %>%
    
    dplyr::select(
      
      identifier,
      
      module,
      
      status
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\n============================================\n")
cat("MODULE 06 REGISTER UPDATE COMPLETE\n")
cat("============================================\n")

cat(
  
  "\nPrevious unrelated entries preserved:",
  
  nrow(preserved),
  
  "\n"
)

cat(
  
  "Module 06 entries recorded:",
  
  nrow(entries),
  
  "\n"
)

cat(
  
  "Total register entries:",
  
  nrow(saved),
  
  "\n"
)

cat("Duplicate identifiers: 0\n")

cat("All Module 06 output files verified: TRUE\n")

cat(
  
  "Updated register:",
  
  REGISTER_PATH,
  
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
