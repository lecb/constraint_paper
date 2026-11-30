
#!/usr/bin/env Rscript

# ============================================================
# MODULE 05: UPDATE FIGURE AND TABLE REGISTER
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

REGISTER <- "manuscript/figure_table_register.csv"

BASE_DIR <- "gnomad_lof_discordance_out/revised"

stopifnot(file.exists(REGISTER))

existing <- read_csv(
  REGISTER,
  col_types = cols(.default = col_character())
)

new_entries <- tribble(
  ~identifier,
  ~title,
  ~module,
  ~manuscript_location,
  ~script,
  ~output_file,
  ~analytical_population,
  ~status,
  
  "Figure S3",
  "LOEUF-matched sensitivity analyses",
  "05",
  "Supplementary material",
  "scripts/core/05c_make_figure_S03_loeuf_matching.R",
  "figures/Figure_S03_loeuf_matched.pdf",
  "360 primary genes; 31 Design A pairs; 20 Design B pairs",
  "Validated",
  
  "Figure S3a",
  "Representative-transcript LOEUF distributions",
  "05",
  "Supplementary Figure S3",
  "scripts/core/05c_make_figure_S03_loeuf_matching.R",
  "figures/Figure_S03a_loeuf_distributions.pdf",
  "360 primary genes; both matched populations",
  "Validated",
  
  "Figure S3b",
  "Pairwise LOEUF matching distances",
  "05",
  "Supplementary Figure S3",
  "scripts/core/05c_make_figure_S03_loeuf_matching.R",
  "figures/Figure_S03b_matching_distances.pdf",
  "31 Design A pairs; 20 Design B pairs",
  "Validated",
  
  "Figure S3c",
  "Covariate balance before and after matching",
  "05",
  "Supplementary Figure S3",
  "scripts/core/05c_make_figure_S03_loeuf_matching.R",
  "figures/Figure_S03c_covariate_balance.pdf",
  "360 primary genes; both matched populations",
  "Validated",
  
  "Figure S3d",
  "Paired pLoF-excess score differences",
  "05",
  "Supplementary Figure S3",
  "scripts/core/05c_make_figure_S03_loeuf_matching.R",
  "figures/Figure_S03d_matched_excess_scores.pdf",
  "31 Design A pairs; 20 Design B pairs",
  "Validated",
  
  "Table S7",
  "Matched discordant and background gene pairs",
  "05",
  "Supplementary material",
  "scripts/core/05a_loeuf_matching.R",
  "tables/Table_S07_loeuf_matched_genes.csv",
  "31 Design A pairs; 20 Design B pairs",
  "Validated",
  
  "Table S8",
  "Covariate balance before and after matching",
  "05",
  "Supplementary material",
  "scripts/core/05a_loeuf_matching.R",
  "tables/Table_S08_loeuf_matching_balance.csv",
  "Primary population; retained targets; matched populations",
  "Validated",
  
  "Table S9",
  "Matched comparisons of observed and adjusted pLoF burden",
  "05",
  "Supplementary material",
  "scripts/core/05b_matched_burden_comparisons.R",
  "tables/Table_S09_matched_burden_comparisons.csv",
  "31 Design A pairs; 20 Design B pairs",
  "Validated"
)

# Construct complete output paths.

new_entries$output_file <- file.path(
  BASE_DIR,
  new_entries$output_file
)

# Verify output and script existence.

stopifnot(
  all(file.exists(new_entries$output_file)),
  all(file.exists(new_entries$script))
)

# Guard against accidental reuse of an identifier
# already assigned to another module.

conflicts <- existing %>%
  filter(
    identifier %in% new_entries$identifier,
    module != "05"
  )

if (nrow(conflicts) > 0) {
  
  print(conflicts, width = Inf)
  
  stop(
    "Register identifier conflict. ",
    "Resolve before overwriting existing entries."
  )
}

# Preserve previous modules.

updated <- existing %>%
  filter(
    !identifier %in% new_entries$identifier
  ) %>%
  bind_rows(new_entries)

stopifnot(
  !anyDuplicated(updated$identifier)
)

write_csv(
  updated,
  REGISTER
)

cat("\nMODULE 05 REGISTER UPDATED\n")

print(
  updated %>%
    select(
      identifier,
      title,
      module,
      status
    ),
  
  n = Inf,
  width = Inf
)

cat("\nRegister:", REGISTER, "\n")

# END OF SCRIPT
