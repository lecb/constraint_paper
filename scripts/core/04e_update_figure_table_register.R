
#!/usr/bin/env Rscript

# ============================================================
# MODULE 04: UPDATE FIGURE AND TABLE REGISTER
# ============================================================

library(dplyr)
library(readr)
library(tibble)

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
  
  "Figure 2",
  "Observed and adjusted pLoF burden",
  "04",
  "Results: Observed and adjusted pLoF burden",
  "scripts/core/04b_make_figure_02_plof_burden.R",
  "figures/Figure_02_plof_burden.pdf",
  "32 discordant; 328 background",
  "Validated",
  
  "Figure 3",
  "Representative-transcript constraint metrics",
  "04",
  "Results; supplementary placement preferred",
  "scripts/core/04c_make_figure_03_constraint_metrics.R",
  "figures/Figure_03_constraint_metrics.pdf",
  "32 discordant; 328 background",
  "Validated; final placement pending",
  
  "Figure S1",
  "Robustness and contextualisation of relative pLoF excess",
  "03;04",
  "Supplementary material",
  "scripts/core/04d_make_figure_S01_robustness.R",
  "figures/Figure_S01_robustness.pdf",
  "Primary population; threshold grids; genome-wide",
  "Validated",
  
  "Figure S1b",
  "Primary pLoF-excess scores",
  "04",
  "Supplementary Figure S1",
  "scripts/core/04d_make_figure_S01_robustness.R",
  "figures/Figure_S01b_plof_excess.pdf",
  "32 discordant; 328 background",
  "Validated",
  
  "Figure S1c",
  "Multivariable regression coefficients",
  "04",
  "Supplementary Figure S1",
  "scripts/core/04d_make_figure_S01_robustness.R",
  "figures/Figure_S01c_regression_models.pdf",
  "32 discordant; 328 background",
  "Validated",
  
  "Figure S1d",
  "Genome-wide context of relative pLoF excess",
  "04",
  "Supplementary Figure S1",
  "scripts/core/04d_make_figure_S01_robustness.R",
  "figures/Figure_S01d_genomewide_context.pdf",
  "17,874 genome-wide genes; primary subsets",
  "Validated",
  
  "Table S4",
  "Burden and constraint comparisons",
  "04",
  "Supplementary material",
  "scripts/core/04a_plof_burden_and_mutability.R",
  "tables/Table_S04_burden_comparisons.csv",
  "32 discordant; 328 background",
  "Validated",
  
  "Table S5",
  "Linear regression models",
  "04",
  "Supplementary material",
  "scripts/core/04a_plof_burden_and_mutability.R",
  "tables/Table_S05_regression_models.csv",
  "32 discordant; 328 background",
  "Validated",
  
  "Table S6",
  "Quasi-Poisson model sensitivity",
  "04",
  "Supplementary material",
  "scripts/core/04a_plof_burden_and_mutability.R",
  "tables/Table_S06_count_model_sensitivity.csv",
  "32 discordant; 328 background",
  "Validated"
)

new_entries$output_file <- file.path(
  BASE_DIR,
  new_entries$output_file
)

stopifnot(
  all(file.exists(new_entries$output_file)),
  all(file.exists(new_entries$script))
)

updated <- existing %>%
  filter(!identifier %in% new_entries$identifier) %>%
  mutate(
    status = if_else(
      identifier == "Figure S1a",
      "Validated; incorporated into complete Figure S1",
      status
    )
  ) %>%
  bind_rows(new_entries)

stopifnot(
  !anyDuplicated(updated$identifier)
)

write_csv(updated, REGISTER)

cat("\nFIGURE AND TABLE REGISTER UPDATED\n")

print(
  updated %>%
    select(identifier, title, module, status),
  n = Inf,
  width = Inf
)

cat("\nRegister:", REGISTER, "\n")
