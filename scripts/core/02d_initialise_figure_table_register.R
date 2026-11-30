
#!/usr/bin/env Rscript

# Initialise manuscript figure and table register.
# Do not overwrite an existing register.

library(tibble)
library(readr)

dir.create(
  "manuscript",
  recursive = TRUE,
  showWarnings = FALSE
)

REGISTER <- "manuscript/figure_table_register.csv"

if (file.exists(REGISTER)) {
  stop("Register already exists. Do not overwrite.")
}

figure_table_register <- tribble(
  ~identifier,
  ~title,
  ~module,
  ~manuscript_location,
  ~script,
  ~output_file,
  ~analytical_population,
  ~status,
  
  "Figure 1",
  "Defining discordance within ultra-constrained genes",
  "02",
  "Introduction",
  "scripts/core/02b_make_figure_01_constraint_context.R",
  "figures/Figure_01_constraint_context.pdf",
  "Primary Ensembl",
  "Validated",
  
  "Table 1",
  "Top 15 discordant ultra-constrained genes",
  "02;06",
  "Results: Identification of discordant genes",
  "scripts/core/02c_make_discordant_gene_tables.R",
  "tables/Table_01_discordant_genes.csv",
  "Primary Ensembl",
  "Constraint metrics validated; variant QC pending",
  
  "Table S1",
  "Complete discordant gene set",
  "02",
  "Supplementary material",
  "scripts/core/02c_make_discordant_gene_tables.R",
  "tables/Table_S01_discordant_genes_all.csv",
  "Primary Ensembl",
  "Validated"
)

figure_table_register$output_file <- file.path(
  "gnomad_lof_discordance_out/revised",
  figure_table_register$output_file
)

stopifnot(
  !anyDuplicated(figure_table_register$identifier),
  all(file.exists(figure_table_register$output_file)),
  all(file.exists(figure_table_register$script))
)

write_csv(
  figure_table_register,
  REGISTER
)

print(
  figure_table_register,
  width = Inf
)

cat("\nFigure and table register created:\n")
cat(REGISTER, "\n")
