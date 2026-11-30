
#!/usr/bin/env Rscript

# ============================================================
# MODULE 03: UPDATE MANUSCRIPT FIGURE AND TABLE REGISTER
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
  
  "Figure S1a",
  "Robustness to alternative selection thresholds",
  "03;04",
  "Supplementary material",
  "scripts/core/03b_make_figure_S01a_threshold_robustness.R",
  "figures/Figure_S01a_threshold_robustness.pdf",
  "Ensembl; alternative selection regimes",
  "Validated panel; complete Figure S1 assembly pending Module 04",
  
  "Table S2",
  "Transcript-first threshold sensitivity",
  "03",
  "Supplementary material",
  "scripts/core/03a_threshold_sensitivity.R",
  "tables/Table_S02_threshold_sensitivity.csv",
  "Ensembl transcript-first threshold grid",
  "Validated",
  
  "Table S3",
  "Representative-transcript threshold sensitivity",
  "03",
  "Supplementary material",
  "scripts/core/03a_threshold_sensitivity.R",
  "tables/Table_S03_representative_transcript_sensitivity.csv",
  "Ensembl representative-transcript threshold grid",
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

# Replace only the specified entries if the script is rerun.
# Preserve all unrelated register entries.

updated <- existing %>%
  filter(!identifier %in% new_entries$identifier) %>%
  bind_rows(new_entries)

stopifnot(
  !anyDuplicated(updated$identifier)
)

write_csv(
  updated,
  REGISTER
)

cat("\nFIGURE AND TABLE REGISTER UPDATED\n")

print(
  updated %>%
    select(identifier, title, module, status),
  n = Inf,
  width = Inf
)

cat("\nRegister:", REGISTER, "\n")
