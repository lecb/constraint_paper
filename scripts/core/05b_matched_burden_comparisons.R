
#!/usr/bin/env Rscript

# ============================================================
# MODULE 05: MATCHED BURDEN COMPARISONS
#
# Uses fixed matched pairs from Module 05a.
# Uses authoritative burden scores from Module 04.
#
# No rematching.
# No refitting of residual models.
# No additional package dependencies.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

TOL <- 1e-10

# ------------------------------------------------------------
# 2. Load authoritative analytical data
# ------------------------------------------------------------

matching <- readRDS(
  file.path(
    CACHE_DIR,
    "05_loeuf_matching_results.rds"
  )
)

membership <- readRDS(
  file.path(
    CACHE_DIR,
    "loeuf_matched_membership.rds"
  )
)

burden <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_burden_scores.rds"
  )
)

stopifnot(
  nrow(burden) == 360,
  !anyDuplicated(burden$gene),
  sum(burden$is_discordant) == 32,
  
  nrow(membership) == 102,
  
  sum(membership$design == "A") == 62,
  sum(membership$design == "B") == 40,
  
  nrow(matching$pairs) == 51,
  
  !anyDuplicated(
    membership[c("design", "gene")]
  )
)

# ------------------------------------------------------------
# 3. Prespecified comparison metrics
#
# Raw burden and adjusted burden are related
# to the original classification procedure.
# Comparisons are descriptive, not independent
# evidence of biological LoF tolerance.
# ------------------------------------------------------------

metrics <- c(
  "plof_obs",
  "syn_obs",
  "cds_length",
  "plof_per_kb",
  "plof_residual",
  "plof_excess_score",
  "genomewide_excess_score"
)

stopifnot(
  all(metrics %in% names(burden)),
  
  all(
    vapply(
      burden[metrics],
      function(x) all(is.finite(x)),
      logical(1)
    )
  )
)

# ------------------------------------------------------------
# 4. Join fixed matched membership to burden data
# ------------------------------------------------------------

burden_features <- burden %>%
  select(
    gene,
    transcript,
    is_discordant,
    all_of(metrics)
  ) %>%
  rename(
    original_is_discordant = is_discordant
  )

matched_data <- membership %>%
  left_join(
    burden_features,
    by = "gene"
  )

stopifnot(
  nrow(matched_data) == nrow(membership),
  
  !anyNA(
    matched_data$original_is_discordant
  ),
  
  all(
    matched_data$is_discordant ==
      matched_data$original_is_discordant
  ),
  
  all(
    vapply(
      matched_data[metrics],
      function(x) all(is.finite(x)),
      logical(1)
    )
  )
)

# Verify that every pair has exactly one
# discordant and one background gene.

pair_qc <- matched_data %>%
  group_by(design, pair_id) %>%
  summarise(
    n_members = n(),
    n_discordant = sum(is_discordant),
    n_background = sum(!is_discordant),
    .groups = "drop"
  )

stopifnot(
  all(pair_qc$n_members == 2),
  all(pair_qc$n_discordant == 1),
  all(pair_qc$n_background == 1)
)

# ------------------------------------------------------------
# 5. Construct paired analytical dataset
# ------------------------------------------------------------

paired_data <- matched_data %>%
  select(
    design,
    pair_id,
    gene,
    group,
    all_of(metrics)
  ) %>%
  pivot_longer(
    cols = all_of(metrics),
    names_to = "metric",
    values_to = "value"
  ) %>%
  pivot_wider(
    id_cols = c(
      design,
      pair_id,
      metric
    ),
    names_from = group,
    values_from = c(gene, value)
  ) %>%
  rename(
    discordant_gene = gene_Discordant,
    background_gene = gene_Background,
    
    discordant_value = value_Discordant,
    background_value = value_Background
  ) %>%
  mutate(
    paired_difference =
      discordant_value - background_value
  ) %>%
  arrange(
    design,
    metric,
    pair_id
  )

stopifnot(
  nrow(paired_data) ==
    51 * length(metrics),
  
  !anyNA(
    paired_data$paired_difference
  ),
  
  !anyDuplicated(
    paired_data[
      c("design", "pair_id", "metric")
    ]
  )
)

# ------------------------------------------------------------
# 6. Paired statistical summaries
#
# Wilcoxon signed-rank:
#   paired = TRUE
#   alternative = "two.sided"
#   exact = FALSE
#   continuity correction enabled
#
# Sign test:
#   exact binomial comparison of positive
#   and negative paired differences;
#   zero differences excluded.
#
# Both P values are nominal and descriptive.
# ------------------------------------------------------------

summarise_pairs <- function(x) {
  
  differences <- x$paired_difference
  
  n_positive <- sum(differences > TOL)
  n_negative <- sum(differences < -TOL)
  
  n_zero <- length(differences) -
    n_positive - n_negative
  
  n_nonzero <- n_positive + n_negative
  
  signed_rank <- if (n_nonzero > 0) {
    
    wilcox.test(
      differences,
      mu = 0,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
    
  } else {
    
    NULL
  }
  
  sign_p <- if (n_nonzero > 0) {
    
    binom.test(
      x = n_positive,
      n = n_nonzero,
      p = 0.5,
      alternative = "two.sided"
    )$p.value
    
  } else {
    
    NA_real_
  }
  
  tibble(
    
    n_pairs = nrow(x),
    
    median_discordant =
      median(x$discordant_value),
    
    Q1_discordant =
      quantile(
        x$discordant_value,
        0.25,
        names = FALSE
      ),
    
    Q3_discordant =
      quantile(
        x$discordant_value,
        0.75,
        names = FALSE
      ),
    
    median_background =
      median(x$background_value),
    
    Q1_background =
      quantile(
        x$background_value,
        0.25,
        names = FALSE
      ),
    
    Q3_background =
      quantile(
        x$background_value,
        0.75,
        names = FALSE
      ),
    
    difference_of_group_medians =
      median(x$discordant_value) -
      median(x$background_value),
    
    median_paired_difference =
      median(differences),
    
    Q1_paired_difference =
      quantile(
        differences,
        0.25,
        names = FALSE
      ),
    
    Q3_paired_difference =
      quantile(
        differences,
        0.75,
        names = FALSE
      ),
    
    mean_paired_difference =
      mean(differences),
    
    n_positive = n_positive,
    n_negative = n_negative,
    n_zero = n_zero,
    
    proportion_positive =
      n_positive / nrow(x),
    
    signed_rank_V =
      if (is.null(signed_rank)) {
        
        NA_real_
        
      } else {
        
        unname(signed_rank$statistic)
      },
    
    p_signed_rank =
      if (is.null(signed_rank)) {
        
        NA_real_
        
      } else {
        
        signed_rank$p.value
      },
    
    p_sign_test = sign_p
  )
}

comparisons <- paired_data %>%
  group_by(design, metric) %>%
  group_modify(
    ~ summarise_pairs(.x)
  ) %>%
  ungroup() %>%
  mutate(
    metric = factor(
      metric,
      levels = metrics
    )
  ) %>%
  arrange(design, metric) %>%
  mutate(
    metric = as.character(metric)
  )

# ------------------------------------------------------------
# 7. Validate paired statistical summaries
# ------------------------------------------------------------

stopifnot(
  nrow(comparisons) == 14,
  
  all(
    comparisons$n_pairs[
      comparisons$design == "A"
    ] == 31
  ),
  
  all(
    comparisons$n_pairs[
      comparisons$design == "B"
    ] == 20
  ),
  
  all(
    comparisons$n_positive +
      comparisons$n_negative +
      comparisons$n_zero ==
      comparisons$n_pairs
  )
)

# ------------------------------------------------------------
# 8. Descriptive target-retention assessment
#
# Compare retained and excluded discordant genes.
# This documents differences in population
# composition, not matching performance.
# ------------------------------------------------------------

retention_data <- bind_rows(
  
  burden %>%
    filter(is_discordant) %>%
    mutate(
      design = "A",
      retained = gene %in%
        matching$pairs$discordant_gene[
          matching$pairs$design == "A"
        ]
    ),
  
  burden %>%
    filter(is_discordant) %>%
    mutate(
      design = "B",
      retained = gene %in%
        matching$pairs$discordant_gene[
          matching$pairs$design == "B"
        ]
    )
)

retention_summary <- retention_data %>%
  group_by(design, retained) %>%
  summarise(
    n = n(),
    
    median_loeuf = median(loeuf),
    
    median_cds_length =
      median(cds_length),
    
    median_syn_obs =
      median(syn_obs),
    
    median_plof_obs =
      median(plof_obs),
    
    median_plof_excess_score =
      median(plof_excess_score),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 9. Export manuscript and QC tables
# ------------------------------------------------------------

write_csv(
  comparisons,
  file.path(
    TABLE_DIR,
    "Table_S09_matched_burden_comparisons.csv"
  )
)

write_csv(
  paired_data,
  file.path(
    QC_DIR,
    "05_matched_pair_differences.csv"
  )
)

write_csv(
  retention_summary,
  file.path(
    QC_DIR,
    "05_matched_target_retention.csv"
  )
)

# ------------------------------------------------------------
# 10. Save analytical cache
# ------------------------------------------------------------

saveRDS(
  list(
    matched_data = matched_data,
    paired_data = paired_data,
    comparisons = comparisons,
    retention_summary = retention_summary
  ),
  file.path(
    CACHE_DIR,
    "05_matched_burden_results.rds"
  )
)

# ------------------------------------------------------------
# 11. Console validation
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MODULE 05: MATCHED BURDEN COMPARISONS\n")
cat("============================================\n")

cat("\nCHECK 1: MATCHED POPULATIONS\n")

matched_data %>%
  count(design, group) %>%
  print(n = Inf, width = Inf)

cat("\nCHECK 2: PAIRED BURDEN COMPARISONS\n")

comparisons %>%
  select(
    design,
    metric,
    n_pairs,
    median_discordant,
    median_background,
    median_paired_difference,
    Q1_paired_difference,
    Q3_paired_difference,
    n_positive,
    n_negative,
    n_zero,
    p_signed_rank,
    p_sign_test
  ) %>%
  print(n = Inf, width = Inf)

cat("\nCHECK 3: DISCORDANT TARGET RETENTION\n")

print(
  retention_summary,
  n = Inf,
  width = Inf
)

cat("\nCHECK 4: PRIMARY pLoF-EXCESS SCORES\n")

paired_data %>%
  filter(metric == "plof_excess_score") %>%
  select(
    design,
    pair_id,
    discordant_gene,
    background_gene,
    discordant_value,
    background_value,
    paired_difference
  ) %>%
  print(n = Inf, width = Inf)

cat("\nCHECK 5: SAVED OUTPUTS\n")

expected_files <- c(
  
  file.path(
    TABLE_DIR,
    "Table_S09_matched_burden_comparisons.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_matched_pair_differences.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_matched_target_retention.csv"
  ),
  
  file.path(
    CACHE_DIR,
    "05_matched_burden_results.rds"
  )
)

stopifnot(
  all(file.exists(expected_files))
)

print(
  tibble(
    file = expected_files,
    exists = file.exists(expected_files)
  ),
  n = Inf,
  width = Inf
)

cat("\n============================================\n")
cat("MATCHED BURDEN ANALYSIS COMPLETE\n")
cat("============================================\n")

# END OF SCRIPT
