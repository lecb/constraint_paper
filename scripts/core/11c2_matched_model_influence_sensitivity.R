#!/usr/bin/env Rscript

# ============================================================
# MODULE 11c2: MATCHED MODEL INFLUENCE SENSITIVITY
#
# Reuse existing full-360 and common-354 regression scores.
# Preserve original matched pairs.
# No new regression models, variant selection or matching.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
TABLES <- file.path(BASE, "tables")
QC <- file.path(BASE, "qc")

INPUT <- file.path(
  CACHE, "11_technical_burden_sensitivity.rds"
)

OUT <- file.path(
  CACHE, "11_matched_model_influence_sensitivity.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$technical_burden_sensitivity_complete
  ),
  nrow(x$gene_scores) == 4284L,
  nrow(x$pairs) == 51L,
  length(x$common_genes) == 354L,
  all(x$pairs$discordant_gene %in% x$common_genes),
  all(x$pairs$background_gene %in% x$common_genes)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

designs <- x$design_spec$design

populations <- c(
  "Full_360",
  "Common_positive_syn"
)

fields <- c(
  "retained_residual",
  "retained_excess_score"
)

# ------------------------------------------------------------
# 1. Recover existing scores for each frozen pair
# ------------------------------------------------------------

compare_pairs <- function(
    design_name, population_name,
    matched_name, field
) {
  
  z <- x$gene_scores %>%
    dplyr::filter(
      design == design_name,
      model_population == population_name
    )
  
  m <- x$pairs %>%
    dplyr::filter(
      matched_design == matched_name
    )
  
  di <- match(m$discordant_gene, z$gene)
  bi <- match(m$background_gene, z$gene)
  
  stopifnot(
    !anyNA(di),
    !anyNA(bi),
    all(z$group[di] == "Discordant"),
    all(z$group[bi] == "Background")
  )
  
  d <- z[[field]][di]
  b <- z[[field]][bi]
  
  stopifnot(
    all(is.finite(d)),
    all(is.finite(b))
  )
  
  delta <- d - b
  n_nonzero <- sum(delta != 0)
  
  if (n_nonzero == 0L) {
    
    p <- 1
    sign_p <- 1
    V <- 0
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      paired = TRUE,
      exact = FALSE,
      correct = TRUE
    )
    
    p <- test$p.value
    V <- unname(test$statistic)
    
    sign_p <- stats::binom.test(
      sum(delta > 0),
      n_nonzero,
      p = 0.5
    )$p.value
  }
  
  result <- tibble::tibble(
    design = design_name,
    model_population = population_name,
    matched_design = matched_name,
    field = field,
    n_pairs = nrow(m),
    discordant_median = median(d),
    background_median = median(b),
    median_paired_difference = median(delta),
    mean_paired_difference = mean(delta),
    n_positive = sum(delta > 0),
    n_negative = sum(delta < 0),
    n_tied = sum(delta == 0),
    wilcoxon_V = V,
    nominal_p = p,
    sign_test_p = sign_p
  )
  
  pair_data <- m %>%
    dplyr::mutate(
      design = design_name,
      model_population = population_name,
      field = field,
      discordant_value = d,
      background_value = b,
      paired_difference = delta
    )
  
  list(
    result = result,
    pair_data = pair_data
  )
}

# ------------------------------------------------------------
# 2. Apply both existing regression score definitions
# ------------------------------------------------------------

results <- list()

for (design_name in designs) {
  
  for (population_name in populations) {
    
    for (matched_name in c("A", "B")) {
      
      for (field in fields) {
        
        nm <- paste(
          design_name,
          population_name,
          matched_name,
          field,
          sep = "|"
        )
        
        results[[nm]] <- compare_pairs(
          design_name,
          population_name,
          matched_name,
          field
        )
      }
    }
  }
}

comparisons <- dplyr::bind_rows(
  lapply(results, function(z) z$result)
)

pair_data <- dplyr::bind_rows(
  lapply(results, function(z) z$pair_data)
)

stopifnot(
  nrow(comparisons) == 48L,
  nrow(pair_data) == 1224L,
  all(is.finite(comparisons$nominal_p)),
  all(
    comparisons$n_positive +
      comparisons$n_negative +
      comparisons$n_tied ==
      comparisons$n_pairs
  )
)

# ------------------------------------------------------------
# 3. Reconcile full-population matched results
# ------------------------------------------------------------

reconciliation <- comparisons %>%
  dplyr::filter(
    model_population == "Full_360"
  ) %>%
  dplyr::left_join(
    x$matched_comparisons %>%
      dplyr::filter(field %in% fields) %>%
      dplyr::select(
        design,
        matched_design,
        field,
        previous_difference = median_paired_difference,
        previous_p = nominal_p
      ),
    by = c(
      "design",
      "matched_design",
      "field"
    )
  ) %>%
  dplyr::mutate(
    difference_matches = abs(
      median_paired_difference -
        previous_difference
    ) < 1e-10,
    
    p_matches = abs(
      nominal_p - previous_p
    ) < 1e-10
  )

stopifnot(
  nrow(reconciliation) == 24L,
  all(reconciliation$difference_matches),
  all(reconciliation$p_matches)
)

cat("\nCHECK 2: FULL-MODEL RECONCILIATION\n")

print(
  tibble::tibble(
    n_comparisons = nrow(reconciliation),
    n_difference_matches =
      sum(reconciliation$difference_matches),
    n_p_matches =
      sum(reconciliation$p_matches)
  ),
  width = Inf
)

# ------------------------------------------------------------
# 4. Compare full and common-subset regression scores
# ------------------------------------------------------------

display <- comparisons %>%
  dplyr::filter(
    field == "retained_residual"
  ) %>%
  dplyr::select(
    design,
    matched_design,
    model_population,
    n_pairs,
    median_paired_difference,
    nominal_p,
    sign_test_p
  )

cat("\nCHECK 3: MATCHED RAW RESIDUAL SENSITIVITY\n")

print(display, n = Inf, width = Inf)

cat("\nCHECK 4: MATCHED STUDENTISED SENSITIVITY\n")

print(
  comparisons %>%
    dplyr::filter(
      field == "retained_excess_score"
    ) %>%
    dplyr::select(
      design,
      matched_design,
      model_population,
      n_pairs,
      median_paired_difference,
      nominal_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Save supplementary table and validation evidence
# ------------------------------------------------------------

table_path <- file.path(
  TABLES,
  "Table_S37_matched_model_influence_sensitivity.csv"
)

readr::write_csv(
  comparisons,
  table_path
)

validation_summary <- tibble::tibble(
  n_existing_models_reused = 12L,
  n_sensitivity_designs = length(designs),
  n_frozen_matched_pairs = nrow(x$pairs),
  n_comparisons = nrow(comparisons),
  n_full_model_comparisons_reconciled =
    sum(
      reconciliation$difference_matches &
        reconciliation$p_matches
    ),
  n_pair_data_records = nrow(pair_data),
  
  all_pairs_retained = all(
    comparisons$n_pairs ==
      ifelse(
        comparisons$matched_design == "A",
        31L, 20L
      )
  ),
  
  original_input_unchanged = identical(
    unname(tools::md5sum(INPUT)),
    input_md5
  ),
  
  new_regression_models_fitted = FALSE,
  new_matching_performed = FALSE
)

validation_summary$matched_model_influence_complete <-
  validation_summary$n_comparisons == 48L &
  validation_summary$n_full_model_comparisons_reconciled == 24L &
  validation_summary$all_pairs_retained &
  validation_summary$original_input_unchanged

stopifnot(
  isTRUE(
    validation_summary$matched_model_influence_complete
  )
)

cat("\nCHECK 5: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

readr::write_csv(
  reconciliation,
  file.path(QC, "11c2_full_model_reconciliation.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "11c2_validation_summary.csv")
)

result <- list(
  analytical_population =
    "51 frozen matched pairs; existing full and common-subset regression scores.",
  
  interpretation = paste(
    "Post hoc nominal sensitivity to regression influence.",
    "No new regression models or matched populations."
  ),
  
  input_provenance = tibble::tibble(
    path = INPUT,
    md5 = input_md5
  ),
  
  comparisons = comparisons,
  pair_data = pair_data,
  reconciliation = reconciliation,
  display = display,
  table_path = table_path,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("MATCHED MODEL INFLUENCE SENSITIVITY COMPLETE\n")
cat("============================================\n")

cat("Frozen matched pairs: 51\n")
cat("Full-model comparisons reconciled: 24/24\n")
cat("Common-subset comparisons: 24\n")
cat("New regression models fitted: FALSE\n")
cat("New matching performed: FALSE\n")
cat("Original input unchanged: TRUE\n")

cat("\nSupplementary table:\n")
cat(table_path, "\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")