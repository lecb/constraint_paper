
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11e2: POPULATION BURDEN SENSITIVITY
#
# Five validated population-frequency designs.
# Fixed 360-gene membership and 51 frozen matched pairs.
#
# Refit established synonymous-adjusted burden model.
# No new ascertainment, variant retrieval or matching.
# All comparisons are nominal sensitivity analyses.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
TABLES <- file.path(BASE, "tables")

INPUTS <- c(
  eligibility = file.path(
    CACHE, "11_population_analysis_eligibility.rds"
  ),
  technical = file.path(
    CACHE, "11_technical_burden_sensitivity.rds"
  )
)

OUT <- file.path(
  CACHE, "11_population_burden_sensitivity.rds"
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

e <- readRDS(INPUTS[["eligibility"]])
t <- readRDS(INPUTS[["technical"]])

stopifnot(
  isTRUE(
    e$validation_summary$population_eligibility_complete
  ),
  isTRUE(
    t$validation_summary$technical_burden_sensitivity_complete
  ),
  nrow(e$gene_counts) == 1800L,
  nrow(e$gene_reference) == 360L,
  nrow(t$pairs) == 51L
)

counts <- e$gene_counts
designs <- e$design_spec$design
pairs <- t$pairs

stopifnot(
  length(designs) == 5L,
  !anyDuplicated(counts[c("design", "gene")]),
  all(counts$syn_retained > 0),
  all(counts$plof_retained >= 0),
  all(counts$cds_length > 0)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

print(e$gene_count_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 1. Fit the established burden model
# ------------------------------------------------------------

fit_design <- function(design_name) {
  
  z <- counts %>%
    dplyr::filter(design == design_name) %>%
    dplyr::arrange(gene) %>%
    dplyr::mutate(
      retained_log_plof = log1p(plof_retained),
      retained_log_syn = log1p(syn_retained),
      retained_plof_per_kb =
        plof_retained / (cds_length / 1000)
    )
  
  stopifnot(
    nrow(z) == 360L,
    sum(z$group == "Discordant") == 32L,
    sum(z$group == "Background") == 328L
  )
  
  model <- stats::lm(
    retained_log_plof ~ retained_log_syn,
    data = z,
    na.action = stats::na.fail
  )
  
  stopifnot(
    stats::nobs(model) == 360L,
    model$rank == 2L
  )
  
  z$retained_fitted <-
    unname(stats::fitted(model))
  
  z$retained_residual <-
    unname(stats::residuals(model))
  
  z$retained_excess_score <-
    unname(stats::rstudent(model))
  
  z$retained_leverage <-
    unname(stats::hatvalues(model))
  
  z$retained_cooks_distance <-
    unname(stats::cooks.distance(model))
  
  stopifnot(
    all(is.finite(z$retained_residual)),
    all(is.finite(z$retained_excess_score)),
    all(is.finite(z$retained_leverage)),
    all(is.finite(z$retained_cooks_distance)),
    abs(sum(z$retained_residual)) < 1e-8
  )
  
  sm <- summary(model)
  
  model_summary <- tibble::tibble(
    design = design_name,
    n_genes = nrow(z),
    n_zero_syn = sum(z$syn_retained == 0),
    intercept = unname(stats::coef(model)[1]),
    slope = unname(stats::coef(model)[2]),
    r_squared = sm$r.squared,
    residual_sd = sm$sigma,
    maximum_leverage = max(z$retained_leverage),
    maximum_leverage_gene =
      z$gene[which.max(z$retained_leverage)],
    maximum_cooks_distance =
      max(z$retained_cooks_distance),
    maximum_cooks_distance_gene =
      z$gene[which.max(z$retained_cooks_distance)]
  )
  
  list(
    genes = z,
    model = model,
    model_summary = model_summary
  )
}

fits <- setNames(
  lapply(designs, fit_design),
  designs
)

gene_scores <- dplyr::bind_rows(
  lapply(fits, function(x) x$genes)
)

model_summary <- dplyr::bind_rows(
  lapply(fits, function(x) x$model_summary)
)

stopifnot(
  nrow(model_summary) == 5L,
  nrow(gene_scores) == 1800L,
  !anyDuplicated(gene_scores[c("design", "gene")])
)

cat("\nCHECK 2: POPULATION BURDEN MODELS\n")

print(model_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Reproduce the original baseline scores
# ------------------------------------------------------------

baseline <- gene_scores %>%
  dplyr::filter(design == "Baseline")

original <- e$gene_reference

idx <- match(baseline$gene, original$gene)

stopifnot(
  !anyNA(idx),
  all(baseline$plof_retained == original$plof_obs[idx]),
  all(baseline$syn_retained == original$syn_obs[idx])
)

baseline_qc <- tibble::tibble(
  n_genes = nrow(baseline),
  
  maximum_raw_residual_difference = max(
    abs(
      baseline$retained_residual -
        original$plof_residual[idx]
    )
  ),
  
  maximum_studentised_difference = max(
    abs(
      baseline$retained_excess_score -
        original$plof_excess_score[idx]
    )
  )
)

baseline_qc$baseline_reproduced <-
  baseline_qc$maximum_raw_residual_difference < 1e-8 &
  baseline_qc$maximum_studentised_difference < 1e-8

stopifnot(isTRUE(baseline_qc$baseline_reproduced))

cat("\nCHECK 3: BASELINE MODEL RECONCILIATION\n")

print(baseline_qc, width = Inf)

# ------------------------------------------------------------
# 3. Define endpoints
# ------------------------------------------------------------

endpoint_spec <- tibble::tribble(
  ~endpoint, ~field,
  
  "Raw pLoF count",
  "plof_retained",
  
  "pLoF per original CDS kb",
  "retained_plof_per_kb",
  
  "Synonymous-adjusted raw residual",
  "retained_residual",
  
  "Externally studentised residual",
  "retained_excess_score"
)

# ------------------------------------------------------------
# 4. Unpaired gene-level comparisons
# ------------------------------------------------------------

compare_endpoint <- function(z, endpoint, field) {
  
  d <- z[[field]][z$group == "Discordant"]
  b <- z[[field]][z$group == "Background"]
  
  stopifnot(
    length(d) == 32L,
    length(b) == 328L,
    all(is.finite(d)),
    all(is.finite(b))
  )
  
  if (length(unique(c(d, b))) == 1L) {
    
    U <- length(d) * length(b) / 2
    p <- 1
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      exact = FALSE,
      correct = TRUE,
      alternative = "two.sided"
    )
    
    U <- unname(test$statistic)
    p <- test$p.value
  }
  
  tibble::tibble(
    design = z$design[1],
    endpoint = endpoint,
    field = field,
    n_discordant = length(d),
    n_background = length(b),
    
    discordant_median = median(d),
    discordant_q25 = unname(quantile(d, 0.25)),
    discordant_q75 = unname(quantile(d, 0.75)),
    
    background_median = median(b),
    background_q25 = unname(quantile(b, 0.25)),
    background_q75 = unname(quantile(b, 0.75)),
    
    median_difference = median(d) - median(b),
    
    discordant_mean = mean(d),
    background_mean = mean(b),
    mean_difference = mean(d) - mean(b),
    
    wilcoxon_U = U,
    rank_biserial =
      2 * U / (length(d) * length(b)) - 1,
    nominal_p = p
  )
}

comparisons <- dplyr::bind_rows(
  lapply(fits, function(f) {
    
    dplyr::bind_rows(
      lapply(seq_len(nrow(endpoint_spec)), function(i) {
        
        compare_endpoint(
          f$genes,
          endpoint_spec$endpoint[i],
          endpoint_spec$field[i]
        )
      })
    )
  })
)

stopifnot(
  nrow(comparisons) == 20L,
  all(is.finite(comparisons$nominal_p)),
  all(abs(comparisons$rank_biserial) <= 1)
)

cat("\nCHECK 4: FULL-POPULATION BURDEN COMPARISONS\n")

print(
  comparisons %>%
    dplyr::select(
      design, endpoint,
      discordant_median, background_median,
      median_difference, rank_biserial, nominal_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Frozen matched comparisons
#
# Use scores from the corresponding full 360-gene
# model; do not refit within matched populations.
# ------------------------------------------------------------

compare_pairs <- function(
    design_name, matched_name, endpoint, field
) {
  
  z <- fits[[design_name]]$genes
  
  m <- pairs %>%
    dplyr::filter(matched_design == matched_name)
  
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
  
  delta <- d - b
  
  nonzero <- sum(delta != 0)
  
  if (nonzero == 0L) {
    
    V <- 0
    p <- 1
    sign_p <- 1
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      paired = TRUE,
      exact = FALSE,
      correct = TRUE,
      alternative = "two.sided"
    )
    
    V <- unname(test$statistic)
    p <- test$p.value
    
    sign_p <- stats::binom.test(
      sum(delta > 0),
      nonzero,
      p = 0.5
    )$p.value
  }
  
  comparison <- tibble::tibble(
    design = design_name,
    matched_design = matched_name,
    endpoint = endpoint,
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
      endpoint = endpoint,
      field = field,
      discordant_value = d,
      background_value = b,
      paired_difference = delta
    )
  
  list(
    comparison = comparison,
    pair_data = pair_data
  )
}

matched_results <- list()

for (design_name in designs) {
  
  for (matched_name in c("A", "B")) {
    
    for (i in seq_len(nrow(endpoint_spec))) {
      
      nm <- paste(
        design_name,
        matched_name,
        endpoint_spec$field[i],
        sep = "|"
      )
      
      matched_results[[nm]] <- compare_pairs(
        design_name,
        matched_name,
        endpoint_spec$endpoint[i],
        endpoint_spec$field[i]
      )
    }
  }
}

matched_comparisons <- dplyr::bind_rows(
  lapply(matched_results, function(x) x$comparison)
)

matched_pair_data <- dplyr::bind_rows(
  lapply(matched_results, function(x) x$pair_data)
)

stopifnot(
  nrow(matched_comparisons) == 40L,
  nrow(matched_pair_data) == 1020L,
  all(is.finite(matched_comparisons$nominal_p)),
  all(
    matched_comparisons$n_pairs ==
      ifelse(
        matched_comparisons$matched_design == "A",
        31L, 20L
      )
  )
)

cat("\nCHECK 5: MATCHED BURDEN COMPARISONS\n")

print(
  matched_comparisons %>%
    dplyr::filter(
      field %in% c(
        "retained_residual",
        "retained_excess_score"
      )
    ) %>%
    dplyr::select(
      design, matched_design, endpoint,
      n_pairs, median_paired_difference,
      nominal_p, sign_test_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Independently reconcile matched baseline
#    against Module 11c
# ------------------------------------------------------------

matched_baseline_qc <- matched_comparisons %>%
  dplyr::filter(design == "Baseline") %>%
  dplyr::left_join(
    t$matched_comparisons %>%
      dplyr::filter(design == "Baseline") %>%
      dplyr::select(
        matched_design,
        field,
        previous_difference =
          median_paired_difference,
        previous_p = nominal_p,
        previous_sign_p = sign_test_p
      ),
    by = c("matched_design", "field")
  ) %>%
  dplyr::mutate(
    difference_matches =
      abs(
        median_paired_difference -
          previous_difference
      ) < 1e-10,
    
    p_matches =
      abs(nominal_p - previous_p) < 1e-10,
    
    sign_p_matches =
      abs(sign_test_p - previous_sign_p) < 1e-10
  )

stopifnot(
  nrow(matched_baseline_qc) == 8L,
  all(matched_baseline_qc$difference_matches),
  all(matched_baseline_qc$p_matches),
  all(matched_baseline_qc$sign_p_matches)
)

cat("\nCHECK 6: MATCHED BASELINE RECONCILIATION\n")

print(
  matched_baseline_qc %>%
    dplyr::select(
      matched_design, field,
      difference_matches,
      p_matches, sign_p_matches
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Primary residual burden summary
# ------------------------------------------------------------

primary_display <- comparisons %>%
  dplyr::filter(field == "retained_residual") %>%
  dplyr::select(
    design,
    discordant_median,
    background_median,
    median_difference,
    rank_biserial,
    nominal_p
  )

cat("\nCHECK 7: PRIMARY RESIDUAL BURDEN SUMMARY\n")

print(primary_display, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Identify ancestry-frequency exclusions
#
# Four pLoF variants excluded by the nine-category
# and minimum-denominator rarity definitions.
# ------------------------------------------------------------

rarity_exclusions <- e$frequency_endpoints %>%
  dplyr::filter(
    variant_class == "pLoF",
    ancestry_AF_above_threshold
  ) %>%
  dplyr::select(
    gene, group, transcript, variant_id,
    AC, AN, AF, nhomalt,
    grpmax, AF_grpmax,
    max_nine_AF, max_min_AN_AF,
    min_AN_AF_above_threshold
  )

stopifnot(
  nrow(rarity_exclusions) == 4L,
  all(rarity_exclusions$group == "Background"),
  all(rarity_exclusions$min_AN_AF_above_threshold)
)

cat("\nCHECK 8: ANCESTRY-FREQUENCY EXCLUDED PLOF VARIANTS\n")

print(rarity_exclusions, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Supplementary tables
# ------------------------------------------------------------

table_s42 <- gene_scores %>%
  dplyr::select(
    gene, group, transcript, design,
    loeuf, cds_length,
    plof_obs, syn_obs,
    plof_retained, syn_retained,
    plof_removed, syn_removed,
    retained_plof_per_kb,
    retained_fitted,
    retained_residual,
    retained_excess_score,
    retained_leverage,
    retained_cooks_distance
  )

table_paths <- c(
  S42 = file.path(
    TABLES,
    "Table_S42_population_sensitivity_gene_scores.csv"
  ),
  S43 = file.path(
    TABLES,
    "Table_S43_population_burden_comparisons.csv"
  ),
  S44 = file.path(
    TABLES,
    "Table_S44_matched_population_burden_comparisons.csv"
  )
)

readr::write_csv(table_s42, table_paths[["S42"]])
readr::write_csv(comparisons, table_paths[["S43"]])
readr::write_csv(matched_comparisons, table_paths[["S44"]])

# ------------------------------------------------------------
# 10. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_designs = length(designs),
  n_frozen_genes = nrow(e$gene_reference),
  n_models = nrow(model_summary),
  n_gene_model_records = nrow(gene_scores),
  
  n_zero_synonymous_records =
    sum(gene_scores$syn_retained == 0),
  
  n_unpaired_comparisons = nrow(comparisons),
  n_matched_comparisons = nrow(matched_comparisons),
  n_matched_pair_records = nrow(matched_pair_data),
  n_frozen_pairs = nrow(pairs),
  
  baseline_reproduced =
    baseline_qc$baseline_reproduced,
  
  n_matched_baseline_reconciled = sum(
    matched_baseline_qc$difference_matches &
      matched_baseline_qc$p_matches &
      matched_baseline_qc$sign_p_matches
  ),
  
  n_ancestry_frequency_excluded_plof =
    nrow(rarity_exclusions),
  
  n_supplementary_tables =
    sum(file.exists(table_paths)),
  
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  
  gene_membership_changed = FALSE,
  new_matching_performed = FALSE,
  new_variant_retrieval = FALSE
)

validation_summary$population_burden_sensitivity_complete <-
  validation_summary$n_designs == 5L &
  validation_summary$n_models == 5L &
  validation_summary$n_gene_model_records == 1800L &
  validation_summary$n_zero_synonymous_records == 0L &
  validation_summary$n_unpaired_comparisons == 20L &
  validation_summary$n_matched_comparisons == 40L &
  validation_summary$n_frozen_pairs == 51L &
  validation_summary$baseline_reproduced &
  validation_summary$n_matched_baseline_reconciled == 8L &
  validation_summary$n_supplementary_tables == 3L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$population_burden_sensitivity_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "11e2_model_summary.csv" = model_summary,
  "11e2_baseline_reconciliation.csv" = baseline_qc,
  "11e2_matched_baseline_reconciliation.csv" =
    matched_baseline_qc,
  "11e2_primary_residual_summary.csv" =
    primary_display,
  "11e2_ancestry_frequency_exclusions.csv" =
    rarity_exclusions,
  "11e2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 11. Save authoritative cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "360 frozen representative genes;",
    "five population-related retention designs."
  ),
  
  interpretation = paste(
    "Sensitivity analyses within the original",
    "globally rare observed variant ascertainment.",
    "Not newly ascertained non-UKB or ancestry-specific",
    "constraint populations.",
    "All hypothesis tests are nominal."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  design_spec = e$design_spec,
  endpoint_spec = endpoint_spec,
  
  gene_scores = gene_scores,
  models = lapply(fits, function(x) x$model),
  model_summary = model_summary,
  
  baseline_qc = baseline_qc,
  matched_baseline_qc = matched_baseline_qc,
  
  comparisons = comparisons,
  primary_display = primary_display,
  
  pairs = pairs,
  matched_comparisons = matched_comparisons,
  matched_pair_data = matched_pair_data,
  
  rarity_exclusions = rarity_exclusions,
  retention_summary = e$retention_summary,
  gene_count_summary = e$gene_count_summary,
  
  table_paths = table_paths,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("POPULATION BURDEN SENSITIVITY COMPLETE\n")
cat("============================================\n")

cat("Sensitivity designs: 5\n")
cat("Representative genes: 360\n")
cat("Regression models fitted: 5\n")
cat("Baseline reproduced: TRUE\n")
cat("Unpaired comparisons: 20\n")
cat("Matched comparisons: 40\n")
cat("Frozen matched pairs: 51\n")
cat("Matched baseline comparisons reconciled: 8/8\n")
cat("Original inputs unchanged: TRUE\n")
cat("New matching: FALSE\n")
cat("New variant retrieval: FALSE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
