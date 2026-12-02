
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10d: GENE-LEVEL PEXT COMPARISONS
#
# Primary endpoint:
# Per-gene proportion of observed stop-gained SNVs
# with all-stop pext < 0.2.
#
# Secondary endpoints: median and mean pext.
# Sensitivity: HC-specific pext.
#
# Genes are the statistical unit.
# No pooled variant-level hypothesis testing.
# No opportunity-adjusted tests at this stage.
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

INPUT <- file.path(
  CACHE, "10_reconciled_pext_annotations.rds"
)

OUT <- file.path(
  CACHE, "10_gene_level_pext_comparisons.rds"
)

for (p in c(QC, TABLES)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

LOW_PEXT <- 0.2

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$pext_reconciliation_complete
  ),
  x$parameters$low_pext_threshold == LOW_PEXT
)

observed <- x$observed
opportunities <- x$opportunities
inventory <- x$gene_inventory

stopifnot(
  nrow(observed) == 2912L,
  nrow(opportunities) == 180577L,
  nrow(inventory) == 360L,
  all(observed$all_stop_usable),
  all(observed$hc_stop_usable),
  !anyDuplicated(observed$annotation_key),
  !anyDuplicated(opportunities$annotation_key),
  all(observed$all_stop_pext >= 0),
  all(observed$all_stop_pext <= 1),
  all(observed$hc_stop_pext >= 0),
  all(observed$hc_stop_pext <= 1)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Summarise observed pext by gene
# ------------------------------------------------------------

observed_gene_summary <- observed %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    n_observed_stop_snvs = dplyr::n(),
    
    n_low_all_stop = sum(all_stop_pext < LOW_PEXT),
    proportion_low_all_stop = mean(all_stop_pext < LOW_PEXT),
    mean_all_stop = mean(all_stop_pext),
    median_all_stop = median(all_stop_pext),
    
    n_low_hc_stop = sum(hc_stop_pext < LOW_PEXT),
    proportion_low_hc_stop = mean(hc_stop_pext < LOW_PEXT),
    mean_hc_stop = mean(hc_stop_pext),
    median_hc_stop = median(hc_stop_pext),
    
    n_multiple_annotation_strata =
      sum(n_all_strata > 1L),
    
    .groups = "drop"
  )

stopifnot(
  nrow(observed_gene_summary) == 324L,
  sum(observed_gene_summary$n_observed_stop_snvs) == 2912L,
  sum(observed_gene_summary$n_low_all_stop) == 768L,
  sum(observed_gene_summary$n_low_hc_stop) == 768L,
  all(
    observed_gene_summary$n_low_all_stop ==
      observed_gene_summary$n_low_hc_stop
  )
)

# ------------------------------------------------------------
# 2. Retain the complete 360-gene population
#
# Genes without observed stop SNVs retain NA proportions.
# Counts of observed variants are zero, not missing.
# ------------------------------------------------------------

all_genes <- inventory %>%
  dplyr::left_join(
    observed_gene_summary,
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(c(
        "n_observed_stop_snvs",
        "n_low_all_stop",
        "n_low_hc_stop",
        "n_multiple_annotation_strata"
      )),
      ~ dplyr::coalesce(.x, 0L)
    ),
    pext_gene_evaluable = n_observed_stop_snvs > 0L
  )

genes <- all_genes %>%
  dplyr::filter(pext_gene_evaluable) %>%
  dplyr::arrange(group, gene)

stopifnot(
  nrow(all_genes) == 360L,
  !anyDuplicated(all_genes$gene),
  all(all_genes$n_observed == all_genes$n_observed_stop_snvs),
  sum(genes$group == "Discordant") == 32L,
  sum(genes$group == "Background") == 292L,
  all(is.finite(genes$proportion_low_all_stop)),
  all(is.finite(genes$proportion_low_hc_stop)),
  all(is.na(
    all_genes$proportion_low_all_stop[
      !all_genes$pext_gene_evaluable
    ]
  ))
)

denominator_qc <- all_genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_representative_genes = dplyr::n(),
    n_evaluable_genes = sum(pext_gene_evaluable),
    n_genes_without_observed_stop_snvs =
      sum(!pext_gene_evaluable),
    n_observed_stop_snvs = sum(n_observed_stop_snvs),
    n_low_all_stop = sum(n_low_all_stop),
    n_low_hc_stop = sum(n_low_hc_stop),
    .groups = "drop"
  )

cat("\nCHECK 2: GENE-LEVEL DENOMINATORS\n")

print(denominator_qc, width = Inf)

# ------------------------------------------------------------
# 3. Reconcile pooled descriptive results
# ------------------------------------------------------------

pooled_summary <- observed %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_low = sum(all_stop_pext < LOW_PEXT),
    proportion_low = mean(all_stop_pext < LOW_PEXT),
    mean_pext = mean(all_stop_pext),
    median_pext = median(all_stop_pext),
    .groups = "drop"
  )

stopifnot(
  pooled_summary$n_low[
    pooled_summary$group == "Discordant"
  ] == 230L,
  pooled_summary$n_low[
    pooled_summary$group == "Background"
  ] == 538L
)

cat("\nCHECK 3: POOLED DESCRIPTIVE RECONCILIATION\n")

print(pooled_summary, width = Inf)

# ------------------------------------------------------------
# 4. Gene-level endpoint specification
# ------------------------------------------------------------

endpoint_spec <- tibble::tribble(
  ~endpoint, ~field, ~analysis_role, ~definition,
  
  "Low-pext proportion",
  "proportion_low_all_stop",
  "Primary",
  "All-stop",
  
  "Median pext",
  "median_all_stop",
  "Secondary",
  "All-stop",
  
  "Mean pext",
  "mean_all_stop",
  "Secondary",
  "All-stop",
  
  "Low-pext proportion",
  "proportion_low_hc_stop",
  "Sensitivity",
  "HC-stop",
  
  "Median pext",
  "median_hc_stop",
  "Sensitivity",
  "HC-stop",
  
  "Mean pext",
  "mean_hc_stop",
  "Sensitivity",
  "HC-stop"
)

# ------------------------------------------------------------
# 5. Gene-weighted descriptive distributions
# ------------------------------------------------------------

distribution_summary <- dplyr::bind_rows(
  lapply(seq_len(nrow(endpoint_spec)), function(i) {
    
    field <- endpoint_spec$field[i]
    
    genes %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        n_genes = dplyr::n(),
        mean = mean(.data[[field]]),
        median = median(.data[[field]]),
        q25 = unname(quantile(.data[[field]], 0.25)),
        q75 = unname(quantile(.data[[field]], 0.75)),
        minimum = min(.data[[field]]),
        maximum = max(.data[[field]]),
        n_zero = sum(.data[[field]] == 0),
        n_one = sum(.data[[field]] == 1),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        endpoint = endpoint_spec$endpoint[i],
        field = field,
        definition = endpoint_spec$definition[i],
        analysis_role = endpoint_spec$analysis_role[i]
      )
  })
)

cat("\nCHECK 4: GENE-WEIGHTED PEXT DISTRIBUTIONS\n")

print(
  distribution_summary %>%
    dplyr::select(
      definition,
      endpoint,
      group,
      n_genes,
      mean,
      median,
      q25,
      q75,
      n_zero,
      n_one
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Gene-level Wilcoxon comparisons
#
# Explicit ordering: Discordant minus Background.
#
# Rank-biserial correlation:
# r = 2U/(n_D*n_B) - 1
#
# Positive: higher endpoint values in discordant genes.
# Negative: lower endpoint values in discordant genes.
#
# Asymptotic Wilcoxon with continuity correction,
# consistent with preceding modules.
# ------------------------------------------------------------

compare_endpoint <- function(i) {
  
  field <- endpoint_spec$field[i]
  
  d <- genes[[field]][genes$group == "Discordant"]
  b <- genes[[field]][genes$group == "Background"]
  
  stopifnot(
    length(d) == 32L,
    length(b) == 292L,
    all(is.finite(d)),
    all(is.finite(b))
  )
  
  test <- stats::wilcox.test(
    x = d,
    y = b,
    alternative = "two.sided",
    exact = FALSE,
    correct = TRUE
  )
  
  U <- unname(test$statistic)
  
  # Independent calculation of probability of superiority,
  # assigning half weight to tied pairs.
  
  probability_superiority <- mean(
    outer(d, b, ">") +
      0.5 * outer(d, b, "==")
  )
  
  rank_biserial <- 2 * U / (length(d) * length(b)) - 1
  
  stopifnot(
    isTRUE(all.equal(
      rank_biserial,
      2 * probability_superiority - 1,
      tolerance = 1e-12
    ))
  )
  
  tibble::tibble(
    endpoint = endpoint_spec$endpoint[i],
    field = field,
    definition = endpoint_spec$definition[i],
    analysis_role = endpoint_spec$analysis_role[i],
    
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
    nominal_p = test$p.value,
    probability_superiority = probability_superiority,
    rank_biserial = rank_biserial
  )
}

comparisons <- dplyr::bind_rows(
  lapply(seq_len(nrow(endpoint_spec)), compare_endpoint)
)

# BH adjustment across the two secondary endpoints only.
# The single primary endpoint retains its nominal P-value.
# HC sensitivity comparisons remain nominal and descriptive
# of robustness, not independent confirmatory analyses.

comparisons$secondary_BH_p <- NA_real_

secondary_idx <- which(
  comparisons$analysis_role == "Secondary"
)

comparisons$secondary_BH_p[secondary_idx] <-
  stats::p.adjust(
    comparisons$nominal_p[secondary_idx],
    method = "BH"
  )

primary_comparison <- comparisons %>%
  dplyr::filter(analysis_role == "Primary")

stopifnot(
  nrow(comparisons) == 6L,
  nrow(primary_comparison) == 1L,
  all(is.finite(comparisons$nominal_p)),
  all(abs(comparisons$rank_biserial) <= 1)
)

cat("\nCHECK 5: PRIMARY GENE-LEVEL COMPARISON\n")

print(primary_comparison, width = Inf)

cat("\nCHECK 6: ALL GENE-LEVEL COMPARISONS\n")

print(
  comparisons %>%
    dplyr::select(
      definition,
      endpoint,
      analysis_role,
      discordant_median,
      background_median,
      median_difference,
      mean_difference,
      rank_biserial,
      nominal_p,
      secondary_BH_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Verify identical low-pext classification between
#    all-stop and HC-stop definitions
# ------------------------------------------------------------

primary_hc <- comparisons %>%
  dplyr::filter(
    definition == "HC-stop",
    endpoint == "Low-pext proportion"
  )

stopifnot(
  nrow(primary_hc) == 1L,
  identical(
    genes$proportion_low_all_stop,
    genes$proportion_low_hc_stop
  ),
  isTRUE(all.equal(
    primary_comparison$nominal_p,
    primary_hc$nominal_p
  )),
  isTRUE(all.equal(
    primary_comparison$rank_biserial,
    primary_hc$rank_biserial
  ))
)

cat("\nCHECK 7: ALL-STOP / HC LOW-PEXT CONCORDANCE\n")

print(
  tibble::tibble(
    n_observed_variants = nrow(observed),
    n_identical_low_pext_classifications = sum(
      observed$all_stop_low_pext ==
        observed$hc_stop_low_pext
    ),
    n_identical_gene_proportions = sum(
      genes$proportion_low_all_stop ==
        genes$proportion_low_hc_stop
    ),
    primary_p = primary_comparison$nominal_p,
    hc_sensitivity_p = primary_hc$nominal_p
  ),
  width = Inf
)

# ------------------------------------------------------------
# 8. Variant-count inventory
#
# Describe the precision differences in observed
# per-gene proportions. No additional tests here.
# ------------------------------------------------------------

variant_count_inventory <- genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    median_n_variants = median(n_observed_stop_snvs),
    q25 = unname(quantile(n_observed_stop_snvs, 0.25)),
    q75 = unname(quantile(n_observed_stop_snvs, 0.75)),
    minimum = min(n_observed_stop_snvs),
    maximum = max(n_observed_stop_snvs),
    n_genes_min_3 = sum(n_observed_stop_snvs >= 3L),
    n_genes_min_5 = sum(n_observed_stop_snvs >= 5L),
    n_genes_min_10 = sum(n_observed_stop_snvs >= 10L),
    .groups = "drop"
  )

cat("\nCHECK 8: OBSERVED VARIANT-COUNT INVENTORY\n")

print(variant_count_inventory, width = Inf)

# ------------------------------------------------------------
# 9. Equal-gene-weighted observed pext ECDF
#
# Each gene contributes total weight one within its group,
# irrespective of how many observed SNVs it contains.
# ------------------------------------------------------------

weighted_variants <- observed %>%
  dplyr::left_join(
    genes %>%
      dplyr::select(gene, group, n_observed_stop_snvs),
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    variant_weight = 1 / n_observed_stop_snvs
  )

weight_qc <- weighted_variants %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    total_weight = sum(variant_weight),
    .groups = "drop"
  )

stopifnot(
  nrow(weight_qc) == 324L,
  all(abs(weight_qc$total_weight - 1) < 1e-10)
)

ecdf_data <- weighted_variants %>%
  dplyr::group_by(group, all_stop_pext) %>%
  dplyr::summarise(
    weight = sum(variant_weight),
    n_variants = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::group_by(group) %>%
  dplyr::arrange(all_stop_pext, .by_group = TRUE) %>%
  dplyr::mutate(
    cumulative_weight = cumsum(weight),
    ecdf = cumulative_weight / sum(weight)
  ) %>%
  dplyr::ungroup()

ecdf_reconciliation <- weighted_variants %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    weighted_low_pext = sum(
      variant_weight[all_stop_pext < LOW_PEXT]
    ) / sum(variant_weight),
    total_weight = sum(variant_weight),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    genes %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        mean_gene_low_pext = mean(proportion_low_all_stop),
        .groups = "drop"
      ),
    by = "group"
  ) %>%
  dplyr::mutate(
    difference = weighted_low_pext - mean_gene_low_pext
  )

stopifnot(
  all(abs(ecdf_reconciliation$difference) < 1e-10),
  all(
    abs(
      ecdf_data %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(
          endpoint = max(ecdf),
          .groups = "drop"
        ) %>%
        dplyr::pull(endpoint) - 1
    ) < 1e-10
  )
)

cat("\nCHECK 9: EQUAL-GENE-WEIGHTED ECDF RECONCILIATION\n")

print(ecdf_reconciliation, width = Inf)

# ------------------------------------------------------------
# 10. Supplementary tables
# ------------------------------------------------------------

table_s30 <- all_genes %>%
  dplyr::select(
    gene,
    group,
    n_observed_stop_snvs,
    n_low_all_stop,
    proportion_low_all_stop,
    mean_all_stop,
    median_all_stop,
    n_low_hc_stop,
    proportion_low_hc_stop,
    mean_hc_stop,
    median_hc_stop,
    n_multiple_annotation_strata,
    pext_gene_evaluable
  ) %>%
  dplyr::arrange(group, gene)

table_paths <- c(
  S30 = file.path(
    TABLES, "Table_S30_gene_level_pext.csv"
  ),
  S31 = file.path(
    TABLES, "Table_S31_gene_level_pext_comparisons.csv"
  )
)

readr::write_csv(
  table_s30,
  table_paths[["S30"]]
)

readr::write_csv(
  comparisons,
  table_paths[["S31"]]
)

# ------------------------------------------------------------
# 11. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes = nrow(all_genes),
  n_evaluable_genes = nrow(genes),
  n_discordant_evaluable = sum(genes$group == "Discordant"),
  n_background_evaluable = sum(genes$group == "Background"),
  n_observed_stop_snvs = nrow(observed),
  n_primary_comparisons = nrow(primary_comparison),
  n_secondary_comparisons = sum(
    comparisons$analysis_role == "Secondary"
  ),
  n_sensitivity_comparisons = sum(
    comparisons$analysis_role == "Sensitivity"
  ),
  n_gene_weights_verified = nrow(weight_qc),
  all_stop_hc_low_classification_identical = all(
    observed$all_stop_low_pext ==
      observed$hc_stop_low_pext
  ),
  equal_gene_ecdf_reconciled = all(
    abs(ecdf_reconciliation$difference) < 1e-10
  ),
  pooled_variant_hypothesis_tests_performed = FALSE,
  opportunity_adjusted_tests_performed = FALSE,
  original_input_unchanged = identical(
    unname(tools::md5sum(INPUT)),
    input_md5
  ),
  supplementary_tables_written = all(
    file.exists(table_paths)
  )
)

validation_summary$gene_level_pext_comparison_complete <-
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_evaluable_genes == 324L &
  validation_summary$n_observed_stop_snvs == 2912L &
  validation_summary$n_primary_comparisons == 1L &
  validation_summary$n_gene_weights_verified == 324L &
  validation_summary$equal_gene_ecdf_reconciled &
  validation_summary$original_input_unchanged &
  validation_summary$supplementary_tables_written

stopifnot(
  isTRUE(
    validation_summary$gene_level_pext_comparison_complete
  )
)

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 12. Save QC and authoritative cache
# ------------------------------------------------------------

qc_outputs <- list(
  "10d_denominator_qc.csv" = denominator_qc,
  "10d_distribution_summary.csv" = distribution_summary,
  "10d_variant_count_inventory.csv" = variant_count_inventory,
  "10d_ecdf_reconciliation.csv" = ecdf_reconciliation,
  "10d_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(qc_outputs[[nm]], file.path(QC, nm))
}

result <- list(
  analytical_population =
    "2912 observed stop-gained SNVs across 324 genes",
  
  primary_endpoint =
    "Per-gene proportion of all-stop pext values below 0.2",
  
  input_provenance = tibble::tibble(
    path = INPUT,
    md5 = input_md5
  ),
  
  all_genes = all_genes,
  genes = genes,
  denominator_qc = denominator_qc,
  pooled_summary = pooled_summary,
  endpoint_spec = endpoint_spec,
  distribution_summary = distribution_summary,
  primary_comparison = primary_comparison,
  comparisons = comparisons,
  variant_count_inventory = variant_count_inventory,
  weighted_variants = weighted_variants,
  ecdf_data = ecdf_data,
  weight_qc = weight_qc,
  ecdf_reconciliation = ecdf_reconciliation,
  table_paths = table_paths,
  validation_summary = validation_summary
)

tmp <- tempfile(tmpdir = CACHE, fileext = ".rds")

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("GENE-LEVEL PEXT COMPARISONS COMPLETE\n")
cat("============================================\n")

cat("Representative genes: 360\n")
cat("Evaluable genes: 324\n")
cat("Discordant genes: 32\n")
cat("Background genes: 292\n")
cat("Observed stop-gained SNVs: 2912\n")

cat(
  "Primary gene-level Wilcoxon P:",
  primary_comparison$nominal_p,
  "\n"
)

cat(
  "Primary rank-biserial correlation:",
  primary_comparison$rank_biserial,
  "\n"
)

cat("Pooled variant-level hypothesis tests: FALSE\n")
cat("Opportunity-adjusted tests: FALSE\n")
cat("Original input unchanged: TRUE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
