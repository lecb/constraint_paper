
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09d: GENE-LEVEL NMD ESCAPE COMPARISONS
#
# Primary endpoint:
#   Proportion of observed stop-gained SNVs predicted
#   to escape exon-junction-dependent NMD.
#
# Primary definition:
#   Complete transcript, 50 nt threshold.
#
# Primary statistical unit: gene.
#
# Preserve all 360 representative genes.
# Compare the 324 NMD-evaluable genes.
#
# Pooled variant-level summaries are descriptive only.
# No opportunity adjustment, matching or simulations.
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

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")
TABLE_DIR <- file.path(BASE_DIR, "tables")

INPUT_PATH <- file.path(
  CACHE_DIR,
  "09_observed_nmd_escape.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "09_gene_level_nmd_comparisons.rds"
)

TABLE_S26_PATH <- file.path(
  TABLE_DIR,
  "Table_S26_gene_level_nmd_escape.csv"
)

TABLE_S27_PATH <- file.path(
  TABLE_DIR,
  "Table_S27_gene_level_nmd_comparisons.csv"
)

stopifnot(file.exists(INPUT_PATH))

input_md5 <- unname(
  tools::md5sum(INPUT_PATH)
)

for (path in c(QC_DIR, TABLE_DIR)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

nmd <- readRDS(INPUT_PATH)

stopifnot(
  isTRUE(
    nmd$validation_summary$
      observed_nmd_annotation_complete
  ),
  nmd$validation_summary$
    n_primary_predictions == 2912L,
  nmd$validation_summary$
    n_primary_unresolved == 0L,
  isTRUE(
    nmd$validation_summary$
      original_population_preserved
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUT VERIFIED\n")

# ------------------------------------------------------------
# 2. Recover frozen variant and gene populations
# ------------------------------------------------------------

variants <- nmd$variants
all_genes <- nmd$gene_summary

stopifnot(
  nrow(variants) == 2912L,
  nrow(all_genes) == 360L,
  !anyDuplicated(all_genes$gene),
  all(variants$coordinate_validated),
  !anyNA(variants$nmd_escape_50),
  sum(variants$group == "Discordant") == 709L,
  sum(variants$group == "Background") == 2203L,
  sum(all_genes$group == "Discordant") == 32L,
  sum(all_genes$group == "Background") == 328L
)

genes <- all_genes %>%
  dplyr::filter(observed_nmd_evaluable) %>%
  dplyr::arrange(gene)

genes_without_variants <- all_genes %>%
  dplyr::filter(
    n_observed_stop_gained == 0L
  )

stopifnot(
  nrow(genes) == 324L,
  nrow(genes_without_variants) == 36L,
  sum(genes$group == "Discordant") == 32L,
  sum(genes$group == "Background") == 292L,
  all(genes$n_nmd_evaluable > 0L),
  all(
    genes$n_nmd_evaluable ==
      genes$n_observed_stop_gained
  ),
  all(genes$n_unresolved == 0L),
  all(
    is.finite(genes$proportion_escape_50)
  ),
  all(
    genes$proportion_escape_50 >= 0 &
      genes$proportion_escape_50 <= 1
  ),
  all(
    is.na(
      genes_without_variants$
        proportion_escape_50
    )
  )
)

denominator_qc <- all_genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_representative_genes = dplyr::n(),
    n_evaluable_genes =
      sum(observed_nmd_evaluable),
    n_genes_without_variants =
      sum(n_observed_stop_gained == 0L),
    n_observed_variants =
      sum(n_observed_stop_gained),
    n_evaluable_variants =
      sum(n_nmd_evaluable),
    .groups = "drop"
  )

cat("\nCHECK 2: FROZEN ANALYTICAL POPULATION\n")

print(
  denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 3. Independently reconstruct gene-level proportions
#
# Recalculate from the observed variant-level annotations
# before accepting the saved gene summaries.
# ------------------------------------------------------------

reconstructed <- variants %>%
  dplyr::group_by(
    requested_gene,
    group
  ) %>%
  dplyr::summarise(
    reconstructed_n_variants = dplyr::n(),
    reconstructed_n_escape =
      sum(nmd_escape_50),
    reconstructed_n_susceptible =
      sum(!nmd_escape_50),
    reconstructed_proportion =
      mean(nmd_escape_50),
    .groups = "drop"
  )

gene_reconciliation <- genes %>%
  dplyr::select(
    gene,
    group,
    n_observed_stop_gained,
    n_predicted_escape_50,
    n_predicted_susceptible_50,
    proportion_escape_50
  ) %>%
  dplyr::left_join(
    reconstructed,
    by = c(
      "gene" = "requested_gene",
      "group" = "group"
    )
  ) %>%
  dplyr::mutate(
    count_matches =
      n_observed_stop_gained ==
      reconstructed_n_variants,
    escape_count_matches =
      n_predicted_escape_50 ==
      reconstructed_n_escape,
    susceptible_count_matches =
      n_predicted_susceptible_50 ==
      reconstructed_n_susceptible,
    proportion_matches =
      abs(
        proportion_escape_50 -
          reconstructed_proportion
      ) < 1e-12,
    all_fields_match =
      count_matches &
      escape_count_matches &
      susceptible_count_matches &
      proportion_matches
  )

stopifnot(
  nrow(reconstructed) == 324L,
  nrow(gene_reconciliation) == 324L,
  all(gene_reconciliation$all_fields_match)
)

cat("\nCHECK 3: GENE-LEVEL RECONCILIATION\n")

print(
  gene_reconciliation %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_count_matches =
        sum(count_matches),
      n_escape_count_matches =
        sum(escape_count_matches),
      n_susceptible_count_matches =
        sum(susceptible_count_matches),
      n_proportion_matches =
        sum(proportion_matches),
      n_complete_matches =
        sum(all_fields_match),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 4. Pooled variant-level descriptive summaries
#
# No Fisher test or other variant-level hypothesis test.
# ------------------------------------------------------------

pooled_summary <- variants %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_genes =
      dplyr::n_distinct(requested_gene),
    n_predicted_escape =
      sum(nmd_escape_50),
    n_predicted_susceptible =
      sum(!nmd_escape_50),
    proportion_escape =
      mean(nmd_escape_50),
    proportion_susceptible =
      mean(!nmd_escape_50),
    .groups = "drop"
  )

stopifnot(
  nrow(pooled_summary) == 2L,
  sum(pooled_summary$n_variants) == 2912L,
  sum(pooled_summary$n_predicted_escape) == 478L,
  sum(
    pooled_summary$n_predicted_susceptible
  ) == 2434L,
  pooled_summary$n_predicted_escape[
    pooled_summary$group == "Discordant"
  ] == 69L,
  pooled_summary$n_predicted_escape[
    pooled_summary$group == "Background"
  ] == 409L
)

pooled_d <- pooled_summary$proportion_escape[
  pooled_summary$group == "Discordant"
]

pooled_b <- pooled_summary$proportion_escape[
  pooled_summary$group == "Background"
]

pooled_contrast <- tibble::tibble(
  discordant_proportion = pooled_d,
  background_proportion = pooled_b,
  difference = pooled_d - pooled_b,
  difference_percentage_points =
    100 * (pooled_d - pooled_b),
  analysis_status = "Descriptive pooled comparison"
)

cat("\nCHECK 4: POOLED VARIANT-LEVEL SUMMARY\n")

print(
  pooled_summary,
  width = Inf
)

print(
  pooled_contrast,
  width = Inf
)

# ------------------------------------------------------------
# 5. Gene-level distribution summaries
#
# Each gene contributes equally.
# Explicitly quantify zero and one proportions.
# ------------------------------------------------------------

gene_distribution_summary <- genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_variants =
      sum(n_observed_stop_gained),
    median_variants_per_gene =
      stats::median(n_observed_stop_gained),
    mean_escape_proportion =
      mean(proportion_escape_50),
    sd_escape_proportion =
      stats::sd(proportion_escape_50),
    median_escape_proportion =
      stats::median(proportion_escape_50),
    q25_escape_proportion =
      as.numeric(
        stats::quantile(
          proportion_escape_50,
          0.25,
          type = 7
        )
      ),
    q75_escape_proportion =
      as.numeric(
        stats::quantile(
          proportion_escape_50,
          0.75,
          type = 7
        )
      ),
    n_zero_escape_genes =
      sum(proportion_escape_50 == 0),
    n_all_escape_genes =
      sum(proportion_escape_50 == 1),
    proportion_zero_escape_genes =
      mean(proportion_escape_50 == 0),
    proportion_all_escape_genes =
      mean(proportion_escape_50 == 1),
    n_genes_with_any_escape =
      sum(proportion_escape_50 > 0),
    .groups = "drop"
  )

cat("\nCHECK 5: GENE-LEVEL DISTRIBUTIONS\n")

print(
  gene_distribution_summary,
  width = Inf
)

# ------------------------------------------------------------
# 6. Primary gene-level statistical comparison
#
# Two-sided Wilcoxon rank-sum test.
#
# Use asymptotic inference with continuity correction
# because proportions may contain numerous ties.
#
# Rank-biserial correlation:
#   Positive = higher proportions in discordant genes.
#   Negative = lower proportions in discordant genes.
# ------------------------------------------------------------

d <- genes$proportion_escape_50[
  genes$group == "Discordant"
]

b <- genes$proportion_escape_50[
  genes$group == "Background"
]

stopifnot(
  length(d) == 32L,
  length(b) == 292L,
  all(is.finite(d)),
  all(is.finite(b)),
  length(unique(c(d, b))) > 1L
)

wilcox_result <- stats::wilcox.test(
  d,
  b,
  alternative = "two.sided",
  exact = FALSE,
  correct = TRUE,
  conf.int = FALSE
)

n_d <- length(d)
n_b <- length(b)

W <- unname(
  wilcox_result$statistic
)

# R's two-sample Wilcoxon statistic is equivalent
# to the Mann-Whitney U statistic for the first group.

probability_superiority <-
  W / (n_d * n_b)

rank_biserial <-
  2 * probability_superiority - 1

# Independent pairwise verification.
# Ties contribute one-half.

pairwise_differences <- outer(
  d,
  b,
  "-"
)

independent_probability <-
  mean(pairwise_differences > 0) +
  0.5 * mean(pairwise_differences == 0)

independent_rank_biserial <-
  2 * independent_probability - 1

stopifnot(
  abs(
    probability_superiority -
      independent_probability
  ) < 1e-12,
  abs(
    rank_biserial -
      independent_rank_biserial
  ) < 1e-12,
  rank_biserial >= -1,
  rank_biserial <= 1
)

primary_comparison <- tibble::tibble(
  endpoint = "proportion_escape_50",
  analytical_population =
    "Full observed NMD-evaluable population",
  n_discordant = n_d,
  n_background = n_b,
  n_discordant_variants = sum(
    genes$n_observed_stop_gained[
      genes$group == "Discordant"
    ]
  ),
  n_background_variants = sum(
    genes$n_observed_stop_gained[
      genes$group == "Background"
    ]
  ),
  discordant_median = stats::median(d),
  discordant_q25 = as.numeric(
    stats::quantile(d, 0.25, type = 7)
  ),
  discordant_q75 = as.numeric(
    stats::quantile(d, 0.75, type = 7)
  ),
  background_median = stats::median(b),
  background_q25 = as.numeric(
    stats::quantile(b, 0.25, type = 7)
  ),
  background_q75 = as.numeric(
    stats::quantile(b, 0.75, type = 7)
  ),
  median_difference =
    stats::median(d) - stats::median(b),
  discordant_mean = mean(d),
  background_mean = mean(b),
  mean_difference = mean(d) - mean(b),
  discordant_zero_fraction = mean(d == 0),
  background_zero_fraction = mean(b == 0),
  wilcoxon_W = W,
  probability_superiority =
    probability_superiority,
  rank_biserial_correlation =
    rank_biserial,
  p_value = wilcox_result$p.value,
  test = paste(
    "Two-sided Wilcoxon rank-sum;",
    "asymptotic with continuity correction"
  ),
  analysis_status =
    "Primary unadjusted gene-level comparison"
)

stopifnot(
  nrow(primary_comparison) == 1L,
  is.finite(primary_comparison$p_value),
  primary_comparison$p_value >= 0,
  primary_comparison$p_value <= 1
)

cat("\nCHECK 6: PRIMARY GENE-LEVEL COMPARISON\n")

print(
  primary_comparison,
  width = Inf
)

cat("\nFull Wilcoxon test output:\n")

print(wilcox_result)

# ------------------------------------------------------------
# 7. Descriptive sensitivity summaries
#
# No additional hypothesis tests.
# Compare the same frozen gene population under
# alternative annotation definitions.
# ------------------------------------------------------------

endpoint_spec <- tibble::tribble(
  ~endpoint, ~definition,
  "proportion_escape_50",
  "Complete transcript, 50 nt",
  "proportion_escape_55",
  "Complete transcript, 55 nt",
  "proportion_escape_coding_50",
  "Final coding junction, 50 nt",
  "proportion_escape_translation_50",
  "Final translation junction, 50 nt",
  "proportion_escape_stop_start_50",
  "First PTC nucleotide, 50 nt"
)

stopifnot(
  all(
    endpoint_spec$endpoint %in%
      names(genes)
  )
)

definition_sensitivity <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(endpoint_spec)),
    function(i) {
      
      nm <- endpoint_spec$endpoint[i]
      
      definition <- endpoint_spec$definition[i]
      
      x_d <- genes[[nm]][
        genes$group == "Discordant"
      ]
      
      x_b <- genes[[nm]][
        genes$group == "Background"
      ]
      
      stopifnot(
        length(x_d) == 32L,
        length(x_b) == 292L,
        all(is.finite(x_d)),
        all(is.finite(x_b)),
        all(x_d >= 0 & x_d <= 1),
        all(x_b >= 0 & x_b <= 1)
      )
      
      tibble::tibble(
        endpoint = nm,
        definition = definition,
        n_discordant = length(x_d),
        n_background = length(x_b),
        discordant_median =
          stats::median(x_d),
        background_median =
          stats::median(x_b),
        median_difference =
          stats::median(x_d) -
          stats::median(x_b),
        discordant_mean =
          mean(x_d),
        background_mean =
          mean(x_b),
        mean_difference =
          mean(x_d) - mean(x_b),
        n_changed_discordant_genes =
          sum(abs(x_d - d) > 1e-12),
        n_changed_background_genes =
          sum(abs(x_b - b) > 1e-12),
        analysis_status =
          "Descriptive definition sensitivity"
      )
    }
  )
)

stopifnot(
  nrow(definition_sensitivity) == 5L,
  all(
    definition_sensitivity$n_discordant == 32L
  ),
  all(
    definition_sensitivity$n_background == 292L
  )
)

cat("\nCHECK 7: GENE-LEVEL DEFINITION SENSITIVITY\n")

print(
  definition_sensitivity,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Variant-count inventory
#
# Establish denominators for later sensitivity analyses.
# Do not test restricted populations in this module.
# ------------------------------------------------------------

minimum_counts <- c(1L, 3L, 5L, 10L)

variant_count_inventory <- dplyr::bind_rows(
  lapply(
    minimum_counts,
    function(k) {
      
      genes %>%
        dplyr::filter(
          n_observed_stop_gained >= k
        ) %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(
          minimum_variants = k,
          n_genes = dplyr::n(),
          n_variants =
            sum(n_observed_stop_gained),
          .groups = "drop"
        )
    }
  )
)

cat("\nCHECK 8: VARIANT-COUNT SENSITIVITY INVENTORY\n")

print(
  variant_count_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Empirical cumulative distribution source data
#
# Prepare gene-weighted ECDF data for later plotting.
# No KS test or permutation test is performed.
# ------------------------------------------------------------

ecdf_grid <- sort(
  unique(
    c(
      0,
      1,
      genes$proportion_escape_50
    )
  )
)

ecdf_d <- stats::ecdf(d)
ecdf_b <- stats::ecdf(b)

ecdf_data <- tibble::tibble(
  proportion_escape = ecdf_grid,
  discordant_ecdf = ecdf_d(ecdf_grid),
  background_ecdf = ecdf_b(ecdf_grid)
)

stopifnot(
  all(diff(ecdf_data$discordant_ecdf) >= 0),
  all(diff(ecdf_data$background_ecdf) >= 0),
  tail(ecdf_data$discordant_ecdf, 1L) == 1,
  tail(ecdf_data$background_ecdf, 1L) == 1,
  abs(
    ecdf_data$discordant_ecdf[1L] -
      mean(d == 0)
  ) < 1e-12,
  abs(
    ecdf_data$background_ecdf[1L] -
      mean(b == 0)
  ) < 1e-12
)

# ------------------------------------------------------------
# 10. Supplementary Table S26
#
# Preserve all 360 genes and explicit denominators.
# Genes without observed SNVs retain missing proportions.
# ------------------------------------------------------------

table_s26 <- all_genes %>%
  dplyr::select(
    gene,
    group,
    transcript,
    archived_transcript_id,
    versioned_protein_id,
    chromosome,
    strand,
    protein_length_aa,
    cds_length,
    transcript_length,
    n_exons,
    n_coding_exons,
    n_wholly_3utr_exons,
    utr5_length,
    utr3_length,
    cds_start_tx,
    cds_end_tx,
    native_stop_end_tx,
    final_junction_tx,
    final_coding_junction_tx,
    final_translation_junction_tx,
    native_stop_has_downstream_junction,
    native_stop_to_final_junction,
    final_coding_exon_is_final_transcript_exon,
    n_observed_stop_gained,
    n_nmd_evaluable,
    n_predicted_escape_50,
    n_predicted_susceptible_50,
    n_unresolved,
    proportion_escape_50,
    n_evaluable_55,
    n_predicted_escape_55,
    proportion_escape_55,
    n_evaluable_coding_50,
    n_predicted_escape_coding_50,
    proportion_escape_coding_50,
    n_evaluable_translation_50,
    n_predicted_escape_translation_50,
    proportion_escape_translation_50,
    n_evaluable_stop_start_50,
    n_predicted_escape_stop_start_50,
    proportion_escape_stop_start_50,
    n_split_ptc_variants,
    observed_nmd_evaluable,
    observed_nmd_status
  ) %>%
  dplyr::arrange(group, gene)

stopifnot(
  nrow(table_s26) == 360L,
  !anyDuplicated(table_s26$gene),
  sum(table_s26$n_observed_stop_gained) ==
    2912L,
  sum(table_s26$n_nmd_evaluable) ==
    2912L,
  sum(table_s26$n_predicted_escape_50) ==
    478L,
  sum(
    table_s26$n_predicted_susceptible_50
  ) == 2434L,
  sum(table_s26$observed_nmd_evaluable) ==
    324L,
  sum(is.na(table_s26$proportion_escape_50)) ==
    36L
)

readr::write_csv(
  table_s26,
  TABLE_S26_PATH
)

# ------------------------------------------------------------
# 11. Supplementary Table S27
#
# One primary gene-level inferential comparison.
# ------------------------------------------------------------

readr::write_csv(
  primary_comparison,
  TABLE_S27_PATH
)

stopifnot(
  file.exists(TABLE_S26_PATH),
  file.exists(TABLE_S27_PATH),
  file.info(TABLE_S26_PATH)$size > 0,
  file.info(TABLE_S27_PATH)$size > 0
)

cat("\nCHECK 9: SUPPLEMENTARY TABLE VALIDATION\n")

print(
  tibble::tibble(
    table = c("Table S26", "Table S27"),
    n_rows = c(
      nrow(table_s26),
      nrow(primary_comparison)
    ),
    output_path = c(
      TABLE_S26_PATH,
      TABLE_S27_PATH
    )
  ),
  width = Inf
)

# ------------------------------------------------------------
# 12. Final validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes =
    nrow(all_genes),
  n_nmd_evaluable_genes =
    nrow(genes),
  n_discordant_evaluable_genes =
    length(d),
  n_background_evaluable_genes =
    length(b),
  n_genes_without_stop_gained =
    nrow(genes_without_variants),
  n_observed_variants =
    nrow(variants),
  n_gene_summaries_reconciled =
    sum(gene_reconciliation$all_fields_match),
  n_predicted_escape =
    sum(variants$nmd_escape_50),
  n_predicted_susceptible =
    sum(!variants$nmd_escape_50),
  n_unresolved_predictions =
    sum(is.na(variants$nmd_escape_50)),
  n_primary_statistical_comparisons =
    nrow(primary_comparison),
  n_descriptive_definition_comparisons =
    nrow(definition_sensitivity),
  rank_effect_independently_verified =
    abs(
      rank_biserial -
        independent_rank_biserial
    ) < 1e-12,
  n_table_s26_genes =
    nrow(table_s26),
  n_table_s27_comparisons =
    nrow(primary_comparison),
  pooled_variant_hypothesis_test_performed =
    FALSE,
  opportunity_adjustment_performed =
    FALSE,
  matched_comparisons_performed =
    FALSE,
  simulations_performed =
    FALSE,
  missing_proportions_recoded_as_zero =
    FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUT_PATH)),
      input_md5
    )
)

validation_summary$gene_level_nmd_comparison_complete <-
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_nmd_evaluable_genes == 324L &
  validation_summary$n_discordant_evaluable_genes == 32L &
  validation_summary$n_background_evaluable_genes == 292L &
  validation_summary$n_genes_without_stop_gained == 36L &
  validation_summary$n_observed_variants == 2912L &
  validation_summary$n_gene_summaries_reconciled == 324L &
  validation_summary$n_predicted_escape == 478L &
  validation_summary$n_predicted_susceptible == 2434L &
  validation_summary$n_unresolved_predictions == 0L &
  validation_summary$n_primary_statistical_comparisons == 1L &
  validation_summary$rank_effect_independently_verified &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      gene_level_nmd_comparison_complete
  )
)

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 13. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "09d_gene_denominator_qc.csv" =
    denominator_qc,
  "09d_gene_summary_reconciliation.csv" =
    gene_reconciliation,
  "09d_pooled_variant_summary.csv" =
    pooled_summary,
  "09d_pooled_variant_contrast.csv" =
    pooled_contrast,
  "09d_gene_distribution_summary.csv" =
    gene_distribution_summary,
  "09d_primary_gene_comparison.csv" =
    primary_comparison,
  "09d_definition_sensitivity.csv" =
    definition_sensitivity,
  "09d_variant_count_inventory.csv" =
    variant_count_inventory,
  "09d_gene_ecdf_data.csv" =
    ecdf_data,
  "09d_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 14. Save authoritative gene-level comparison cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "324 NMD-evaluable representative genes;",
    "32 discordant and 292 background;",
    "2912 observed stop-gained SNVs."
  ),
  primary_endpoint = "proportion_escape_50",
  primary_definition = nmd$primary_definition,
  statistical_unit = "Gene",
  interpretation = paste(
    "Unadjusted gene-level comparison.",
    "Pooled variant-level summaries are descriptive.",
    "Predicted escape is based on the classical",
    "exon-junction rule and is not experimental",
    "evidence of transcript stability.",
    "No adjustment for transcript-specific",
    "stop-SNV opportunities has been performed."
  ),
  input_provenance = tibble::tibble(
    input_file = INPUT_PATH,
    md5 = input_md5
  ),
  all_genes = all_genes,
  genes = genes,
  genes_without_variants =
    genes_without_variants,
  denominator_qc =
    denominator_qc,
  gene_reconciliation =
    gene_reconciliation,
  pooled_summary =
    pooled_summary,
  pooled_contrast =
    pooled_contrast,
  gene_distribution_summary =
    gene_distribution_summary,
  primary_comparison =
    primary_comparison,
  wilcox_result =
    wilcox_result,
  endpoint_spec =
    endpoint_spec,
  definition_sensitivity =
    definition_sensitivity,
  variant_count_inventory =
    variant_count_inventory,
  ecdf_data =
    ecdf_data,
  table_s26 =
    table_s26,
  table_paths = c(
    S26 = TABLE_S26_PATH,
    S27 = TABLE_S27_PATH
  ),
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  tmpdir = CACHE_DIR,
  fileext = ".rds"
)

saveRDS(
  result,
  temporary_cache
)

stopifnot(
  file.rename(
    temporary_cache,
    OUTPUT_PATH
  ),
  file.exists(OUTPUT_PATH),
  identical(
    unname(tools::md5sum(INPUT_PATH)),
    input_md5
  )
)

# ------------------------------------------------------------
# 15. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("GENE-LEVEL NMD COMPARISON COMPLETE\n")
cat("============================================\n")

cat("\nRepresentative genes: 360\n")
cat("NMD-evaluable genes: 324\n")
cat("Discordant genes: 32\n")
cat("Background genes: 292\n")
cat("Gene summaries reconciled: 324/324\n")
cat("Observed variants: 2912\n")
cat("Predicted escape variants: 478\n")
cat("Predicted susceptible variants: 2434\n")
cat("Unresolved predictions: 0\n")

cat(
  "\nDiscordant median escape proportion:",
  primary_comparison$discordant_median,
  "\n"
)

cat(
  "Background median escape proportion:",
  primary_comparison$background_median,
  "\n"
)

cat(
  "Median difference:",
  primary_comparison$median_difference,
  "\n"
)

cat(
  "Mean difference:",
  primary_comparison$mean_difference,
  "\n"
)

cat(
  "Rank-biserial correlation:",
  primary_comparison$rank_biserial_correlation,
  "\n"
)

cat(
  "Wilcoxon P-value:",
  primary_comparison$p_value,
  "\n"
)

cat("\nPooled variant-level hypothesis test: FALSE\n")
cat("Opportunity adjustment performed: FALSE\n")
cat("Matched comparisons performed: FALSE\n")
cat("Simulations performed: FALSE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

cat("\nSupplementary tables:\n")
cat(TABLE_S26_PATH, "\n")
cat(TABLE_S27_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
