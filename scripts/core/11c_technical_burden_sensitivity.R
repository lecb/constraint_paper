
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11c: TECHNICAL BURDEN SENSITIVITY
#
# Six frozen technical / annotation-confidence designs.
# Primary models: all 360 representative genes.
# Sensitivity models: common positive-synonymous subset.
# Frozen matched comparisons using full-population scores.
#
# No new variant retrieval, gene selection or matching.
# All hypothesis tests are nominal sensitivity comparisons.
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
  technical = file.path(
    CACHE, "11_validated_technical_annotations.rds"
  ),
  matched = file.path(
    CACHE, "loeuf_matched_membership.rds"
  )
)

OUT <- file.path(
  CACHE, "11_technical_burden_sensitivity.rds"
)

for (p in c(QC, TABLES)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

a <- readRDS(INPUTS[["technical"]])
membership <- readRDS(INPUTS[["matched"]])

stopifnot(
  isTRUE(
    a$validation_summary$technical_annotation_validation_complete
  ),
  nrow(a$gene_counts) == 2160L,
  nrow(a$gene_reference) == 360L,
  nrow(membership) == 102L
)

designs <- a$design_spec$design
counts <- a$gene_counts

stopifnot(
  length(designs) == 6L,
  !anyDuplicated(counts[c("design", "gene")]),
  all(counts$plof_retained >= 0),
  all(counts$syn_retained >= 0),
  all(counts$cds_length > 0)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Identify zero-synonymous genes
#
# Common positive-synonymous subset:
# genes with positive retained synonymous counts
# in every design.
# ------------------------------------------------------------

zero_syn <- counts %>%
  dplyr::filter(syn_retained == 0L) %>%
  dplyr::select(
    design, gene, group, transcript,
    loeuf, cds_length,
    plof_obs, syn_obs,
    plof_retained, syn_retained,
    plof_removed, syn_removed
  )

excluded_genes <- sort(unique(zero_syn$gene))

common_genes <- setdiff(
  a$gene_reference$gene,
  excluded_genes
)

stopifnot(
  length(excluded_genes) == 6L,
  length(common_genes) == 354L,
  all(zero_syn$group == "Background"),
  all(
    counts$syn_retained[
      counts$gene %in% common_genes
    ] > 0L
  )
)

cat("\nCHECK 2: ZERO-SYNONYMOUS GENES\n")

print(zero_syn, n = Inf, width = Inf)

cat("\nGenes excluded from common-subset models:\n")
print(excluded_genes)

# ------------------------------------------------------------
# 2. Fit the frozen Module 04 model
#
# Model fitted independently for each design.
# Preserve original constraint and selection variables.
# ------------------------------------------------------------

fit_design <- function(design_name, population_name) {
  
  z <- counts[
    counts$design == design_name, ,
    drop = FALSE
  ]
  
  if (population_name == "Common_positive_syn") {
    z <- z[z$gene %in% common_genes, , drop = FALSE]
  }
  
  z <- z %>% dplyr::arrange(gene)
  
  z <- z %>%
    dplyr::mutate(
      model_population = population_name,
      retained_log_plof = log1p(plof_retained),
      retained_log_syn = log1p(syn_retained),
      retained_plof_per_kb =
        plof_retained / (cds_length / 1000)
    )
  
  model <- stats::lm(
    retained_log_plof ~ retained_log_syn,
    data = z,
    na.action = stats::na.fail
  )
  
  stopifnot(
    stats::nobs(model) == nrow(z),
    model$rank == 2L
  )
  
  z$retained_fitted <- unname(stats::fitted(model))
  z$retained_residual <- unname(stats::residuals(model))
  z$retained_excess_score <- unname(stats::rstudent(model))
  z$retained_leverage <- unname(stats::hatvalues(model))
  z$retained_cooks_distance <- unname(stats::cooks.distance(model))
  
  stopifnot(
    all(is.finite(z$retained_residual)),
    all(is.finite(z$retained_excess_score)),
    all(is.finite(z$retained_leverage)),
    all(is.finite(z$retained_cooks_distance)),
    abs(sum(z$retained_residual)) < 1e-8
  )
  
  sm <- summary(model)
  
  model_qc <- tibble::tibble(
    design = design_name,
    model_population = population_name,
    n_genes = nrow(z),
    n_discordant = sum(z$group == "Discordant"),
    n_background = sum(z$group == "Background"),
    n_zero_syn = sum(z$syn_retained == 0L),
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
    model_qc = model_qc
  )
}

populations <- c(
  "Full_360",
  "Common_positive_syn"
)

fits <- list()

for (population_name in populations) {
  
  for (design_name in designs) {
    
    nm <- paste(
      population_name, design_name,
      sep = "|"
    )
    
    fits[[nm]] <- fit_design(
      design_name,
      population_name
    )
  }
}

gene_scores <- dplyr::bind_rows(
  lapply(fits, function(x) x$genes)
)

model_summary <- dplyr::bind_rows(
  lapply(fits, function(x) x$model_qc)
)

stopifnot(
  length(fits) == 12L,
  nrow(model_summary) == 12L,
  nrow(gene_scores) == 4284L,
  !anyDuplicated(
    gene_scores[c("model_population", "design", "gene")]
  ),
  all(model_summary$n_discordant == 32L),
  all(
    model_summary$n_genes[
      model_summary$model_population == "Full_360"
    ] == 360L
  ),
  all(
    model_summary$n_genes[
      model_summary$model_population == "Common_positive_syn"
    ] == 354L
  )
)

cat("\nCHECK 3: REFITTED BURDEN MODELS\n")

print(model_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Independently reproduce the Module 04 baseline
# ------------------------------------------------------------

baseline <- gene_scores %>%
  dplyr::filter(
    model_population == "Full_360",
    design == "Baseline"
  )

original <- a$gene_reference

idx <- match(baseline$gene, original$gene)

stopifnot(
  nrow(baseline) == 360L,
  !anyNA(idx),
  all(baseline$plof_retained == original$plof_obs[idx]),
  all(baseline$syn_retained == original$syn_obs[idx])
)

baseline_qc <- tibble::tibble(
  n_genes = nrow(baseline),
  
  maximum_absolute_raw_residual_difference = max(
    abs(
      baseline$retained_residual -
        original$plof_residual[idx]
    )
  ),
  
  maximum_absolute_studentised_difference = max(
    abs(
      baseline$retained_excess_score -
        original$plof_excess_score[idx]
    )
  )
)

baseline_qc$baseline_reproduced <-
  baseline_qc$maximum_absolute_raw_residual_difference < 1e-8 &
  baseline_qc$maximum_absolute_studentised_difference < 1e-8

cat("\nCHECK 4: MODULE 04 BASELINE RECONCILIATION\n")

print(baseline_qc, width = Inf)

stopifnot(isTRUE(baseline_qc$baseline_reproduced))

# ------------------------------------------------------------
# 4. Define burden endpoints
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
# 5. Unpaired gene-level comparisons
#
# Original gene membership is retained.
# These tests are descriptive / nominal sensitivity tests,
# not independent validation of discordant gene selection.
# ------------------------------------------------------------

compare_endpoint <- function(z, endpoint, field) {
  
  d <- z[[field]][z$group == "Discordant"]
  b <- z[[field]][z$group == "Background"]
  
  stopifnot(
    length(d) == 32L,
    length(b) %in% c(322L, 328L),
    all(is.finite(d)),
    all(is.finite(b))
  )
  
  # Handle a possible constant endpoint explicitly.
  
  constant_endpoint <-
    length(unique(c(d, b))) == 1L
  
  if (constant_endpoint) {
    
    U <- length(d) * length(b) / 2
    p <- 1
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
    
    U <- unname(test$statistic)
    p <- test$p.value
  }
  
  rank_biserial <- 2 * U / (length(d) * length(b)) - 1
  
  tibble::tibble(
    design = z$design[1],
    model_population = z$model_population[1],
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
    rank_biserial = rank_biserial,
    nominal_p = p,
    constant_endpoint = constant_endpoint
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
  nrow(comparisons) == 48L,
  all(is.finite(comparisons$nominal_p)),
  all(comparisons$nominal_p >= 0),
  all(comparisons$nominal_p <= 1),
  all(abs(comparisons$rank_biserial) <= 1)
)

cat("\nCHECK 5: FULL-POPULATION BURDEN COMPARISONS\n")

print(
  comparisons %>%
    dplyr::filter(model_population == "Full_360") %>%
    dplyr::select(
      design, endpoint,
      discordant_median, background_median,
      median_difference, rank_biserial, nominal_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Examine common positive-synonymous sensitivity
#
# Compare the same endpoint across both model populations.
# ------------------------------------------------------------

residual_comparisons <- comparisons %>%
  dplyr::filter(
    field %in% c(
      "retained_residual",
      "retained_excess_score"
    )
  )

cat("\nCHECK 6: ZERO-SYNONYMOUS MODEL SENSITIVITY\n")

print(
  residual_comparisons %>%
    dplyr::select(
      design, model_population, endpoint,
      discordant_median, background_median,
      median_difference, nominal_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Influence diagnostics for zero-synonymous genes
# ------------------------------------------------------------

influence_qc <- gene_scores %>%
  dplyr::filter(
    model_population == "Full_360",
    syn_retained == 0L
  ) %>%
  dplyr::select(
    design, gene, group,
    plof_retained, syn_retained,
    retained_fitted, retained_residual,
    retained_excess_score,
    retained_leverage,
    retained_cooks_distance
  ) %>%
  dplyr::arrange(
    design,
    dplyr::desc(retained_cooks_distance)
  )

cat("\nCHECK 7: ZERO-SYNONYMOUS GENE INFLUENCE\n")

print(influence_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Recover frozen matched pairs
# ------------------------------------------------------------

stopifnot(
  all(
    c("design", "pair_id", "gene", "group") %in%
      names(membership)
  )
)

matched_d <- membership %>%
  dplyr::filter(group == "Discordant") %>%
  dplyr::transmute(
    matched_design = design,
    pair_id,
    discordant_gene = gene
  )

matched_b <- membership %>%
  dplyr::filter(group == "Background") %>%
  dplyr::transmute(
    matched_design = design,
    pair_id,
    background_gene = gene
  )

pairs <- dplyr::inner_join(
  matched_d,
  matched_b,
  by = c("matched_design", "pair_id")
) %>%
  dplyr::arrange(matched_design, pair_id)

pair_inventory <- pairs %>%
  dplyr::count(matched_design, name = "n_pairs")

stopifnot(
  nrow(pairs) == 51L,
  !anyDuplicated(pairs[c("matched_design", "pair_id")]),
  pair_inventory$n_pairs[
    pair_inventory$matched_design == "A"
  ] == 31L,
  pair_inventory$n_pairs[
    pair_inventory$matched_design == "B"
  ] == 20L
)

# Record whether the zero-synonymous genes occur
# in either frozen matched design.

matched_zero_syn <- pairs %>%
  dplyr::filter(
    discordant_gene %in% excluded_genes |
      background_gene %in% excluded_genes
  )

cat("\nCHECK 8: FROZEN MATCHED POPULATIONS\n")

print(pair_inventory, width = Inf)

cat("\nPairs containing zero-synonymous genes:\n")
print(matched_zero_syn, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Matched burden comparisons
#
# Scores are calculated in the corresponding full
# 360-gene model, not refitted within each matched subset.
#
# Preserve all original pairs.
# ------------------------------------------------------------

matched_endpoint <- function(
    design_name, matched_name, endpoint, field
) {
  
  z <- gene_scores %>%
    dplyr::filter(
      model_population == "Full_360",
      design == design_name
    )
  
  m <- pairs[
    pairs$matched_design == matched_name, ,
    drop = FALSE
  ]
  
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
    
    statistic <- 0
    p <- 1
    sign_p <- 1
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      paired = TRUE,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
    
    statistic <- unname(test$statistic)
    p <- test$p.value
    
    sign_p <- stats::binom.test(
      sum(delta > 0),
      nonzero,
      p = 0.5
    )$p.value
  }
  
  result <- tibble::tibble(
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
    wilcoxon_V = statistic,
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
    result = result,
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
      
      matched_results[[nm]] <- matched_endpoint(
        design_name,
        matched_name,
        endpoint_spec$endpoint[i],
        endpoint_spec$field[i]
      )
    }
  }
}

matched_comparisons <- dplyr::bind_rows(
  lapply(matched_results, function(x) x$result)
)

matched_pair_data <- dplyr::bind_rows(
  lapply(matched_results, function(x) x$pair_data)
)

stopifnot(
  nrow(matched_comparisons) == 48L,
  nrow(matched_pair_data) == 1224L,
  all(is.finite(matched_comparisons$nominal_p)),
  all(
    matched_comparisons$n_positive +
      matched_comparisons$n_negative +
      matched_comparisons$n_tied ==
      matched_comparisons$n_pairs
  )
)

cat("\nCHECK 9: MATCHED RESIDUAL BURDEN COMPARISONS\n")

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
# 10. Compact primary sensitivity summary
# ------------------------------------------------------------

primary_display <- comparisons %>%
  dplyr::filter(
    field == "retained_residual"
  ) %>%
  dplyr::select(
    design,
    model_population,
    n_discordant,
    n_background,
    discordant_median,
    background_median,
    median_difference,
    rank_biserial,
    nominal_p
  )

cat("\nCHECK 10: SYNONYMOUS-ADJUSTED BURDEN SUMMARY\n")

print(primary_display, n = Inf, width = Inf)

# ------------------------------------------------------------
# 11. Supplementary tables
# ------------------------------------------------------------

table_s34 <- gene_scores %>%
  dplyr::select(
    gene, group, transcript,
    design, model_population,
    loeuf, cds_length,
    plof_obs, syn_obs,
    plof_retained, syn_retained,
    plof_removed, syn_removed,
    plof_AC_retained,
    retained_plof_per_kb,
    retained_fitted,
    retained_residual,
    retained_excess_score,
    retained_leverage,
    retained_cooks_distance
  )

table_paths <- c(
  S34 = file.path(
    TABLES,
    "Table_S34_technical_sensitivity_gene_scores.csv"
  ),
  S35 = file.path(
    TABLES,
    "Table_S35_technical_burden_comparisons.csv"
  ),
  S36 = file.path(
    TABLES,
    "Table_S36_matched_technical_burden_comparisons.csv"
  )
)

readr::write_csv(table_s34, table_paths[["S34"]])
readr::write_csv(comparisons, table_paths[["S35"]])
readr::write_csv(matched_comparisons, table_paths[["S36"]])

# ------------------------------------------------------------
# 12. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_sensitivity_designs = length(designs),
  n_full_population_genes = 360L,
  n_common_subset_genes = length(common_genes),
  n_zero_synonymous_genes = length(excluded_genes),
  n_models = nrow(model_summary),
  n_gene_model_records = nrow(gene_scores),
  n_unpaired_comparisons = nrow(comparisons),
  n_matched_comparisons = nrow(matched_comparisons),
  n_frozen_matched_pairs = nrow(pairs),
  
  baseline_model_reproduced =
    baseline_qc$baseline_reproduced,
  
  supplementary_tables_written =
    all(file.exists(table_paths)),
  
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUTS)),
      input_md5
    ),
  
  gene_membership_redefined = FALSE,
  new_matching_performed = FALSE,
  new_variant_retrieval_performed = FALSE
)

validation_summary$technical_burden_sensitivity_complete <-
  validation_summary$n_models == 12L &
  validation_summary$n_gene_model_records == 4284L &
  validation_summary$n_unpaired_comparisons == 48L &
  validation_summary$n_matched_comparisons == 48L &
  validation_summary$n_frozen_matched_pairs == 51L &
  validation_summary$baseline_model_reproduced &
  validation_summary$supplementary_tables_written &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$technical_burden_sensitivity_complete
  )
)

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 13. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "11c_zero_synonymous_genes.csv" = zero_syn,
  "11c_model_summary.csv" = model_summary,
  "11c_baseline_reconciliation.csv" = baseline_qc,
  "11c_zero_synonymous_influence.csv" = influence_qc,
  "11c_matched_pair_inventory.csv" = pair_inventory,
  "11c_matched_zero_synonymous_pairs.csv" = matched_zero_syn,
  "11c_primary_residual_summary.csv" = primary_display,
  "11c_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(qc_outputs[[nm]], file.path(QC, nm))
}

# ------------------------------------------------------------
# 14. Save authoritative analysis cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "360 frozen representative genes;",
    "354-gene common positive-synonymous sensitivity subset."
  ),
  
  model_definition = paste(
    "lm(log1p(retained pLoF) ~",
    "log1p(retained synonymous count))"
  ),
  
  interpretation = paste(
    "Technical and annotation-confidence sensitivity.",
    "Group membership is defined using original constraint",
    "metrics; results are not independent validation.",
    "Per-kb counts use original CDS length.",
    "All hypothesis tests are nominal."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  design_spec = a$design_spec,
  endpoint_spec = endpoint_spec,
  zero_synonymous_genes = zero_syn,
  excluded_common_subset_genes = excluded_genes,
  common_genes = common_genes,
  
  gene_scores = gene_scores,
  models = lapply(fits, function(x) x$model),
  model_summary = model_summary,
  baseline_qc = baseline_qc,
  influence_qc = influence_qc,
  
  comparisons = comparisons,
  residual_comparisons = residual_comparisons,
  primary_display = primary_display,
  
  pairs = pairs,
  pair_inventory = pair_inventory,
  matched_zero_synonymous_pairs = matched_zero_syn,
  matched_comparisons = matched_comparisons,
  matched_pair_data = matched_pair_data,
  
  retention_summary = a$retention_summary,
  gene_count_summary = a$gene_count_summary,
  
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
cat("TECHNICAL BURDEN SENSITIVITY COMPLETE\n")
cat("============================================\n")

cat("Sensitivity designs: 6\n")
cat("Full-population genes: 360\n")
cat("Common positive-synonymous subset: 354\n")
cat("Regression models fitted: 12\n")
cat("Module 04 baseline reproduced: TRUE\n")
cat("Unpaired endpoint comparisons: 48\n")
cat("Matched endpoint comparisons: 48\n")
cat("Frozen matched pairs: 51\n")
cat("New gene selection: FALSE\n")
cat("New matching: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
