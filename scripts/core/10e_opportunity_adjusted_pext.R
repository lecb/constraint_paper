
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10e: OPPORTUNITY-ADJUSTED PEXT ANALYSIS
#
# Equal-weight distinct stop-SNV opportunities sampled
# without replacement, conditional on observed gene counts.
#
# Primary: all-stop pext < 0.2.
# Sensitivity: HC-stop pext < 0.2.
#
# Fixed populations and frozen matched pairs.
# 10000 conditional hypergeometric simulations.
# No new matching or variant selection.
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
  annotation = file.path(
    CACHE, "10_reconciled_pext_annotations.rds"
  ),
  gene_comparisons = file.path(
    CACHE, "10_gene_level_pext_comparisons.rds"
  ),
  matched_membership = file.path(
    CACHE, "loeuf_matched_membership.rds"
  )
)

OUT <- file.path(
  CACHE, "10_opportunity_adjusted_pext.rds"
)

N_SIM <- 10000L
SEED <- 42L
LOW_PEXT <- 0.2

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

a <- readRDS(INPUTS[["annotation"]])
g <- readRDS(INPUTS[["gene_comparisons"]])
membership <- readRDS(INPUTS[["matched_membership"]])

stopifnot(
  isTRUE(
    a$validation_summary$pext_reconciliation_complete
  ),
  isTRUE(
    g$validation_summary$gene_level_pext_comparison_complete
  ),
  a$parameters$low_pext_threshold == LOW_PEXT,
  nrow(a$observed) == 2912L,
  nrow(a$opportunities) == 180577L,
  nrow(g$all_genes) == 360L,
  nrow(g$genes) == 324L,
  nrow(membership) == 102L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Construct gene-specific opportunity references
# ------------------------------------------------------------

make_reference <- function(definition, field) {
  
  observed <- a$observed
  opportunities <- a$opportunities
  
  usable <- opportunities[
    is.finite(opportunities[[field]]), ,
    drop = FALSE
  ]
  
  stopifnot(
    all(is.finite(observed[[field]])),
    !anyDuplicated(usable$annotation_key),
    !anyDuplicated(observed$annotation_key)
  )
  
  idx <- match(
    observed$annotation_key,
    usable$annotation_key
  )
  
  stopifnot(
    !anyNA(idx),
    identical(
      observed$gene,
      usable$gene[idx]
    ),
    identical(
      observed[[field]],
      usable[[field]][idx]
    )
  )
  
  opportunity_summary <- usable %>%
    dplyr::group_by(gene, group) %>%
    dplyr::summarise(
      N = dplyr::n(),
      K = sum(.data[[field]] < LOW_PEXT),
      expected_proportion = K / N,
      .groups = "drop"
    )
  
  observed_summary <- observed %>%
    dplyr::group_by(gene, group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      k = sum(.data[[field]] < LOW_PEXT),
      observed_proportion = k / n,
      .groups = "drop"
    )
  
  out <- g$all_genes %>%
    dplyr::select(gene, group) %>%
    dplyr::left_join(
      opportunity_summary,
      by = c("gene", "group")
    ) %>%
    dplyr::left_join(
      observed_summary,
      by = c("gene", "group")
    ) %>%
    dplyr::mutate(
      N = dplyr::coalesce(N, 0L),
      K = dplyr::coalesce(K, 0L),
      n = dplyr::coalesce(n, 0L),
      k = dplyr::coalesce(k, 0L),
      
      centred_proportion =
        observed_proportion - expected_proportion,
      
      reference_evaluable = N > 0L,
      observed_evaluable = n > 0L,
      analysis_evaluable = N > 0L & n > 0L,
      definition = definition
    ) %>%
    dplyr::arrange(gene)
  
  evaluable <- out[out$analysis_evaluable, ]
  
  stopifnot(
    nrow(out) == 360L,
    nrow(evaluable) == 324L,
    sum(out$n) == 2912L,
    sum(out$k) == 768L,
    sum(out$reference_evaluable) == 359L,
    all(evaluable$n <= evaluable$N),
    all(evaluable$K <= evaluable$N),
    all(evaluable$k <= evaluable$K),
    all(
      evaluable$n - evaluable$k <=
        evaluable$N - evaluable$K
    )
  )
  
  expected_observed_field <- if (
    definition == "All-stop"
  ) {
    "proportion_low_all_stop"
  } else {
    "proportion_low_hc_stop"
  }
  
  gi <- match(evaluable$gene, g$genes$gene)
  
  stopifnot(
    !anyNA(gi),
    isTRUE(all.equal(
      evaluable$observed_proportion,
      g$genes[[expected_observed_field]][gi],
      tolerance = 1e-12
    ))
  )
  
  out
}

references <- dplyr::bind_rows(
  make_reference("All-stop", "all_stop_pext"),
  make_reference("HC-stop", "hc_stop_pext")
)

reference_qc <- references %>%
  dplyr::group_by(definition, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_reference_evaluable = sum(reference_evaluable),
    n_observed_evaluable = sum(observed_evaluable),
    n_opportunities = sum(N),
    n_low_opportunities = sum(K),
    n_observed = sum(n),
    n_low_observed = sum(k),
    .groups = "drop"
  )

stopifnot(
  nrow(references) == 720L,
  sum(references$N[
    references$definition == "All-stop"
  ]) == 180393L,
  sum(references$N[
    references$definition == "HC-stop"
  ]) == 179905L
)

cat("\nCHECK 2: OPPORTUNITY REFERENCE INVENTORY\n")
print(reference_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Describe expected expression architecture
# ------------------------------------------------------------

architecture_summary <- references %>%
  dplyr::filter(reference_evaluable) %>%
  dplyr::group_by(definition, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    mean_expected = mean(expected_proportion),
    median_expected = median(expected_proportion),
    q25_expected = unname(
      quantile(expected_proportion, 0.25)
    ),
    q75_expected = unname(
      quantile(expected_proportion, 0.75)
    ),
    n_zero_expected = sum(expected_proportion == 0),
    n_one_expected = sum(expected_proportion == 1),
    .groups = "drop"
  )

observed_reference_summary <- references %>%
  dplyr::filter(analysis_evaluable) %>%
  dplyr::group_by(definition, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    mean_observed = mean(observed_proportion),
    mean_expected = mean(expected_proportion),
    mean_centred = mean(centred_proportion),
    
    median_observed = median(observed_proportion),
    median_expected = median(expected_proportion),
    median_centred = median(centred_proportion),
    
    n_positive_centred = sum(
      centred_proportion > 1e-12
    ),
    n_negative_centred = sum(
      centred_proportion < -1e-12
    ),
    n_zero_centred = sum(
      abs(centred_proportion) <= 1e-12
    ),
    
    .groups = "drop"
  )

cat("\nCHECK 3: THEORETICAL EXPRESSION ARCHITECTURE\n")
print(architecture_summary, n = Inf, width = Inf)

cat("\nCHECK 4: OBSERVED-GENE REFERENCE SUMMARY\n")
print(observed_reference_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Recover frozen matched pairs
#
# Identify designs using their verified pair counts,
# rather than assuming a particular design-label format.
# ------------------------------------------------------------

required_membership <- c(
  "design", "pair_id", "gene", "group"
)

stopifnot(
  all(required_membership %in% names(membership))
)

pair_inventory <- membership %>%
  dplyr::group_by(design, pair_id) %>%
  dplyr::summarise(
    n_members = dplyr::n(),
    n_discordant = sum(group == "Discordant"),
    n_background = sum(group == "Background"),
    .groups = "drop"
  )

stopifnot(
  nrow(pair_inventory) == 51L,
  all(pair_inventory$n_members == 2L),
  all(pair_inventory$n_discordant == 1L),
  all(pair_inventory$n_background == 1L)
)

design_inventory <- pair_inventory %>%
  dplyr::count(design, name = "n_pairs")

stopifnot(
  nrow(design_inventory) == 2L,
  setequal(design_inventory$n_pairs, c(31L, 20L))
)

design_A <- design_inventory$design[
  design_inventory$n_pairs == 31L
]

design_B <- design_inventory$design[
  design_inventory$n_pairs == 20L
]

make_pairs <- function(design_label) {
  
  m <- membership[
    membership$design == design_label, ,
    drop = FALSE
  ]
  
  d <- m[m$group == "Discordant", ] %>%
    dplyr::transmute(
      pair_id,
      discordant_gene = gene
    )
  
  b <- m[m$group == "Background", ] %>%
    dplyr::transmute(
      pair_id,
      background_gene = gene
    )
  
  pairs <- dplyr::inner_join(
    d, b, by = "pair_id"
  ) %>%
    dplyr::arrange(pair_id)
  
  stopifnot(
    nrow(pairs) * 2L == nrow(m),
    !anyDuplicated(pairs$discordant_gene),
    !anyDuplicated(pairs$background_gene),
    all(pairs$discordant_gene %in% g$genes$gene),
    all(pairs$background_gene %in% g$genes$gene)
  )
  
  pairs
}

pairs_A <- make_pairs(design_A)
pairs_B <- make_pairs(design_B)

cat("\nCHECK 5: FROZEN MATCHED DESIGNS\n")
print(design_inventory, width = Inf)

# ------------------------------------------------------------
# 4. Conditional simulation
#
# Identical observed sample size for every simulation.
# All subsets within a definition reuse the same draws.
# ------------------------------------------------------------

simulate_reference <- function(definition) {
  
  genes <- references %>%
    dplyr::filter(
      .data$definition == .env$definition,
      analysis_evaluable
    ) %>%
    dplyr::arrange(gene)
  
  RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  
  set.seed(SEED)
  
  simulated_counts <- vapply(
    seq_len(nrow(genes)),
    function(i) {
      
      stats::rhyper(
        nn = N_SIM,
        m = genes$K[i],
        n = genes$N[i] - genes$K[i],
        k = genes$n[i]
      )
    },
    numeric(N_SIM)
  )
  
  colnames(simulated_counts) <- genes$gene
  
  lower_bound <- pmax(
    0,
    genes$n - (genes$N - genes$K)
  )
  
  upper_bound <- pmin(genes$n, genes$K)
  
  stopifnot(
    identical(
      dim(simulated_counts),
      c(N_SIM, nrow(genes))
    ),
    all(
      sweep(
        simulated_counts, 2, lower_bound, "-"
      ) >= 0
    ),
    all(
      sweep(
        simulated_counts, 2, upper_bound, "-"
      ) <= 0
    )
  )
  
  # Exact hypergeometric mean and variance.
  
  expected_count <-
    genes$n * genes$expected_proportion
  
  expected_variance <- ifelse(
    genes$N > 1,
    genes$n *
      genes$expected_proportion *
      (1 - genes$expected_proportion) *
      (genes$N - genes$n) /
      (genes$N - 1),
    0
  )
  
  mc_mean <- colMeans(simulated_counts)
  
  mc_standard_error <- sqrt(
    expected_variance / N_SIM
  )
  
  mc_z <- rep(NA_real_, nrow(genes))
  
  stochastic <- mc_standard_error > 0
  
  mc_z[stochastic] <-
    (
      mc_mean[stochastic] -
        expected_count[stochastic]
    ) / mc_standard_error[stochastic]
  
  stopifnot(
    all(
      abs(
        mc_mean[!stochastic] -
          expected_count[!stochastic]
      ) < 1e-10
    )
  )
  
  simulation_qc <- tibble::tibble(
    definition = definition,
    gene = genes$gene,
    expected_count = expected_count,
    expected_variance = expected_variance,
    simulated_mean_count = mc_mean,
    simulated_variance = apply(
      simulated_counts, 2, stats::var
    ),
    mc_z = mc_z,
    degenerate_reference = !stochastic
  )
  
  simulated_proportions <- sweep(
    simulated_counts, 2, genes$n, "/"
  )
  
  simulated_centred <- sweep(
    simulated_proportions,
    2,
    genes$expected_proportion,
    "-"
  )
  
  list(
    genes = genes,
    counts = simulated_counts,
    centred = simulated_centred,
    qc = simulation_qc
  )
}

simulations <- list(
  "All-stop" = simulate_reference("All-stop"),
  "HC-stop" = simulate_reference("HC-stop")
)

simulation_qc <- dplyr::bind_rows(
  lapply(simulations, function(s) s$qc)
)

simulation_summary <- simulation_qc %>%
  dplyr::group_by(definition) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_simulations = N_SIM,
    n_gene_draws = dplyr::n() * N_SIM,
    n_degenerate_references =
      sum(degenerate_reference),
    maximum_absolute_mc_z =
      max(abs(mc_z), na.rm = TRUE),
    .groups = "drop"
  )

cat("\nCHECK 6: CONDITIONAL SIMULATION QC\n")
print(simulation_summary, width = Inf)

# ------------------------------------------------------------
# 5. Evaluate frozen analysis populations
# ------------------------------------------------------------

compare_design <- function(
    s, definition, design,
    d_genes, b_genes, paired = FALSE
) {
  
  gi <- s$genes
  
  di <- match(d_genes, gi$gene)
  bi <- match(b_genes, gi$gene)
  
  stopifnot(
    !anyNA(di),
    !anyNA(bi),
    length(di) > 0L,
    length(bi) > 0L,
    all(gi$group[di] == "Discordant"),
    all(gi$group[bi] == "Background")
  )
  
  if (paired) {
    stopifnot(length(di) == length(bi))
  }
  
  raw_contrast <-
    mean(gi$observed_proportion[di]) -
    mean(gi$observed_proportion[bi])
  
  expected_contrast <-
    mean(gi$expected_proportion[di]) -
    mean(gi$expected_proportion[bi])
  
  centred_contrast <-
    mean(gi$centred_proportion[di]) -
    mean(gi$centred_proportion[bi])
  
  stopifnot(
    abs(
      raw_contrast -
        expected_contrast -
        centred_contrast
    ) < 1e-12
  )
  
  null <- if (paired) {
    
    rowMeans(
      s$centred[, di, drop = FALSE] -
        s$centred[, bi, drop = FALSE]
    )
    
  } else {
    
    rowMeans(s$centred[, di, drop = FALSE]) -
      rowMeans(s$centred[, bi, drop = FALSE])
  }
  
  # Two-sided equal-tail Monte Carlo P-value.
  # Include a +1 correction in each tail.
  # Numerical tolerance protects equality comparisons.
  
  tolerance <- 1e-12
  
  p_lower <- (
    1 + sum(null <= centred_contrast + tolerance)
  ) / (N_SIM + 1)
  
  p_upper <- (
    1 + sum(null >= centred_contrast - tolerance)
  ) / (N_SIM + 1)
  
  empirical_p <- min(
    1,
    2 * min(p_lower, p_upper)
  )
  
  qs <- unname(
    quantile(null, c(0.025, 0.5, 0.975))
  )
  
  result <- tibble::tibble(
    definition = definition,
    design = design,
    paired = paired,
    n_discordant = length(di),
    n_background = length(bi),
    n_pairs = if (paired) length(di) else NA_integer_,
    
    n_discordant_variants = sum(gi$n[di]),
    n_background_variants = sum(gi$n[bi]),
    
    discordant_observed_mean =
      mean(gi$observed_proportion[di]),
    
    background_observed_mean =
      mean(gi$observed_proportion[bi]),
    
    discordant_expected_mean =
      mean(gi$expected_proportion[di]),
    
    background_expected_mean =
      mean(gi$expected_proportion[bi]),
    
    discordant_centred_mean =
      mean(gi$centred_proportion[di]),
    
    background_centred_mean =
      mean(gi$centred_proportion[bi]),
    
    observed_raw_contrast = raw_contrast,
    expected_opportunity_contrast = expected_contrast,
    observed_centred_contrast = centred_contrast,
    
    null_q025 = qs[1],
    null_median = qs[2],
    null_q975 = qs[3],
    null_mean = mean(null),
    
    empirical_p = empirical_p,
    
    degenerate_null_interval =
      abs(qs[3] - qs[1]) < tolerance,
    
    n_simulations = N_SIM
  )
  
  list(
    result = result,
    null = null,
    population = tibble::tibble(
      definition = definition,
      design = design,
      gene = c(d_genes, b_genes),
      group = c(
        rep("Discordant", length(d_genes)),
        rep("Background", length(b_genes))
      ),
      pair_id = if (paired) {
        rep(seq_along(d_genes), 2L)
      } else {
        rep(NA_integer_, length(d_genes) + length(b_genes))
      }
    )
  )
}

run_designs <- function(definition) {
  
  s <- simulations[[definition]]
  genes <- s$genes
  
  output <- lapply(
    c(1L, 3L, 5L, 10L),
    function(minimum) {
      
      selected <- genes[
        genes$n >= minimum, ,
        drop = FALSE
      ]
      
      compare_design(
        s = s,
        definition = definition,
        design = paste0(
          "Minimum_", minimum, "_variants"
        ),
        d_genes = selected$gene[
          selected$group == "Discordant"
        ],
        b_genes = selected$gene[
          selected$group == "Background"
        ]
      )
    }
  )
  
  output[[5L]] <- compare_design(
    s, definition, "Matched_A",
    pairs_A$discordant_gene,
    pairs_A$background_gene,
    paired = TRUE
  )
  
  output[[6L]] <- compare_design(
    s, definition, "Matched_B",
    pairs_B$discordant_gene,
    pairs_B$background_gene,
    paired = TRUE
  )
  
  output
}

analyses <- c(
  run_designs("All-stop"),
  run_designs("HC-stop")
)

comparison_results <- dplyr::bind_rows(
  lapply(analyses, function(z) z$result)
)

population_membership <- dplyr::bind_rows(
  lapply(analyses, function(z) z$population)
)

null_distributions <- dplyr::bind_rows(
  lapply(analyses, function(z) {
    
    tibble::tibble(
      definition = z$result$definition,
      design = z$result$design,
      simulation = seq_len(N_SIM),
      simulated_centred_contrast = z$null
    )
  })
)

stopifnot(
  nrow(comparison_results) == 12L,
  nrow(null_distributions) == 120000L,
  
  identical(
    comparison_results$n_discordant,
    rep(c(32L, 32L, 31L, 28L, 31L, 20L), 2L)
  ),
  
  identical(
    comparison_results$n_background,
    rep(c(292L, 225L, 173L, 71L, 31L, 20L), 2L)
  ),
  
  all(is.finite(comparison_results$empirical_p)),
  all(comparison_results$empirical_p > 0),
  all(comparison_results$empirical_p <= 1)
)

primary_comparison <- comparison_results %>%
  dplyr::filter(
    definition == "All-stop",
    design == "Minimum_1_variants"
  )

stopifnot(nrow(primary_comparison) == 1L)

cat("\nCHECK 7: PRIMARY OPPORTUNITY-ADJUSTED COMPARISON\n")
print(primary_comparison, width = Inf)

# ------------------------------------------------------------
# 6. Display contrasts in percentage points
# ------------------------------------------------------------

comparison_display <- comparison_results %>%
  dplyr::transmute(
    definition,
    design,
    n_discordant,
    n_background,
    
    raw_pp = 100 * observed_raw_contrast,
    expected_pp = 100 * expected_opportunity_contrast,
    centred_pp = 100 * observed_centred_contrast,
    
    null_lower_pp = 100 * null_q025,
    null_upper_pp = 100 * null_q975,
    
    empirical_p
  )

cat("\nCHECK 8: ALL OPPORTUNITY-ADJUSTED COMPARISONS\n")
print(comparison_display, n = Inf, width = Inf)

# ------------------------------------------------------------
# 7. Verify raw mean contrast against Module 10d
# ------------------------------------------------------------

previous_mean <- g$primary_comparison$mean_difference

raw_contrast_reconciled <- isTRUE(all.equal(
  primary_comparison$observed_raw_contrast,
  previous_mean,
  tolerance = 1e-12
))

stopifnot(raw_contrast_reconciled)

cat("\nCHECK 9: RAW CONTRAST RECONCILIATION\n")

print(
  tibble::tibble(
    module_10d_mean_difference = previous_mean,
    module_10e_raw_difference =
      primary_comparison$observed_raw_contrast,
    exact_reconciliation = raw_contrast_reconciled
  ),
  width = Inf
)

# ------------------------------------------------------------
# 8. Supplementary tables
#
# S32: 360 genes under each annotation definition.
# S33: 12 opportunity-adjusted comparisons.
# ------------------------------------------------------------

dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(QC, recursive = TRUE, showWarnings = FALSE)

table_paths <- c(
  S32 = file.path(
    TABLES, "Table_S32_pext_opportunity_reference.csv"
  ),
  S33 = file.path(
    TABLES, "Table_S33_pext_opportunity_comparisons.csv"
  )
)

readr::write_csv(references, table_paths[["S32"]])
readr::write_csv(comparison_results, table_paths[["S33"]])

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_reference_definitions = 2L,
  n_representative_genes = 360L,
  n_observed_evaluable_genes = 324L,
  n_observed_stop_snvs = 2912L,
  
  n_all_stop_usable_opportunities = 180393L,
  n_hc_stop_usable_opportunities = 179905L,
  
  n_observed_opportunity_matches_per_definition = 2912L,
  n_frozen_matched_pairs = 51L,
  
  n_comparisons = nrow(comparison_results),
  n_simulations_per_comparison = N_SIM,
  
  n_simulated_gene_draws = sum(
    simulation_summary$n_gene_draws
  ),
  
  n_null_distribution_rows = nrow(null_distributions),
  
  raw_contrast_reconciled = raw_contrast_reconciled,
  
  contrast_decomposition_verified = all(
    abs(
      comparison_results$observed_raw_contrast -
        comparison_results$expected_opportunity_contrast -
        comparison_results$observed_centred_contrast
    ) < 1e-12
  ),
  
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  
  supplementary_tables_written = all(
    file.exists(table_paths)
  ),
  
  new_matching_performed = FALSE,
  missing_expression_imputed = FALSE
)

validation_summary$opportunity_adjusted_pext_complete <-
  validation_summary$n_comparisons == 12L &
  validation_summary$n_null_distribution_rows == 120000L &
  validation_summary$raw_contrast_reconciled &
  validation_summary$contrast_decomposition_verified &
  validation_summary$original_inputs_unchanged &
  validation_summary$supplementary_tables_written

stopifnot(
  isTRUE(
    validation_summary$opportunity_adjusted_pext_complete
  )
)

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")
print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 10. Export QC and save analysis cache
# ------------------------------------------------------------

qc_outputs <- list(
  "10e_reference_qc.csv" = reference_qc,
  "10e_architecture_summary.csv" = architecture_summary,
  "10e_observed_reference_summary.csv" =
    observed_reference_summary,
  "10e_matched_design_inventory.csv" = design_inventory,
  "10e_simulation_qc.csv" = simulation_qc,
  "10e_simulation_summary.csv" = simulation_summary,
  "10e_comparison_display.csv" = comparison_display,
  "10e_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(qc_outputs[[nm]], file.path(QC, nm))
}

result <- list(
  analytical_population =
    "2912 observed stop-gained SNVs across 324 genes",
  
  primary_endpoint =
    "Opportunity-centred per-gene low-pext proportion",
  
  reference_definition = paste(
    "Equal-weight distinct theoretical stop-SNV",
    "opportunities sampled without replacement,",
    "conditional on each gene's observed variant count."
  ),
  
  interpretation = paste(
    "Exploratory nominal comparisons.",
    "Reference is not calibrated for mutation rates,",
    "sequencing coverage or complete LOFTEE ascertainment."
  ),
  
  parameters = list(
    n_simulations = N_SIM,
    seed = SEED,
    low_pext_threshold = LOW_PEXT
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  references = references,
  reference_qc = reference_qc,
  architecture_summary = architecture_summary,
  observed_reference_summary = observed_reference_summary,
  
  pair_membership = membership,
  pairs_A = pairs_A,
  pairs_B = pairs_B,
  design_inventory = design_inventory,
  population_membership = population_membership,
  
  simulation_qc = simulation_qc,
  simulation_summary = simulation_summary,
  
  simulated_counts = lapply(
    simulations, function(s) s$counts
  ),
  
  primary_comparison = primary_comparison,
  comparison_results = comparison_results,
  comparison_display = comparison_display,
  null_distributions = null_distributions,
  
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
cat("OPPORTUNITY-ADJUSTED PEXT ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("\nPrimary raw contrast:",
    100 * primary_comparison$observed_raw_contrast,
    "percentage points\n")

cat("Primary expected contrast:",
    100 * primary_comparison$expected_opportunity_contrast,
    "percentage points\n")

cat("Primary centred contrast:",
    100 * primary_comparison$observed_centred_contrast,
    "percentage points\n")

cat("Primary empirical P:",
    primary_comparison$empirical_p, "\n")

cat("Frozen matched pairs: 51\n")
cat("New matching performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
