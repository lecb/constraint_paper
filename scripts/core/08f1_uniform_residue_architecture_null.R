
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08f.1: UNIFORM-RESIDUE ARCHITECTURE-ADJUSTED NULL
#
# Primary population:
#   301 domain-evaluable genes
#   31 Discordant / 270 Background
#   2780 validated stop-gained SNVs
#
# Primary endpoint:
#   Gene-level median consolidated boundary distance
#
# Secondary exploratory endpoints:
#   Proportion within annotated domains
#   Proportion after last annotated domain
#   Median downstream domain coverage fraction
#
# Null model:
#   Uniform sampling of amino acid positions within
#   each representative protein, with replacement.
#
# Preserve:
#   Protein length
#   Domain architecture
#   Observed variant count per gene
#   Gene group membership
#
# Centre each gene-level statistic using its
# protein-specific uniform-residue reference.
#
# Compare observed between-group differences against
# 10000 simulated differences.
#
# This is an architecture-adjusted reference model,
# NOT a mutation-rate-adjusted stop-gained SNV model.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and parameters
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")
TABLE_DIR <- file.path(BASE_DIR, "tables")

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

OBSERVED_PATH <- file.path(
  CACHE_DIR,
  "08_observed_variant_domain_context.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_uniform_residue_architecture_null.rds"
)

N_SIM <- 10000L
RANDOM_SEED <- 42L

input_paths <- c(
  ARCHITECTURE_PATH,
  OBSERVED_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  TABLE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative inputs
# ------------------------------------------------------------

architecture <- readRDS(
  ARCHITECTURE_PATH
)

observed <- readRDS(
  OBSERVED_PATH
)

stopifnot(
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  
  isTRUE(
    observed$validation_summary$
      observed_variant_domain_annotation_complete
  )
)

all_genes <- observed$gene_summary

genes <- all_genes %>%
  dplyr::filter(
    observed_domain_evaluable
  ) %>%
  dplyr::arrange(gene)

variants <- observed$evaluable_variants

residue_reference <- architecture$residue_architecture

stopifnot(
  nrow(all_genes) == 360L,
  
  nrow(genes) == 301L,
  
  nrow(variants) == 2780L,
  
  sum(
    genes$group == "Discordant"
  ) == 31L,
  
  sum(
    genes$group == "Background"
  ) == 270L,
  
  sum(
    genes$n_domain_evaluable_variants
  ) == 2780L,
  
  all(
    genes$has_domain_annotation
  ),
  
  all(
    genes$n_domain_evaluable_variants >= 1L
  ),
  
  !anyDuplicated(genes$gene),
  
  all(
    genes$gene %in%
      names(residue_reference)
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Define endpoints before hypothesis testing
# ------------------------------------------------------------

endpoint_spec <- tibble::tibble(
  
  endpoint = c(
    "boundary_distance",
    "domain_overlap",
    "after_last_domain",
    "downstream_coverage"
  ),
  
  label = c(
    "Median consolidated boundary distance",
    "Proportion within annotated domains",
    "Proportion after last annotated domain",
    "Median downstream domain coverage fraction"
  ),
  
  observed_column = c(
    "median_boundary_distance_aa",
    "proportion_within_domain",
    "proportion_after_last_domain",
    "median_downstream_domain_fraction"
  ),
  
  residue_column = c(
    "distance_consolidated_boundary_aa",
    "within_annotated_domain",
    "after_last_domain",
    "fraction_domain_coverage_downstream"
  ),
  
  summary_type = c(
    "median",
    "mean",
    "mean",
    "median"
  ),
  
  units = c(
    "amino acids",
    "fraction",
    "fraction",
    "fraction"
  ),
  
  analysis_status = c(
    "Primary",
    "Secondary exploratory",
    "Secondary exploratory",
    "Secondary exploratory"
  )
)

N_ENDPOINTS <- nrow(endpoint_spec)

stopifnot(
  all(
    endpoint_spec$observed_column %in%
      names(genes)
  ),
  
  all(
    endpoint_spec$residue_column %in%
      names(residue_reference[[genes$gene[1L]]])
  )
)

# ------------------------------------------------------------
# 4. Calculate protein-specific reference statistics
#
# For distance and downstream coverage:
#   Median across every amino acid position.
#
# For overlap and terminal position:
#   Mean across every amino acid position.
#
# These are deterministic population summaries.
# The finite-sample simulation accounts for
# the sampling properties of observed statistics.
# ------------------------------------------------------------

calculate_summary <- function(x, summary_type) {
  
  stopifnot(
    length(x) > 0L,
    !anyNA(x)
  )
  
  if (summary_type == "median") {
    return(stats::median(x))
  }
  
  if (summary_type == "mean") {
    return(mean(x))
  }
  
  stop(
    "Unknown summary type: ",
    summary_type
  )
}

reference_matrix <- matrix(
  
  NA_real_,
  
  nrow = nrow(genes),
  
  ncol = N_ENDPOINTS,
  
  dimnames = list(
    genes$gene,
    endpoint_spec$endpoint
  )
)

observed_matrix <- reference_matrix

for (i in seq_len(nrow(genes))) {
  
  g <- genes$gene[[i]]
  
  r <- residue_reference[[g]]
  
  stopifnot(
    
    nrow(r) ==
      genes$protein_length_aa[[i]],
    
    identical(
      r$aa_position,
      seq_len(nrow(r))
    )
  )
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    reference_matrix[i, j] <-
      
      calculate_summary(
        
        r[[endpoint_spec$residue_column[[j]]]],
        
        endpoint_spec$summary_type[[j]]
      )
    
    observed_matrix[i, j] <-
      
      genes[[
        endpoint_spec$observed_column[[j]]
      ]][[i]]
  }
}

stopifnot(
  all(is.finite(reference_matrix)),
  all(is.finite(observed_matrix))
)

# ------------------------------------------------------------
# 5. Independently validate reference statistics
# ------------------------------------------------------------

reference_qc <- genes %>%
  
  dplyr::select(
    gene,
    group,
    protein_length_aa,
    n_domain_evaluable_variants,
    domain_coverage_fraction,
    terminal_uncovered_fraction,
    uniform_residue_median_boundary_distance
  ) %>%
  
  dplyr::mutate(
    
    reference_boundary_distance =
      reference_matrix[, "boundary_distance"],
    
    reference_domain_overlap =
      reference_matrix[, "domain_overlap"],
    
    reference_after_last =
      reference_matrix[, "after_last_domain"],
    
    reference_downstream_coverage =
      reference_matrix[, "downstream_coverage"],
    
    boundary_reference_matches =
      
      abs(
        
        reference_boundary_distance -
          
          uniform_residue_median_boundary_distance
        
      ) < 1e-12,
    
    overlap_reference_matches =
      
      abs(
        
        reference_domain_overlap -
          
          domain_coverage_fraction
        
      ) < 1e-12,
    
    terminal_reference_matches =
      
      abs(
        
        reference_after_last -
          
          terminal_uncovered_fraction
        
      ) < 1e-12
  )

stopifnot(
  
  all(
    reference_qc$boundary_reference_matches
  ),
  
  all(
    reference_qc$overlap_reference_matches
  ),
  
  all(
    reference_qc$terminal_reference_matches
  ),
  
  all(
    
    reference_matrix[, "downstream_coverage"] >= 0 &
      
      reference_matrix[, "downstream_coverage"] <= 1
  )
)

cat("\nCHECK 2: PROTEIN-SPECIFIC REFERENCES\n")

print(
  
  reference_qc %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_boundary_reference_matches =
        sum(boundary_reference_matches),
      
      n_overlap_reference_matches =
        sum(overlap_reference_matches),
      
      n_terminal_reference_matches =
        sum(terminal_reference_matches),
      
      median_reference_boundary_distance =
        stats::median(reference_boundary_distance),
      
      median_reference_domain_overlap =
        stats::median(reference_domain_overlap),
      
      median_reference_after_last =
        stats::median(reference_after_last),
      
      median_reference_downstream_coverage =
        stats::median(reference_downstream_coverage),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 6. Reconcile observed gene-level statistics
#
# Independently recompute observed endpoint values
# directly from the residue reference and the
# observed amino acid positions.
# ------------------------------------------------------------

variants_by_gene <- split(
  variants,
  variants$gene
)

observed_reconciliation <- lapply(
  
  seq_len(nrow(genes)),
  
  function(i) {
    
    g <- genes$gene[[i]]
    
    v <- variants_by_gene[[g]]
    
    r <- residue_reference[[g]]
    
    stopifnot(
      
      nrow(v) ==
        genes$n_domain_evaluable_variants[[i]],
      
      all(v$aa_position >= 1L),
      
      all(
        v$aa_position <= nrow(r)
      )
    )
    
    recalculated <- vapply(
      
      seq_len(N_ENDPOINTS),
      
      function(j) {
        
        calculate_summary(
          
          r[[
            endpoint_spec$residue_column[[j]]
          ]][v$aa_position],
          
          endpoint_spec$summary_type[[j]]
        )
      },
      
      numeric(1)
    )
    
    tibble::tibble(
      
      gene = g,
      
      group = genes$group[[i]],
      
      endpoint = endpoint_spec$endpoint,
      
      observed_value =
        as.numeric(observed_matrix[i, ]),
      
      recalculated_value =
        recalculated,
      
      values_match =
        
        abs(
          
          as.numeric(observed_matrix[i, ]) -
            
            recalculated
          
        ) < 1e-12
    )
  }
) %>%
  dplyr::bind_rows()

stopifnot(
  
  nrow(observed_reconciliation) ==
    301L * N_ENDPOINTS,
  
  all(
    observed_reconciliation$values_match
  )
)

cat("\nCHECK 3: OBSERVED ENDPOINT RECONCILIATION\n")

print(
  
  observed_reconciliation %>%
    
    dplyr::group_by(
      group,
      endpoint
    ) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_matching =
        sum(values_match),
      
      .groups = "drop"
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Calculate observed architecture-centred statistics
# ------------------------------------------------------------

observed_centred <- observed_matrix -
  reference_matrix

discordant_index <- which(
  genes$group == "Discordant"
)

background_index <- which(
  genes$group == "Background"
)

median_group_contrast <- function(x) {
  
  stats::median(
    x[discordant_index]
  ) -
    
    stats::median(
      x[background_index]
    )
}

observed_raw_contrast <- apply(
  
  observed_matrix,
  
  2,
  
  median_group_contrast
)

observed_centred_contrast <- apply(
  
  observed_centred,
  
  2,
  
  median_group_contrast
)

# ------------------------------------------------------------
# 8. Validate sampling/statistic helper functions
# ------------------------------------------------------------

summarise_draws <- function(
    values,
    sampled_positions,
    summary_type
) {
  
  sampled_values <- matrix(
    
    values[as.vector(sampled_positions)],
    
    nrow = nrow(sampled_positions),
    
    ncol = ncol(sampled_positions)
  )
  
  if (summary_type == "mean") {
    
    return(
      colMeans(sampled_values)
    )
  }
  
  if (summary_type == "median") {
    
    return(
      
      apply(
        
        sampled_values,
        
        2,
        
        stats::median
      )
    )
  }
  
  stop("Unknown summary type.")
}

# Deterministic toy example:
#
# Positions:
#   replicate 1: 1, 2, 3
#   replicate 2: 2, 3, 4
#
# Values:
#   0, 2, 4, 6
#
# Expected medians and means: 2, 4

test_positions <- matrix(
  
  c(
    1L, 2L, 3L,
    2L, 3L, 4L
  ),
  
  nrow = 3L
)

stopifnot(
  
  identical(
    
    as.numeric(
      
      summarise_draws(
        
        c(0, 2, 4, 6),
        
        test_positions,
        
        "median"
      )
    ),
    
    c(2, 4)
  ),
  
  identical(
    
    as.numeric(
      
      summarise_draws(
        
        c(0, 2, 4, 6),
        
        test_positions,
        
        "mean"
      )
    ),
    
    c(2, 4)
  )
)

# Explicit single-variant gene test.

test_single <- matrix(
  
  c(1L, 2L, 4L),
  
  nrow = 1L
)

stopifnot(
  
  identical(
    
    as.numeric(
      
      summarise_draws(
        
        c(0, 2, 4, 6),
        
        test_single,
        
        "median"
      )
    ),
    
    c(0, 2, 6)
  )
)

# Binary proportion test.

stopifnot(
  
  isTRUE(
    
    all.equal(
      
      summarise_draws(
        
        c(TRUE, FALSE, TRUE, FALSE),
        
        test_positions,
        
        "mean"
      ),
      
      c(2 / 3, 1 / 3)
    )
  )
)

cat("\nCHECK 4: SIMULATION HELPER UNIT TESTS\n")

cat("Median calculation: PASS\n")
cat("Mean calculation: PASS\n")
cat("Single-variant genes: PASS\n")
cat("Binary proportions: PASS\n")

# ------------------------------------------------------------
# 9. Simulate the uniform-residue reference
#
# Generate one set of sampled positions per gene
# and replicate.
#
# Reuse those positions across all four endpoints
# to preserve dependence between domain metrics.
#
# Sampling is with replacement.
#
# Each simulation has exactly the observed number
# of variants for each gene.
# ------------------------------------------------------------

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(RANDOM_SEED)

simulation_matrices <- setNames(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      matrix(
        
        NA_real_,
        
        nrow = nrow(genes),
        
        ncol = N_SIM,
        
        dimnames = list(
          genes$gene,
          NULL
        )
      )
    }
  ),
  
  endpoint_spec$endpoint
)

simulation_manifest <- vector(
  "list",
  nrow(genes)
)

for (i in seq_len(nrow(genes))) {
  
  g <- genes$gene[[i]]
  
  n_variants <-
    genes$n_domain_evaluable_variants[[i]]
  
  protein_length <-
    genes$protein_length_aa[[i]]
  
  r <- residue_reference[[g]]
  
  sampled_positions <- matrix(
    
    sample.int(
      
      n = protein_length,
      
      size = n_variants * N_SIM,
      
      replace = TRUE
    ),
    
    nrow = n_variants,
    
    ncol = N_SIM
  )
  
  stopifnot(
    
    nrow(sampled_positions) == n_variants,
    
    ncol(sampled_positions) == N_SIM,
    
    all(sampled_positions >= 1L),
    
    all(
      sampled_positions <= protein_length
    )
  )
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    endpoint_name <-
      endpoint_spec$endpoint[[j]]
    
    simulation_matrices[[endpoint_name]][i, ] <-
      
      summarise_draws(
        
        values = r[[
          endpoint_spec$residue_column[[j]]
        ]],
        
        sampled_positions =
          sampled_positions,
        
        summary_type =
          endpoint_spec$summary_type[[j]]
      )
  }
  
  simulation_manifest[[i]] <- tibble::tibble(
    
    gene = g,
    
    group = genes$group[[i]],
    
    protein_length_aa =
      protein_length,
    
    observed_variant_count =
      n_variants,
    
    simulated_variants_per_replicate =
      nrow(sampled_positions),
    
    n_replicates =
      ncol(sampled_positions),
    
    n_total_sampled_positions =
      length(sampled_positions)
  )
  
  if (
    
    i %% 25L == 0L ||
    
    i == nrow(genes)
    
  ) {
    
    cat(
      
      "[SIMULATION]",
      
      i,
      
      "/",
      
      nrow(genes),
      
      "|",
      
      g,
      
      "\n"
    )
  }
}

simulation_manifest <- dplyr::bind_rows(
  simulation_manifest
)

stopifnot(
  
  nrow(simulation_manifest) == 301L,
  
  all(
    
    simulation_manifest$observed_variant_count ==
      
      simulation_manifest$
      simulated_variants_per_replicate
  ),
  
  all(
    simulation_manifest$n_replicates == N_SIM
  ),
  
  sum(
    simulation_manifest$n_total_sampled_positions
  ) == 2780L * N_SIM,
  
  all(
    
    vapply(
      
      simulation_matrices,
      
      function(x) {
        
        identical(
          
          dim(x),
          
          c(
            301L,
            N_SIM
          )
        ) && all(is.finite(x))
      },
      
      logical(1)
    )
  )
)

for (nm in c(
  
  "domain_overlap",
  
  "after_last_domain",
  
  "downstream_coverage"
)) {
  
  stopifnot(
    
    all(
      simulation_matrices[[nm]] >= 0
    ),
    
    all(
      simulation_matrices[[nm]] <= 1
    )
  )
}

stopifnot(
  
  all(
    simulation_matrices$boundary_distance >= 0
  )
)

cat("\nCHECK 5: SIMULATION COMPLETENESS\n")

print(
  
  simulation_manifest %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_observed_variants =
        sum(observed_variant_count),
      
      n_sampled_positions =
        sum(n_total_sampled_positions),
      
      minimum_replicates =
        min(n_replicates),
      
      maximum_replicates =
        max(n_replicates),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Construct group-level null distributions
#
# For each simulated replicate:
#
#   1. Centre each simulated gene-level statistic
#      using its protein-specific reference.
#
#   2. Calculate the median centred value in each
#      gene group.
#
#   3. Subtract Background from Discordant.
#
# Preserve raw between-group contrasts as a
# descriptive secondary null representation.
# ------------------------------------------------------------

null_distributions <- vector(
  "list",
  N_ENDPOINTS
)

names(null_distributions) <-
  endpoint_spec$endpoint

for (j in seq_len(N_ENDPOINTS)) {
  
  nm <- endpoint_spec$endpoint[[j]]
  
  sim <- simulation_matrices[[nm]]
  
  centred_sim <- sweep(
    
    sim,
    
    MARGIN = 1,
    
    STATS = reference_matrix[, j],
    
    FUN = "-"
  )
  
  raw_discordant <- apply(
    
    sim[discordant_index, , drop = FALSE],
    
    2,
    
    stats::median
  )
  
  raw_background <- apply(
    
    sim[background_index, , drop = FALSE],
    
    2,
    
    stats::median
  )
  
  centred_discordant <- apply(
    
    centred_sim[
      discordant_index,
      ,
      drop = FALSE
    ],
    
    2,
    
    stats::median
  )
  
  centred_background <- apply(
    
    centred_sim[
      background_index,
      ,
      drop = FALSE
    ],
    
    2,
    
    stats::median
  )
  
  null_distributions[[nm]] <- tibble::tibble(
    
    replicate =
      seq_len(N_SIM),
    
    endpoint = nm,
    
    raw_discordant_median =
      raw_discordant,
    
    raw_background_median =
      raw_background,
    
    raw_contrast =
      raw_discordant - raw_background,
    
    centred_discordant_median =
      centred_discordant,
    
    centred_background_median =
      centred_background,
    
    centred_contrast =
      
      centred_discordant -
      centred_background
  )
}

null_distributions <- dplyr::bind_rows(
  null_distributions
)

stopifnot(
  
  nrow(null_distributions) ==
    N_SIM * N_ENDPOINTS,
  
  all(
    is.finite(
      null_distributions$centred_contrast
    )
  )
)

# ------------------------------------------------------------
# 11. Empirical Monte Carlo P-values
#
# Use a two-sided equal-tail test.
#
# Do not assume that the null is symmetric or
# centred exactly at zero.
#
# Apply the +1 correction to avoid zero P-values.
#
# Primary endpoint:
#   Report nominal empirical P-value.
#
# Three secondary exploratory endpoints:
#   BH correction within the secondary family.
# ------------------------------------------------------------

empirical_p <- function(
    observed_value,
    null_values
) {
  
  stopifnot(
    is.finite(observed_value),
    all(is.finite(null_values))
  )
  
  B <- length(null_values)
  
  p_lower <- (
    
    1 + sum(
      null_values <= observed_value
    )
    
  ) / (B + 1)
  
  p_upper <- (
    
    1 + sum(
      null_values >= observed_value
    )
    
  ) / (B + 1)
  
  p_two_sided <- min(
    
    1,
    
    2 * min(
      p_lower,
      p_upper
    )
  )
  
  c(
    
    p_lower = p_lower,
    
    p_upper = p_upper,
    
    p_two_sided = p_two_sided
  )
}

# Validate the empirical P-value calculation.

p_test <- empirical_p(
  
  observed_value = 10,
  
  null_values = 1:9
)

stopifnot(
  
  isTRUE(
    
    all.equal(
      
      unname(p_test["p_two_sided"]),
      
      0.2
    )
  )
)

# ------------------------------------------------------------
# 12. Construct definitive group comparisons
# ------------------------------------------------------------

comparison_results <- lapply(
  
  seq_len(N_ENDPOINTS),
  
  function(j) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    null <- null_distributions %>%
      
      dplyr::filter(
        endpoint == nm
      )
    
    stopifnot(
      nrow(null) == N_SIM
    )
    
    observed_t <-
      observed_centred_contrast[[nm]]
    
    p <- empirical_p(
      
      observed_value =
        observed_t,
      
      null_values =
        null$centred_contrast
    )
    
    null_quantiles <- stats::quantile(
      
      null$centred_contrast,
      
      probs = c(
        0.025,
        0.5,
        0.975
      ),
      
      type = 7,
      
      names = FALSE
    )
    
    raw_null_quantiles <- stats::quantile(
      
      null$raw_contrast,
      
      probs = c(
        0.025,
        0.5,
        0.975
      ),
      
      type = 7,
      
      names = FALSE
    )
    
    tibble::tibble(
      
      endpoint = nm,
      
      label =
        endpoint_spec$label[[j]],
      
      analysis_status =
        endpoint_spec$analysis_status[[j]],
      
      units =
        endpoint_spec$units[[j]],
      
      n_discordant =
        length(discordant_index),
      
      n_background =
        length(background_index),
      
      observed_discordant_median =
        
        stats::median(
          
          observed_matrix[
            discordant_index,
            j
          ]
        ),
      
      observed_background_median =
        
        stats::median(
          
          observed_matrix[
            background_index,
            j
          ]
        ),
      
      reference_discordant_median =
        
        stats::median(
          
          reference_matrix[
            discordant_index,
            j
          ]
        ),
      
      reference_background_median =
        
        stats::median(
          
          reference_matrix[
            background_index,
            j
          ]
        ),
      
      centred_discordant_median =
        
        stats::median(
          
          observed_centred[
            discordant_index,
            j
          ]
        ),
      
      centred_background_median =
        
        stats::median(
          
          observed_centred[
            background_index,
            j
          ]
        ),
      
      observed_raw_contrast =
        observed_raw_contrast[[nm]],
      
      raw_null_q025 =
        raw_null_quantiles[[1]],
      
      raw_null_median =
        raw_null_quantiles[[2]],
      
      raw_null_q975 =
        raw_null_quantiles[[3]],
      
      observed_centred_contrast =
        observed_t,
      
      centred_null_q025 =
        null_quantiles[[1]],
      
      centred_null_median =
        null_quantiles[[2]],
      
      centred_null_q975 =
        null_quantiles[[3]],
      
      deviation_from_null_median =
        
        observed_t -
        null_quantiles[[2]],
      
      p_lower =
        unname(p["p_lower"]),
      
      p_upper =
        unname(p["p_upper"]),
      
      empirical_p =
        unname(p["p_two_sided"]),
      
      n_simulations =
        N_SIM
    )
  }
) %>%
  dplyr::bind_rows()

comparison_results$p_BH_secondary <-
  NA_real_

secondary_index <- which(
  
  comparison_results$analysis_status ==
    "Secondary exploratory"
)

comparison_results$p_BH_secondary[
  secondary_index
] <- stats::p.adjust(
  
  comparison_results$empirical_p[
    secondary_index
  ],
  
  method = "BH"
)

stopifnot(
  
  nrow(comparison_results) == 4L,
  
  length(secondary_index) == 3L,
  
  all(
    comparison_results$empirical_p > 0
  ),
  
  all(
    comparison_results$empirical_p <= 1
  ),
  
  all(
    
    comparison_results$
      p_BH_secondary[secondary_index] >=
      
      comparison_results$
      empirical_p[secondary_index]
  )
)

cat("\nCHECK 6: RAW AND ARCHITECTURE-CENTRED CONTRASTS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      observed_discordant_median,
      
      observed_background_median,
      
      observed_raw_contrast,
      
      reference_discordant_median,
      
      reference_background_median,
      
      centred_discordant_median,
      
      centred_background_median,
      
      observed_centred_contrast
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\nCHECK 7: ARCHITECTURE-ADJUSTED EMPIRICAL TESTS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      analysis_status,
      
      observed_centred_contrast,
      
      centred_null_q025,
      
      centred_null_median,
      
      centred_null_q975,
      
      deviation_from_null_median,
      
      empirical_p,
      
      p_BH_secondary
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\nCHECK 8: RAW CONTRAST NULL DISTRIBUTIONS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      observed_raw_contrast,
      
      raw_null_q025,
      
      raw_null_median,
      
      raw_null_q975
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Construct gene-level observed and reference summaries
#
# Include finite-sample null summaries.
#
# These are descriptive gene-level diagnostics.
# Do not perform individual gene significance tests.
# ------------------------------------------------------------

gene_reference_results <- lapply(
  
  seq_len(N_ENDPOINTS),
  
  function(j) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    sim <- simulation_matrices[[nm]]
    
    null_quantiles <- t(
      
      apply(
        
        sim,
        
        1,
        
        stats::quantile,
        
        probs = c(
          0.025,
          0.5,
          0.975
        ),
        
        type = 7,
        
        names = FALSE
      )
    )
    
    tibble::tibble(
      
      gene =
        genes$gene,
      
      group =
        genes$group,
      
      protein_length_aa =
        genes$protein_length_aa,
      
      n_observed_variants =
        genes$n_domain_evaluable_variants,
      
      endpoint = nm,
      
      observed_value =
        observed_matrix[, j],
      
      uniform_residue_reference =
        reference_matrix[, j],
      
      architecture_centred_value =
        observed_centred[, j],
      
      finite_sample_null_mean =
        rowMeans(sim),
      
      finite_sample_null_q025 =
        null_quantiles[, 1],
      
      finite_sample_null_median =
        null_quantiles[, 2],
      
      finite_sample_null_q975 =
        null_quantiles[, 3],
      
      finite_sample_null_sd =
        
        apply(
          sim,
          1,
          stats::sd
        ),
      
      observed_minus_finite_sample_median =
        
        observed_matrix[, j] -
        null_quantiles[, 2]
    )
  }
) %>%
  dplyr::bind_rows()

stopifnot(
  
  nrow(gene_reference_results) ==
    301L * N_ENDPOINTS,
  
  !anyDuplicated(
    
    gene_reference_results[
      c(
        "gene",
        "endpoint"
      )
    ]
  ),
  
  all(
    
    abs(
      
      gene_reference_results$observed_value -
        
        gene_reference_results$uniform_residue_reference -
        
        gene_reference_results$architecture_centred_value
      
    ) < 1e-12
  )
)

gene_reference_group_summary <-
  
  gene_reference_results %>%
  
  dplyr::group_by(
    
    endpoint,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    median_observed =
      stats::median(observed_value),
    
    median_reference =
      stats::median(uniform_residue_reference),
    
    median_centred =
      stats::median(architecture_centred_value),
    
    centred_q1 =
      
      as.numeric(
        
        stats::quantile(
          
          architecture_centred_value,
          
          0.25,
          
          type = 7
        )
      ),
    
    centred_q3 =
      
      as.numeric(
        
        stats::quantile(
          
          architecture_centred_value,
          
          0.75,
          
          type = 7
        )
      ),
    
    median_finite_sample_null_median =
      
      stats::median(
        
        finite_sample_null_median
      ),
    
    median_observed_minus_finite_sample_median =
      
      stats::median(
        
        observed_minus_finite_sample_median
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 9: GENE-LEVEL CENTRED DISTRIBUTIONS\n")

print(
  
  gene_reference_group_summary,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 14. Monte Carlo stability diagnostic
#
# Compare P-values from the first and second
# halves of the existing simulation.
#
# This is a numerical stability diagnostic,
# not an additional hypothesis-testing family.
# ------------------------------------------------------------

half_B <- N_SIM %/% 2L

monte_carlo_qc <- lapply(
  
  seq_len(N_ENDPOINTS),
  
  function(j) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    null <- null_distributions %>%
      
      dplyr::filter(
        endpoint == nm
      ) %>%
      
      dplyr::arrange(replicate)
    
    obs <- observed_centred_contrast[[nm]]
    
    first_half <- empirical_p(
      
      obs,
      
      null$centred_contrast[
        seq_len(half_B)
      ]
    )
    
    second_half <- empirical_p(
      
      obs,
      
      null$centred_contrast[
        seq.int(
          half_B + 1L,
          N_SIM
        )
      ]
    )
    
    tibble::tibble(
      
      endpoint = nm,
      
      n_simulations_per_half =
        half_B,
      
      p_first_half =
        
        unname(
          first_half["p_two_sided"]
        ),
      
      p_second_half =
        
        unname(
          second_half["p_two_sided"]
        ),
      
      p_full =
        
        comparison_results$empirical_p[
          comparison_results$endpoint == nm
        ],
      
      absolute_half_difference =
        
        abs(
          
          unname(
            first_half["p_two_sided"]
          ) -
            
            unname(
              second_half["p_two_sided"]
            )
        )
    )
  }
) %>%
  dplyr::bind_rows()

cat("\nCHECK 10: MONTE CARLO STABILITY\n")

print(
  
  monte_carlo_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 15. Preserve all 360 original genes
#
# Store the full analytical membership and
# explicit reasons for non-evaluability.
# ------------------------------------------------------------

analytical_membership <- all_genes %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    has_domain_annotation,
    
    n_primary_stop_gained,
    
    n_domain_evaluable_variants,
    
    observed_domain_evaluable,
    
    observed_domain_status
  )

stopifnot(
  
  nrow(analytical_membership) == 360L,
  
  sum(
    analytical_membership$observed_domain_evaluable
  ) == 301L,
  
  sum(
    !analytical_membership$observed_domain_evaluable
  ) == 59L
)

# ------------------------------------------------------------
# 16. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(all_genes),
  
  n_domain_evaluable_genes =
    nrow(genes),
  
  n_discordant =
    length(discordant_index),
  
  n_background =
    length(background_index),
  
  n_observed_variants =
    nrow(variants),
  
  n_endpoints =
    N_ENDPOINTS,
  
  n_primary_endpoints =
    
    sum(
      
      endpoint_spec$analysis_status ==
        "Primary"
    ),
  
  n_secondary_endpoints =
    length(secondary_index),
  
  n_simulations =
    N_SIM,
  
  random_seed =
    RANDOM_SEED,
  
  n_total_sampled_positions =
    
    sum(
      
      simulation_manifest$
        n_total_sampled_positions
    ),
  
  n_observed_endpoint_checks =
    nrow(observed_reconciliation),
  
  n_observed_endpoint_matches =
    
    sum(
      
      observed_reconciliation$
        values_match
    ),
  
  all_gene_variant_counts_preserved =
    
    all(
      
      simulation_manifest$
        observed_variant_count ==
        
        simulation_manifest$
        simulated_variants_per_replicate
    ),
  
  all_reference_checks_pass =
    
    all(
      reference_qc$boundary_reference_matches
    ) &
    
    all(
      reference_qc$overlap_reference_matches
    ) &
    
    all(
      reference_qc$terminal_reference_matches
    ),
  
  n_null_contrast_records =
    nrow(null_distributions),
  
  sampling_with_replacement =
    TRUE,
  
  gene_labels_permuted =
    FALSE,
  
  protein_architecture_preserved =
    TRUE,
  
  primary_endpoint_tested =
    TRUE,
  
  secondary_BH_correction_applied =
    TRUE,
  
  mutation_opportunity_model_constructed =
    FALSE,
  
  mutation_rate_adjustment_performed =
    FALSE,
  
  original_inputs_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(input_paths)
      ),
      
      input_md5
    )
)

validation_summary$
  uniform_residue_architecture_null_complete <-
  
  validation_summary$n_original_genes == 360L &
  
  validation_summary$n_domain_evaluable_genes == 301L &
  
  validation_summary$n_discordant == 31L &
  
  validation_summary$n_background == 270L &
  
  validation_summary$n_observed_variants == 2780L &
  
  validation_summary$n_endpoints == 4L &
  
  validation_summary$n_primary_endpoints == 1L &
  
  validation_summary$n_secondary_endpoints == 3L &
  
  validation_summary$n_simulations == 10000L &
  
  validation_summary$n_total_sampled_positions ==
  27800000 &
  
  validation_summary$n_observed_endpoint_matches ==
  1204L &
  
  validation_summary$n_null_contrast_records ==
  40000L &
  
  validation_summary$all_gene_variant_counts_preserved &
  
  validation_summary$all_reference_checks_pass &
  
  validation_summary$original_inputs_unchanged

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 17. Export QC records and supplementary table
#
# Supplementary numbering:
#   S20: uniform-residue architecture comparisons
#
# Numbering remains provisional until final
# manuscript and figure/table register review.
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08f1_protein_specific_references.csv" =
    reference_qc,
  
  "08f1_observed_endpoint_reconciliation.csv" =
    observed_reconciliation,
  
  "08f1_simulation_manifest.csv" =
    simulation_manifest,
  
  "08f1_null_distributions.csv" =
    null_distributions,
  
  "08f1_comparison_results.csv" =
    comparison_results,
  
  "08f1_gene_level_reference_results.csv" =
    gene_reference_results,
  
  "08f1_gene_reference_group_summary.csv" =
    gene_reference_group_summary,
  
  "08f1_monte_carlo_stability.csv" =
    monte_carlo_qc,
  
  "08f1_analytical_membership.csv" =
    analytical_membership,
  
  "08f1_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(
      QC_DIR,
      nm
    )
  )
}

if (
  
  !isTRUE(
    
    validation_summary$
    uniform_residue_architecture_null_complete
  )
  
) {
  
  stop(
    
    "Uniform-residue architecture analysis requires review.\n",
    
    "Inspect CHECKS 2-11.\n",
    
    "Original analytical inputs remain unchanged."
  )
}

table_path <- file.path(
  
  TABLE_DIR,
  
  "Table_S20_uniform_residue_architecture_comparisons.csv"
)

readr::write_csv(
  
  comparison_results,
  
  table_path
)

# ------------------------------------------------------------
# 18. Save authoritative analysis cache
#
# Save group-level null distributions and
# gene-specific simulation summaries.
#
# Full simulation matrices are not retained,
# because they can be reconstructed using the
# fixed input order, parameters and RNG seed.
# ------------------------------------------------------------

result <- list(
  
  analytical_population = paste(
    
    "2780 domain-evaluable stop-gained SNVs",
    
    "across 301 representative proteins;",
    
    "31 Discordant and 270 Background genes."
  ),
  
  analysis_status = paste(
    
    "Primary boundary-distance comparison",
    
    "and three secondary exploratory endpoints",
    
    "under a uniform-residue architecture null."
  ),
  
  null_definition = paste(
    
    "Within each protein, sample amino acid",
    
    "positions uniformly with replacement,",
    
    "preserving the observed stop-gained",
    
    "variant count and annotated architecture."
  ),
  
  centring_definition = paste(
    
    "Subtract the corresponding deterministic",
    
    "protein-specific uniform-residue reference",
    
    "from each observed or simulated gene-level",
    
    "summary statistic."
  ),
  
  comparison_definition = paste(
    
    "Difference between Discordant and Background",
    
    "medians of architecture-centred gene-level",
    
    "statistics."
  ),
  
  p_value_definition = paste(
    
    "Two-sided equal-tail empirical Monte Carlo",
    
    "P-value with +1 correction and inclusive tails.",
    
    "BH adjustment across the three secondary endpoints."
  ),
  
  interpretation = paste(
    
    "Conditional reference test of domain architecture",
    
    "under uniform amino acid sampling.",
    
    "Not a codon-specific stop-generating opportunity",
    
    "model or mutation-rate-adjusted analysis."
  ),
  
  parameters = list(
    
    n_simulations =
      N_SIM,
    
    seed =
      RANDOM_SEED,
    
    sampling_with_replacement =
      TRUE,
    
    RNG_kind =
      RNGkind(),
    
    R_version =
      R.version.string,
    
    gene_order =
      genes$gene
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  endpoint_spec =
    endpoint_spec,
  
  analytical_membership =
    analytical_membership,
  
  genes =
    genes,
  
  reference_matrix =
    reference_matrix,
  
  observed_matrix =
    observed_matrix,
  
  observed_centred =
    observed_centred,
  
  reference_qc =
    reference_qc,
  
  observed_reconciliation =
    observed_reconciliation,
  
  simulation_manifest =
    simulation_manifest,
  
  null_distributions =
    null_distributions,
  
  comparison_results =
    comparison_results,
  
  gene_reference_results =
    gene_reference_results,
  
  gene_reference_group_summary =
    gene_reference_group_summary,
  
  monte_carlo_qc =
    monte_carlo_qc,
  
  table_path =
    table_path,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern =
    "08f1_uniform_residue_",
  
  tmpdir =
    CACHE_DIR,
  
  fileext =
    ".rds"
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
  
  file.exists(table_path),
  
  identical(
    
    unname(
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

# ------------------------------------------------------------
# 19. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("UNIFORM-RESIDUE ARCHITECTURE ANALYSIS COMPLETE\n")

cat("============================================\n")

cat("\nOriginal representative genes: 360\n")

cat("Domain-evaluable genes: 301\n")

cat("Discordant genes: 31\n")

cat("Background genes: 270\n")

cat("Observed domain-evaluable variants: 2780\n")

cat("Simulations per gene: 10000\n")

cat("Total sampled amino acid positions: 27800000\n")

cat("Observed endpoint checks: 1204/1204\n")

cat("Primary endpoints: 1\n")

cat("Secondary exploratory endpoints: 3\n")

cat("Gene-specific variant counts preserved: TRUE\n")

cat("Protein architecture preserved: TRUE\n")

cat("Mutation opportunity model constructed: FALSE\n")

cat("Mutation rate adjustment performed: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

cat("\nSupplementary table:\n")

cat(table_path, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
