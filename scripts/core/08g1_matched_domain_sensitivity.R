#!/usr/bin/env Rscript

# ============================================================
# MODULE 08g.1: MATCHED DOMAIN SENSITIVITY ANALYSES
#
# Reconstruct previously validated gene-level simulations.
# Verify full-population null distributions before subsetting.
#
# Sensitivities:
#   Frozen LOEUF-matched pairs
#   Frozen LOEUF + CDS-length-matched pairs
#   Minimum 5 observed stop-gained variants per gene
#   Minimum 10 observed stop-gained variants per gene
#
# Endpoints:
#   Boundary distance
#   After-last-domain proportion
#
# Matched statistic:
#   Median within-pair difference in centred gene statistics.
#
# Unmatched statistic:
#   Difference between group medians.
#
# All sensitivity P-values are nominal and exploratory.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

# 1. Paths

BASE_DIR <- "gnomad_lof_discordance_out/revised"
CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")
TABLE_DIR <- file.path(BASE_DIR, "tables")

input_paths <- file.path(
  CACHE_DIR,
  c(
    architecture = "08_primary_domain_architecture.rds",
    observed = "08_observed_variant_domain_context.rds",
    uniform = "08_uniform_residue_architecture_null.rds",
    opportunity = "08_stop_snv_opportunity_null.rds",
    synonymous = "08_synonymous_domain_reference.rds",
    matching = "loeuf_matched_membership.rds"
  )
)

names(input_paths) <- c(
  "architecture", "observed", "uniform",
  "opportunity", "synonymous", "matching"
)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(tools::md5sum(input_paths))

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_matched_domain_sensitivity.rds"
)

TABLE_PATH <- file.path(
  TABLE_DIR,
  "Table_S23_matched_domain_sensitivity.csv"
)

dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

inputs <- lapply(input_paths, readRDS)

architecture <- inputs$architecture
observed <- inputs$observed
uniform <- inputs$uniform
opportunity <- inputs$opportunity
synonymous <- inputs$synonymous
membership <- inputs$matching

stopifnot(
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  isTRUE(
    observed$validation_summary$
      observed_variant_domain_annotation_complete
  ),
  isTRUE(
    uniform$validation_summary$
      uniform_residue_architecture_null_complete
  ),
  isTRUE(
    opportunity$validation_summary$
      stop_snv_opportunity_null_complete
  ),
  isTRUE(
    synonymous$validation_summary$
      synonymous_domain_reference_complete
  )
)

genes <- opportunity$genes
residues <- architecture$residue_architecture

ENDPOINTS <- c(
  "boundary_distance",
  "after_last_domain"
)

N_SIM <- 10000L
SEED <- 42L

stopifnot(
  nrow(genes) == 301L,
  sum(genes$group == "Discordant") == 31L,
  sum(genes$group == "Background") == 270L,
  sum(genes$n_domain_evaluable_variants) == 2780L,
  identical(genes$gene, uniform$genes$gene),
  identical(genes$gene, synonymous$genes$gene),
  !anyDuplicated(genes$gene),
  all(
    c("design", "pair_id", "gene", "group") %in%
      names(membership)
  ),
  nrow(membership) == 102L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# 2. Reconstruct frozen matched pairs

pair_qc <- membership %>%
  dplyr::group_by(design, pair_id) %>%
  dplyr::summarise(
    n_members = dplyr::n(),
    n_discordant = sum(group == "Discordant"),
    n_background = sum(group == "Background"),
    .groups = "drop"
  )

stopifnot(
  nrow(pair_qc) == 51L,
  all(pair_qc$n_members == 2L),
  all(pair_qc$n_discordant == 1L),
  all(pair_qc$n_background == 1L)
)

pair_membership <- membership %>%
  dplyr::group_by(design, pair_id) %>%
  dplyr::summarise(
    discordant_gene = gene[group == "Discordant"],
    background_gene = gene[group == "Background"],
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    discordant_evaluable =
      discordant_gene %in% genes$gene,
    background_evaluable =
      background_gene %in% genes$gene,
    complete_pair_evaluable =
      discordant_evaluable & background_evaluable
  )

stopifnot(
  nrow(pair_membership) == 51L
)

pair_inventory <- pair_membership %>%
  dplyr::group_by(design) %>%
  dplyr::summarise(
    n_original_pairs = dplyr::n(),
    n_evaluable_pairs = sum(complete_pair_evaluable),
    n_excluded_pairs = sum(!complete_pair_evaluable),
    .groups = "drop"
  )

stopifnot(
  identical(
    sort(pair_inventory$n_original_pairs),
    c(20L, 31L)
  )
)

cat("\nCHECK 2: MATCHED PAIR INVENTORY\n")
print(pair_inventory, width = Inf)

cat("\nExcluded matched pairs:\n")
print(
  pair_membership %>%
    dplyr::filter(!complete_pair_evaluable),
  n = Inf,
  width = Inf
)

# 3. Variant-count sensitivity populations

count_inventory <- dplyr::bind_rows(
  lapply(c(1L, 5L, 10L), function(k) {
    genes %>%
      dplyr::filter(
        n_domain_evaluable_variants >= k
      ) %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        n_genes = dplyr::n(),
        n_variants = sum(n_domain_evaluable_variants),
        .groups = "drop"
      ) %>%
      dplyr::mutate(minimum_variants = k)
  })
)

cat("\nCHECK 3: VARIANT-COUNT SENSITIVITY INVENTORY\n")
print(count_inventory, n = Inf, width = Inf)

# 4. Prepare original reference populations
#
# Preserve original row order for sampling reproducibility.

opportunities <- opportunity$opportunities %>%
  dplyr::filter(gene %in% genes$gene)

synonymous_variants <- synonymous$synonymous_reference

opportunities_by_gene <- split(
  opportunities,
  opportunities$gene
)

synonymous_by_gene <- split(
  synonymous_variants,
  synonymous_variants$gene
)

stopifnot(
  nrow(opportunities) == 166093L,
  nrow(synonymous_variants) == 196679L,
  setequal(names(opportunities_by_gene), genes$gene),
  setequal(names(synonymous_by_gene), genes$gene)
)

# 5. Helper functions

empirical_p <- function(obs, null) {
  
  stopifnot(
    is.finite(obs),
    all(is.finite(null)),
    length(null) == N_SIM
  )
  
  lower <- (1 + sum(null <= obs)) /
    (length(null) + 1)
  
  upper <- (1 + sum(null >= obs)) /
    (length(null) + 1)
  
  min(1, 2 * min(lower, upper))
}

summarise_draws <- function(values, indices, type) {
  
  x <- matrix(
    values[as.vector(indices)],
    nrow = nrow(indices),
    ncol = ncol(indices)
  )
  
  if (type == "mean") {
    return(colMeans(x))
  }
  
  if (type == "median") {
    return(apply(x, 2, stats::median))
  }
  
  stop("Unknown summary type.")
}

unmatched_contrast <- function(x, d, b) {
  stats::median(x[d]) - stats::median(x[b])
}

paired_contrast <- function(x, d, b) {
  stats::median(x[d] - x[b])
}

# 6. Reconstruct original gene-level simulations
#
# Original RNG order and reference row ordering
# must be preserved.
#
# Only calculate the two required endpoints.
# Sampling draws were originally shared across endpoints.

reconstruct_simulations <- function(model, original) {
  
  stopifnot(
    original$parameters$n_simulations == N_SIM,
    original$parameters$seed == SEED,
    identical(original$parameters$gene_order, genes$gene)
  )
  
  RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  
  set.seed(SEED)
  
  simulations <- setNames(
    lapply(ENDPOINTS, function(nm) {
      matrix(
        NA_real_,
        nrow = nrow(genes),
        ncol = N_SIM,
        dimnames = list(genes$gene, NULL)
      )
    }),
    ENDPOINTS
  )
  
  for (i in seq_len(nrow(genes))) {
    
    g <- genes$gene[[i]]
    
    n_observed <-
      genes$n_domain_evaluable_variants[[i]]
    
    r <- residues[[g]]
    
    if (model == "uniform") {
      
      reference_positions <- seq_len(nrow(r))
      
      indices <- matrix(
        sample.int(
          n = nrow(r),
          size = n_observed * N_SIM,
          replace = TRUE
        ),
        nrow = n_observed,
        ncol = N_SIM
      )
      
    } else {
      
      reference_positions <- if (
        model == "opportunity"
      ) {
        opportunities_by_gene[[g]]$aa_position
      } else {
        synonymous_by_gene[[g]]$aa_position
      }
      
      stopifnot(
        length(reference_positions) >= n_observed
      )
      
      indices <- matrix(
        replicate(
          N_SIM,
          sample.int(
            n = length(reference_positions),
            size = n_observed,
            replace = FALSE
          )
        ),
        nrow = n_observed,
        ncol = N_SIM
      )
    }
    
    stopifnot(
      nrow(indices) == n_observed,
      ncol(indices) == N_SIM,
      all(reference_positions >= 1L),
      all(reference_positions <= nrow(r))
    )
    
    # Check the reference statistics themselves
    # before reconstructing their simulations.
    
    boundary_values <-
      r$distance_consolidated_boundary_aa[
        reference_positions
      ]
    
    terminal_values <-
      r$after_last_domain[
        reference_positions
      ]
    
    stopifnot(
      abs(
        stats::median(boundary_values) -
          original$reference_matrix[i, "boundary_distance"]
      ) < 1e-12,
      abs(
        mean(terminal_values) -
          original$reference_matrix[i, "after_last_domain"]
      ) < 1e-12
    )
    
    simulations$boundary_distance[i, ] <-
      summarise_draws(
        boundary_values,
        indices,
        "median"
      )
    
    simulations$after_last_domain[i, ] <-
      summarise_draws(
        terminal_values,
        indices,
        "mean"
      )
    
    if (i %% 50L == 0L || i == nrow(genes)) {
      cat(
        "[RECONSTRUCTION]", model,
        i, "/", nrow(genes), "\n"
      )
    }
  }
  
  stopifnot(
    all(vapply(
      simulations,
      function(x) all(is.finite(x)),
      logical(1)
    ))
  )
  
  simulations
}

# 7. Verify reconstructed full-population nulls

verify_full_null <- function(
    model,
    original,
    simulations
) {
  
  d <- which(genes$group == "Discordant")
  b <- which(genes$group == "Background")
  
  dplyr::bind_rows(
    lapply(ENDPOINTS, function(nm) {
      
      sim <- simulations[[nm]]
      
      centred <- sweep(
        sim,
        1,
        original$reference_matrix[, nm],
        "-"
      )
      
      reconstructed_raw <- apply(
        sim,
        2,
        unmatched_contrast,
        d = d,
        b = b
      )
      
      reconstructed_centred <- apply(
        centred,
        2,
        unmatched_contrast,
        d = d,
        b = b
      )
      
      saved <- original$null_distributions %>%
        dplyr::filter(endpoint == nm) %>%
        dplyr::arrange(replicate)
      
      stopifnot(nrow(saved) == N_SIM)
      
      raw_error <- max(
        abs(reconstructed_raw - saved$raw_contrast)
      )
      
      centred_error <- max(
        abs(
          reconstructed_centred -
            saved$centred_contrast
        )
      )
      
      tibble::tibble(
        model = model,
        endpoint = nm,
        n_replicates = N_SIM,
        maximum_raw_discrepancy = raw_error,
        maximum_centred_discrepancy = centred_error,
        original_null_reproduced =
          raw_error < 1e-12 &
          centred_error < 1e-12
      )
    })
  )
}

# 8. Sensitivity comparison function

run_comparison <- function(
    model,
    endpoint,
    design,
    original,
    simulations,
    d,
    b,
    paired = FALSE
) {
  
  stopifnot(
    length(d) > 0L,
    length(b) > 0L,
    !anyNA(d),
    !anyNA(b),
    !anyDuplicated(d),
    !anyDuplicated(b),
    all(genes$group[d] == "Discordant"),
    all(genes$group[b] == "Background")
  )
  
  if (paired) {
    stopifnot(length(d) == length(b))
  }
  
  contrast <- if (paired) {
    paired_contrast
  } else {
    unmatched_contrast
  }
  
  obs <- original$observed_matrix[, endpoint]
  ref <- original$reference_matrix[, endpoint]
  
  obs_centred <- obs - ref
  
  sim <- simulations[[endpoint]]
  
  centred_sim <- sweep(
    sim,
    1,
    ref,
    "-"
  )
  
  observed_raw <- contrast(obs, d, b)
  
  observed_t <- contrast(
    obs_centred,
    d,
    b
  )
  
  null <- apply(
    centred_sim,
    2,
    contrast,
    d = d,
    b = b
  )
  
  q <- stats::quantile(
    null,
    c(0.025, 0.5, 0.975),
    type = 7,
    names = FALSE
  )
  
  tibble::tibble(
    reference_model = model,
    endpoint = endpoint,
    design = design,
    paired = paired,
    statistic = if (paired) {
      "Median within-pair difference"
    } else {
      "Difference between group medians"
    },
    n_discordant = length(d),
    n_background = length(b),
    n_pairs = if (paired) length(d) else NA_integer_,
    n_discordant_variants =
      sum(genes$n_domain_evaluable_variants[d]),
    n_background_variants =
      sum(genes$n_domain_evaluable_variants[b]),
    observed_raw_contrast = observed_raw,
    observed_centred_contrast = observed_t,
    null_q025 = q[1],
    null_median = q[2],
    null_q975 = q[3],
    empirical_p = empirical_p(observed_t, null),
    degenerate_null_interval =
      abs(q[3] - q[1]) < 1e-12,
    n_simulations = N_SIM,
    analysis_status =
      "Exploratory sensitivity; nominal P-value"
  )
}

# 9. Run all reference models
#
# Process one model at a time to limit memory use.

models <- list(
  uniform = uniform,
  opportunity = opportunity,
  synonymous = synonymous
)

reconstruction_qc <- list()
comparison_results <- list()

for (model in names(models)) {
  
  original <- models[[model]]
  
  simulations <- reconstruct_simulations(
    model,
    original
  )
  
  qc <- verify_full_null(
    model,
    original,
    simulations
  )
  
  reconstruction_qc[[model]] <- qc
  
  cat(
    "\nFULL NULL RECONCILIATION:",
    model, "\n"
  )
  
  print(qc, width = Inf)
  
  stopifnot(
    all(qc$original_null_reproduced)
  )
  
  model_results <- list()
  k <- 0L
  
  for (endpoint in ENDPOINTS) {
    
    # Full-population comparison and minimum
    # variant-count sensitivity analyses.
    
    for (minimum_n in c(1L, 5L, 10L)) {
      
      d <- which(
        genes$group == "Discordant" &
          genes$n_domain_evaluable_variants >= minimum_n
      )
      
      b <- which(
        genes$group == "Background" &
          genes$n_domain_evaluable_variants >= minimum_n
      )
      
      k <- k + 1L
      
      model_results[[k]] <- run_comparison(
        model = model,
        endpoint = endpoint,
        design = paste0(
          "Minimum_", minimum_n, "_variants"
        ),
        original = original,
        simulations = simulations,
        d = d,
        b = b,
        paired = FALSE
      )
    }
    
    # Frozen matched designs.
    
    for (design_name in unique(pair_membership$design)) {
      
      pairs <- pair_membership %>%
        dplyr::filter(
          design == design_name,
          complete_pair_evaluable
        ) %>%
        dplyr::arrange(pair_id)
      
      d <- match(
        pairs$discordant_gene,
        genes$gene
      )
      
      b <- match(
        pairs$background_gene,
        genes$gene
      )
      
      k <- k + 1L
      
      model_results[[k]] <- run_comparison(
        model = model,
        endpoint = endpoint,
        design = paste0(
          "Matched_", design_name
        ),
        original = original,
        simulations = simulations,
        d = d,
        b = b,
        paired = TRUE
      )
    }
  }
  
  comparison_results[[model]] <-
    dplyr::bind_rows(model_results)
  
  rm(simulations)
  invisible(gc())
}

reconstruction_qc <- dplyr::bind_rows(
  reconstruction_qc
)

comparison_results <- dplyr::bind_rows(
  comparison_results
)

stopifnot(
  nrow(reconstruction_qc) == 6L,
  all(reconstruction_qc$original_null_reproduced),
  nrow(comparison_results) == 30L,
  all(comparison_results$empirical_p > 0),
  all(comparison_results$empirical_p <= 1)
)

# 10. Reconcile full-population comparisons

original_comparisons <- dplyr::bind_rows(
  lapply(names(models), function(model) {
    
    models[[model]]$comparison_results %>%
      dplyr::filter(endpoint %in% ENDPOINTS) %>%
      dplyr::transmute(
        reference_model = model,
        endpoint,
        original_raw = observed_raw_contrast,
        original_centred = observed_centred_contrast,
        original_p = empirical_p
      )
  })
)

full_comparison_qc <- comparison_results %>%
  dplyr::filter(design == "Minimum_1_variants") %>%
  dplyr::left_join(
    original_comparisons,
    by = c("reference_model", "endpoint")
  ) %>%
  dplyr::mutate(
    raw_matches =
      abs(observed_raw_contrast - original_raw) < 1e-12,
    centred_matches =
      abs(
        observed_centred_contrast - original_centred
      ) < 1e-12,
    p_matches =
      abs(empirical_p - original_p) < 1e-12,
    all_match =
      raw_matches & centred_matches & p_matches
  )

stopifnot(
  nrow(full_comparison_qc) == 6L,
  all(full_comparison_qc$all_match)
)

cat("\nCHECK 4: FULL-POPULATION RECONCILIATION\n")

print(
  full_comparison_qc %>%
    dplyr::select(
      reference_model,
      endpoint,
      original_p,
      empirical_p,
      all_match
    ),
  n = Inf,
  width = Inf
)

# 11. Display sensitivity results

display_columns <- c(
  "reference_model",
  "design",
  "n_discordant",
  "n_background",
  "observed_centred_contrast",
  "null_q025",
  "null_q975",
  "empirical_p"
)

cat("\nCHECK 5: BOUNDARY DISTANCE SENSITIVITY\n")

print(
  comparison_results %>%
    dplyr::filter(endpoint == "boundary_distance") %>%
    dplyr::select(dplyr::all_of(display_columns)),
  n = Inf,
  width = Inf
)

cat("\nCHECK 6: TERMINAL POSITION SENSITIVITY\n")

print(
  comparison_results %>%
    dplyr::filter(endpoint == "after_last_domain") %>%
    dplyr::select(dplyr::all_of(display_columns)),
  n = Inf,
  width = Inf
)

# 12. Final validation

validation_summary <- tibble::tibble(
  n_original_genes = nrow(genes),
  n_reference_models = length(models),
  n_endpoints = length(ENDPOINTS),
  n_original_matched_pairs = nrow(pair_membership),
  n_reconstructed_null_distributions =
    nrow(reconstruction_qc),
  n_original_nulls_reproduced =
    sum(reconstruction_qc$original_null_reproduced),
  n_full_comparisons_reproduced =
    sum(full_comparison_qc$all_match),
  n_comparison_results =
    nrow(comparison_results),
  n_simulations = N_SIM,
  matched_pairs_preserved = TRUE,
  new_matching_performed = FALSE,
  gene_labels_permuted = FALSE,
  multiplicity_adjustment_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(input_paths)),
      input_md5
    )
)

validation_summary$matched_domain_sensitivity_complete <-
  validation_summary$n_original_genes == 301L &
  validation_summary$n_original_matched_pairs == 51L &
  validation_summary$n_original_nulls_reproduced == 6L &
  validation_summary$n_full_comparisons_reproduced == 6L &
  validation_summary$n_comparison_results == 30L &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")
print(validation_summary, width = Inf)

stopifnot(
  isTRUE(
    validation_summary$
      matched_domain_sensitivity_complete
  )
)

# 13. Export QC records and supplementary table

qc_outputs <- list(
  "08g1_pair_inventory.csv" = pair_inventory,
  "08g1_pair_membership.csv" = pair_membership,
  "08g1_variant_count_inventory.csv" = count_inventory,
  "08g1_simulation_reconstruction_qc.csv" =
    reconstruction_qc,
  "08g1_full_comparison_reconciliation.csv" =
    full_comparison_qc,
  "08g1_sensitivity_comparisons.csv" =
    comparison_results,
  "08g1_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

readr::write_csv(
  comparison_results,
  TABLE_PATH
)

result <- list(
  interpretation = paste(
    "Exploratory matched and variant-count",
    "sensitivity analyses across three reference models.",
    "Matched statistics use median within-pair differences.",
    "All sensitivity P-values are nominal."
  ),
  parameters = list(
    n_simulations = N_SIM,
    seed = SEED,
    endpoints = ENDPOINTS,
    minimum_variant_counts = c(1L, 5L, 10L),
    R_version = R.version.string
  ),
  input_provenance = tibble::tibble(
    input_file = unname(input_paths),
    md5 = input_md5
  ),
  pair_membership = pair_membership,
  pair_inventory = pair_inventory,
  count_inventory = count_inventory,
  reconstruction_qc = reconstruction_qc,
  full_comparison_qc = full_comparison_qc,
  comparison_results = comparison_results,
  table_path = TABLE_PATH,
  validation_summary = validation_summary
)

temporary_cache <- tempfile(
  tmpdir = CACHE_DIR,
  fileext = ".rds"
)

saveRDS(result, temporary_cache)

stopifnot(
  file.rename(temporary_cache, OUTPUT_PATH),
  file.exists(OUTPUT_PATH),
  file.exists(TABLE_PATH),
  identical(
    unname(tools::md5sum(input_paths)),
    input_md5
  )
)

cat("\n============================================\n")
cat("MATCHED DOMAIN SENSITIVITY COMPLETE\n")
cat("============================================\n")

cat("\nOriginal matched pairs: 51\n")
cat("Original null distributions reproduced: 6/6\n")
cat("Original full comparisons reproduced: 6/6\n")
cat("Reference models: 3\n")
cat("Endpoints: 2\n")
cat("Comparison records: 30\n")
cat("New matching performed: FALSE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

cat("\nSupplementary table:\n")
cat(TABLE_PATH, "\n")