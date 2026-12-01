#!/usr/bin/env Rscript

# ============================================================
# MODULE 08g.2: PFAM DOMAIN ANNOTATION SENSITIVITY
#
# Compare InterPro domain-type and Pfam annotations
# on a common population of domain-evaluable proteins.
#
# Endpoints:
#   Median nearest consolidated boundary distance
#   Proportion beyond the final annotated domain
#
# Reference models:
#   Uniform amino acid positions
#   Possible stop-generating SNVs
#   Observed synonymous SNVs
#
# Preserve observed gene-specific variant counts.
# Reuse identical draws for InterPro and Pfam.
#
# All comparisons are exploratory.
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

input_paths <- setNames(
  file.path(
    CACHE_DIR,
    c(
      "08_archived_domain_annotations.rds",
      "08_primary_domain_architecture.rds",
      "08_observed_variant_domain_context.rds",
      "08_uniform_residue_architecture_null.rds",
      "08_stop_snv_opportunity_null.rds",
      "08_synonymous_domain_reference.rds",
      "08_matched_domain_sensitivity.rds"
    )
  ),
  c(
    "annotation",
    "architecture",
    "observed",
    "uniform",
    "opportunity",
    "synonymous",
    "matched"
  )
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_pfam_domain_sensitivity.rds"
)

TABLE_PATH <- file.path(
  TABLE_DIR,
  "Table_S24_pfam_domain_sensitivity.csv"
)

N_SIM <- 10000L
SEED <- 42L

ENDPOINTS <- c(
  "boundary_distance",
  "after_last_domain"
)

RESOURCES <- c(
  "InterPro",
  "Pfam"
)

MODELS <- c(
  "uniform",
  "opportunity",
  "synonymous"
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

inputs <- lapply(
  input_paths,
  readRDS
)

annotation <- inputs$annotation
architecture <- inputs$architecture
observed <- inputs$observed
uniform <- inputs$uniform
opportunity <- inputs$opportunity
synonymous <- inputs$synonymous
matched <- inputs$matched

stopifnot(
  isTRUE(
    annotation$validation_summary$
      archived_annotation_acquisition_complete
  ),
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
  ),
  isTRUE(
    matched$validation_summary$
      matched_domain_sensitivity_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 2. Recover validated Pfam annotations
# ------------------------------------------------------------

pfam_raw <- annotation$pfam_annotated

required_fields <- c(
  "gene",
  "group",
  "transcript",
  "versioned_protein_id",
  "protein_length_aa",
  "feature_id",
  "feature_start",
  "feature_end",
  "feature_present",
  "feature_id_valid",
  "transcript_matches",
  "coordinates_integer",
  "coordinates_in_bounds"
)

stopifnot(
  all(
    required_fields %in%
      names(pfam_raw)
  ),
  nrow(pfam_raw) == 1431L
)

pfam <- pfam_raw %>%
  dplyr::filter(
    feature_present,
    feature_id_valid,
    transcript_matches,
    coordinates_integer,
    coordinates_in_bounds
  ) %>%
  dplyr::transmute(
    gene,
    group,
    transcript,
    versioned_protein_id,
    protein_length_aa,
    domain_id = as.character(feature_id),
    domain_start = as.integer(feature_start),
    domain_end = as.integer(feature_end)
  )

stopifnot(
  nrow(pfam) == 1420L,
  dplyr::n_distinct(pfam$gene) == 349L,
  all(pfam$domain_start >= 1L),
  all(pfam$domain_end >= pfam$domain_start),
  all(
    pfam$domain_end <=
      pfam$protein_length_aa
  )
)

protein_reference <-
  architecture$protein_reference

pfam_identity_qc <- pfam %>%
  dplyr::distinct(
    gene,
    transcript,
    versioned_protein_id,
    protein_length_aa
  ) %>%
  dplyr::left_join(
    protein_reference %>%
      dplyr::transmute(
        gene,
        expected_transcript = transcript,
        expected_protein = versioned_protein_id,
        expected_length = protein_length_aa
      ),
    by = "gene"
  ) %>%
  dplyr::mutate(
    identity_verified =
      transcript == expected_transcript &
      versioned_protein_id == expected_protein &
      protein_length_aa == expected_length
  )

stopifnot(
  nrow(pfam_identity_qc) == 349L,
  all(pfam_identity_qc$identity_verified)
)

cat("\nCHECK 2: VALIDATED PFAM ANNOTATIONS\n")

print(
  pfam %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_intervals = dplyr::n(),
      n_genes = dplyr::n_distinct(gene),
      n_accessions =
        dplyr::n_distinct(domain_id),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 3. Consolidate overlapping intervals
#
# Merge overlapping intervals belonging to the
# same accession within a protein.
#
# Do not merge adjacent, non-overlapping intervals.
# Do not merge across different accessions.
# ------------------------------------------------------------

reduce_overlapping <- function(start, end) {
  
  stopifnot(
    length(start) == length(end),
    length(start) > 0L,
    all(start <= end)
  )
  
  ord <- order(start, end)
  
  start <- as.integer(start[ord])
  end <- as.integer(end[ord])
  
  out_start <- integer()
  out_end <- integer()
  
  current_start <- start[1L]
  current_end <- end[1L]
  
  if (length(start) > 1L) {
    
    for (i in 2:length(start)) {
      
      if (start[i] <= current_end) {
        
        current_end <- max(
          current_end,
          end[i]
        )
        
      } else {
        
        out_start <- c(
          out_start,
          current_start
        )
        
        out_end <- c(
          out_end,
          current_end
        )
        
        current_start <- start[i]
        current_end <- end[i]
      }
    }
  }
  
  tibble::tibble(
    domain_start = c(
      out_start,
      current_start
    ),
    domain_end = c(
      out_end,
      current_end
    )
  )
}

# Unit tests:
# overlapping and nested intervals,
# transitive overlap, adjacent intervals.

toy <- reduce_overlapping(
  c(1L, 3L, 8L, 13L),
  c(5L, 9L, 12L, 15L)
)

stopifnot(
  identical(
    toy$domain_start,
    c(1L, 13L)
  ),
  identical(
    toy$domain_end,
    c(12L, 15L)
  )
)

nested <- reduce_overlapping(
  c(1L, 3L, 5L),
  c(10L, 4L, 7L)
)

stopifnot(
  nrow(nested) == 1L,
  nested$domain_start == 1L,
  nested$domain_end == 10L
)

pfam_unique <- pfam %>%
  dplyr::distinct()

pfam_consolidated <- pfam_unique %>%
  dplyr::group_by(
    gene,
    group,
    transcript,
    versioned_protein_id,
    protein_length_aa,
    domain_id
  ) %>%
  dplyr::group_modify(
    ~ reduce_overlapping(
      .x$domain_start,
      .x$domain_end
    )
  ) %>%
  dplyr::ungroup()

stopifnot(
  nrow(pfam_consolidated) <=
    nrow(pfam_unique),
  setequal(
    pfam_consolidated$gene,
    pfam$gene
  )
)

cat("\nCHECK 3: PFAM INTERVAL CONSOLIDATION\n")

cat(
  "Original valid intervals:",
  nrow(pfam),
  "\n"
)

cat(
  "Unique intervals:",
  nrow(pfam_unique),
  "\n"
)

cat(
  "Consolidated intervals:",
  nrow(pfam_consolidated),
  "\n"
)

# ------------------------------------------------------------
# 4. Construct independent residue-level Pfam metrics
#
# Verify that consolidation does not change the
# residues covered by the original annotations.
# ------------------------------------------------------------

coverage_mask <- function(intervals, L) {
  
  covered <- rep(FALSE, L)
  
  for (i in seq_len(nrow(intervals))) {
    
    covered[
      seq.int(
        intervals$domain_start[i],
        intervals$domain_end[i]
      )
    ] <- TRUE
  }
  
  covered
}

pfam_by_gene <- split(
  pfam,
  pfam$gene
)

consolidated_by_gene <- split(
  pfam_consolidated,
  pfam_consolidated$gene
)

pfam_residues <- list()
pfam_architecture_qc <- list()

for (g in names(pfam_by_gene)) {
  
  original <- pfam_by_gene[[g]]
  consolidated <- consolidated_by_gene[[g]]
  
  L <- unique(
    original$protein_length_aa
  )
  
  stopifnot(
    length(L) == 1L,
    L > 0L
  )
  
  original_mask <- coverage_mask(
    original,
    L
  )
  
  consolidated_mask <- coverage_mask(
    consolidated,
    L
  )
  
  stopifnot(
    identical(
      original_mask,
      consolidated_mask
    )
  )
  
  positions <- seq_len(L)
  
  boundaries <- sort(
    unique(
      c(
        consolidated$domain_start,
        consolidated$domain_end
      )
    )
  )
  
  distance <- vapply(
    positions,
    function(p) {
      min(abs(p - boundaries))
    },
    numeric(1)
  )
  
  last_domain_end <- max(
    consolidated$domain_end
  )
  
  after_last <- positions >
    last_domain_end
  
  stopifnot(
    all(distance >= 0),
    all(distance[boundaries] == 0),
    all(
      consolidated_mask[boundaries]
    ),
    sum(after_last) ==
      L - last_domain_end
  )
  
  pfam_residues[[g]] <- tibble::tibble(
    aa_position = positions,
    within_annotated_domain =
      consolidated_mask,
    distance_consolidated_boundary_aa =
      distance,
    after_last_domain = after_last
  )
  
  pfam_architecture_qc[[g]] <- tibble::tibble(
    gene = g,
    group = unique(original$group),
    protein_length_aa = L,
    n_original_intervals = nrow(original),
    n_consolidated_intervals =
      nrow(consolidated),
    n_boundaries = length(boundaries),
    n_covered_residues =
      sum(consolidated_mask),
    domain_coverage_fraction =
      mean(consolidated_mask),
    last_domain_end = last_domain_end,
    terminal_uncovered_fraction =
      mean(after_last),
    coverage_preserved =
      identical(
        original_mask,
        consolidated_mask
      )
  )
}

pfam_architecture_qc <- dplyr::bind_rows(
  pfam_architecture_qc
)

stopifnot(
  length(pfam_residues) == 349L,
  nrow(pfam_architecture_qc) == 349L,
  all(
    pfam_architecture_qc$
      coverage_preserved
  )
)

cat("\nCHECK 4: PFAM ARCHITECTURE VALIDATION\n")

print(
  pfam_architecture_qc %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_coverage_checks_passed =
        sum(coverage_preserved),
      median_coverage =
        stats::median(
          domain_coverage_fraction
        ),
      median_terminal_fraction =
        stats::median(
          terminal_uncovered_fraction
        ),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 5. Establish common analytical population
#
# Require observed stop-gained variants and valid
# annotations from both resources.
# ------------------------------------------------------------

original_genes <- opportunity$genes

membership <- original_genes %>%
  dplyr::mutate(
    pfam_available =
      gene %in% names(pfam_residues),
    common_evaluable =
      observed_domain_evaluable &
      pfam_available
  )

genes <- membership %>%
  dplyr::filter(common_evaluable) %>%
  dplyr::arrange(gene)

excluded_genes <- membership %>%
  dplyr::filter(!common_evaluable)

stopifnot(
  nrow(original_genes) == 301L,
  nrow(genes) + nrow(excluded_genes) ==
    301L,
  !anyDuplicated(genes$gene),
  all(
    genes$gene %in%
      names(architecture$residue_architecture)
  ),
  all(
    genes$gene %in%
      names(pfam_residues)
  )
)

denominator_qc <- membership %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_original_genes = dplyr::n(),
    n_common_genes = sum(common_evaluable),
    n_excluded_genes =
      sum(!common_evaluable),
    n_original_variants =
      sum(n_domain_evaluable_variants),
    n_common_variants =
      sum(
        n_domain_evaluable_variants[
          common_evaluable
        ]
      ),
    .groups = "drop"
  )

cat("\nCHECK 5: COMMON ANALYTICAL POPULATION\n")

print(
  denominator_qc,
  width = Inf
)

cat("\nGenes excluded from common population:\n")

print(
  excluded_genes %>%
    dplyr::select(
      gene,
      group,
      n_domain_evaluable_variants
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Prepare reference populations
# ------------------------------------------------------------

observed_by_gene <- split(
  observed$evaluable_variants,
  observed$evaluable_variants$gene
)

opportunity_by_gene <- split(
  opportunity$opportunities,
  opportunity$opportunities$gene
)

synonymous_by_gene <- split(
  synonymous$synonymous_reference,
  synonymous$synonymous_reference$gene
)

resources <- list(
  InterPro = architecture$residue_architecture,
  Pfam = pfam_residues
)

original_models <- list(
  uniform = uniform,
  opportunity = opportunity,
  synonymous = synonymous
)

get_metric <- function(r, endpoint) {
  
  if (endpoint == "boundary_distance") {
    return(
      r$distance_consolidated_boundary_aa
    )
  }
  
  if (endpoint == "after_last_domain") {
    return(
      as.numeric(r$after_last_domain)
    )
  }
  
  stop("Unknown endpoint.")
}

summarise_metric <- function(x, endpoint) {
  
  stopifnot(
    length(x) > 0L,
    all(is.finite(x))
  )
  
  if (endpoint == "boundary_distance") {
    return(stats::median(x))
  }
  
  if (endpoint == "after_last_domain") {
    return(mean(x))
  }
  
  stop("Unknown endpoint.")
}

summarise_draws <- function(
    values,
    indices,
    endpoint
) {
  
  x <- matrix(
    values[as.vector(indices)],
    nrow = nrow(indices),
    ncol = ncol(indices)
  )
  
  if (endpoint == "boundary_distance") {
    return(
      apply(x, 2, stats::median)
    )
  }
  
  if (endpoint == "after_last_domain") {
    return(colMeans(x))
  }
  
  stop("Unknown endpoint.")
}

# ------------------------------------------------------------
# 7. Construct observed gene-level statistics
# ------------------------------------------------------------

observed_gene_metrics <- dplyr::bind_rows(
  lapply(
    RESOURCES,
    function(resource) {
      
      dplyr::bind_rows(
        lapply(
          seq_len(nrow(genes)),
          function(i) {
            
            g <- genes$gene[i]
            
            r <- resources[[resource]][[g]]
            
            v <- observed_by_gene[[g]]
            
            stopifnot(
              nrow(v) ==
                genes$n_domain_evaluable_variants[i],
              nrow(r) ==
                genes$protein_length_aa[i],
              all(v$aa_position >= 1L),
              all(v$aa_position <= nrow(r))
            )
            
            tibble::tibble(
              resource = resource,
              gene = g,
              group = genes$group[i],
              n_observed_variants = nrow(v),
              endpoint = ENDPOINTS,
              observed_value = vapply(
                ENDPOINTS,
                function(endpoint) {
                  summarise_metric(
                    get_metric(r, endpoint)[
                      v$aa_position
                    ],
                    endpoint
                  )
                },
                numeric(1)
              )
            )
          }
        )
      )
    }
  )
)

interpro_observed_qc <-
  observed_gene_metrics %>%
  dplyr::filter(resource == "InterPro") %>%
  dplyr::mutate(
    original_value = mapply(
      function(g, e) {
        opportunity$observed_matrix[g, e]
      },
      gene,
      endpoint
    ),
    values_match =
      abs(
        observed_value -
          original_value
      ) < 1e-12
  )

stopifnot(
  nrow(observed_gene_metrics) ==
    nrow(genes) * 4L,
  all(interpro_observed_qc$values_match)
)

cat("\nCHECK 6: OBSERVED METRIC RECONCILIATION\n")

cat(
  "InterPro observed endpoint matches:",
  sum(interpro_observed_qc$values_match),
  "/",
  nrow(interpro_observed_qc),
  "\n"
)

# ------------------------------------------------------------
# 8. Simulation helpers
# ------------------------------------------------------------

d_index <- which(
  genes$group == "Discordant"
)

b_index <- which(
  genes$group == "Background"
)

stopifnot(
  length(d_index) > 0L,
  length(b_index) > 0L
)

group_contrast <- function(x) {
  
  stats::median(x[d_index]) -
    stats::median(x[b_index])
}

empirical_p <- function(obs, null) {
  
  stopifnot(
    is.finite(obs),
    all(is.finite(null))
  )
  
  B <- length(null)
  
  lower <- (1 + sum(null <= obs)) /
    (B + 1)
  
  upper <- (1 + sum(null >= obs)) /
    (B + 1)
  
  min(
    1,
    2 * min(lower, upper)
  )
}

get_reference_positions <- function(model, g, L) {
  
  if (model == "uniform") {
    return(seq_len(L))
  }
  
  if (model == "opportunity") {
    return(
      opportunity_by_gene[[g]]$aa_position
    )
  }
  
  if (model == "synonymous") {
    return(
      synonymous_by_gene[[g]]$aa_position
    )
  }
  
  stop("Unknown reference model.")
}

draw_indices <- function(
    model,
    n_reference,
    n_observed
) {
  
  stopifnot(
    n_reference > 0L,
    n_observed > 0L
  )
  
  if (model == "uniform") {
    
    return(
      matrix(
        sample.int(
          n_reference,
          n_observed * N_SIM,
          replace = TRUE
        ),
        nrow = n_observed,
        ncol = N_SIM
      )
    )
  }
  
  stopifnot(
    n_reference >= n_observed
  )
  
  matrix(
    replicate(
      N_SIM,
      sample.int(
        n_reference,
        n_observed,
        replace = FALSE
      )
    ),
    nrow = n_observed,
    ncol = N_SIM
  )
}

# ------------------------------------------------------------
# 9. Compare alternative architectures
#
# For each reference model, reconstruct the original
# sampling sequence across all 301 genes.
#
# Only retain results for the common population.
#
# Reuse the same sampled positions or alleles
# for both InterPro and Pfam.
# ------------------------------------------------------------

comparison_results <- list()
null_results <- list()
gene_results <- list()
reference_qc <- list()
simulation_manifest <- list()

result_counter <- 0L

for (model in MODELS) {
  
  RNGkind(
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  
  set.seed(SEED)
  
  keys <- as.vector(
    outer(
      RESOURCES,
      ENDPOINTS,
      paste,
      sep = "__"
    )
  )
  
  simulations <- setNames(
    lapply(
      keys,
      function(x) {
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
    keys
  )
  
  reference_values <- matrix(
    NA_real_,
    nrow = nrow(genes),
    ncol = length(keys),
    dimnames = list(
      genes$gene,
      keys
    )
  )
  
  observed_values <- reference_values
  
  full_interpro_simulations <- setNames(
    lapply(
      ENDPOINTS,
      function(x) {
        matrix(
          NA_real_,
          nrow = nrow(original_genes),
          ncol = N_SIM,
          dimnames = list(
            original_genes$gene,
            NULL
          )
        )
      }
    ),
    ENDPOINTS
  )
  
  model_manifest <- list()
  
  for (i in seq_len(nrow(original_genes))) {
    
    g <- original_genes$gene[i]
    
    L <- original_genes$protein_length_aa[i]
    
    n <- original_genes$
      n_domain_evaluable_variants[i]
    
    ref_positions <- get_reference_positions(
      model,
      g,
      L
    )
    
    stopifnot(
      length(ref_positions) > 0L,
      all(ref_positions >= 1L),
      all(ref_positions <= L)
    )
    
    indices <- draw_indices(
      model,
      length(ref_positions),
      n
    )
    
    stopifnot(
      nrow(indices) == n,
      ncol(indices) == N_SIM,
      all(indices >= 1L),
      all(indices <= length(ref_positions))
    )
    
    unique_draws <- if (model == "uniform") {
      
      NA
      
    } else {
      
      all(
        apply(
          indices,
          2,
          function(x) !anyDuplicated(x)
        )
      )
    }
    
    if (model != "uniform") {
      stopifnot(unique_draws)
    }
    
    # Independently reconstruct the original full
    # InterPro null before restricting population.
    
    r_interpro <- resources$InterPro[[g]]
    
    for (endpoint in ENDPOINTS) {
      
      values <- get_metric(
        r_interpro,
        endpoint
      )[ref_positions]
      
      full_interpro_simulations[[endpoint]][i, ] <-
        summarise_draws(
          values,
          indices,
          endpoint
        )
    }
    
    common_index <- match(
      g,
      genes$gene
    )
    
    if (!is.na(common_index)) {
      
      obs_positions <-
        observed_by_gene[[g]]$aa_position
      
      for (resource in RESOURCES) {
        
        r <- resources[[resource]][[g]]
        
        stopifnot(
          nrow(r) == L,
          identical(
            r$aa_position,
            seq_len(nrow(r))
          )
        )
        
        for (endpoint in ENDPOINTS) {
          
          key <- paste(
            resource,
            endpoint,
            sep = "__"
          )
          
          metric <- get_metric(
            r,
            endpoint
          )
          
          values <- metric[
            ref_positions
          ]
          
          reference_values[
            common_index,
            key
          ] <- summarise_metric(
            values,
            endpoint
          )
          
          observed_values[
            common_index,
            key
          ] <- summarise_metric(
            metric[obs_positions],
            endpoint
          )
          
          if (resource == "InterPro") {
            
            simulations[[key]][common_index, ] <-
              full_interpro_simulations[[endpoint]][i, ]
            
            stopifnot(
              abs(
                reference_values[
                  common_index,
                  key
                ] -
                  original_models[[model]]$
                  reference_matrix[g, endpoint]
              ) < 1e-12
            )
            
          } else {
            
            simulations[[key]][common_index, ] <-
              summarise_draws(
                values,
                indices,
                endpoint
              )
          }
        }
      }
      
      model_manifest[[g]] <- tibble::tibble(
        reference_model = model,
        gene = g,
        group = genes$group[common_index],
        n_observed = n,
        n_reference = length(ref_positions),
        n_simulations = ncol(indices),
        n_draws = length(indices),
        unique_draws = unique_draws,
        same_draws_for_both_resources = TRUE
      )
    }
    
    if (i %% 50L == 0L ||
        i == nrow(original_genes)) {
      
      cat(
        "[SIMULATION]",
        model,
        i,
        "/",
        nrow(original_genes),
        "\n"
      )
    }
  }
  
  # ----------------------------------------------------------
  # Verify exact reconstruction of original InterPro null.
  # ----------------------------------------------------------
  
  full_d <- which(
    original_genes$group == "Discordant"
  )
  
  full_b <- which(
    original_genes$group == "Background"
  )
  
  for (endpoint in ENDPOINTS) {
    
    original <- original_models[[model]]
    
    full_sim <- full_interpro_simulations[[endpoint]]
    
    full_centred <- sweep(
      full_sim,
      1,
      original$reference_matrix[
        original_genes$gene,
        endpoint
      ],
      "-"
    )
    
    reconstructed_raw <-
      apply(
        full_sim[full_d, , drop = FALSE],
        2,
        stats::median
      ) -
      apply(
        full_sim[full_b, , drop = FALSE],
        2,
        stats::median
      )
    
    reconstructed_centred <-
      apply(
        full_centred[full_d, , drop = FALSE],
        2,
        stats::median
      ) -
      apply(
        full_centred[full_b, , drop = FALSE],
        2,
        stats::median
      )
    
    saved <- original$null_distributions %>%
      dplyr::filter(
        .data$endpoint == .env$endpoint
      ) %>%
      dplyr::arrange(replicate)
    
    stopifnot(
      nrow(saved) == N_SIM
    )
    
    raw_error <- max(
      abs(
        reconstructed_raw -
          saved$raw_contrast
      )
    )
    
    centred_error <- max(
      abs(
        reconstructed_centred -
          saved$centred_contrast
      )
    )
    
    qc_key <- paste(
      model,
      endpoint,
      sep = "__"
    )
    
    reference_qc[[qc_key]] <- tibble::tibble(
      reference_model = model,
      endpoint = endpoint,
      maximum_raw_error = raw_error,
      maximum_centred_error = centred_error,
      original_null_reproduced =
        raw_error < 1e-12 &
        centred_error < 1e-12
    )
    
    stopifnot(
      reference_qc[[qc_key]]$
        original_null_reproduced
    )
  }
  
  stopifnot(
    all(is.finite(reference_values)),
    all(is.finite(observed_values)),
    all(
      vapply(
        simulations,
        function(x) all(is.finite(x)),
        logical(1)
      )
    )
  )
  
  simulation_manifest[[model]] <-
    dplyr::bind_rows(model_manifest)
  
  # ----------------------------------------------------------
  # Calculate resource-specific group contrasts.
  # ----------------------------------------------------------
  
  for (resource in RESOURCES) {
    
    for (endpoint in ENDPOINTS) {
      
      key <- paste(
        resource,
        endpoint,
        sep = "__"
      )
      
      obs <- observed_values[, key]
      
      ref <- reference_values[, key]
      
      centred <- obs - ref
      
      sim <- simulations[[key]]
      
      centred_sim <- sweep(
        sim,
        1,
        ref,
        "-"
      )
      
      null <- apply(
        centred_sim,
        2,
        group_contrast
      )
      
      raw_null <- apply(
        sim,
        2,
        group_contrast
      )
      
      observed_t <- group_contrast(
        centred
      )
      
      q <- stats::quantile(
        null,
        c(0.025, 0.5, 0.975),
        type = 7,
        names = FALSE
      )
      
      result_counter <- result_counter + 1L
      
      comparison_results[[result_counter]
      ] <- tibble::tibble(
        reference_model = model,
        resource = resource,
        endpoint = endpoint,
        n_discordant = length(d_index),
        n_background = length(b_index),
        n_discordant_variants = sum(
          genes$n_domain_evaluable_variants[
            d_index
          ]
        ),
        n_background_variants = sum(
          genes$n_domain_evaluable_variants[
            b_index
          ]
        ),
        observed_discordant_median =
          stats::median(obs[d_index]),
        observed_background_median =
          stats::median(obs[b_index]),
        reference_discordant_median =
          stats::median(ref[d_index]),
        reference_background_median =
          stats::median(ref[b_index]),
        centred_discordant_median =
          stats::median(centred[d_index]),
        centred_background_median =
          stats::median(centred[b_index]),
        observed_raw_contrast =
          group_contrast(obs),
        observed_centred_contrast =
          observed_t,
        null_q025 = q[1L],
        null_median = q[2L],
        null_q975 = q[3L],
        empirical_p =
          empirical_p(observed_t, null),
        n_simulations = N_SIM,
        analysis_status =
          "Exploratory annotation sensitivity"
      )
      
      null_results[[result_counter]
      ] <- tibble::tibble(
        reference_model = model,
        resource = resource,
        endpoint = endpoint,
        replicate = seq_len(N_SIM),
        raw_contrast = raw_null,
        centred_contrast = null
      )
      
      gene_results[[result_counter]
      ] <- tibble::tibble(
        reference_model = model,
        resource = resource,
        endpoint = endpoint,
        gene = genes$gene,
        group = genes$group,
        n_observed_variants =
          genes$n_domain_evaluable_variants,
        observed_value = obs,
        reference_value = ref,
        centred_value = centred
      )
    }
  }
  
  rm(
    simulations,
    full_interpro_simulations
  )
  
  invisible(gc())
}

comparison_results <- dplyr::bind_rows(
  comparison_results
)

null_results <- dplyr::bind_rows(
  null_results
)

gene_results <- dplyr::bind_rows(
  gene_results
)

reference_qc <- dplyr::bind_rows(
  reference_qc
)

simulation_manifest <- dplyr::bind_rows(
  simulation_manifest
)

stopifnot(
  nrow(comparison_results) == 12L,
  nrow(null_results) == 120000L,
  nrow(gene_results) ==
    nrow(genes) * 12L,
  nrow(reference_qc) == 6L,
  all(reference_qc$original_null_reproduced),
  nrow(simulation_manifest) ==
    nrow(genes) * 3L,
  all(
    simulation_manifest$
      same_draws_for_both_resources
  )
)

cat("\nCHECK 7: ORIGINAL INTERPRO NULL RECONCILIATION\n")

print(
  reference_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Direct annotation-resource comparisons
#
# Both resources use the same proteins and
# observed variant counts.
#
# Differences are descriptive sensitivity results.
# No separate test of the difference between
# annotation resources is performed.
# ------------------------------------------------------------

resource_comparison <- comparison_results %>%
  dplyr::filter(resource == "InterPro") %>%
  dplyr::transmute(
    reference_model,
    endpoint,
    n_discordant,
    n_background,
    interpro_raw_contrast =
      observed_raw_contrast,
    interpro_centred_contrast =
      observed_centred_contrast,
    interpro_p = empirical_p
  ) %>%
  dplyr::left_join(
    comparison_results %>%
      dplyr::filter(resource == "Pfam") %>%
      dplyr::transmute(
        reference_model,
        endpoint,
        pfam_raw_contrast =
          observed_raw_contrast,
        pfam_centred_contrast =
          observed_centred_contrast,
        pfam_p = empirical_p
      ),
    by = c(
      "reference_model",
      "endpoint"
    )
  ) %>%
  dplyr::mutate(
    difference_in_centred_contrast =
      pfam_centred_contrast -
      interpro_centred_contrast,
    same_direction =
      sign(pfam_centred_contrast) ==
      sign(interpro_centred_contrast)
  )

stopifnot(
  nrow(resource_comparison) == 6L,
  all(is.finite(resource_comparison$pfam_p)),
  all(
    comparison_results$empirical_p > 0 &
      comparison_results$empirical_p <= 1
  )
)

cat("\nCHECK 8: BOUNDARY DISTANCE SENSITIVITY\n")

print(
  resource_comparison %>%
    dplyr::filter(
      endpoint == "boundary_distance"
    ),
  n = Inf,
  width = Inf
)

cat("\nCHECK 9: TERMINAL POSITION SENSITIVITY\n")

print(
  resource_comparison %>%
    dplyr::filter(
      endpoint == "after_last_domain"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_valid_pfam_intervals = nrow(pfam),
  n_pfam_annotated_genes =
    length(pfam_residues),
  n_pfam_coverage_checks_passed =
    sum(
      pfam_architecture_qc$
        coverage_preserved
    ),
  n_original_domain_evaluable_genes =
    nrow(original_genes),
  n_common_genes = nrow(genes),
  n_common_discordant = length(d_index),
  n_common_background = length(b_index),
  n_common_variants =
    sum(genes$n_domain_evaluable_variants),
  n_excluded_genes = nrow(excluded_genes),
  n_reference_models = length(MODELS),
  n_endpoints = length(ENDPOINTS),
  n_annotation_resources = length(RESOURCES),
  n_original_nulls_reproduced =
    sum(reference_qc$original_null_reproduced),
  n_comparison_records =
    nrow(comparison_results),
  n_null_records = nrow(null_results),
  n_simulations = N_SIM,
  same_draws_for_both_resources =
    all(
      simulation_manifest$
        same_draws_for_both_resources
    ),
  multiplicity_adjustment_performed = FALSE,
  new_matching_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(input_paths)),
      input_md5
    )
)

validation_summary$
  pfam_domain_sensitivity_complete <-
  validation_summary$n_valid_pfam_intervals ==
  1420L &
  validation_summary$n_pfam_annotated_genes ==
  349L &
  validation_summary$
  n_pfam_coverage_checks_passed ==
  349L &
  validation_summary$
  n_original_domain_evaluable_genes ==
  301L &
  validation_summary$n_original_nulls_reproduced ==
  6L &
  validation_summary$n_comparison_records ==
  12L &
  validation_summary$n_null_records ==
  120000L &
  validation_summary$
  same_draws_for_both_resources &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

stopifnot(
  isTRUE(
    validation_summary$
      pfam_domain_sensitivity_complete
  )
)

# ------------------------------------------------------------
# 12. Export supplementary table and QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "08g2_pfam_identity_qc.csv" =
    pfam_identity_qc,
  "08g2_pfam_consolidated_intervals.csv" =
    pfam_consolidated,
  "08g2_pfam_architecture_qc.csv" =
    pfam_architecture_qc,
  "08g2_common_population_membership.csv" =
    membership,
  "08g2_common_population_denominators.csv" =
    denominator_qc,
  "08g2_excluded_genes.csv" =
    excluded_genes,
  "08g2_observed_endpoint_reconciliation.csv" =
    interpro_observed_qc,
  "08g2_original_null_reconciliation.csv" =
    reference_qc,
  "08g2_simulation_manifest.csv" =
    simulation_manifest,
  "08g2_gene_level_reference_results.csv" =
    gene_results,
  "08g2_comparison_results.csv" =
    comparison_results,
  "08g2_resource_comparison.csv" =
    resource_comparison,
  "08g2_null_distributions.csv" =
    null_results,
  "08g2_validation_summary.csv" =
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

# ------------------------------------------------------------
# 13. Save authoritative sensitivity cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "Common domain-evaluable proteins with both",
    "InterPro domain-type and Pfam annotations."
  ),
  interpretation = paste(
    "Exploratory alternative annotation sensitivity.",
    "Identical genes and sampled reference positions",
    "are used for both resources.",
    "Pfam is not independent of InterPro.",
    "All reported P-values are nominal."
  ),
  parameters = list(
    seed = SEED,
    n_simulations = N_SIM,
    endpoints = ENDPOINTS,
    resources = RESOURCES,
    reference_models = MODELS,
    R_version = R.version.string,
    gene_order = original_genes$gene
  ),
  input_provenance = tibble::tibble(
    input_file = unname(input_paths),
    md5 = input_md5
  ),
  pfam_original_intervals = pfam,
  pfam_unique_intervals = pfam_unique,
  pfam_consolidated_intervals =
    pfam_consolidated,
  pfam_identity_qc = pfam_identity_qc,
  pfam_architecture_qc =
    pfam_architecture_qc,
  pfam_residues = pfam_residues,
  membership = membership,
  genes = genes,
  excluded_genes = excluded_genes,
  denominator_qc = denominator_qc,
  observed_gene_metrics =
    observed_gene_metrics,
  interpro_observed_qc =
    interpro_observed_qc,
  reference_qc = reference_qc,
  simulation_manifest = simulation_manifest,
  comparison_results = comparison_results,
  resource_comparison = resource_comparison,
  gene_results = gene_results,
  null_results = null_results,
  table_path = TABLE_PATH,
  validation_summary = validation_summary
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
  file.exists(TABLE_PATH),
  identical(
    unname(tools::md5sum(input_paths)),
    input_md5
  )
)

cat("\n============================================\n")
cat("PFAM DOMAIN SENSITIVITY COMPLETE\n")
cat("============================================\n")

cat("\nValid Pfam intervals: 1420\n")
cat("Pfam-annotated proteins: 349\n")
cat("Coverage preservation checks: 349/349\n")

cat(
  "Common analytical population:",
  nrow(genes),
  "\n"
)

cat("Original InterPro nulls reproduced: 6/6\n")
cat("Reference models: 3\n")
cat("Annotation resources: 2\n")
cat("Endpoints: 2\n")
cat("Comparison records: 12\n")
cat("Identical draws for both resources: TRUE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

cat("\nSupplementary table:\n")
cat(TABLE_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
