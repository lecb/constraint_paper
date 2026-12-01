
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08f.3: EMPIRICAL SYNONYMOUS DOMAIN REFERENCE
#
# Reference population:
#   213775 validated constraint-aligned synonymous SNVs
#   across 360 representative transcripts.
#
# Analytical population:
#   301 domain-evaluable genes
#   31 Discordant / 270 Background
#   2780 observed stop-gained SNVs
#
# Sample distinct observed synonymous SNVs without
# replacement, preserving gene-specific variant counts.
#
# Preserve the five endpoints from Module 08f.2b.
#
# This is an empirical positional reference, NOT a
# calibrated mutation-rate-adjusted nonsense-SNV null.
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

VARIANT_PATH <- file.path(
  CACHE_DIR,
  "06_constraint_aligned_variants_final.rds"
)

POSITION_REFERENCE_PATH <- file.path(
  CACHE_DIR,
  "07_synonymous_positional_reference.rds"
)

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

OBSERVED_PATH <- file.path(
  CACHE_DIR,
  "08_observed_variant_domain_context.rds"
)

UNIFORM_PATH <- file.path(
  CACHE_DIR,
  "08_uniform_residue_architecture_null.rds"
)

OPPORTUNITY_PATH <- file.path(
  CACHE_DIR,
  "08_stop_snv_opportunity_null.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_synonymous_domain_reference.rds"
)

TABLE_PATH <- file.path(
  TABLE_DIR,
  "Table_S22_synonymous_domain_reference.csv"
)

N_SIM <- 10000L
RANDOM_SEED <- 42L

input_paths <- c(
  VARIANT_PATH,
  POSITION_REFERENCE_PATH,
  ARCHITECTURE_PATH,
  OBSERVED_PATH,
  UNIFORM_PATH,
  OPPORTUNITY_PATH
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
# 2. Load validated inputs
# ------------------------------------------------------------

variant_data <- readRDS(VARIANT_PATH)

position_reference <- readRDS(
  POSITION_REFERENCE_PATH
)

architecture <- readRDS(ARCHITECTURE_PATH)

observed <- readRDS(OBSERVED_PATH)

uniform <- readRDS(UNIFORM_PATH)

opportunity <- readRDS(OPPORTUNITY_PATH)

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
  )
)

synonymous <- variant_data$primary_synonymous

all_genes <- observed$gene_summary

genes <- all_genes %>%
  dplyr::filter(observed_domain_evaluable) %>%
  dplyr::arrange(gene)

residue_reference <- architecture$residue_architecture

stopifnot(
  
  nrow(synonymous) == 213775L,
  
  nrow(all_genes) == 360L,
  
  nrow(genes) == 301L,
  
  sum(genes$group == "Discordant") == 31L,
  
  sum(genes$group == "Background") == 270L,
  
  sum(
    genes$n_domain_evaluable_variants
  ) == 2780L,
  
  identical(
    genes$gene,
    opportunity$genes$gene
  ),
  
  identical(
    genes$gene,
    uniform$genes$gene
  ),
  
  !anyDuplicated(
    synonymous[
      c("requested_gene", "variant_id")
    ]
  ),
  
  all(
    synonymous$Consequence ==
      "synonymous_variant"
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Reconstruct synonymous protein positions
#
# CDS positions are 1-based nucleotide coordinates.
# Protein position = ceiling(CDS position / 3).
#
# Reconcile against archived VEP Protein_position.
# ------------------------------------------------------------

parse_integer <- function(x) {
  
  x <- as.character(x)
  
  valid <- !is.na(x) &
    grepl("^[0-9]+$", x)
  
  result <- rep(
    NA_integer_,
    length(x)
  )
  
  result[valid] <- as.integer(
    x[valid]
  )
  
  result
}

syn_positions <- synonymous %>%
  
  dplyr::transmute(
    
    gene = requested_gene,
    
    transcript = requested_transcript,
    
    group = as.character(group),
    
    variant_id,
    
    Feature,
    
    vep_protein_id = sub(
      "\\.[0-9]+$",
      "",
      as.character(ENSP)
    ),
    
    cds_position =
      parse_integer(CDS_position),
    
    vep_protein_position =
      parse_integer(Protein_position)
  ) %>%
  
  dplyr::left_join(
    
    architecture$protein_reference %>%
      
      dplyr::select(
        gene,
        transcript,
        protein_id,
        versioned_protein_id,
        protein_length_aa
      ),
    
    by = c(
      "gene",
      "transcript"
    )
  ) %>%
  
  dplyr::mutate(
    
    aa_position = as.integer(
      ceiling(cds_position / 3)
    ),
    
    relative_position =
      aa_position / protein_length_aa,
    
    transcript_matches =
      
      sub(
        "\\.[0-9]+$",
        "",
        as.character(Feature)
      ) ==
      
      sub(
        "\\.[0-9]+$",
        "",
        transcript
      ),
    
    protein_identity_matches =
      
      vep_protein_id ==
      protein_id,
    
    cds_position_in_bounds =
      
      !is.na(cds_position) &
      
      cds_position >= 1L &
      
      cds_position <=
      protein_length_aa * 3L,
    
    protein_position_in_bounds =
      
      !is.na(aa_position) &
      
      aa_position >= 1L &
      
      aa_position <=
      protein_length_aa,
    
    protein_position_matches =
      
      aa_position ==
      vep_protein_position,
    
    position_verified =
      
      transcript_matches &
      
      protein_identity_matches &
      
      cds_position_in_bounds &
      
      protein_position_in_bounds &
      
      protein_position_matches
  )

position_problems <- syn_positions %>%
  
  dplyr::filter(
    
    is.na(position_verified) |
      
      !position_verified
  )

position_qc <- syn_positions %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_transcript_matches =
      
      sum(
        transcript_matches,
        na.rm = TRUE
      ),
    
    n_protein_identity_matches =
      
      sum(
        protein_identity_matches,
        na.rm = TRUE
      ),
    
    n_position_matches =
      
      sum(
        protein_position_matches,
        na.rm = TRUE
      ),
    
    n_verified =
      
      sum(
        position_verified,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 2: SYNONYMOUS POSITION VERIFICATION\n")

print(
  position_qc,
  width = Inf
)

readr::write_csv(
  
  position_problems,
  
  file.path(
    QC_DIR,
    "08f3_synonymous_position_problems.csv"
  )
)

if (nrow(position_problems) > 0L) {
  
  print(
    head(position_problems, 20),
    width = Inf
  )
  
  stop(
    "Synonymous position verification requires review."
  )
}

stopifnot(
  
  nrow(syn_positions) == 213775L,
  
  all(syn_positions$position_verified),
  
  sum(
    syn_positions$group == "Discordant"
  ) == 36320L,
  
  sum(
    syn_positions$group == "Background"
  ) == 177455L
)

# ------------------------------------------------------------
# 4. Reconcile synonymous counts against frozen
#    constraint-aligned variant population
# ------------------------------------------------------------

syn_counts <- syn_positions %>%
  
  dplyr::count(
    gene,
    group,
    name = "n_synonymous"
  )

frozen_counts <- variant_data$gene_reconciliation %>%
  
  dplyr::select(
    gene,
    group,
    frozen_synonymous
  )

count_qc <- frozen_counts %>%
  
  dplyr::left_join(
    
    syn_counts,
    
    by = c("gene", "group")
  ) %>%
  
  dplyr::mutate(
    
    n_synonymous =
      
      dplyr::coalesce(
        n_synonymous,
        0L
      ),
    
    counts_match =
      
      n_synonymous ==
      frozen_synonymous
  )

stopifnot(
  
  nrow(count_qc) == 360L,
  
  all(count_qc$counts_match),
  
  sum(count_qc$n_synonymous) == 213775L
)

# ------------------------------------------------------------
# 5. Reconcile Module 07 positional summaries
# ------------------------------------------------------------

recalculated_positions <- syn_positions %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    recalculated_n_synonymous =
      dplyr::n(),
    
    recalculated_median_rel_pos =
      
      stats::median(
        relative_position
      ),
    
    recalculated_proportion_early =
      
      mean(
        relative_position < 1 / 3
      ),
    
    .groups = "drop"
  )

# Inspect the preserved Module 07 summary schema.
# Match exact known fields where available.

previous_summary <-
  position_reference$syn_gene_summary %>%
  
  dplyr::rename(
    
    gene = requested_gene,
    
    transcript = requested_transcript
  )

cat("\nCHECK 3A: MODULE 07 REFERENCE SCHEMA\n")

print(names(previous_summary))

stopifnot(
  
  is.data.frame(previous_summary),
  
  "gene" %in% names(previous_summary),
  
  !anyDuplicated(previous_summary$gene),
  
  setequal(
    previous_summary$gene,
    recalculated_positions$gene
  )
)

# Identify supported column names without guessing
# between multiple competing fields.

find_summary_column <- function(
    candidates,
    available
) {
  
  hits <- intersect(
    candidates,
    available
  )
  
  if (length(hits) != 1L) {
    
    stop(
      "Module 07 summary field requires review: ",
      paste(candidates, collapse = ", ")
    )
  }
  
  hits[[1]]
}

previous_median_column <- find_summary_column(
  
  c(
    "median_syn_rel_pos",
    "median_synonymous_rel_pos",
    "syn_median_rel_pos",
    "median_syn_pos",
    "median_rel_pos",
    "syn_median_position",
    "median_synonymous_position"
  ),
  
  names(previous_summary)
)

previous_early_column <- find_summary_column(
  
  c(
    "proportion_syn_early",
    "proportion_synonymous_early",
    "syn_proportion_early",
    "proportion_early",
    "syn_early_fraction",
    "synonymous_early_fraction"
  ),
  
  names(previous_summary)
)

# Independently reconcile synonymous variant counts
# against the saved Module 07 summaries.

module07_count_qc <- recalculated_positions %>%
  
  dplyr::left_join(
    
    previous_summary %>%
      
      dplyr::select(
        gene,
        n_synonymous_validated
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    counts_match =
      
      recalculated_n_synonymous ==
      n_synonymous_validated
  )

stopifnot(
  
  nrow(module07_count_qc) == 360L,
  
  all(module07_count_qc$counts_match),
  
  sum(
    module07_count_qc$n_synonymous_validated
  ) == 213775L
)

cat("\nModule 07 synonymous count matches: 360/360\n")

readr::write_csv(
  
  module07_count_qc,
  
  file.path(
    QC_DIR,
    "08f3_module07_count_reconciliation.csv"
  )
)

previous_reference <- previous_summary %>%
  
  dplyr::transmute(
    
    gene,
    
    previous_median =
      
      .data[[previous_median_column]],
    
    previous_early =
      
      .data[[previous_early_column]]
  )

position_reconciliation <-
  
  recalculated_positions %>%
  
  dplyr::left_join(
    
    previous_reference,
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    median_matches =
      
      abs(
        
        recalculated_median_rel_pos -
          
          previous_median
        
      ) < 1e-12,
    
    early_fraction_matches =
      
      abs(
        
        recalculated_proportion_early -
          
          previous_early
        
      ) < 1e-12
  )

stopifnot(
  
  nrow(position_reconciliation) == 360L,
  
  all(
    position_reconciliation$median_matches
  ),
  
  all(
    position_reconciliation$
      early_fraction_matches
  )
)

cat("\nCHECK 3: FROZEN SYNONYMOUS RECONCILIATION\n")

cat("Exact synonymous count matches: 360/360\n")

cat("Module 07 median position matches: 360/360\n")

cat("Module 07 early fraction matches: 360/360\n")

# ------------------------------------------------------------
# 6. Define empirical synonymous reference population
#
# Exclude initiating codons to maintain compatibility
# with the internal stop-generating SNV analysis.
#
# Retain a complete inventory of exclusions.
# ------------------------------------------------------------

syn_positions <- syn_positions %>%
  
  dplyr::left_join(
    
    all_genes %>%
      
      dplyr::select(
        
        gene,
        
        has_domain_annotation,
        
        observed_domain_evaluable,
        
        n_domain_evaluable_variants
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    initiating_codon =
      aa_position == 1L,
    
    reference_eligible =
      
      observed_domain_evaluable &
      
      !initiating_codon
  )

stopifnot(
  
  !anyNA(
    syn_positions$reference_eligible
  )
)

syn_reference <- syn_positions %>%
  
  dplyr::filter(
    reference_eligible
  ) %>%
  
  dplyr::arrange(
    gene,
    variant_id
  )

syn_inventory <- syn_positions %>%
  
  dplyr::group_by(
    gene,
    group
  ) %>%
  
  dplyr::summarise(
    
    n_original_synonymous =
      dplyr::n(),
    
    n_initiating_codon =
      sum(initiating_codon),
    
    n_reference_eligible =
      sum(reference_eligible),
    
    .groups = "drop"
  ) %>%
  
  dplyr::left_join(
    
    all_genes %>%
      
      dplyr::select(
        
        gene,
        
        observed_domain_evaluable,
        
        n_domain_evaluable_variants
      ),
    
    by = "gene"
  )

analysis_inventory <- syn_inventory %>%
  
  dplyr::filter(
    observed_domain_evaluable
  ) %>%
  
  dplyr::arrange(gene)

stopifnot(
  
  nrow(syn_inventory) == 360L,
  
  nrow(analysis_inventory) == 301L,
  
  identical(
    analysis_inventory$gene,
    genes$gene
  ),
  
  all(
    
    analysis_inventory$n_reference_eligible >=
      
      analysis_inventory$
      n_domain_evaluable_variants
  ),
  
  sum(
    analysis_inventory$
      n_domain_evaluable_variants
  ) == 2780L,
  
  sum(
    analysis_inventory$n_reference_eligible
  ) == nrow(syn_reference)
)

denominator_qc <- analysis_inventory %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    median_synonymous_per_gene =
      
      stats::median(
        n_reference_eligible
      ),
    
    minimum_synonymous_per_gene =
      
      min(
        n_reference_eligible
      ),
    
    n_original_synonymous =
      sum(n_original_synonymous),
    
    n_initiating_codon_excluded =
      sum(n_initiating_codon),
    
    n_reference_synonymous =
      sum(n_reference_eligible),
    
    n_observed_stop_gained =
      
      sum(
        n_domain_evaluable_variants
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 4: EMPIRICAL REFERENCE DENOMINATORS\n")

print(
  denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 7. Preserve endpoint definitions from Module 08f.2b
# ------------------------------------------------------------

endpoint_spec <- opportunity$endpoint_spec

N_ENDPOINTS <- nrow(endpoint_spec)

stopifnot(
  
  N_ENDPOINTS == 5L,
  
  identical(
    
    endpoint_spec$endpoint,
    
    c(
      "boundary_distance",
      "domain_overlap",
      "after_last_domain",
      "downstream_coverage",
      "mean_downstream_coverage"
    )
  ),
  
  all(
    
    endpoint_spec$observed_column %in%
      
      names(genes)
  )
)

calculate_summary <- function(x, summary_type) {
  
  stopifnot(
    
    length(x) > 0L,
    
    all(is.finite(x))
  )
  
  if (summary_type == "median") {
    
    return(stats::median(x))
  }
  
  if (summary_type == "mean") {
    
    return(mean(x))
  }
  
  stop("Unknown summary type.")
}

# ------------------------------------------------------------
# 8. Annotate synonymous reference positions against
#    validated residue-level domain architecture
# ------------------------------------------------------------

syn_by_gene <- split(
  
  syn_reference,
  
  syn_reference$gene
)

reference_metrics <- setNames(
  
  vector(
    "list",
    nrow(genes)
  ),
  
  genes$gene
)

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

annotated_synonymous <- vector(
  
  "list",
  
  nrow(genes)
)

for (i in seq_len(nrow(genes))) {
  
  g <- genes$gene[[i]]
  
  s <- syn_by_gene[[g]]
  
  r <- residue_reference[[g]]
  
  stopifnot(
    
    nrow(s) ==
      
      analysis_inventory$
      n_reference_eligible[[i]],
    
    nrow(r) ==
      genes$protein_length_aa[[i]],
    
    all(s$aa_position > 1L),
    
    all(
      s$aa_position <= nrow(r)
    ),
    
    identical(
      r$aa_position,
      seq_len(nrow(r))
    )
  )
  
  metrics <- setNames(
    
    lapply(
      
      seq_len(N_ENDPOINTS),
      
      function(j) {
        
        values <- r[[
          
          endpoint_spec$residue_column[[j]]
          
        ]][s$aa_position]
        
        stopifnot(
          
          length(values) == nrow(s),
          
          all(is.finite(values))
        )
        
        as.numeric(values)
      }
    ),
    
    endpoint_spec$endpoint
  )
  
  reference_metrics[[g]] <- metrics
  
  annotated_synonymous[[i]] <-
    
    dplyr::bind_cols(
      
      s,
      
      tibble::as_tibble(metrics)
    )
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    reference_matrix[i, j] <-
      
      calculate_summary(
        
        metrics[[nm]],
        
        endpoint_spec$summary_type[[j]]
      )
    
    observed_matrix[i, j] <-
      
      genes[[
        
        endpoint_spec$observed_column[[j]]
        
      ]][[i]]
  }
}

annotated_synonymous <- dplyr::bind_rows(
  
  annotated_synonymous
)

stopifnot(
  
  nrow(annotated_synonymous) ==
    nrow(syn_reference),
  
  all(is.finite(reference_matrix)),
  
  all(is.finite(observed_matrix)),
  
  identical(
    
    dimnames(observed_matrix),
    
    dimnames(opportunity$observed_matrix)
  ),
  
  all(
    
    abs(
      
      observed_matrix -
        
        opportunity$observed_matrix
      
    ) < 1e-12
  )
)

cat("\nCHECK 5: SYNONYMOUS DOMAIN ANNOTATION\n")

cat(
  
  "Annotated synonymous reference SNVs:",
  
  nrow(annotated_synonymous),
  
  "\n"
)

cat("Observed endpoint reconciliation: 1505/1505\n")

# ------------------------------------------------------------
# 9. Compare protein-specific reference statistics
# ------------------------------------------------------------

reference_comparison <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      tibble::tibble(
        
        gene =
          genes$gene,
        
        group =
          genes$group,
        
        endpoint =
          endpoint_spec$endpoint[[j]],
        
        n_observed_variants =
          
          genes$n_domain_evaluable_variants,
        
        n_reference_synonymous =
          
          analysis_inventory$
          n_reference_eligible,
        
        observed_value =
          observed_matrix[, j],
        
        uniform_residue_reference =
          
          opportunity$
          uniform_reference_matrix[, j],
        
        stop_snv_opportunity_reference =
          
          opportunity$reference_matrix[, j],
        
        synonymous_reference =
          
          reference_matrix[, j]
      )
    }
  )
)

reference_group_qc <- reference_comparison %>%
  
  dplyr::group_by(
    endpoint,
    group
  ) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    median_uniform_reference =
      
      stats::median(
        uniform_residue_reference
      ),
    
    median_stop_snv_reference =
      
      stats::median(
        stop_snv_opportunity_reference
      ),
    
    median_synonymous_reference =
      
      stats::median(
        synonymous_reference
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 6: COMPARISON OF REFERENCE STATISTICS\n")

print(
  
  reference_group_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Define observed centred contrasts
# ------------------------------------------------------------

observed_centred <-
  
  observed_matrix -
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
# 11. Sampling helpers
#
# Sample distinct synonymous alleles without
# replacement within each gene and replicate.
#
# Different synonymous variants at the same
# amino acid position remain distinct alleles.
# ------------------------------------------------------------

sample_reference <- function(
    
  n_reference,
  
  n_observed,
  
  n_replicates
  
) {
  
  stopifnot(
    
    n_observed >= 1L,
    
    n_observed <= n_reference
  )
  
  matrix(
    
    replicate(
      
      n_replicates,
      
      sample.int(
        
        n_reference,
        
        n_observed,
        
        replace = FALSE
      )
    ),
    
    nrow = n_observed,
    
    ncol = n_replicates
  )
}

summarise_draws <- function(
    
  values,
  
  indices,
  
  summary_type
  
) {
  
  sampled_values <- matrix(
    
    values[as.vector(indices)],
    
    nrow = nrow(indices),
    
    ncol = ncol(indices)
  )
  
  if (summary_type == "mean") {
    
    return(colMeans(sampled_values))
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

# Unit tests.

set.seed(100L)

toy <- sample_reference(
  10L,
  5L,
  100L
)

stopifnot(
  
  identical(
    dim(toy),
    c(5L, 100L)
  ),
  
  all(
    
    apply(
      
      toy,
      
      2,
      
      function(x) !anyDuplicated(x)
    )
  )
)

toy_single <- sample_reference(
  10L,
  1L,
  100L
)

stopifnot(
  
  identical(
    dim(toy_single),
    c(1L, 100L)
  )
)

toy_complete <- sample_reference(
  5L,
  5L,
  100L
)

stopifnot(
  
  all(
    
    summarise_draws(
      1:5,
      toy_complete,
      "median"
    ) == 3
  ),
  
  all(
    
    summarise_draws(
      1:5,
      toy_complete,
      "mean"
    ) == 3
  )
)

cat("\nCHECK 7: SAMPLING HELPER TESTS PASSED\n")

# ------------------------------------------------------------
# 12. Simulate empirical synonymous reference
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
  
  n_reference <-
    
    analysis_inventory$
    n_reference_eligible[[i]]
  
  n_observed <-
    
    genes$n_domain_evaluable_variants[[i]]
  
  indices <- sample_reference(
    
    n_reference = n_reference,
    
    n_observed = n_observed,
    
    n_replicates = N_SIM
  )
  
  all_draws_unique <- all(
    
    apply(
      
      indices,
      
      2,
      
      function(x) !anyDuplicated(x)
    )
  )
  
  stopifnot(
    
    nrow(indices) == n_observed,
    
    ncol(indices) == N_SIM,
    
    all(indices >= 1L),
    
    all(indices <= n_reference),
    
    all_draws_unique
  )
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    simulation_matrices[[nm]][i, ] <-
      
      summarise_draws(
        
        values =
          reference_metrics[[g]][[nm]],
        
        indices =
          indices,
        
        summary_type =
          
          endpoint_spec$summary_type[[j]]
      )
  }
  
  simulation_manifest[[i]] <- tibble::tibble(
    
    gene = g,
    
    group =
      genes$group[[i]],
    
    n_reference_synonymous =
      n_reference,
    
    observed_variant_count =
      n_observed,
    
    simulated_variants_per_replicate =
      nrow(indices),
    
    n_replicates =
      ncol(indices),
    
    n_total_sampled_synonymous =
      length(indices),
    
    all_draws_unique =
      all_draws_unique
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
    
    simulation_manifest$
      all_draws_unique
  ),
  
  all(
    
    simulation_manifest$
      observed_variant_count ==
      
      simulation_manifest$
      simulated_variants_per_replicate
  ),
  
  all(
    
    simulation_manifest$n_replicates ==
      N_SIM
  ),
  
  sum(
    
    simulation_manifest$
      n_total_sampled_synonymous
    
  ) == 27800000,
  
  all(
    
    vapply(
      
      simulation_matrices,
      
      function(x) {
        
        identical(
          dim(x),
          c(301L, N_SIM)
        ) && all(is.finite(x))
      },
      
      logical(1)
    )
  )
)

cat("\nCHECK 8: SIMULATION COMPLETENESS\n")

print(
  
  simulation_manifest %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      n_observed_variants =
        
        sum(observed_variant_count),
      
      n_sampled_synonymous =
        
        sum(n_total_sampled_synonymous),
      
      all_draws_unique =
        all(all_draws_unique),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Construct group-level null distributions
# ------------------------------------------------------------

null_distributions <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      sim <- simulation_matrices[[nm]]
      
      centred <- sweep(
        
        sim,
        
        1,
        
        reference_matrix[, j],
        
        "-"
      )
      
      raw_d <- apply(
        
        sim[
          discordant_index,
          ,
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      raw_b <- apply(
        
        sim[
          background_index,
          ,
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      centred_d <- apply(
        
        centred[
          discordant_index,
          ,
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      centred_b <- apply(
        
        centred[
          background_index,
          ,
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      tibble::tibble(
        
        endpoint = nm,
        
        replicate =
          seq_len(N_SIM),
        
        raw_discordant_median =
          raw_d,
        
        raw_background_median =
          raw_b,
        
        raw_contrast =
          raw_d - raw_b,
        
        centred_discordant_median =
          centred_d,
        
        centred_background_median =
          centred_b,
        
        centred_contrast =
          centred_d - centred_b
      )
    }
  )
)

stopifnot(
  
  nrow(null_distributions) == 50000L,
  
  all(
    
    is.finite(
      null_distributions$centred_contrast
    )
  )
)

# ------------------------------------------------------------
# 14. Empirical P-values
#
# Same equal-tail method as preceding analyses.
# Inclusive tails and +1 correction.
# ------------------------------------------------------------

empirical_p <- function(obs, null) {
  
  B <- length(null)
  
  p_lower <- (
    
    1 + sum(null <= obs)
    
  ) / (B + 1)
  
  p_upper <- (
    
    1 + sum(null >= obs)
    
  ) / (B + 1)
  
  c(
    
    p_lower = p_lower,
    
    p_upper = p_upper,
    
    p_two_sided =
      
      min(
        1,
        2 * min(p_lower, p_upper)
      )
  )
}

stopifnot(
  
  isTRUE(
    
    all.equal(
      
      unname(
        
        empirical_p(
          10,
          1:9
        )["p_two_sided"]
      ),
      
      0.2
    )
  )
)

# ------------------------------------------------------------
# 15. Construct group comparisons
# ------------------------------------------------------------

comparison_results <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      null <- null_distributions %>%
        
        dplyr::filter(endpoint == nm)
      
      obs <-
        
        observed_centred_contrast[[nm]]
      
      p <- empirical_p(
        
        obs,
        
        null$centred_contrast
      )
      
      q <- stats::quantile(
        
        null$centred_contrast,
        
        c(0.025, 0.5, 0.975),
        
        type = 7,
        
        names = FALSE
      )
      
      raw_q <- stats::quantile(
        
        null$raw_contrast,
        
        c(0.025, 0.5, 0.975),
        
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
          raw_q[[1]],
        
        raw_null_median =
          raw_q[[2]],
        
        raw_null_q975 =
          raw_q[[3]],
        
        observed_centred_contrast =
          obs,
        
        centred_null_q025 =
          q[[1]],
        
        centred_null_median =
          q[[2]],
        
        centred_null_q975 =
          q[[3]],
        
        deviation_from_null_median =
          obs - q[[2]],
        
        centred_null_sd =
          
          stats::sd(
            null$centred_contrast
          ),
        
        n_distinct_null_statistics =
          
          dplyr::n_distinct(
            
            round(
              null$centred_contrast,
              12L
            )
          ),
        
        central_null_interval_degenerate =
          
          abs(q[[3]] - q[[1]]) < 1e-12,
        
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
  )
)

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
  
  nrow(comparison_results) == 5L,
  
  length(secondary_index) == 3L,
  
  all(comparison_results$empirical_p > 0),
  
  all(comparison_results$empirical_p <= 1)
)

cat("\nCHECK 9: RAW AND SYNONYMOUS-CENTRED CONTRASTS\n")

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

cat("\nCHECK 10: SYNONYMOUS REFERENCE EMPIRICAL TESTS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      analysis_status,
      
      observed_centred_contrast,
      
      centred_null_q025,
      
      centred_null_median,
      
      centred_null_q975,
      
      empirical_p,
      
      p_BH_secondary,
      
      central_null_interval_degenerate
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 16. Compare all three reference models
# ------------------------------------------------------------

reference_model_comparison <-
  
  comparison_results %>%
  
  dplyr::select(
    
    endpoint,
    
    label,
    
    analysis_status,
    
    observed_raw_contrast,
    
    synonymous_centred_contrast =
      observed_centred_contrast,
    
    synonymous_null_q025 =
      centred_null_q025,
    
    synonymous_null_median =
      centred_null_median,
    
    synonymous_null_q975 =
      centred_null_q975,
    
    synonymous_empirical_p =
      empirical_p,
    
    synonymous_p_BH_secondary =
      p_BH_secondary,
    
    synonymous_degenerate_interval =
      central_null_interval_degenerate
  ) %>%
  
  dplyr::left_join(
    
    opportunity$reference_model_comparison %>%
      
      dplyr::select(
        
        -label,
        
        -analysis_status,
        
        -observed_raw_contrast
      ),
    
    by = "endpoint"
  )

stopifnot(
  
  nrow(reference_model_comparison) == 5L,
  
  all(
    
    abs(
      
      comparison_results$observed_raw_contrast -
        
        opportunity$comparison_results$
        observed_raw_contrast
      
    ) < 1e-12
  )
)

cat("\nCHECK 11: ALL THREE REFERENCE MODELS\n")

print(
  
  reference_model_comparison %>%
    
    dplyr::select(
      
      endpoint,
      
      observed_raw_contrast,
      
      uniform_centred_contrast,
      
      opportunity_centred_contrast,
      
      synonymous_centred_contrast,
      
      uniform_empirical_p,
      
      opportunity_empirical_p,
      
      synonymous_empirical_p
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 17. Gene-level empirical reference summaries
# ------------------------------------------------------------

gene_reference_results <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      sim <- simulation_matrices[[nm]]
      
      q <- t(
        
        apply(
          
          sim,
          
          1,
          
          stats::quantile,
          
          probs = c(0.025, 0.5, 0.975),
          
          type = 7,
          
          names = FALSE
        )
      )
      
      tibble::tibble(
        
        gene =
          genes$gene,
        
        group =
          genes$group,
        
        endpoint = nm,
        
        protein_length_aa =
          genes$protein_length_aa,
        
        n_observed_variants =
          
          genes$n_domain_evaluable_variants,
        
        n_reference_synonymous =
          
          analysis_inventory$
          n_reference_eligible,
        
        observed_value =
          observed_matrix[, j],
        
        synonymous_reference =
          reference_matrix[, j],
        
        architecture_centred_value =
          observed_centred[, j],
        
        finite_sample_null_mean =
          rowMeans(sim),
        
        finite_sample_null_q025 =
          q[, 1],
        
        finite_sample_null_median =
          q[, 2],
        
        finite_sample_null_q975 =
          q[, 3],
        
        finite_sample_null_sd =
          
          apply(
            sim,
            1,
            stats::sd
          ),
        
        observed_minus_finite_sample_median =
          
          observed_matrix[, j] - q[, 2]
      )
    }
  )
)

stopifnot(
  
  nrow(gene_reference_results) == 1505L,
  
  !anyDuplicated(
    
    gene_reference_results[
      c("gene", "endpoint")
    ]
  )
)

# ------------------------------------------------------------
# 18. Monte Carlo stability
# ------------------------------------------------------------

half_B <- N_SIM %/% 2L

monte_carlo_qc <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      null <- null_distributions %>%
        
        dplyr::filter(endpoint == nm) %>%
        
        dplyr::arrange(replicate)
      
      obs <- observed_centred_contrast[[nm]]
      
      p1 <- empirical_p(
        
        obs,
        
        null$centred_contrast[
          seq_len(half_B)
        ]
      )
      
      p2 <- empirical_p(
        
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
        
        p_first_half =
          unname(p1["p_two_sided"]),
        
        p_second_half =
          unname(p2["p_two_sided"]),
        
        p_full =
          
          comparison_results$empirical_p[
            comparison_results$endpoint == nm
          ],
        
        absolute_half_difference =
          
          abs(
            
            unname(p1["p_two_sided"]) -
              
              unname(p2["p_two_sided"])
          )
      )
    }
  )
)

cat("\nCHECK 12: MONTE CARLO STABILITY\n")

print(
  
  monte_carlo_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 19. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(all_genes),
  
  n_original_synonymous =
    nrow(syn_positions),
  
  n_synonymous_positions_verified =
    
    sum(
      syn_positions$position_verified
    ),
  
  n_frozen_count_matches =
    sum(count_qc$counts_match),
  
  n_module07_position_matches =
    
    sum(
      
      position_reconciliation$median_matches &
        
        position_reconciliation$
        early_fraction_matches
    ),
  
  n_domain_evaluable_genes =
    nrow(genes),
  
  n_discordant =
    length(discordant_index),
  
  n_background =
    length(background_index),
  
  n_observed_stop_gained =
    
    sum(
      genes$n_domain_evaluable_variants
    ),
  
  n_synonymous_reference_variants =
    nrow(syn_reference),
  
  n_endpoints =
    N_ENDPOINTS,
  
  n_simulations =
    N_SIM,
  
  n_total_sampled_synonymous =
    
    sum(
      
      simulation_manifest$
        n_total_sampled_synonymous
    ),
  
  n_observed_endpoint_matches =
    
    sum(
      
      abs(
        
        observed_matrix -
          
          opportunity$observed_matrix
        
      ) < 1e-12
    ),
  
  n_null_contrast_records =
    nrow(null_distributions),
  
  all_draws_unique =
    
    all(
      simulation_manifest$all_draws_unique
    ),
  
  all_gene_variant_counts_preserved =
    
    all(
      
      simulation_manifest$
        observed_variant_count ==
        
        simulation_manifest$
        simulated_variants_per_replicate
    ),
  
  initiating_codons_excluded =
    TRUE,
  
  sampling_without_replacement =
    TRUE,
  
  calibrated_mutation_rate_adjustment =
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
  synonymous_domain_reference_complete <-
  
  validation_summary$n_original_genes == 360L &
  
  validation_summary$n_original_synonymous ==
  213775L &
  
  validation_summary$
  n_synonymous_positions_verified ==
  213775L &
  
  validation_summary$n_frozen_count_matches ==
  360L &
  
  validation_summary$
  n_module07_position_matches ==
  360L &
  
  validation_summary$n_domain_evaluable_genes ==
  301L &
  
  validation_summary$n_discordant == 31L &
  
  validation_summary$n_background == 270L &
  
  validation_summary$n_observed_stop_gained ==
  2780L &
  
  validation_summary$n_endpoints == 5L &
  
  validation_summary$n_simulations == 10000L &
  
  validation_summary$n_total_sampled_synonymous ==
  27800000 &
  
  validation_summary$n_observed_endpoint_matches ==
  1505L &
  
  validation_summary$n_null_contrast_records ==
  50000L &
  
  validation_summary$all_draws_unique &
  
  validation_summary$
  all_gene_variant_counts_preserved &
  
  validation_summary$original_inputs_unchanged

cat("\nCHECK 13: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 20. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08f3_synonymous_position_qc.csv" =
    position_qc,
  
  "08f3_frozen_count_reconciliation.csv" =
    count_qc,
  
  "08f3_module07_position_reconciliation.csv" =
    position_reconciliation,
  
  "08f3_synonymous_reference_inventory.csv" =
    syn_inventory,
  
  "08f3_reference_denominators.csv" =
    denominator_qc,
  
  "08f3_reference_model_gene_comparisons.csv" =
    reference_comparison,
  
  "08f3_reference_model_group_summary.csv" =
    reference_group_qc,
  
  "08f3_simulation_manifest.csv" =
    simulation_manifest,
  
  "08f3_null_distributions.csv" =
    null_distributions,
  
  "08f3_comparison_results.csv" =
    comparison_results,
  
  "08f3_all_reference_model_comparisons.csv" =
    reference_model_comparison,
  
  "08f3_gene_level_reference_results.csv" =
    gene_reference_results,
  
  "08f3_monte_carlo_stability.csv" =
    monte_carlo_qc,
  
  "08f3_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

stopifnot(
  
  isTRUE(
    
    validation_summary$
      synonymous_domain_reference_complete
  )
)

# ------------------------------------------------------------
# 21. Export supplementary table
# ------------------------------------------------------------

readr::write_csv(
  
  comparison_results,
  
  TABLE_PATH
)

# ------------------------------------------------------------
# 22. Save authoritative reference cache
# ------------------------------------------------------------

result <- list(
  
  analytical_population = paste(
    
    "301 domain-evaluable representative genes;",
    
    "31 Discordant and 270 Background;",
    
    "2780 observed stop-gained SNVs."
  ),
  
  reference_definition = paste(
    
    "Observed constraint-aligned synonymous SNVs",
    
    "within the same representative transcripts.",
    
    "Initiating codons excluded."
  ),
  
  null_definition = paste(
    
    "Within each gene, sample distinct synonymous",
    
    "SNVs without replacement, preserving the",
    
    "observed stop-gained variant count."
  ),
  
  interpretation = paste(
    
    "Empirical positional reference incorporating",
    
    "some aspects of observed mutation and",
    
    "ascertainment.",
    
    "Not a calibrated nonsense-SNV mutation model."
  ),
  
  parameters = list(
    
    n_simulations = N_SIM,
    
    seed = RANDOM_SEED,
    
    RNG_kind = RNGkind(),
    
    R_version = R.version.string,
    
    sampling_with_replacement = FALSE,
    
    gene_order = genes$gene,
    
    reference_order =
      "Gene, variant identifier"
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  endpoint_spec =
    endpoint_spec,
  
  synonymous_positions =
    syn_positions,
  
  position_qc =
    position_qc,
  
  position_problems =
    position_problems,
  
  count_qc =
    count_qc,
  
  position_reconciliation =
    position_reconciliation,
  
  synonymous_reference =
    annotated_synonymous,
  
  synonymous_inventory =
    syn_inventory,
  
  analysis_inventory =
    analysis_inventory,
  
  denominator_qc =
    denominator_qc,
  
  genes =
    genes,
  
  reference_matrix =
    reference_matrix,
  
  observed_matrix =
    observed_matrix,
  
  observed_centred =
    observed_centred,
  
  reference_comparison =
    reference_comparison,
  
  reference_group_qc =
    reference_group_qc,
  
  simulation_manifest =
    simulation_manifest,
  
  null_distributions =
    null_distributions,
  
  comparison_results =
    comparison_results,
  
  reference_model_comparison =
    reference_model_comparison,
  
  gene_reference_results =
    gene_reference_results,
  
  monte_carlo_qc =
    monte_carlo_qc,
  
  table_path =
    TABLE_PATH,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08f3_synonymous_reference_",
  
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
    
    unname(
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

cat("\n============================================\n")

cat("SYNONYMOUS DOMAIN REFERENCE ANALYSIS COMPLETE\n")

cat("============================================\n")

cat("\nOriginal synonymous variants: 213775\n")

cat("Verified synonymous positions: 213775\n")

cat("Exact frozen count matches: 360/360\n")

cat("Module 07 position summary matches: 360/360\n")

cat("Domain-evaluable genes: 301\n")

cat("Observed stop-gained variants: 2780\n")

cat(
  
  "Eligible synonymous reference variants:",
  
  nrow(syn_reference),
  
  "\n"
)

cat("Simulations per gene: 10000\n")

cat("Total sampled synonymous SNVs: 27800000\n")

cat("Observed endpoint matches: 1505/1505\n")

cat("Sampling without replacement: TRUE\n")

cat("Initiating codons excluded: TRUE\n")

cat("Calibrated mutation rate adjustment: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

cat("\nSupplementary table:\n")

cat(TABLE_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
