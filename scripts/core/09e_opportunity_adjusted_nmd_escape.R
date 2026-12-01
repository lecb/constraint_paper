
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09e: OPPORTUNITY-ADJUSTED NMD ESCAPE
#
# Reuse all 180577 previously validated theoretical
# stop-generating SNV opportunities.
#
# Primary classification:
#   Complete transcript junction, 50 nt threshold.
#
# Calculate observed minus expected escape proportions.
#
# Generate count-preserving hypergeometric null distributions.
# Each gene contributes equally to group mean contrasts.
#
# Sensitivities:
#   Minimum observed variant counts of 3, 5 and 10.
#   Frozen LOEUF-matched and LOEUF-CDS-matched pairs.
#
# All reference-adjusted comparisons are exploratory.
#
# No new variant or transcript selection.
# No new annotation downloads.
# No modification of authoritative upstream caches.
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

INPUT_PATHS <- c(
  architecture = file.path(
    CACHE_DIR,
    "09_transcript_junction_architecture.rds"
  ),
  observed = file.path(
    CACHE_DIR,
    "09_observed_nmd_escape.rds"
  ),
  comparisons = file.path(
    CACHE_DIR,
    "09_gene_level_nmd_comparisons.rds"
  ),
  opportunities = file.path(
    CACHE_DIR,
    "08_stop_snv_opportunity_null.rds"
  ),
  matching = file.path(
    CACHE_DIR,
    "loeuf_matched_membership.rds"
  )
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "09_opportunity_adjusted_nmd_escape.rds"
)

TABLE_S28_PATH <- file.path(
  TABLE_DIR,
  "Table_S28_nmd_opportunity_reference.csv"
)

TABLE_S29_PATH <- file.path(
  TABLE_DIR,
  "Table_S29_nmd_opportunity_comparisons.csv"
)

N_SIM <- 10000L
SEED <- 42L
THRESHOLD <- 50L

stopifnot(all(file.exists(INPUT_PATHS)))

input_md5 <- unname(
  tools::md5sum(INPUT_PATHS)
)

for (path in c(QC_DIR, TABLE_DIR)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

inputs <- lapply(INPUT_PATHS, readRDS)

architecture <- inputs$architecture
observed <- inputs$observed
comparisons <- inputs$comparisons
opportunity <- inputs$opportunities
matching <- inputs$matching

stopifnot(
  isTRUE(
    architecture$validation_summary$
      transcript_junction_architecture_complete
  ),
  isTRUE(
    observed$validation_summary$
      observed_nmd_annotation_complete
  ),
  isTRUE(
    comparisons$validation_summary$
      gene_level_nmd_comparison_complete
  ),
  isTRUE(
    opportunity$validation_summary$
      stop_snv_opportunity_null_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 2. Recover theoretical stop-SNV opportunities
# ------------------------------------------------------------

opportunities <- opportunity$opportunities

required_fields <- c(
  "opportunity_id",
  "gene",
  "group",
  "transcript",
  "archived_transcript_id",
  "protein_length_aa",
  "cds_position",
  "aa_position",
  "reference_codon",
  "alternative_codon",
  "codon_offset",
  "coding_ref",
  "coding_alt"
)

stopifnot(
  all(required_fields %in% names(opportunities)),
  nrow(opportunities) == 180577L,
  dplyr::n_distinct(opportunities$gene) == 360L,
  all(
    opportunities$alternative_codon %in%
      c("TAA", "TAG", "TGA")
  ),
  all(
    !opportunities$reference_codon %in%
      c("TAA", "TAG", "TGA")
  ),
  all(opportunities$aa_position >= 2L),
  all(
    opportunities$aa_position <=
      opportunities$protein_length_aa
  ),
  !anyDuplicated(
    opportunities[c(
      "gene",
      "archived_transcript_id",
      "cds_position",
      "coding_ref",
      "coding_alt"
    )]
  )
)

cat("\nCHECK 2: STOP-SNV OPPORTUNITY INVENTORY\n")

print(
  opportunities %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n_distinct(gene),
      n_opportunities = dplyr::n(),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 3. Join exact transcript architecture
# ------------------------------------------------------------

tx <- architecture$transcript_architecture

stopifnot(
  nrow(tx) == 360L,
  !anyDuplicated(tx$gene),
  all(tx$architecture_validated)
)

tx_reference <- tx %>%
  dplyr::transmute(
    gene,
    expected_group = group,
    expected_transcript = transcript,
    expected_archived_transcript =
      archived_transcript_id,
    expected_protein_length =
      protein_length_aa,
    cds_length,
    cds_start_tx,
    cds_end_tx,
    native_stop_end_tx,
    final_junction_tx,
    single_exon_transcript
  )

opportunities <- opportunities %>%
  dplyr::left_join(
    tx_reference,
    by = "gene"
  ) %>%
  dplyr::mutate(
    group_matches =
      group == expected_group,
    transcript_matches =
      transcript == expected_transcript,
    archived_transcript_matches =
      archived_transcript_id ==
      expected_archived_transcript,
    protein_length_matches =
      protein_length_aa ==
      expected_protein_length,
    architecture_matches =
      group_matches &
      transcript_matches &
      archived_transcript_matches &
      protein_length_matches
  )

stopifnot(
  nrow(opportunities) == 180577L,
  all(opportunities$architecture_matches)
)

# ------------------------------------------------------------
# 4. Annotate all theoretical opportunities
#
# Reuse the exact Module 09c primary definition:
# final junction minus final PTC nucleotide <= 50 nt.
# ------------------------------------------------------------

opportunities <- opportunities %>%
  dplyr::mutate(
    ptc_cds_start =
      as.integer(
        (aa_position - 1L) * 3L + 1L
      ),
    ptc_cds_end =
      as.integer(aa_position * 3L),
    ptc_tx_start =
      cds_start_tx + ptc_cds_start - 1L,
    ptc_tx_end =
      cds_start_tx + ptc_cds_end - 1L,
    variant_within_ptc =
      cds_position >= ptc_cds_start &
      cds_position <= ptc_cds_end,
    codon_offset_matches =
      cds_position - ptc_cds_start + 1L ==
      codon_offset,
    ptc_within_cds =
      ptc_tx_start >= cds_start_tx &
      ptc_tx_end <= cds_end_tx,
    distance_ptc_end_to_final_junction =
      final_junction_tx - ptc_tx_end,
    nmd_escape_50 =
      dplyr::case_when(
        single_exon_transcript &
          is.na(final_junction_tx) ~ TRUE,
        !single_exon_transcript &
          !is.na(final_junction_tx) ~
          distance_ptc_end_to_final_junction <=
          THRESHOLD,
        TRUE ~ NA
      )
  )

stopifnot(
  all(opportunities$variant_within_ptc),
  all(opportunities$codon_offset_matches),
  all(opportunities$ptc_within_cds),
  !anyNA(opportunities$nmd_escape_50)
)

opportunity_annotation_qc <- opportunities %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_opportunities = dplyr::n(),
    n_architecture_matches =
      sum(architecture_matches),
    n_evaluable =
      sum(!is.na(nmd_escape_50)),
    n_predicted_escape =
      sum(nmd_escape_50),
    n_predicted_susceptible =
      sum(!nmd_escape_50),
    pooled_opportunity_escape_fraction =
      mean(nmd_escape_50),
    .groups = "drop"
  )

cat("\nCHECK 3: OPPORTUNITY NMD ANNOTATION\n")

print(
  opportunity_annotation_qc,
  width = Inf
)

# ------------------------------------------------------------
# 5. Reconcile all observed stop-gained SNVs
#
# Require exact allele and transcript agreement.
# Confirm identical NMD classification and PTC coordinates.
# ------------------------------------------------------------

observed_variants <- observed$variants

stopifnot(
  nrow(observed_variants) == 2912L,
  all(observed_variants$coordinate_validated),
  !anyNA(observed_variants$nmd_escape_50)
)

opportunity_lookup <- opportunities %>%
  dplyr::transmute(
    requested_gene = gene,
    requested_transcript = transcript,
    archived_transcript_id,
    archived_cds_position = cds_position,
    observed_coding_ref = coding_ref,
    observed_coding_alt = coding_alt,
    reference_opportunity_id =
      opportunity_id,
    reference_ptc_tx_end =
      ptc_tx_end,
    reference_nmd_escape =
      nmd_escape_50,
    reference_final_junction =
      final_junction_tx
  )

key_fields <- c(
  "requested_gene",
  "requested_transcript",
  "archived_transcript_id",
  "archived_cds_position",
  "observed_coding_ref",
  "observed_coding_alt"
)

stopifnot(
  !anyDuplicated(
    opportunity_lookup[key_fields]
  ),
  !anyDuplicated(
    observed_variants[key_fields]
  )
)

observed_reconciliation <- observed_variants %>%
  dplyr::select(
    dplyr::all_of(key_fields),
    group,
    variant_id,
    ptc_tx_end,
    nmd_final_junction_tx,
    nmd_escape_50
  ) %>%
  dplyr::left_join(
    opportunity_lookup,
    by = key_fields
  ) %>%
  dplyr::mutate(
    opportunity_recovered =
      !is.na(reference_opportunity_id),
    ptc_coordinate_matches =
      ptc_tx_end == reference_ptc_tx_end,
    junction_matches =
      nmd_final_junction_tx ==
      reference_final_junction,
    prediction_matches =
      nmd_escape_50 ==
      reference_nmd_escape,
    all_fields_match =
      opportunity_recovered &
      ptc_coordinate_matches &
      junction_matches &
      prediction_matches
  )

stopifnot(
  nrow(observed_reconciliation) == 2912L,
  all(observed_reconciliation$all_fields_match)
)

reconciliation_qc <- observed_reconciliation %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_recovered =
      sum(opportunity_recovered),
    n_ptc_coordinate_matches =
      sum(ptc_coordinate_matches),
    n_junction_matches =
      sum(junction_matches),
    n_prediction_matches =
      sum(prediction_matches),
    n_complete_matches =
      sum(all_fields_match),
    .groups = "drop"
  )

cat("\nCHECK 4: OBSERVED OPPORTUNITY RECONCILIATION\n")

print(
  reconciliation_qc,
  width = Inf
)

# ------------------------------------------------------------
# 6. Construct gene-specific opportunity references
# ------------------------------------------------------------

opportunity_gene_summary <- opportunities %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    n_stop_snv_opportunities = dplyr::n(),
    n_escape_opportunities =
      sum(nmd_escape_50),
    n_susceptible_opportunities =
      sum(!nmd_escape_50),
    expected_escape_proportion =
      mean(nmd_escape_50),
    .groups = "drop"
  )

stopifnot(
  nrow(opportunity_gene_summary) == 360L,
  !anyDuplicated(opportunity_gene_summary$gene),
  sum(
    opportunity_gene_summary$
      n_stop_snv_opportunities
  ) == 180577L,
  all(
    opportunity_gene_summary$
      n_stop_snv_opportunities > 0L
  ),
  all(
    opportunity_gene_summary$
      n_escape_opportunities +
      opportunity_gene_summary$
      n_susceptible_opportunities ==
      opportunity_gene_summary$
      n_stop_snv_opportunities
  )
)

all_genes <- comparisons$all_genes %>%
  dplyr::left_join(
    opportunity_gene_summary,
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    expected_n_escape_given_observed_count =
      n_observed_stop_gained *
      expected_escape_proportion,
    
    opportunity_centred_escape_proportion =
      proportion_escape_50 -
      expected_escape_proportion,
    
    excess_escape_variant_count =
      n_predicted_escape_50 -
      expected_n_escape_given_observed_count
  ) %>%
  dplyr::arrange(gene)

stopifnot(
  nrow(all_genes) == 360L,
  !anyDuplicated(all_genes$gene),
  !anyNA(
    all_genes$expected_escape_proportion
  ),
  all(
    all_genes$expected_escape_proportion >= 0 &
      all_genes$expected_escape_proportion <= 1
  ),
  all(
    all_genes$n_observed_stop_gained <=
      all_genes$n_stop_snv_opportunities
  ),
  all(
    all_genes$n_predicted_escape_50 <=
      all_genes$n_escape_opportunities
  ),
  all(
    all_genes$n_predicted_susceptible_50 <=
      all_genes$n_susceptible_opportunities
  )
)

genes <- all_genes %>%
  dplyr::filter(observed_nmd_evaluable) %>%
  dplyr::arrange(gene)

stopifnot(
  nrow(genes) == 324L,
  sum(genes$group == "Discordant") == 32L,
  sum(genes$group == "Background") == 292L,
  sum(genes$n_observed_stop_gained) == 2912L,
  sum(genes$n_predicted_escape_50) == 478L,
  all(
    is.finite(
      genes$opportunity_centred_escape_proportion
    )
  ),
  all(
    is.na(
      all_genes$
        opportunity_centred_escape_proportion[
          !all_genes$observed_nmd_evaluable
        ]
    )
  )
)

# ------------------------------------------------------------
# 7. Descriptive reference summaries
#
# Keep the full architecture population separate
# from the observed variant-bearing population.
# ------------------------------------------------------------

architecture_reference_summary <- all_genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_opportunities =
      sum(n_stop_snv_opportunities),
    n_escape_opportunities =
      sum(n_escape_opportunities),
    mean_expected_escape =
      mean(expected_escape_proportion),
    median_expected_escape =
      stats::median(expected_escape_proportion),
    n_zero_escape_opportunity_genes =
      sum(n_escape_opportunities == 0L),
    n_all_escape_opportunity_genes =
      sum(
        n_escape_opportunities ==
          n_stop_snv_opportunities
      ),
    .groups = "drop"
  )

observed_reference_summary <- genes %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_observed_variants =
      sum(n_observed_stop_gained),
    n_predicted_escape =
      sum(n_predicted_escape_50),
    n_opportunities =
      sum(n_stop_snv_opportunities),
    
    mean_observed_escape =
      mean(proportion_escape_50),
    mean_expected_escape =
      mean(expected_escape_proportion),
    mean_centred_escape =
      mean(opportunity_centred_escape_proportion),
    
    median_observed_escape =
      stats::median(proportion_escape_50),
    median_expected_escape =
      stats::median(expected_escape_proportion),
    median_centred_escape =
      stats::median(
        opportunity_centred_escape_proportion
      ),
    
    pooled_observed_escape =
      sum(n_predicted_escape_50) /
      sum(n_observed_stop_gained),
    
    observed_count_weighted_expected_escape =
      sum(
        expected_n_escape_given_observed_count
      ) /
      sum(n_observed_stop_gained),
    
    n_positive_centred_genes =
      sum(opportunity_centred_escape_proportion > 0),
    n_negative_centred_genes =
      sum(opportunity_centred_escape_proportion < 0),
    n_zero_centred_genes =
      sum(opportunity_centred_escape_proportion == 0),
    
    .groups = "drop"
  )

stopifnot(
  all(
    abs(
      observed_reference_summary$
        mean_observed_escape -
        observed_reference_summary$
        mean_expected_escape -
        observed_reference_summary$
        mean_centred_escape
    ) < 1e-12
  )
)

cat("\nCHECK 5: ARCHITECTURE REFERENCE DISTRIBUTIONS\n")

print(
  architecture_reference_summary,
  width = Inf
)

cat("\nCHECK 6: OBSERVED VERSUS EXPECTED NMD ESCAPE\n")

print(
  observed_reference_summary,
  width = Inf
)

# ------------------------------------------------------------
# 8. Reconstruct frozen matched-pair membership
#
# No new matching is performed.
# Exclude whole pairs if either member lacks
# observed stop-gained SNVs.
# ------------------------------------------------------------

required_matching_fields <- c(
  "design",
  "pair_id",
  "gene",
  "group"
)

stopifnot(
  is.data.frame(matching),
  all(
    required_matching_fields %in%
      names(matching)
  ),
  nrow(matching) == 102L,
  all(matching$design %in% c("A", "B")),
  all(
    matching$group %in%
      c("Discordant", "Background")
  )
)

matching <- matching %>%
  dplyr::mutate(
    design = as.character(design),
    pair_id = as.character(pair_id)
  )

pair_qc <- matching %>%
  dplyr::group_by(design, pair_id) %>%
  dplyr::summarise(
    n_members = dplyr::n(),
    n_discordant =
      sum(group == "Discordant"),
    n_background =
      sum(group == "Background"),
    .groups = "drop"
  )

stopifnot(
  nrow(pair_qc) == 51L,
  all(pair_qc$n_members == 2L),
  all(pair_qc$n_discordant == 1L),
  all(pair_qc$n_background == 1L),
  sum(pair_qc$design == "A") == 31L,
  sum(pair_qc$design == "B") == 20L,
  !anyDuplicated(
    matching[c("design", "gene")]
  )
)

matching_identity_qc <- matching %>%
  dplyr::left_join(
    all_genes %>%
      dplyr::transmute(
        gene,
        expected_group = group
      ),
    by = "gene"
  ) %>%
  dplyr::mutate(
    group_matches = group == expected_group
  )

stopifnot(
  all(matching_identity_qc$group_matches)
)

pair_membership <- matching %>%
  dplyr::filter(group == "Discordant") %>%
  dplyr::transmute(
    design,
    pair_id,
    discordant_gene = gene
  ) %>%
  dplyr::left_join(
    matching %>%
      dplyr::filter(group == "Background") %>%
      dplyr::transmute(
        design,
        pair_id,
        background_gene = gene
      ),
    by = c("design", "pair_id")
  ) %>%
  dplyr::mutate(
    discordant_evaluable =
      discordant_gene %in% genes$gene,
    background_evaluable =
      background_gene %in% genes$gene,
    complete_pair_evaluable =
      discordant_evaluable &
      background_evaluable
  ) %>%
  dplyr::arrange(design, pair_id)

stopifnot(
  nrow(pair_membership) == 51L,
  !anyNA(pair_membership$discordant_gene),
  !anyNA(pair_membership$background_gene)
)

pair_inventory <- pair_membership %>%
  dplyr::group_by(design) %>%
  dplyr::summarise(
    n_original_pairs = dplyr::n(),
    n_evaluable_pairs =
      sum(complete_pair_evaluable),
    n_excluded_pairs =
      sum(!complete_pair_evaluable),
    .groups = "drop"
  )

cat("\nCHECK 7: MATCHED PAIR INVENTORY\n")

print(
  pair_inventory,
  width = Inf
)

cat("\nExcluded matched pairs:\n")

print(
  pair_membership %>%
    dplyr::filter(!complete_pair_evaluable),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Establish population sensitivity subsets
# ------------------------------------------------------------

MIN_COUNTS <- c(1L, 3L, 5L, 10L)

population_membership <- dplyr::bind_rows(
  lapply(
    MIN_COUNTS,
    function(k) {
      
      genes %>%
        dplyr::filter(
          n_observed_stop_gained >= k
        ) %>%
        dplyr::transmute(
          design = paste0(
            "Minimum_", k, "_variants"
          ),
          gene,
          group,
          n_observed_stop_gained
        )
    }
  )
)

count_inventory <- population_membership %>%
  dplyr::group_by(design, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_variants = sum(n_observed_stop_gained),
    .groups = "drop"
  )

# Reconcile with Module 09d population inventory.

expected_counts <- comparisons$
  variant_count_inventory %>%
  dplyr::transmute(
    design = paste0(
      "Minimum_", minimum_variants, "_variants"
    ),
    group,
    expected_n_genes = n_genes,
    expected_n_variants = n_variants
  )

count_reconciliation <- count_inventory %>%
  dplyr::left_join(
    expected_counts,
    by = c("design", "group")
  ) %>%
  dplyr::mutate(
    counts_match =
      n_genes == expected_n_genes &
      n_variants == expected_n_variants
  )

stopifnot(
  nrow(count_reconciliation) == 8L,
  all(count_reconciliation$counts_match)
)

cat("\nCHECK 8: VARIANT-COUNT POPULATIONS\n")

print(
  count_reconciliation,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Hypergeometric sampling unit tests
#
# Sampling n distinct opportunities without replacement:
#
#   K escape opportunities
#   N-K susceptible opportunities
#   n observed variants
#
# X ~ Hypergeometric(K, N-K, n)
#
# Verify theoretical expectation and complete enumeration
# for a small example.
# ------------------------------------------------------------

toy_N <- 5L
toy_K <- 2L
toy_n <- 2L

toy_population <- c(
  rep(1L, toy_K),
  rep(0L, toy_N - toy_K)
)

toy_samples <- utils::combn(
  seq_len(toy_N),
  toy_n
)

toy_counts <- apply(
  toy_samples,
  2,
  function(idx) sum(toy_population[idx])
)

toy_empirical <- vapply(
  0:2,
  function(k) mean(toy_counts == k),
  numeric(1)
)

toy_exact <- stats::dhyper(
  0:2,
  m = toy_K,
  n = toy_N - toy_K,
  k = toy_n
)

stopifnot(
  max(abs(toy_empirical - toy_exact)) < 1e-12,
  abs(
    mean(toy_counts) -
      toy_n * toy_K / toy_N
  ) < 1e-12
)

# Degenerate reference cases.

stopifnot(
  all(
    stats::rhyper(10, 0, 20, 5) == 0
  ),
  all(
    stats::rhyper(10, 20, 0, 5) == 5
  ),
  all(
    stats::rhyper(10, 4, 6, 10) == 4
  )
)

cat("\nCHECK 9: HYPERGEOMETRIC UNIT TESTS\n")

cat("Exact enumeration agreement: PASS\n")
cat("Zero escape opportunities: PASS\n")
cat("All escape opportunities: PASS\n")
cat("Complete opportunity sampling: PASS\n")

# ------------------------------------------------------------
# 11. Generate gene-specific null distributions
#
# Simulate the observed number of distinct SNVs
# without replacement from each gene's opportunities.
#
# Reuse the same gene-specific draws across all designs.
# ------------------------------------------------------------

RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

set.seed(SEED)

n_genes <- nrow(genes)

simulated_escape_counts <- matrix(
  NA_integer_,
  nrow = n_genes,
  ncol = N_SIM,
  dimnames = list(
    genes$gene,
    NULL
  )
)

simulation_manifest <- vector(
  "list",
  n_genes
)

for (i in seq_len(n_genes)) {
  
  g <- genes$gene[i]
  
  N <- genes$n_stop_snv_opportunities[i]
  K <- genes$n_escape_opportunities[i]
  n <- genes$n_observed_stop_gained[i]
  
  stopifnot(
    N > 0L,
    K >= 0L,
    K <= N,
    n > 0L,
    n <= N
  )
  
  draws <- stats::rhyper(
    nn = N_SIM,
    m = K,
    n = N - K,
    k = n
  )
  
  lower_support <- max(
    0,
    n - (N - K)
  )
  
  upper_support <- min(
    n,
    K
  )
  
  stopifnot(
    length(draws) == N_SIM,
    all(is.finite(draws)),
    all(draws == floor(draws)),
    all(draws >= lower_support),
    all(draws <= upper_support)
  )
  
  simulated_escape_counts[i, ] <- as.integer(draws)
  
  p <- K / N
  
  theoretical_mean <- n * p
  
  theoretical_variance <- if (N > 1L) {
    
    n * p * (1 - p) *
      (N - n) / (N - 1)
    
  } else {
    
    0
  }
  
  mc_se <- sqrt(
    theoretical_variance / N_SIM
  )
  
  observed_simulation_mean <- mean(draws)
  
  if (theoretical_variance == 0) {
    
    stopifnot(
      all(draws == theoretical_mean)
    )
  }
  
  simulation_manifest[[i]] <- tibble::tibble(
    gene = g,
    group = genes$group[i],
    n_opportunities = N,
    n_escape_opportunities = K,
    n_observed_variants = n,
    n_simulations = N_SIM,
    theoretical_mean_count =
      theoretical_mean,
    simulated_mean_count =
      observed_simulation_mean,
    theoretical_variance_count =
      theoretical_variance,
    simulated_variance_count =
      stats::var(draws),
    monte_carlo_se_mean = mc_se,
    mean_mc_z = if (mc_se > 0) {
      (
        observed_simulation_mean -
          theoretical_mean
      ) / mc_se
    } else {
      NA_real_
    },
    lower_support = lower_support,
    upper_support = upper_support,
    support_verified = TRUE
  )
}

simulation_manifest <- dplyr::bind_rows(
  simulation_manifest
)

stopifnot(
  all(is.finite(simulated_escape_counts)),
  nrow(simulation_manifest) == 324L,
  all(simulation_manifest$support_verified)
)

simulated_escape_proportions <- sweep(
  simulated_escape_counts,
  1,
  genes$n_observed_stop_gained,
  "/"
)

simulated_centred_proportions <- sweep(
  simulated_escape_proportions,
  1,
  genes$expected_escape_proportion,
  "-"
)

stopifnot(
  all(
    simulated_escape_proportions >= 0 &
      simulated_escape_proportions <= 1
  ),
  all(is.finite(simulated_centred_proportions))
)

simulation_qc <- tibble::tibble(
  n_simulated_genes = n_genes,
  n_simulations_per_gene = N_SIM,
  n_total_gene_draws =
    length(simulated_escape_counts),
  n_support_checks_passed =
    sum(simulation_manifest$support_verified),
  n_degenerate_gene_references =
    sum(
      simulation_manifest$
        theoretical_variance_count == 0
    ),
  max_absolute_mc_z =
    max(
      abs(simulation_manifest$mean_mc_z),
      na.rm = TRUE
    ),
  n_absolute_mc_z_above_5 =
    sum(
      abs(simulation_manifest$mean_mc_z) > 5,
      na.rm = TRUE
    )
)

cat("\nCHECK 10: SIMULATION VALIDATION\n")

print(
  simulation_qc,
  width = Inf
)

# Large Monte Carlo deviations are flagged rather
# than silently ignored.

if (simulation_qc$n_absolute_mc_z_above_5 > 0L) {
  
  warning(
    "Some simulation means differ from theoretical ",
    "expectations by more than five Monte Carlo SEs."
  )
}

# ------------------------------------------------------------
# 12. Define group contrast and empirical P-value
#
# Unmatched:
#   Difference between group means.
#
# Matched:
#   Mean within-pair difference.
#
# All contrasts use discordant minus background.
# ------------------------------------------------------------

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

compare_population <- function(
    design,
    d_idx,
    b_idx,
    paired = FALSE
) {
  
  stopifnot(
    length(d_idx) > 0L,
    length(b_idx) > 0L,
    !anyNA(d_idx),
    !anyNA(b_idx),
    !anyDuplicated(d_idx),
    !anyDuplicated(b_idx),
    all(genes$group[d_idx] == "Discordant"),
    all(genes$group[b_idx] == "Background")
  )
  
  if (paired) {
    stopifnot(length(d_idx) == length(b_idx))
  }
  
  obs <- genes$proportion_escape_50
  
  expected <- genes$expected_escape_proportion
  
  centred <-
    genes$opportunity_centred_escape_proportion
  
  raw_contrast <- mean(obs[d_idx]) -
    mean(obs[b_idx])
  
  expected_contrast <- mean(expected[d_idx]) -
    mean(expected[b_idx])
  
  centred_contrast <- mean(centred[d_idx]) -
    mean(centred[b_idx])
  
  if (paired) {
    
    centred_contrast <- mean(
      centred[d_idx] -
        centred[b_idx]
    )
    
    null <- colMeans(
      simulated_centred_proportions[
        d_idx, , drop = FALSE
      ] -
        simulated_centred_proportions[
          b_idx, , drop = FALSE
        ]
    )
    
  } else {
    
    null <- colMeans(
      simulated_centred_proportions[
        d_idx, , drop = FALSE
      ]
    ) -
      colMeans(
        simulated_centred_proportions[
          b_idx, , drop = FALSE
        ]
      )
  }
  
  raw_null <- colMeans(
    simulated_escape_proportions[
      d_idx, , drop = FALSE
    ]
  ) -
    colMeans(
      simulated_escape_proportions[
        b_idx, , drop = FALSE
      ]
    )
  
  stopifnot(
    abs(
      raw_contrast -
        expected_contrast -
        centred_contrast
    ) < 1e-12,
    max(
      abs(
        raw_null -
          expected_contrast -
          null
      )
    ) < 1e-12
  )
  
  q <- stats::quantile(
    null,
    probs = c(0.025, 0.5, 0.975),
    type = 7,
    names = FALSE
  )
  
  result <- tibble::tibble(
    design = design,
    paired = paired,
    statistic = if (paired) {
      "Mean within-pair difference"
    } else {
      "Difference between group means"
    },
    n_discordant = length(d_idx),
    n_background = length(b_idx),
    n_pairs = if (paired) {
      length(d_idx)
    } else {
      NA_integer_
    },
    n_discordant_variants = sum(
      genes$n_observed_stop_gained[d_idx]
    ),
    n_background_variants = sum(
      genes$n_observed_stop_gained[b_idx]
    ),
    discordant_observed_mean =
      mean(obs[d_idx]),
    background_observed_mean =
      mean(obs[b_idx]),
    discordant_expected_mean =
      mean(expected[d_idx]),
    background_expected_mean =
      mean(expected[b_idx]),
    discordant_centred_mean =
      mean(centred[d_idx]),
    background_centred_mean =
      mean(centred[b_idx]),
    observed_raw_contrast =
      raw_contrast,
    expected_opportunity_contrast =
      expected_contrast,
    observed_centred_contrast =
      centred_contrast,
    null_q025 = q[1L],
    null_median = q[2L],
    null_q975 = q[3L],
    empirical_p =
      empirical_p(centred_contrast, null),
    degenerate_null_interval =
      q[1L] == q[3L],
    n_simulations = N_SIM,
    analysis_status =
      "Exploratory opportunity-centred comparison"
  )
  
  null_data <- tibble::tibble(
    design = design,
    replicate = seq_len(N_SIM),
    raw_contrast = raw_null,
    centred_contrast = null
  )
  
  list(
    comparison = result,
    null = null_data
  )
}

# ------------------------------------------------------------
# 13. Full and variant-count-restricted populations
# ------------------------------------------------------------

results <- list()

for (k in MIN_COUNTS) {
  
  design_name <- paste0(
    "Minimum_", k, "_variants"
  )
  
  d_idx <- which(
    genes$group == "Discordant" &
      genes$n_observed_stop_gained >= k
  )
  
  b_idx <- which(
    genes$group == "Background" &
      genes$n_observed_stop_gained >= k
  )
  
  results[[design_name]] <- compare_population(
    design = design_name,
    d_idx = d_idx,
    b_idx = b_idx,
    paired = FALSE
  )
}

# ------------------------------------------------------------
# 14. Frozen matched populations
# ------------------------------------------------------------

for (matching_design in c("A", "B")) {
  
  pairs <- pair_membership %>%
    dplyr::filter(
      design == matching_design,
      complete_pair_evaluable
    )
  
  stopifnot(nrow(pairs) > 0L)
  
  d_idx <- match(
    pairs$discordant_gene,
    genes$gene
  )
  
  b_idx <- match(
    pairs$background_gene,
    genes$gene
  )
  
  design_name <- paste0(
    "Matched_",
    matching_design
  )
  
  results[[design_name]] <- compare_population(
    design = design_name,
    d_idx = d_idx,
    b_idx = b_idx,
    paired = TRUE
  )
}

comparison_results <- dplyr::bind_rows(
  lapply(
    results,
    function(x) x$comparison
  )
)

null_distributions <- dplyr::bind_rows(
  lapply(
    results,
    function(x) x$null
  )
)

stopifnot(
  nrow(comparison_results) == 6L,
  nrow(null_distributions) ==
    6L * N_SIM,
  all(is.finite(comparison_results$empirical_p)),
  all(
    comparison_results$empirical_p > 0 &
      comparison_results$empirical_p <= 1
  )
)

# ------------------------------------------------------------
# 15. Reconcile original unadjusted mean contrast
# ------------------------------------------------------------

full_result <- comparison_results %>%
  dplyr::filter(
    design == "Minimum_1_variants"
  )

original_mean_difference <-
  comparisons$primary_comparison$mean_difference

stopifnot(
  nrow(full_result) == 1L,
  full_result$n_discordant == 32L,
  full_result$n_background == 292L,
  abs(
    full_result$observed_raw_contrast -
      original_mean_difference
  ) < 1e-12
)

cat("\nCHECK 11: FULL OPPORTUNITY-CENTRED COMPARISON\n")

print(
  full_result,
  width = Inf
)

cat("\nCHECK 12: POPULATION SENSITIVITY COMPARISONS\n")

print(
  comparison_results %>%
    dplyr::select(
      design,
      n_discordant,
      n_background,
      n_pairs,
      observed_raw_contrast,
      expected_opportunity_contrast,
      observed_centred_contrast,
      null_q025,
      null_q975,
      empirical_p
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 16. Supplementary Table S28
#
# All 360 representative genes.
# Expected fractions are available for all genes.
# Observed-centred fractions remain undefined
# for genes without observed stop-gained variants.
# ------------------------------------------------------------

table_s28 <- all_genes %>%
  dplyr::select(
    gene,
    group,
    transcript,
    archived_transcript_id,
    cds_length,
    transcript_length,
    n_exons,
    final_junction_tx,
    native_stop_end_tx,
    n_stop_snv_opportunities,
    n_escape_opportunities,
    n_susceptible_opportunities,
    expected_escape_proportion,
    n_observed_stop_gained,
    n_predicted_escape_50,
    n_predicted_susceptible_50,
    proportion_escape_50,
    expected_n_escape_given_observed_count,
    excess_escape_variant_count,
    opportunity_centred_escape_proportion,
    observed_nmd_evaluable,
    observed_nmd_status
  ) %>%
  dplyr::arrange(group, gene)

stopifnot(
  nrow(table_s28) == 360L,
  sum(table_s28$n_stop_snv_opportunities) ==
    180577L,
  sum(table_s28$n_observed_stop_gained) ==
    2912L,
  sum(table_s28$n_predicted_escape_50) ==
    478L,
  sum(
    is.na(
      table_s28$
        opportunity_centred_escape_proportion
    )
  ) == 36L
)

readr::write_csv(
  table_s28,
  TABLE_S28_PATH
)

# ------------------------------------------------------------
# 17. Supplementary Table S29
#
# Six exploratory opportunity-centred comparisons.
# All empirical P-values are nominal.
# ------------------------------------------------------------

readr::write_csv(
  comparison_results,
  TABLE_S29_PATH
)

stopifnot(
  file.exists(TABLE_S28_PATH),
  file.exists(TABLE_S29_PATH),
  file.info(TABLE_S28_PATH)$size > 0,
  file.info(TABLE_S29_PATH)$size > 0
)

# ------------------------------------------------------------
# 18. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes =
    nrow(all_genes),
  n_theoretical_opportunities =
    nrow(opportunities),
  n_opportunity_architecture_matches =
    sum(opportunities$architecture_matches),
  n_opportunity_predictions =
    sum(!is.na(opportunities$nmd_escape_50)),
  n_observed_variants =
    nrow(observed_reconciliation),
  n_observed_variants_reconciled =
    sum(observed_reconciliation$all_fields_match),
  n_evaluable_genes =
    nrow(genes),
  n_discordant_evaluable_genes =
    sum(genes$group == "Discordant"),
  n_background_evaluable_genes =
    sum(genes$group == "Background"),
  n_missing_observed_centred_proportions =
    sum(
      is.na(
        all_genes$
          opportunity_centred_escape_proportion
      )
    ),
  n_original_matched_pairs =
    nrow(pair_membership),
  n_evaluable_matched_pairs =
    sum(pair_membership$complete_pair_evaluable),
  n_count_populations_reconciled =
    sum(count_reconciliation$counts_match),
  n_simulations_per_gene =
    N_SIM,
  n_total_gene_draws =
    length(simulated_escape_counts),
  n_comparison_records =
    nrow(comparison_results),
  n_null_records =
    nrow(null_distributions),
  all_sampling_support_checks_passed =
    all(simulation_manifest$support_verified),
  original_mean_contrast_reproduced =
    abs(
      full_result$observed_raw_contrast -
        original_mean_difference
    ) < 1e-12,
  n_table_s28_genes =
    nrow(table_s28),
  n_table_s29_comparisons =
    nrow(comparison_results),
  new_matching_performed = FALSE,
  gene_labels_permuted = FALSE,
  multiplicity_adjustment_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUT_PATHS)),
      input_md5
    )
)

validation_summary$
  opportunity_adjusted_nmd_complete <-
  validation_summary$n_representative_genes ==
  360L &
  validation_summary$n_theoretical_opportunities ==
  180577L &
  validation_summary$
  n_opportunity_architecture_matches ==
  180577L &
  validation_summary$n_opportunity_predictions ==
  180577L &
  validation_summary$n_observed_variants_reconciled ==
  2912L &
  validation_summary$n_evaluable_genes ==
  324L &
  validation_summary$
  n_missing_observed_centred_proportions ==
  36L &
  validation_summary$n_original_matched_pairs ==
  51L &
  validation_summary$n_count_populations_reconciled ==
  8L &
  validation_summary$n_comparison_records ==
  6L &
  validation_summary$n_null_records ==
  60000L &
  validation_summary$
  all_sampling_support_checks_passed &
  validation_summary$
  original_mean_contrast_reproduced &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      opportunity_adjusted_nmd_complete
  )
)

cat("\nCHECK 13: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 19. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "09e_opportunity_annotation_qc.csv" =
    opportunity_annotation_qc,
  
  "09e_observed_opportunity_reconciliation.csv" =
    reconciliation_qc,
  
  "09e_architecture_reference_summary.csv" =
    architecture_reference_summary,
  
  "09e_observed_reference_summary.csv" =
    observed_reference_summary,
  
  "09e_pair_membership.csv" =
    pair_membership,
  
  "09e_pair_inventory.csv" =
    pair_inventory,
  
  "09e_count_population_reconciliation.csv" =
    count_reconciliation,
  
  "09e_simulation_manifest.csv" =
    simulation_manifest,
  
  "09e_simulation_qc.csv" =
    simulation_qc,
  
  "09e_comparison_results.csv" =
    comparison_results,
  
  "09e_null_distributions.csv" =
    null_distributions,
  
  "09e_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 20. Save authoritative reference comparison cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "360 representative transcripts;",
    "324 observed variant-bearing genes;",
    "2912 observed stop-gained SNVs;",
    "180577 theoretical stop-SNV opportunities."
  ),
  
  primary_definition =
    observed$primary_definition,
  
  reference_definition = paste(
    "Equal-weight theoretical stop-generating SNVs",
    "from the verified representative CDS sequences.",
    "Initiating codons and native stop codons excluded."
  ),
  
  interpretation = paste(
    "Opportunity-centred escape proportions quantify",
    "observed minus expected proportions under an",
    "equal-weight theoretical stop-SNV reference.",
    "This is not a calibrated mutation-rate, sequencing",
    "coverage or LOFTEE-adjusted reference.",
    "All reference comparisons are exploratory."
  ),
  
  parameters = list(
    threshold = THRESHOLD,
    n_simulations = N_SIM,
    seed = SEED,
    rng_kind = RNGkind(),
    R_version = R.version.string,
    sampling =
      "Hypergeometric; distinct SNVs without replacement",
    gene_order = genes$gene,
    statistic =
      "Mean opportunity-centred proportion contrast",
    minimum_variant_counts = MIN_COUNTS
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUT_PATHS),
    path = unname(INPUT_PATHS),
    md5 = input_md5
  ),
  
  opportunities = opportunities,
  
  opportunity_annotation_qc =
    opportunity_annotation_qc,
  
  observed_reconciliation =
    observed_reconciliation,
  
  reconciliation_qc =
    reconciliation_qc,
  
  opportunity_gene_summary =
    opportunity_gene_summary,
  
  all_genes = all_genes,
  genes = genes,
  
  architecture_reference_summary =
    architecture_reference_summary,
  
  observed_reference_summary =
    observed_reference_summary,
  
  pair_membership =
    pair_membership,
  
  pair_inventory =
    pair_inventory,
  
  population_membership =
    population_membership,
  
  count_reconciliation =
    count_reconciliation,
  
  simulation_manifest =
    simulation_manifest,
  
  simulation_qc =
    simulation_qc,
  
  simulated_escape_counts =
    simulated_escape_counts,
  
  comparison_results =
    comparison_results,
  
  null_distributions =
    null_distributions,
  
  table_s28 = table_s28,
  
  table_paths = c(
    S28 = TABLE_S28_PATH,
    S29 = TABLE_S29_PATH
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
    unname(tools::md5sum(INPUT_PATHS)),
    input_md5
  )
)

# ------------------------------------------------------------
# 21. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("OPPORTUNITY-ADJUSTED NMD ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("\nRepresentative genes: 360\n")
cat("Observed NMD-evaluable genes: 324\n")
cat("Theoretical stop-SNV opportunities: 180577\n")
cat("Observed variants reconciled: 2912/2912\n")
cat("Original matched pairs: 51\n")
cat("Simulations per gene: 10000\n")
cat("Population comparisons: 6\n")

cat(
  "\nObserved raw mean contrast:",
  full_result$observed_raw_contrast,
  "\n"
)

cat(
  "Expected opportunity contrast:",
  full_result$expected_opportunity_contrast,
  "\n"
)

cat(
  "Opportunity-centred mean contrast:",
  full_result$observed_centred_contrast,
  "\n"
)

cat(
  "Empirical P-value:",
  full_result$empirical_p,
  "\n"
)

cat("\nNew matching performed: FALSE\n")
cat("Gene labels permuted: FALSE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

cat("\nSupplementary tables:\n")
cat(TABLE_S28_PATH, "\n")
cat(TABLE_S29_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
