
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13f: CLINVAR STATISTICAL COMPARISONS
#
# Equal-weight gene-level comparisons.
# Gene-cluster bootstrap of pooled overlap differences.
# Exhaustive leave-one-gene-out influence assessment.
# Frozen matched sensitivity comparisons.
#
# No new matching, resource retrieval or regression models.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
TABLES <- file.path(BASE, "tables")
QC <- file.path(BASE, "qc")

N_BOOT <- 10000L
SEED <- 42L

INPUT <- file.path(
  CACHE,
  "13_clinvar_overlap_denominators.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

genes <- x$gene_denominators
matched <- x$matched_data
spec <- x$endpoint_spec
directions <- x$direction_spec

stopifnot(
  isTRUE(
    x$validation_summary$clinvar_denominators_complete
  ),
  nrow(genes) == 1440L,
  nrow(matched) == 408L,
  nrow(spec) == 4L,
  nrow(directions) == 2L,
  nrow(x$allele_table) == 2605L,
  nrow(x$overlapping_alleles) == 149L,
  all(x$table_qc$reconciled)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Construct direction-specific evaluable populations
# ------------------------------------------------------------

make_analysis_data <- function(i, j) {
  
  denominator <- directions$denominator_field[j]
  proportion <- directions$proportion_field[j]
  
  z <- genes %>%
    dplyr::filter(field == spec$field[i]) %>%
    dplyr::transmute(
      gene,
      transcript,
      group,
      field,
      definition,
      priority,
      direction = directions$direction[j],
      
      numerator = n_overlap,
      denominator = .data[[denominator]],
      proportion = .data[[proportion]]
    ) %>%
    dplyr::arrange(group, gene)
  
  stopifnot(
    nrow(z) == 360L,
    !anyDuplicated(z$gene),
    all(z$numerator <= z$denominator),
    all(z$numerator >= 0L),
    all(z$denominator >= 0L),
    all(
      is.na(z$proportion) ==
        (z$denominator == 0L)
    )
  )
  
  z
}

analysis_data <- dplyr::bind_rows(
  lapply(seq_len(nrow(spec)), function(i) {
    
    dplyr::bind_rows(
      lapply(
        seq_len(nrow(directions)),
        function(j) {
          make_analysis_data(i, j)
        }
      )
    )
  })
)

stopifnot(
  nrow(analysis_data) == 2880L,
  
  !anyDuplicated(
    analysis_data[c(
      "gene", "field", "direction"
    )]
  )
)

analysis_inventory <- analysis_data %>%
  dplyr::group_by(
    field, priority, direction, group
  ) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_evaluable = sum(denominator > 0L),
    n_undefined = sum(denominator == 0L),
    n_zero_overlap =
      sum(denominator > 0L & numerator == 0L),
    n_positive_overlap = sum(numerator > 0L),
    total_numerator = sum(numerator),
    total_denominator = sum(denominator),
    .groups = "drop"
  )

cat("\nCHECK 2: ANALYTICAL POPULATION INVENTORY\n")

print(
  analysis_inventory %>%
    dplyr::filter(priority == "Primary"),
  n = Inf, width = Inf
)

# Verify that the Entrez-corroborated population
# is identical to the primary population.

primary_data <- analysis_data %>%
  dplyr::filter(field == "eligible_ge2") %>%
  dplyr::select(
    gene, group, direction,
    numerator, denominator, proportion
  ) %>%
  dplyr::arrange(direction, group, gene)

corroborated_data <- analysis_data %>%
  dplyr::filter(
    field == "eligible_ge2_gene_corroborated"
  ) %>%
  dplyr::select(
    gene, group, direction,
    numerator, denominator, proportion
  ) %>%
  dplyr::arrange(direction, group, gene)

stopifnot(
  identical(
    as.data.frame(primary_data),
    as.data.frame(corroborated_data)
  )
)

# ------------------------------------------------------------
# 2. Equal-weight gene-level comparisons
#
# Rank-biserial effect size:
# probability(D > B) minus probability(D < B).
#
# Positive values favour discordant genes.
# ------------------------------------------------------------

compare_genes <- function(z) {
  
  d <- z$proportion[
    z$group == "Discordant" &
      z$denominator > 0L
  ]
  
  b <- z$proportion[
    z$group == "Background" &
      z$denominator > 0L
  ]
  
  stopifnot(
    !anyNA(d),
    !anyNA(b),
    length(d) > 0L,
    length(b) > 0L
  )
  
  nd <- length(d)
  nb <- length(b)
  
  ranks <- rank(
    c(d, b),
    ties.method = "average"
  )
  
  U <- sum(ranks[seq_len(nd)]) -
    nd * (nd + 1) / 2
  
  rank_biserial <-
    2 * U / (nd * nb) - 1
  
  if (length(unique(c(d, b))) == 1L) {
    
    nominal_p <- 1
    
  } else {
    
    fit <- stats::wilcox.test(
      d, b,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )
    
    nominal_p <- fit$p.value
    
    stopifnot(
      isTRUE(
        all.equal(
          unname(fit$statistic),
          U,
          tolerance = 1e-12
        )
      )
    )
  }
  
  tibble::tibble(
    field = unique(z$field),
    definition = unique(z$definition),
    priority = unique(z$priority),
    direction = unique(z$direction),
    
    n_discordant = nd,
    n_background = nb,
    
    discordant_mean = mean(d),
    background_mean = mean(b),
    
    discordant_median = median(d),
    background_median = median(b),
    
    discordant_Q1 = unname(quantile(d, 0.25)),
    discordant_Q3 = unname(quantile(d, 0.75)),
    
    background_Q1 = unname(quantile(b, 0.25)),
    background_Q3 = unname(quantile(b, 0.75)),
    
    mean_difference_pp =
      100 * (mean(d) - mean(b)),
    
    median_difference_pp =
      100 * (median(d) - median(b)),
    
    wilcoxon_U = U,
    
    rank_biserial = rank_biserial,
    
    nominal_p = nominal_p
  )
}

analysis_sets <- lapply(
  seq_len(nrow(spec)),
  function(i) {
    
    lapply(seq_len(nrow(directions)), function(j) {
      
      analysis_data %>%
        dplyr::filter(
          field == spec$field[i],
          direction == directions$direction[j]
        )
    })
  }
)

analysis_sets <- unlist(
  analysis_sets,
  recursive = FALSE
)

stopifnot(length(analysis_sets) == 8L)

gene_comparisons <- dplyr::bind_rows(
  lapply(analysis_sets, compare_genes)
)

gene_comparisons$BH_p <- NA_real_

primary_index <- which(
  gene_comparisons$priority == "Primary"
)

stopifnot(length(primary_index) == 2L)

gene_comparisons$BH_p[primary_index] <-
  stats::p.adjust(
    gene_comparisons$nominal_p[primary_index],
    method = "BH"
  )

stopifnot(
  nrow(gene_comparisons) == 8L,
  all(
    abs(gene_comparisons$rank_biserial) <= 1
  ),
  all(is.finite(gene_comparisons$nominal_p)),
  all(gene_comparisons$nominal_p >= 0),
  all(gene_comparisons$nominal_p <= 1)
)

cat("\nCHECK 3: PRIMARY GENE-LEVEL COMPARISONS\n")

print(
  gene_comparisons %>%
    dplyr::filter(priority == "Primary"),
  n = Inf, width = Inf
)

cat("\nCHECK 4: GENE-LEVEL SENSITIVITY COMPARISONS\n")

print(
  gene_comparisons %>%
    dplyr::filter(priority == "Sensitivity") %>%
    dplyr::select(
      field, direction,
      n_discordant, n_background,
      discordant_mean, background_mean,
      mean_difference_pp,
      discordant_median, background_median,
      rank_biserial, nominal_p
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 3. Stratified gene-cluster bootstrap
#
# Resample evaluable genes within each group.
# Preserve complete numerator/denominator count pairs.
#
# Report percentile CIs for pooled absolute differences.
# Also report CIs for equal-gene-weighted mean differences.
#
# No bootstrap P-values.
# ------------------------------------------------------------

bootstrap_group <- function(z, B) {
  
  stopifnot(
    nrow(z) > 0L,
    all(z$denominator > 0L),
    !anyNA(z$proportion)
  )
  
  n <- nrow(z)
  
  index <- matrix(
    sample.int(
      n,
      size = n * B,
      replace = TRUE
    ),
    nrow = n,
    ncol = B
  )
  
  sampled_numerator <- matrix(
    z$numerator[index],
    nrow = n,
    ncol = B
  )
  
  sampled_denominator <- matrix(
    z$denominator[index],
    nrow = n,
    ncol = B
  )
  
  sampled_proportion <- matrix(
    z$proportion[index],
    nrow = n,
    ncol = B
  )
  
  pooled <- colSums(sampled_numerator) /
    colSums(sampled_denominator)
  
  gene_mean <- colMeans(
    sampled_proportion
  )
  
  list(
    pooled = pooled,
    gene_mean = gene_mean
  )
}

bootstrap_comparison <- function(z) {
  
  d <- z %>%
    dplyr::filter(
      group == "Discordant",
      denominator > 0L
    ) %>%
    dplyr::arrange(gene)
  
  b <- z %>%
    dplyr::filter(
      group == "Background",
      denominator > 0L
    ) %>%
    dplyr::arrange(gene)
  
  # Reset the seed for each analysis so identical
  # definitions generate identical bootstrap results.
  
  set.seed(SEED)
  
  d_boot <- bootstrap_group(d, N_BOOT)
  b_boot <- bootstrap_group(b, N_BOOT)
  
  pooled_diff <- 100 * (
    d_boot$pooled - b_boot$pooled
  )
  
  gene_mean_diff <- 100 * (
    d_boot$gene_mean - b_boot$gene_mean
  )
  
  stopifnot(
    length(pooled_diff) == N_BOOT,
    length(gene_mean_diff) == N_BOOT,
    all(is.finite(pooled_diff)),
    all(is.finite(gene_mean_diff))
  )
  
  pooled_ci <- unname(
    stats::quantile(
      pooled_diff,
      c(0.025, 0.975),
      type = 7
    )
  )
  
  gene_mean_ci <- unname(
    stats::quantile(
      gene_mean_diff,
      c(0.025, 0.975),
      type = 7
    )
  )
  
  d_pooled <- sum(d$numerator) /
    sum(d$denominator)
  
  b_pooled <- sum(b$numerator) /
    sum(b$denominator)
  
  summary <- tibble::tibble(
    field = unique(z$field),
    definition = unique(z$definition),
    priority = unique(z$priority),
    direction = unique(z$direction),
    
    n_discordant = nrow(d),
    n_background = nrow(b),
    
    discordant_pooled = d_pooled,
    background_pooled = b_pooled,
    
    pooled_difference_pp =
      100 * (d_pooled - b_pooled),
    
    pooled_CI_lower = pooled_ci[1],
    pooled_CI_upper = pooled_ci[2],
    
    gene_mean_difference_pp =
      100 * (
        mean(d$proportion) -
          mean(b$proportion)
      ),
    
    gene_mean_CI_lower = gene_mean_ci[1],
    gene_mean_CI_upper = gene_mean_ci[2],
    
    n_bootstrap = N_BOOT,
    seed = SEED
  )
  
  draws <- tibble::tibble(
    field = unique(z$field),
    direction = unique(z$direction),
    
    iteration = seq_len(N_BOOT),
    
    pooled_difference_pp = pooled_diff,
    gene_mean_difference_pp = gene_mean_diff
  )
  
  list(
    summary = summary,
    draws = draws
  )
}

bootstrap_results <- lapply(
  analysis_sets,
  bootstrap_comparison
)

bootstrap_summary <- dplyr::bind_rows(
  lapply(
    bootstrap_results,
    function(z) z$summary
  )
)

bootstrap_draws <- dplyr::bind_rows(
  lapply(
    bootstrap_results,
    function(z) z$draws
  )
)

stopifnot(
  nrow(bootstrap_summary) == 8L,
  nrow(bootstrap_draws) == 8L * N_BOOT
)

bootstrap_qc <- bootstrap_summary %>%
  dplyr::left_join(
    x$pooled_comparisons %>%
      dplyr::select(
        field, direction,
        expected_pooled_difference_pp =
          difference_pp
      ),
    by = c("field", "direction")
  ) %>%
  dplyr::left_join(
    gene_comparisons %>%
      dplyr::select(
        field, direction,
        expected_gene_mean_difference_pp =
          mean_difference_pp
      ),
    by = c("field", "direction")
  ) %>%
  dplyr::mutate(
    pooled_point_exact =
      abs(
        pooled_difference_pp -
          expected_pooled_difference_pp
      ) < 1e-12,
    
    gene_mean_point_exact =
      abs(
        gene_mean_difference_pp -
          expected_gene_mean_difference_pp
      ) < 1e-12
  )

stopifnot(
  all(bootstrap_qc$pooled_point_exact),
  all(bootstrap_qc$gene_mean_point_exact)
)

cat("\nCHECK 5: GENE-CLUSTER BOOTSTRAP RESULTS\n")

print(
  bootstrap_summary %>%
    dplyr::select(
      field, direction,
      n_discordant, n_background,
      pooled_difference_pp,
      pooled_CI_lower, pooled_CI_upper,
      gene_mean_difference_pp,
      gene_mean_CI_lower, gene_mean_CI_upper
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 4. Exhaustive leave-one-gene-out influence analysis
#
# Primary endpoints only.
# No selective gene exclusion or refitted hypothesis tests.
# ------------------------------------------------------------

leave_one_gene_out <- function(z) {
  
  z <- z %>%
    dplyr::filter(denominator > 0L)
  
  d <- z[z$group == "Discordant", ]
  b <- z[z$group == "Background", ]
  
  kd <- sum(d$numerator)
  nd <- sum(d$denominator)
  
  kb <- sum(b$numerator)
  nb <- sum(b$denominator)
  
  full_pooled <- 100 * (
    kd / nd - kb / nb
  )
  
  full_gene_mean <- 100 * (
    mean(d$proportion) -
      mean(b$proportion)
  )
  
  dplyr::bind_rows(
    lapply(seq_len(nrow(z)), function(i) {
      
      omitted <- z[i, ]
      
      remaining <- z[-i, ]
      
      dr <- remaining[
        remaining$group == "Discordant",
      ]
      
      br <- remaining[
        remaining$group == "Background",
      ]
      
      stopifnot(
        nrow(dr) > 0L,
        nrow(br) > 0L,
        sum(dr$denominator) > 0L,
        sum(br$denominator) > 0L
      )
      
      pooled <- 100 * (
        sum(dr$numerator) /
          sum(dr$denominator) -
          sum(br$numerator) /
          sum(br$denominator)
      )
      
      gene_mean <- 100 * (
        mean(dr$proportion) -
          mean(br$proportion)
      )
      
      tibble::tibble(
        direction = unique(z$direction),
        
        omitted_gene = omitted$gene,
        omitted_group = omitted$group,
        
        omitted_numerator = omitted$numerator,
        omitted_denominator = omitted$denominator,
        
        full_pooled_difference_pp =
          full_pooled,
        
        omitted_pooled_difference_pp =
          pooled,
        
        pooled_change_pp =
          pooled - full_pooled,
        
        full_gene_mean_difference_pp =
          full_gene_mean,
        
        omitted_gene_mean_difference_pp =
          gene_mean,
        
        gene_mean_change_pp =
          gene_mean - full_gene_mean
      )
    })
  )
}

primary_sets <- Filter(
  function(z) {
    unique(z$field) == "eligible_ge2"
  },
  analysis_sets
)

stopifnot(length(primary_sets) == 2L)

influence <- dplyr::bind_rows(
  lapply(primary_sets, leave_one_gene_out)
)

stopifnot(
  nrow(influence) == 476L,
  
  !anyDuplicated(
    influence[c(
      "direction", "omitted_gene"
    )]
  )
)

influence_summary <- influence %>%
  dplyr::group_by(direction) %>%
  dplyr::summarise(
    n_omissions = dplyr::n(),
    
    full_pooled_difference_pp =
      dplyr::first(full_pooled_difference_pp),
    
    minimum_pooled_difference_pp =
      min(omitted_pooled_difference_pp),
    
    maximum_pooled_difference_pp =
      max(omitted_pooled_difference_pp),
    
    n_pooled_direction_reversals =
      sum(
        sign(omitted_pooled_difference_pp) *
          sign(full_pooled_difference_pp) < 0
      ),
    
    most_influential_pooled_gene =
      omitted_gene[
        which.max(abs(pooled_change_pp))
      ],
    
    full_gene_mean_difference_pp =
      dplyr::first(full_gene_mean_difference_pp),
    
    minimum_gene_mean_difference_pp =
      min(omitted_gene_mean_difference_pp),
    
    maximum_gene_mean_difference_pp =
      max(omitted_gene_mean_difference_pp),
    
    n_gene_mean_direction_reversals =
      sum(
        sign(omitted_gene_mean_difference_pp) *
          sign(full_gene_mean_difference_pp) < 0
      ),
    
    most_influential_gene_mean_gene =
      omitted_gene[
        which.max(abs(gene_mean_change_pp))
      ],
    
    .groups = "drop"
  )

cat("\nCHECK 6: LEAVE-ONE-GENE-OUT INFLUENCE\n")

print(
  influence_summary,
  n = Inf, width = Inf
)

cat("\nLargest influences on pooled estimates:\n")

print(
  influence %>%
    dplyr::group_by(direction) %>%
    dplyr::arrange(
      desc(abs(pooled_change_pp)),
      .by_group = TRUE
    ) %>%
    dplyr::slice_head(n = 5L) %>%
    dplyr::ungroup() %>%
    dplyr::select(
      direction,
      omitted_gene,
      omitted_group,
      omitted_denominator,
      omitted_numerator,
      omitted_pooled_difference_pp,
      pooled_change_pp
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 5. Frozen matched comparisons
#
# Complete pairs only.
# Undefined proportions are not imputed.
#
# Exact sign test excludes tied pairs.
# Paired Wilcoxon uses normal approximation where
# at least 10 non-zero differences are available.
#
# Sparse comparisons retain descriptive estimates
# and exact sign-test results.
# ------------------------------------------------------------

make_pair_data <- function(design_name, i, j) {
  
  denominator <- directions$denominator_field[j]
  proportion <- directions$proportion_field[j]
  
  z <- matched %>%
    dplyr::filter(
      design == design_name,
      field == spec$field[i]
    )
  
  d <- z %>%
    dplyr::filter(group == "Discordant") %>%
    dplyr::transmute(
      design,
      pair_id,
      
      discordant_gene = gene,
      discordant_partner = partner_gene,
      
      discordant_numerator = n_overlap,
      discordant_denominator =
        .data[[denominator]],
      
      discordant_proportion =
        .data[[proportion]]
    )
  
  b <- z %>%
    dplyr::filter(group == "Background") %>%
    dplyr::transmute(
      design,
      pair_id,
      
      background_gene = gene,
      background_partner = partner_gene,
      
      background_numerator = n_overlap,
      background_denominator =
        .data[[denominator]],
      
      background_proportion =
        .data[[proportion]]
    )
  
  stopifnot(
    !anyDuplicated(d$pair_id),
    !anyDuplicated(b$pair_id),
    setequal(d$pair_id, b$pair_id)
  )
  
  pairs <- dplyr::inner_join(
    d, b,
    by = c("design", "pair_id")
  ) %>%
    dplyr::mutate(
      field = spec$field[i],
      definition = spec$definition[i],
      priority = spec$priority[i],
      direction = directions$direction[j],
      
      pair_evaluable =
        discordant_denominator > 0L &
        background_denominator > 0L,
      
      difference_pp =
        100 * (
          discordant_proportion -
            background_proportion
        )
    )
  
  stopifnot(
    all(
      pairs$discordant_gene ==
        pairs$background_partner
    ),
    
    all(
      pairs$background_gene ==
        pairs$discordant_partner
    ),
    
    all(
      is.na(pairs$difference_pp) ==
        !pairs$pair_evaluable
    )
  )
  
  pairs
}

pair_sets <- list()

for (design_name in c("A", "B")) {
  
  for (i in seq_len(nrow(spec))) {
    
    for (j in seq_len(nrow(directions))) {
      
      pair_sets[[length(pair_sets) + 1L]] <-
        make_pair_data(
          design_name, i, j
        )
    }
  }
}

pair_data <- dplyr::bind_rows(pair_sets)

stopifnot(
  length(pair_sets) == 16L,
  nrow(pair_data) == 408L,
  
  !anyDuplicated(
    pair_data[c(
      "design", "pair_id",
      "field", "direction"
    )]
  )
)

compare_pairs <- function(z) {
  
  evaluable <- z %>%
    dplyr::filter(pair_evaluable)
  
  delta <- evaluable$difference_pp
  
  # Numerical tolerance only for floating-point ties.
  
  delta[abs(delta) < 1e-12] <- 0
  
  n <- length(delta)
  
  n_positive <- sum(delta > 0)
  n_negative <- sum(delta < 0)
  n_tied <- sum(delta == 0)
  
  informative <- n_positive + n_negative
  
  sign_p <- NA_real_
  wilcoxon_p <- NA_real_
  
  signed_rank_biserial <- NA_real_
  
  if (informative > 0L) {
    
    sign_p <- stats::binom.test(
      n_positive,
      informative,
      p = 0.5,
      alternative = "two.sided"
    )$p.value
    
    nonzero <- delta[delta != 0]
    
    signed_ranks <- rank(
      abs(nonzero),
      ties.method = "average"
    )
    
    signed_rank_biserial <-
      sum(sign(nonzero) * signed_ranks) /
      sum(signed_ranks)
  }
  
  if (informative >= 10L) {
    
    wilcoxon_p <- stats::wilcox.test(
      delta,
      mu = 0,
      alternative = "two.sided",
      exact = FALSE,
      correct = TRUE
    )$p.value
  }
  
  tibble::tibble(
    design = unique(z$design),
    field = unique(z$field),
    definition = unique(z$definition),
    priority = unique(z$priority),
    direction = unique(z$direction),
    
    n_frozen_pairs = nrow(z),
    n_evaluable_pairs = n,
    
    n_undefined_pairs = nrow(z) - n,
    
    discordant_mean = if (n > 0L) {
      mean(evaluable$discordant_proportion)
    } else {
      NA_real_
    },
    
    background_mean = if (n > 0L) {
      mean(evaluable$background_proportion)
    } else {
      NA_real_
    },
    
    mean_paired_difference_pp = if (n > 0L) {
      mean(delta)
    } else {
      NA_real_
    },
    
    median_paired_difference_pp = if (n > 0L) {
      median(delta)
    } else {
      NA_real_
    },
    
    n_positive_pairs = n_positive,
    n_negative_pairs = n_negative,
    n_tied_pairs = n_tied,
    
    n_informative_pairs = informative,
    
    signed_rank_biserial =
      signed_rank_biserial,
    
    exact_sign_p = sign_p,
    
    paired_wilcoxon_p = wilcoxon_p,
    
    sparse_comparison = informative < 10L
  )
}

matched_comparisons <- dplyr::bind_rows(
  lapply(pair_sets, compare_pairs)
)

stopifnot(
  nrow(matched_comparisons) == 16L,
  
  all(
    matched_comparisons$n_positive_pairs +
      matched_comparisons$n_negative_pairs +
      matched_comparisons$n_tied_pairs ==
      matched_comparisons$n_evaluable_pairs
  )
)

# Reconcile matched denominator counts against 13e.

matched_qc <- matched_comparisons %>%
  dplyr::left_join(
    x$matched_inventory,
    by = c("design", "field"),
    suffix = c("", "_expected")
  ) %>%
  dplyr::mutate(
    expected_evaluable_pairs =
      dplyr::case_when(
        direction == "Population-to-ClinVar" ~
          n_population_to_ClinVar_pairs,
        
        direction == "ClinVar-to-population" ~
          n_ClinVar_to_population_pairs
      ),
    
    counts_exact =
      n_frozen_pairs ==
      n_frozen_pairs_expected &
      
      n_evaluable_pairs ==
      expected_evaluable_pairs
  )

stopifnot(
  nrow(matched_qc) == 16L,
  all(matched_qc$counts_exact)
)

cat("\nCHECK 7: PRIMARY MATCHED COMPARISONS\n")

print(
  matched_comparisons %>%
    dplyr::filter(priority == "Primary"),
  n = Inf, width = Inf
)

cat("\nCHECK 8: MATCHED SENSITIVITY COMPARISONS\n")

print(
  matched_comparisons %>%
    dplyr::filter(priority == "Sensitivity") %>%
    dplyr::select(
      design, field, direction,
      n_evaluable_pairs,
      mean_paired_difference_pp,
      median_paired_difference_pp,
      n_positive_pairs,
      n_negative_pairs,
      n_tied_pairs,
      exact_sign_p,
      paired_wilcoxon_p
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 6. Validate identical eligibility definitions
#
# Primary and Entrez-corroborated results must agree.
# Do not treat duplicated endpoints as independent evidence.
# ------------------------------------------------------------

check_identical_results <- function(z) {
  
  a <- z %>%
    dplyr::filter(field == "eligible_ge2") %>%
    dplyr::select(
      -dplyr::any_of(
        c(
          "field", "definition",
          "priority", "BH_p"
        )
      )
    )
  
  b <- z %>%
    dplyr::filter(
      field == "eligible_ge2_gene_corroborated"
    ) %>%
    dplyr::select(
      -dplyr::any_of(
        c(
          "field", "definition",
          "priority", "BH_p"
        )
      )
    )
  
  isTRUE(
    all.equal(
      as.data.frame(a),
      as.data.frame(b),
      check.attributes = FALSE,
      tolerance = 1e-12
    )
  )
}

identical_endpoint_qc <- tibble::tibble(
  analysis = c(
    "Gene-level comparisons",
    "Bootstrap summaries",
    "Bootstrap draws",
    "Matched comparisons"
  ),
  
  identical_results = c(
    check_identical_results(
      gene_comparisons
    ),
    
    check_identical_results(
      bootstrap_summary
    ),
    
    check_identical_results(
      bootstrap_draws
    ),
    
    check_identical_results(
      matched_comparisons
    )
  )
)

stopifnot(
  all(identical_endpoint_qc$identical_results)
)

cat("\nCHECK 9: IDENTICAL ENDPOINT RECONCILIATION\n")

print(
  identical_endpoint_qc,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 7. Supplementary tables
# ------------------------------------------------------------

table_data <- list(
  S59 = gene_comparisons,
  S60 = bootstrap_summary,
  S61 = influence,
  S62 = matched_comparisons
)

table_paths <- c(
  S59 = file.path(
    TABLES,
    "Table_S59_gene_level_ClinVar_comparisons.csv"
  ),
  
  S60 = file.path(
    TABLES,
    "Table_S60_gene_cluster_bootstrap_ClinVar.csv"
  ),
  
  S61 = file.path(
    TABLES,
    "Table_S61_ClinVar_leave_one_gene_out.csv"
  ),
  
  S62 = file.path(
    TABLES,
    "Table_S62_matched_ClinVar_comparisons.csv"
  )
)

table_qc <- dplyr::bind_rows(
  lapply(names(table_data), function(nm) {
    
    original <- table_data[[nm]]
    
    readr::write_csv(
      original,
      table_paths[[nm]],
      na = "NA"
    )
    
    types <- lapply(original, function(z) {
      
      if (is.logical(z)) {
        readr::col_logical()
      } else if (is.numeric(z)) {
        readr::col_double()
      } else {
        readr::col_character()
      }
    })
    
    recovered <- readr::read_csv(
      table_paths[[nm]],
      col_types = do.call(readr::cols, types),
      na = "NA",
      show_col_types = FALSE
    )
    
    reconciled <- isTRUE(
      all.equal(
        as.data.frame(original),
        as.data.frame(recovered),
        check.attributes = FALSE,
        tolerance = 1e-12
      )
    )
    
    tibble::tibble(
      table = nm,
      path = table_paths[[nm]],
      n_rows = nrow(recovered),
      
      parse_problems =
        nrow(readr::problems(recovered)),
      
      reconciled = reconciled
    )
  })
)

stopifnot(
  all(table_qc$reconciled),
  all(table_qc$parse_problems == 0L)
)

cat("\nCHECK 10: SUPPLEMENTARY TABLE RECONCILIATION\n")

print(table_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_gene_direction_definition_records =
    nrow(analysis_data),
  
  n_gene_comparisons =
    nrow(gene_comparisons),
  
  n_primary_gene_comparisons =
    length(primary_index),
  
  n_primary_BH_adjusted =
    sum(!is.na(gene_comparisons$BH_p)),
  
  n_bootstrap_comparisons =
    nrow(bootstrap_summary),
  
  n_bootstrap_draws =
    nrow(bootstrap_draws),
  
  n_bootstrap_point_reconciliations =
    sum(
      bootstrap_qc$pooled_point_exact &
        bootstrap_qc$gene_mean_point_exact
    ),
  
  n_leave_one_gene_out_records =
    nrow(influence),
  
  n_matched_pair_direction_records =
    nrow(pair_data),
  
  n_matched_comparisons =
    nrow(matched_comparisons),
  
  n_matched_count_reconciliations =
    sum(matched_qc$counts_exact),
  
  n_identical_endpoint_reconciliations =
    sum(identical_endpoint_qc$identical_results),
  
  n_reconciled_supplementary_tables =
    sum(table_qc$reconciled),
  
  original_input_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUT))
    ),
  
  regression_models_fitted = FALSE,
  new_matching_performed = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinvar_statistical_comparisons_complete <-
  validation_summary$n_gene_direction_definition_records == 2880L &
  validation_summary$n_gene_comparisons == 8L &
  validation_summary$n_primary_BH_adjusted == 2L &
  validation_summary$n_bootstrap_comparisons == 8L &
  validation_summary$n_bootstrap_draws == 80000L &
  validation_summary$n_bootstrap_point_reconciliations == 8L &
  validation_summary$n_leave_one_gene_out_records == 476L &
  validation_summary$n_matched_pair_direction_records == 408L &
  validation_summary$n_matched_comparisons == 16L &
  validation_summary$n_matched_count_reconciliations == 16L &
  validation_summary$n_identical_endpoint_reconciliations == 4L &
  validation_summary$n_reconciled_supplementary_tables == 4L &
  validation_summary$original_input_unchanged

stopifnot(
  isTRUE(
    validation_summary$clinvar_statistical_comparisons_complete
  )
)

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "13f_analysis_inventory.csv" =
    analysis_inventory,
  
  "13f_bootstrap_point_reconciliation.csv" =
    bootstrap_qc,
  
  "13f_influence_summary.csv" =
    influence_summary,
  
  "13f_matched_pair_data.csv" =
    pair_data,
  
  "13f_matched_count_reconciliation.csv" =
    matched_qc,
  
  "13f_identical_endpoint_qc.csv" =
    identical_endpoint_qc,
  
  "13f_table_reconciliation.csv" =
    table_qc,
  
  "13f_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm),
    na = "NA"
  )
}

# ------------------------------------------------------------
# 9. Save authoritative statistical comparison cache
# ------------------------------------------------------------

OUT <- file.path(
  CACHE,
  "13_clinvar_statistical_comparisons.rds"
)

result <- list(
  input_path = INPUT,
  input_md5 = input_md5,
  
  parameters = list(
    n_bootstrap = N_BOOT,
    seed = SEED,
    CI_method = "Percentile gene-cluster bootstrap",
    bootstrap_population =
      "Positive-denominator genes within each group",
    primary_multiplicity =
      "BH across two primary gene-level Wilcoxon tests",
    matched_wilcoxon_min_informative_pairs =
      10L
  ),
  
  endpoint_spec = spec,
  direction_spec = directions,
  
  analysis_data = analysis_data,
  analysis_inventory = analysis_inventory,
  
  gene_comparisons = gene_comparisons,
  
  bootstrap_summary = bootstrap_summary,
  bootstrap_draws = bootstrap_draws,
  bootstrap_qc = bootstrap_qc,
  
  influence = influence,
  influence_summary = influence_summary,
  
  pair_data = pair_data,
  matched_comparisons = matched_comparisons,
  matched_qc = matched_qc,
  
  identical_endpoint_qc =
    identical_endpoint_qc,
  
  table_paths = table_paths,
  table_qc = table_qc,
  
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("CLINVAR STATISTICAL COMPARISONS COMPLETE\n")
cat("============================================\n")

cat("Gene-level comparisons: 8\n")
cat("Primary BH-adjusted comparisons: 2\n")
cat("Gene-cluster bootstrap comparisons: 8\n")
cat("Bootstrap draws: 80000\n")
cat("Leave-one-gene-out records: 476\n")
cat("Matched comparisons: 16\n")
cat("Matched count reconciliations: 16/16\n")
cat("Identical endpoint reconciliations: 4/4\n")
cat("Supplementary tables reconciled: 4/4\n")
cat("Original input unchanged: TRUE\n")
cat("Regression models fitted: FALSE\n")
cat("New matching performed: FALSE\n")
cat("New resource retrieval: FALSE\n")
cat("Output cache:", OUT, "\n")
