
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06p: BASELINE VARIANT CHARACTERISATION
#
# Primary population:
#   4,394 constraint-aligned HC pLoF SNVs
#   360 frozen representative transcripts
#
# Gene-level proportions:
#   32 discordant + 309 background genes with >=1 pLoF
#
# Absolute counts:
#   All 360 genes
#
# Pooled summaries are descriptive.
# Gene-level Wilcoxon comparisons are exploratory.
#
# No new variant eligibility filters.
# No remote retrieval.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and fixed settings
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

FINAL_PATH <- file.path(
  CACHE_DIR,
  "06_constraint_aligned_variants_final.rds"
)

BURDEN_PATH <- file.path(
  CACHE_DIR,
  "primary_burden_scores.rds"
)

CANDIDATE_PATH <- file.path(
  CACHE_DIR,
  "06_archived_full_population_candidates.rds"
)

stopifnot(
  all(file.exists(c(
    FINAL_PATH,
    BURDEN_PATH,
    CANDIDATE_PATH
  )))
)

input_paths <- c(
  FINAL_PATH,
  BURDEN_PATH,
  CANDIDATE_PATH
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

# ------------------------------------------------------------
# 2. Validate authoritative inputs
# ------------------------------------------------------------

x <- readRDS(FINAL_PATH)

burden <- readRDS(BURDEN_PATH)

v <- x$primary_plof

genes <- x$gene_reconciliation

stopifnot(
  
  isTRUE(
    x$validation_summary$
      full_constraint_reconciliation_signed_off
  ),
  
  nrow(v) == 4394L,
  
  nrow(genes) == 360L,
  
  nrow(burden) == 360L,
  
  !anyDuplicated(genes$gene),
  
  !anyDuplicated(burden$gene),
  
  !anyDuplicated(
    v[c("requested_gene", "variant_id")]
  ),
  
  sum(v$group == "Discordant") == 1052L,
  
  sum(v$group == "Background") == 3342L,
  
  sum(genes$reconstructed_plof == 0) == 19L,
  
  all(
    genes$group[
      genes$reconstructed_plof == 0
    ] == "Background"
  ),
  
  all(
    genes$reconstructed_plof ==
      genes$frozen_plof
  )
)

reference_qc <- genes %>%
  
  dplyr::left_join(
    
    burden %>%
      
      dplyr::transmute(
        
        gene,
        
        burden_group = group,
        
        burden_transcript = transcript,
        
        burden_plof = plof_obs,
        
        burden_synonymous = syn_obs
      ),
    
    by = "gene"
  )

stopifnot(
  
  nrow(reference_qc) == 360L,
  
  all(
    reference_qc$group ==
      reference_qc$burden_group
  ),
  
  all(
    reference_qc$transcript ==
      reference_qc$burden_transcript
  ),
  
  all(
    reference_qc$reconstructed_plof ==
      reference_qc$burden_plof
  ),
  
  all(
    reference_qc$reconstructed_synonymous ==
      reference_qc$burden_synonymous
  )
)

cat("\nCHECK 1: INPUT CONSISTENCY PASSED\n")

# ------------------------------------------------------------
# 3. Define variant-level characteristics
#
# Consequence classes are mutually exclusive.
# Do not silently prioritise multiple primary
# pLoF consequence classes.
# ------------------------------------------------------------

stopifnot(
  
  !anyNA(
    v[c(
      "AC",
      "AN",
      "AF",
      "nhomalt",
      "LoF_flags",
      "loftee_flagged",
      "segdup",
      "lcr",
      "has_stop_gained",
      "has_splice_acceptor",
      "has_splice_donor"
    )]
  ),
  
  all(v$AC >= 1),
  
  all(v$AN >= v$AC),
  
  all(v$AF > 0),
  
  all(v$AF <= 0.001),
  
  all(v$nhomalt >= 0),
  
  all(2 * v$nhomalt <= v$AC),
  
  all(v$AC == floor(v$AC)),
  
  all(v$nhomalt == floor(v$nhomalt))
)

v <- v %>%
  
  dplyr::mutate(
    
    n_primary_consequences =
      
      as.integer(has_stop_gained) +
      
      as.integer(has_splice_acceptor) +
      
      as.integer(has_splice_donor),
    
    consequence_class = dplyr::case_when(
      
      n_primary_consequences != 1L ~
        "Multiple or unresolved",
      
      has_stop_gained ~
        "Stop gained",
      
      has_splice_acceptor ~
        "Splice acceptor",
      
      has_splice_donor ~
        "Splice donor",
      
      TRUE ~
        "Unresolved"
    ),
    
    is_singleton =
      AC == 1,
    
    is_doubleton =
      AC == 2,
    
    observed_homozygote =
      nhomalt > 0,
    
    any_loftee_flag =
      nzchar(LoF_flags),
    
    log10_AF =
      log10(AF),
    
    log10_AC =
      log10(AC)
  )

consequence_qc <- v %>%
  
  dplyr::count(
    
    group,
    
    consequence_class,
    
    n_primary_consequences
  )

cat("\nCHECK 2: CONSEQUENCE CLASSIFICATION\n")

print(
  consequence_qc,
  n = Inf,
  width = Inf
)

stopifnot(
  
  all(v$n_primary_consequences == 1L),
  
  !any(v$has_frameshift),
  
  identical(
    v$any_loftee_flag,
    v$loftee_flagged
  )
)

# ------------------------------------------------------------
# 4. Pooled variant characteristics
#
# Descriptive counts and proportions only.
# Do not assign variant-level inferential P values.
# ------------------------------------------------------------

pooled_qc <- v %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes_with_plof =
      dplyr::n_distinct(requested_gene),
    
    n_stop_gained =
      sum(has_stop_gained),
    
    n_splice_acceptor =
      sum(has_splice_acceptor),
    
    n_splice_donor =
      sum(has_splice_donor),
    
    n_essential_splice =
      
      sum(
        has_splice_acceptor |
          has_splice_donor
      ),
    
    n_singletons =
      sum(is_singleton),
    
    n_doubletons =
      sum(is_doubleton),
    
    n_flagged =
      sum(any_loftee_flag),
    
    n_homozygous_variants =
      sum(observed_homozygote),
    
    cumulative_nhomalt =
      sum(nhomalt),
    
    cumulative_AC =
      sum(AC),
    
    median_AC =
      stats::median(AC),
    
    maximum_AC =
      max(AC),
    
    median_AF =
      stats::median(AF),
    
    maximum_AF =
      max(AF),
    
    median_AN =
      stats::median(AN),
    
    .groups = "drop"
  ) %>%
  
  dplyr::mutate(
    
    proportion_stop_gained =
      n_stop_gained / n_variants,
    
    proportion_splice_acceptor =
      n_splice_acceptor / n_variants,
    
    proportion_splice_donor =
      n_splice_donor / n_variants,
    
    proportion_essential_splice =
      n_essential_splice / n_variants,
    
    proportion_singleton =
      n_singletons / n_variants,
    
    proportion_flagged =
      n_flagged / n_variants,
    
    proportion_homozygous =
      n_homozygous_variants / n_variants
  )

stopifnot(
  
  sum(pooled_qc$n_variants) == 4394L,
  
  sum(pooled_qc$n_genes_with_plof) == 341L,
  
  sum(pooled_qc$n_stop_gained) == 2912L,
  
  sum(pooled_qc$n_splice_acceptor) == 802L,
  
  sum(pooled_qc$n_splice_donor) == 680L,
  
  sum(pooled_qc$n_singletons) == 3525L,
  
  sum(pooled_qc$n_flagged) == 297L,
  
  sum(pooled_qc$n_homozygous_variants) == 3L,
  
  sum(pooled_qc$cumulative_nhomalt) == 9,
  
  sum(pooled_qc$cumulative_AC) == 10790
)

cat("\nCHECK 3: POOLED VARIANT INVENTORY\n")

print(
  pooled_qc,
  width = Inf
)

# ------------------------------------------------------------
# 5. Gene-level variant characteristics
#
# Summarise observed variants first.
# Then left join onto the complete 360-gene universe.
# ------------------------------------------------------------

observed_gene_summary <- v %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_plof =
      dplyr::n(),
    
    n_stop_gained =
      sum(has_stop_gained),
    
    n_splice_acceptor =
      sum(has_splice_acceptor),
    
    n_splice_donor =
      sum(has_splice_donor),
    
    n_essential_splice =
      
      sum(
        has_splice_acceptor |
          has_splice_donor
      ),
    
    n_singletons =
      sum(is_singleton),
    
    n_doubletons =
      sum(is_doubleton),
    
    n_flagged =
      sum(any_loftee_flag),
    
    n_homozygous_variants =
      sum(observed_homozygote),
    
    cumulative_nhomalt =
      sum(nhomalt),
    
    cumulative_AC =
      sum(AC),
    
    median_AC =
      stats::median(AC),
    
    median_AF =
      stats::median(AF),
    
    maximum_AF =
      max(AF),
    
    median_log10_AF =
      stats::median(log10_AF),
    
    median_AN =
      stats::median(AN),
    
    .groups = "drop"
  )

COUNT_COLUMNS <- c(
  
  "n_plof",
  
  "n_stop_gained",
  
  "n_splice_acceptor",
  
  "n_splice_donor",
  
  "n_essential_splice",
  
  "n_singletons",
  
  "n_doubletons",
  
  "n_flagged",
  
  "n_homozygous_variants",
  
  "cumulative_nhomalt",
  
  "cumulative_AC"
)

gene_summary <- genes %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    cds_length,
    
    frozen_plof,
    
    frozen_synonymous
  ) %>%
  
  dplyr::left_join(
    
    observed_gene_summary,
    
    by = c(
      
      "gene" = "requested_gene",
      
      "group" = "group"
    )
  ) %>%
  
  dplyr::mutate(
    
    dplyr::across(
      
      dplyr::all_of(COUNT_COLUMNS),
      
      ~ dplyr::coalesce(.x, 0)
    ),
    
    proportion_evaluable =
      n_plof > 0,
    
    proportion_stop_gained =
      
      ifelse(
        proportion_evaluable,
        n_stop_gained / n_plof,
        NA_real_
      ),
    
    proportion_splice_acceptor =
      
      ifelse(
        proportion_evaluable,
        n_splice_acceptor / n_plof,
        NA_real_
      ),
    
    proportion_splice_donor =
      
      ifelse(
        proportion_evaluable,
        n_splice_donor / n_plof,
        NA_real_
      ),
    
    proportion_essential_splice =
      
      ifelse(
        proportion_evaluable,
        n_essential_splice / n_plof,
        NA_real_
      ),
    
    proportion_singleton =
      
      ifelse(
        proportion_evaluable,
        n_singletons / n_plof,
        NA_real_
      ),
    
    proportion_flagged =
      
      ifelse(
        proportion_evaluable,
        n_flagged / n_plof,
        NA_real_
      ),
    
    proportion_homozygous =
      
      ifelse(
        proportion_evaluable,
        n_homozygous_variants / n_plof,
        NA_real_
      ),
    
    mean_AC =
      
      ifelse(
        proportion_evaluable,
        cumulative_AC / n_plof,
        NA_real_
      )
  )

stopifnot(
  
  nrow(gene_summary) == 360L,
  
  !anyDuplicated(gene_summary$gene),
  
  all(
    gene_summary$n_plof ==
      gene_summary$frozen_plof
  ),
  
  sum(gene_summary$n_plof) == 4394,
  
  sum(!gene_summary$proportion_evaluable) == 19L,
  
  sum(
    gene_summary$proportion_evaluable &
      gene_summary$group == "Discordant"
  ) == 32L,
  
  sum(
    gene_summary$proportion_evaluable &
      gene_summary$group == "Background"
  ) == 309L
)

PROPORTION_COLUMNS <- c(
  
  "proportion_stop_gained",
  
  "proportion_splice_acceptor",
  
  "proportion_splice_donor",
  
  "proportion_essential_splice",
  
  "proportion_singleton",
  
  "proportion_flagged",
  
  "proportion_homozygous"
)

for (nm in PROPORTION_COLUMNS) {
  
  stopifnot(
    
    all(
      is.na(
        gene_summary[[nm]][
          !gene_summary$proportion_evaluable
        ]
      )
    ),
    
    all(
      is.finite(
        gene_summary[[nm]][
          gene_summary$proportion_evaluable
        ]
      )
    ),
    
    all(
      gene_summary[[nm]][
        gene_summary$proportion_evaluable
      ] >= 0
    ),
    
    all(
      gene_summary[[nm]][
        gene_summary$proportion_evaluable
      ] <= 1
    )
  )
}

evaluable_qc <- gene_summary %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_genes_with_plof =
      sum(proportion_evaluable),
    
    n_zero_plof =
      sum(n_plof == 0),
    
    total_plof =
      sum(n_plof),
    
    minimum_plof =
      min(n_plof),
    
    maximum_plof =
      max(n_plof),
    
    .groups = "drop"
  )

cat("\nCHECK 4: GENE-LEVEL DENOMINATORS\n")

print(
  evaluable_qc,
  width = Inf
)

# ------------------------------------------------------------
# 6. Gene-level comparative statistics
#
# Primary exploratory comparisons:
#   Stop-gained proportion
#   Singleton proportion
#   LOFTEE-flagged proportion
#   Mean allele count
#   Median allele frequency
#
# Additional descriptive comparison:
#   Splice acceptor and donor proportions
#
# Essential-splice proportion is complementary
# to stop-gained proportion and is not separately
# hypothesis-tested.
#
# Homozygous observations are too sparse for
# meaningful primary inferential comparison.
# ------------------------------------------------------------

comparison_spec <- tibble::tribble(
  
  ~metric, ~label, ~scale_factor, ~comparison_type,
  
  "proportion_stop_gained",
  "Stop-gained variants (%)",
  100,
  "Primary exploratory",
  
  "proportion_splice_acceptor",
  "Splice acceptor variants (%)",
  100,
  "Descriptive",
  
  "proportion_splice_donor",
  "Splice donor variants (%)",
  100,
  "Descriptive",
  
  "proportion_essential_splice",
  "Essential splice variants (%)",
  100,
  "Descriptive",
  
  "proportion_singleton",
  "Singleton variants (%)",
  100,
  "Primary exploratory",
  
  "proportion_flagged",
  "LOFTEE-flagged variants (%)",
  100,
  "Primary exploratory",
  
  "mean_AC",
  "Mean allele count per variant",
  1,
  "Primary exploratory",
  
  "median_AC",
  "Median allele count",
  1,
  "Descriptive",
  
  "median_AF",
  "Median allele frequency",
  1,
  "Primary exploratory",
  
  "maximum_AF",
  "Maximum allele frequency",
  1,
  "Descriptive",
  
  "proportion_homozygous",
  "Variants observed in homozygotes (%)",
  100,
  "Descriptive"
)

compare_gene_metric <- function(
    metric,
    label,
    scale_factor,
    comparison_type
) {
  
  d <- gene_summary[[metric]][
    
    gene_summary$group == "Discordant"
  ]
  
  b <- gene_summary[[metric]][
    
    gene_summary$group == "Background"
  ]
  
  d <- d[is.finite(d)] * scale_factor
  
  b <- b[is.finite(b)] * scale_factor
  
  stopifnot(
    
    length(d) == 32L,
    
    length(b) == 309L
  )
  
  med_d <- stats::median(d)
  
  med_b <- stats::median(b)
  
  q_d <- stats::quantile(
    
    d,
    
    c(0.25, 0.75),
    
    names = FALSE,
    
    type = 7
  )
  
  q_b <- stats::quantile(
    
    b,
    
    c(0.25, 0.75),
    
    names = FALSE,
    
    type = 7
  )
  
  # Rank-biserial effect:
  # P(discordant > background)
  # minus P(discordant < background).
  #
  # Ties contribute zero.
  
  pairwise_difference <- outer(
    
    d,
    
    b,
    
    FUN = "-"
  )
  
  rank_biserial <- mean(
    
    sign(pairwise_difference)
  )
  
  p <- NA_real_
  
  test_status <- "Descriptive only"
  
  if (
    comparison_type == "Primary exploratory"
  ) {
    
    if (
      length(unique(c(d, b))) > 1L
    ) {
      
      fit <- stats::wilcox.test(
        
        d,
        
        b,
        
        alternative = "two.sided",
        
        exact = FALSE,
        
        correct = TRUE
      )
      
      p <- fit$p.value
      
      test_status <-
        "Wilcoxon rank-sum, nominal"
      
    } else {
      
      test_status <-
        "Not tested: no variation"
    }
  }
  
  tibble::tibble(
    
    metric = metric,
    
    label = label,
    
    comparison_type =
      comparison_type,
    
    n_discordant =
      length(d),
    
    n_background =
      length(b),
    
    discordant_median =
      med_d,
    
    discordant_q1 =
      q_d[1],
    
    discordant_q3 =
      q_d[2],
    
    background_median =
      med_b,
    
    background_q1 =
      q_b[1],
    
    background_q3 =
      q_b[2],
    
    median_difference =
      med_d - med_b,
    
    rank_biserial =
      rank_biserial,
    
    p_nominal =
      p,
    
    test_status =
      test_status
  )
}

comparisons <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(nrow(comparison_spec)),
    
    function(i) {
      
      do.call(
        
        compare_gene_metric,
        
        as.list(
          comparison_spec[i, ]
        )
      )
    }
  )
)

# Benjamini-Hochberg adjustment across the five
# prespecified exploratory comparisons only.
#
# Retain nominal P values alongside adjusted values.

comparisons$p_BH <- NA_real_

tested <- which(
  
  comparisons$comparison_type ==
    "Primary exploratory" &
    
    is.finite(comparisons$p_nominal)
)

if (length(tested) > 0L) {
  
  comparisons$p_BH[tested] <-
    
    stats::p.adjust(
      
      comparisons$p_nominal[tested],
      
      method = "BH"
    )
}

cat("\nCHECK 5: GENE-LEVEL COMPARISONS\n")

print(
  
  comparisons %>%
    
    dplyr::select(
      
      label,
      
      n_discordant,
      
      n_background,
      
      discordant_median,
      
      discordant_q1,
      
      discordant_q3,
      
      background_median,
      
      background_q1,
      
      background_q3,
      
      median_difference,
      
      rank_biserial,
      
      p_nominal,
      
      p_BH
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Allele-count distribution
#
# Descriptive pooled distribution.
# Do not treat individual variants as independent.
# ------------------------------------------------------------

v <- v %>%
  
  dplyr::mutate(
    
    AC_category = dplyr::case_when(
      
      AC == 1 ~ "1",
      
      AC == 2 ~ "2",
      
      AC <= 5 ~ "3-5",
      
      AC <= 10 ~ "6-10",
      
      AC <= 50 ~ "11-50",
      
      AC > 50 ~ "51+",
      
      TRUE ~ "Unclassified"
    )
  )

AC_LEVELS <- c(
  
  "1",
  
  "2",
  
  "3-5",
  
  "6-10",
  
  "11-50",
  
  "51+"
)

stopifnot(
  all(v$AC_category %in% AC_LEVELS)
)

AC_distribution <- v %>%
  
  dplyr::count(
    
    group,
    
    AC_category,
    
    name = "n_variants"
  ) %>%
  
  tidyr::complete(
    
    group,
    
    AC_category = AC_LEVELS,
    
    fill = list(n_variants = 0L)
  ) %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::mutate(
    
    proportion =
      
      n_variants / sum(n_variants)
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::mutate(
    
    category_order =
      
      match(
        AC_category,
        AC_LEVELS
      )
  ) %>%
  
  dplyr::arrange(
    
    group,
    
    category_order
  )

cat("\nCHECK 6: ALLELE-COUNT DISTRIBUTION\n")

print(
  
  AC_distribution,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Homozygous and highest-frequency variant inventory
#
# Do not infer individual clinical phenotypes.
# Cumulative nhomalt is not a count of unique people.
# ------------------------------------------------------------

homozygous_variants <- v %>%
  
  dplyr::filter(
    observed_homozygote
  ) %>%
  
  dplyr::select(
    
    requested_gene,
    
    requested_transcript,
    
    group,
    
    variant_id,
    
    Consequence,
    
    HGVSc,
    
    HGVSp,
    
    AC,
    
    AN,
    
    AF,
    
    nhomalt,
    
    LoF_flags,
    
    segdup,
    
    lcr,
    
    median_depth
  ) %>%
  
  dplyr::arrange(
    
    dplyr::desc(nhomalt),
    
    dplyr::desc(AF)
  )

highest_frequency_variants <- v %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::arrange(
    
    dplyr::desc(AF),
    
    variant_id,
    
    .by_group = TRUE
  ) %>%
  
  dplyr::slice_head(n = 10L) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::select(
    
    requested_gene,
    
    requested_transcript,
    
    group,
    
    variant_id,
    
    Consequence,
    
    HGVSc,
    
    HGVSp,
    
    AC,
    
    AN,
    
    AF,
    
    nhomalt,
    
    LoF_flags,
    
    segdup,
    
    lcr,
    
    median_depth
  )

stopifnot(
  
  nrow(homozygous_variants) == 3L,
  
  sum(homozygous_variants$nhomalt) == 9,
  
  all(
    homozygous_variants$group ==
      "Background"
  )
)

cat("\nCHECK 7: HOMOZYGOUS OBSERVATIONS\n")

print(
  
  homozygous_variants,
  
  n = Inf,
  
  width = Inf
)

cat("\nHighest-frequency variants by group:\n")

print(
  
  highest_frequency_variants,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Individual LOFTEE flag inventory
#
# Split comma-separated flag combinations into
# individual tokens. A variant may contribute to
# more than one token category.
# ------------------------------------------------------------

flag_tokens <- v %>%
  
  dplyr::filter(
    any_loftee_flag
  ) %>%
  
  dplyr::select(
    
    requested_gene,
    
    group,
    
    variant_id,
    
    LoF_flags
  ) %>%
  
  tidyr::separate_rows(
    
    LoF_flags,
    
    sep = ","
  ) %>%
  
  dplyr::mutate(
    
    LoF_flags =
      trimws(LoF_flags)
  ) %>%
  
  dplyr::distinct(
    
    requested_gene,
    
    group,
    
    variant_id,
    
    LoF_flags
  )

stopifnot(
  
  all(nzchar(flag_tokens$LoF_flags)),
  
  nrow(
    
    flag_tokens %>%
      
      dplyr::distinct(
        requested_gene,
        variant_id
      )
    
  ) == 297L
)

flag_inventory <- flag_tokens %>%
  
  dplyr::group_by(
    
    group,
    
    LoF_flags
  ) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(
        requested_gene
      ),
    
    .groups = "drop"
  ) %>%
  
  tidyr::complete(
    
    group,
    
    LoF_flags,
    
    fill = list(
      
      n_variants = 0L,
      
      n_genes = 0L
    )
  ) %>%
  
  dplyr::left_join(
    
    pooled_qc %>%
      
      dplyr::select(
        
        group,
        
        total_plof = n_variants
      ),
    
    by = "group"
  ) %>%
  
  dplyr::mutate(
    
    proportion_all_plof =
      
      n_variants / total_plof
  )

cat("\nCHECK 8: LOFTEE FLAG INVENTORY\n")

print(
  
  flag_inventory,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Extended SNV/indel population
#
# Descriptive separate population.
#
# Same PASS, positive AC, HC and pLoF consequence
# requirements, but no median-coverage restriction.
#
# Report rare subset separately.
# Do not present these as variants contributing
# directly to the frozen constraint counts.
# ------------------------------------------------------------

candidate <- readRDS(CANDIDATE_PATH)

stopifnot(
  
  nrow(candidate$variants) == 305960L,
  
  isTRUE(
    
    candidate$validation_summary$
      complete_extraction_verified
  )
)

extended_plof <- candidate$variants %>%
  
  dplyr::filter(
    
    is_HC,
    
    is_plof_consequence,
    
    sequencing_pass,
    
    positive_AC
  ) %>%
  
  dplyr::mutate(
    
    variant_type = dplyr::case_when(
      
      is_SNV ~ "SNV",
      
      nchar(ref) < nchar(alt) ~ "Insertion",
      
      nchar(ref) > nchar(alt) ~ "Deletion",
      
      TRUE ~ "Other"
    )
  )

rm(candidate)

invisible(gc())

stopifnot(
  
  nrow(extended_plof) == 13081L,
  
  !anyDuplicated(
    
    extended_plof[c(
      
      "requested_gene",
      
      "variant_id"
    )]
  )
)

extended_inventory <- extended_plof %>%
  
  dplyr::group_by(
    
    group,
    
    variant_type
  ) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_rare =
      sum(rare_001),
    
    n_flagged =
      sum(loftee_flagged),
    
    n_genes =
      dplyr::n_distinct(
        requested_gene
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 9: EXTENDED PLOF INVENTORY\n")

print(
  
  extended_inventory,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Create supplementary table-ready summaries
#
# Main Table 1 integration will occur separately
# after checking its existing schema.
# ------------------------------------------------------------

pooled_long <- dplyr::bind_rows(
  
  lapply(
    
    c(
      
      "n_stop_gained",
      
      "n_splice_acceptor",
      
      "n_splice_donor",
      
      "n_essential_splice",
      
      "n_singletons",
      
      "n_doubletons",
      
      "n_flagged",
      
      "n_homozygous_variants"
    ),
    
    function(metric) {
      
      tibble::tibble(
        
        group =
          pooled_qc$group,
        
        characteristic =
          metric,
        
        n_variants =
          pooled_qc[[metric]],
        
        denominator =
          pooled_qc$n_variants,
        
        proportion =
          pooled_qc[[metric]] /
          pooled_qc$n_variants
      )
    }
  )
)

# ------------------------------------------------------------
# 12. Validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    nrow(gene_summary),
  
  n_discordant =
    sum(gene_summary$group == "Discordant"),
  
  n_background =
    sum(gene_summary$group == "Background"),
  
  n_primary_plof =
    nrow(v),
  
  n_genes_with_plof =
    sum(gene_summary$proportion_evaluable),
  
  n_zero_plof_genes =
    sum(!gene_summary$proportion_evaluable),
  
  n_evaluable_discordant =
    
    sum(
      
      gene_summary$group == "Discordant" &
        
        gene_summary$proportion_evaluable
    ),
  
  n_evaluable_background =
    
    sum(
      
      gene_summary$group == "Background" &
        
        gene_summary$proportion_evaluable
    ),
  
  n_primary_exploratory_tests =
    
    length(tested),
  
  n_homozygous_variants =
    nrow(homozygous_variants),
  
  n_flagged_variants =
    sum(v$any_loftee_flag),
  
  n_extended_plof =
    nrow(extended_plof),
  
  cross_module_consistency_verified =
    TRUE,
  
  zero_count_proportions_preserved_as_NA =
    TRUE,
  
  new_eligibility_filters_applied =
    FALSE,
  
  gene_level_inference =
    TRUE,
  
  pooled_variant_level_inference =
    FALSE,
  
  baseline_characterisation_complete =
    TRUE
)

cat("\nCHECK 10: FINAL VALIDATION\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Save supplementary tables and QC outputs
#
# Use the next available supplementary table
# identifiers following Module 05 (S7-S9).
# Final numbering remains subject to manuscript review.
# ------------------------------------------------------------

table_outputs <- list(
  
  "Table_S10_constraint_count_reconciliation.csv" =
    genes,
  
  "Table_S11_primary_variant_characteristics.csv" =
    pooled_long,
  
  "Table_S12_gene_level_variant_comparisons.csv" =
    comparisons
)

qc_outputs <- list(
  
  "06p_cross_module_consistency.csv" =
    reference_qc,
  
  "06p_consequence_qc.csv" =
    consequence_qc,
  
  "06p_pooled_variant_inventory.csv" =
    pooled_qc,
  
  "06p_gene_variant_characteristics.csv" =
    gene_summary,
  
  "06p_evaluable_gene_denominators.csv" =
    evaluable_qc,
  
  "06p_allele_count_distribution.csv" =
    AC_distribution,
  
  "06p_homozygous_variants.csv" =
    homozygous_variants,
  
  "06p_highest_frequency_variants.csv" =
    highest_frequency_variants,
  
  "06p_loftee_flag_inventory.csv" =
    flag_inventory,
  
  "06p_extended_plof_inventory.csv" =
    extended_inventory,
  
  "06p_validation_summary.csv" =
    validation_summary
)

for (nm in names(table_outputs)) {
  
  readr::write_csv(
    
    table_outputs[[nm]],
    
    file.path(TABLE_DIR, nm)
  )
}

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 14. Save analysis cache
# ------------------------------------------------------------

OUTPUT_CACHE <- file.path(
  
  CACHE_DIR,
  
  "06_primary_variant_characterisation.rds"
)

result <- list(
  
  analytical_population =
    "Constraint-aligned HC pLoF SNVs",
  
  input_provenance =
    tibble::tibble(
      
      input_file = input_paths,
      
      md5 = input_md5
    ),
  
  variants =
    v,
  
  gene_summary =
    gene_summary,
  
  pooled_qc =
    pooled_qc,
  
  pooled_long =
    pooled_long,
  
  evaluable_qc =
    evaluable_qc,
  
  comparison_spec =
    comparison_spec,
  
  comparisons =
    comparisons,
  
  AC_distribution =
    AC_distribution,
  
  homozygous_variants =
    homozygous_variants,
  
  highest_frequency_variants =
    highest_frequency_variants,
  
  flag_inventory =
    flag_inventory,
  
  extended_inventory =
    extended_inventory,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "06p_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  
  result,
  
  temporary_cache
)

stopifnot(
  
  file.exists(temporary_cache),
  
  file.rename(
    temporary_cache,
    OUTPUT_CACHE
  )
)

# ------------------------------------------------------------
# 15. Final integrity checks
# ------------------------------------------------------------

stopifnot(
  
  file.exists(OUTPUT_CACHE),
  
  all(
    file.exists(
      file.path(
        TABLE_DIR,
        names(table_outputs)
      )
    )
  ),
  
  all(
    file.exists(
      file.path(
        QC_DIR,
        names(qc_outputs)
      )
    )
  ),
  
  identical(
    
    unname(tools::md5sum(input_paths)),
    
    input_md5
  ),
  
  validation_summary$n_primary_plof == 4394L,
  
  validation_summary$n_genes == 360L,
  
  validation_summary$n_zero_plof_genes == 19L,
  
  validation_summary$n_genes_with_plof == 341L,
  
  validation_summary$
    baseline_characterisation_complete
)

cat("\n============================================\n")
cat("PRIMARY VARIANT CHARACTERISATION COMPLETE\n")
cat("============================================\n")

cat(
  "\nPrimary HC pLoF SNVs:",
  nrow(v),
  "\n"
)

cat(
  "Total genes:",
  nrow(gene_summary),
  "\n"
)

cat(
  "Genes evaluable for variant proportions:",
  sum(gene_summary$proportion_evaluable),
  "\n"
)

cat(
  "Zero-pLoF genes retained:",
  sum(!gene_summary$proportion_evaluable),
  "\n"
)

cat(
  "Original input caches unchanged: TRUE\n"
)

cat(
  "Output cache:",
  OUTPUT_CACHE,
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
