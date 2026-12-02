
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11e1: ANCESTRY REPRESENTATION
#
# Singleton ancestry composition:
#   site-specific AN reference and within-gene
#   synonymous singleton reference.
#
# Non-singleton ancestry breadth:
#   exact-AC, site-specific hypergeometric expectation;
#   within-gene exact-AC synonymous reference.
#
# Gene-level nominal exploratory comparisons.
# No variant reselection or new matching.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
TABLES <- file.path(BASE, "tables")

INPUTS <- c(
  population = file.path(
    CACHE, "11_archived_population_annotations.rds"
  ),
  eligibility = file.path(
    CACHE, "11_population_analysis_eligibility.rds"
  )
)

OUT <- file.path(
  CACHE, "11_ancestry_representation.rds"
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

p <- readRDS(INPUTS[["population"]])
e <- readRDS(INPUTS[["eligibility"]])

stopifnot(
  isTRUE(
    p$validation_summary$population_annotation_recovery_complete
  ),
  isTRUE(
    e$validation_summary$population_eligibility_complete
  )
)

z <- p$annotations
anc <- p$ancestry_groups

stopifnot(
  nrow(z) == 218169L,
  length(anc) == 9L,
  !anyDuplicated(z$allele_key)
)

ac <- as.matrix(z[paste0("AC_", anc)])
an <- as.matrix(z[paste0("AN_", anc)])

colnames(ac) <- colnames(an) <- anc

stopifnot(
  !anyNA(ac),
  !anyNA(an),
  all(rowSums(ac) == z$AC),
  all(rowSums(an) == z$AN),
  all(an > 0)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Singleton ancestry composition
# ------------------------------------------------------------

si <- which(z$AC == 1)

singleton <- z[si, ] %>%
  dplyr::select(
    gene, group, variant_class, variant_id, AC, AN
  )

observed_matrix <- ac[si, , drop = FALSE]

expected_matrix <- sweep(
  an[si, , drop = FALSE],
  1,
  z$AN[si],
  "/"
)

stopifnot(
  nrow(singleton) == 97348L,
  all(rowSums(observed_matrix) == 1),
  max(abs(rowSums(expected_matrix) - 1)) < 1e-10
)

singleton_long <- dplyr::bind_rows(
  lapply(seq_along(anc), function(j) {
    
    singleton %>%
      dplyr::mutate(
        ancestry = anc[j],
        observed = observed_matrix[, j],
        expected = expected_matrix[, j]
      )
  })
)

singleton_gene <- singleton_long %>%
  dplyr::group_by(
    gene, group, variant_class, ancestry
  ) %>%
  dplyr::summarise(
    n_singletons = dplyr::n(),
    observed_count = sum(observed),
    expected_count = sum(expected),
    observed_proportion = mean(observed),
    expected_proportion = mean(expected),
    AN_centred_proportion =
      mean(observed - expected),
    .groups = "drop"
  )

singleton_totals <- singleton_gene %>%
  dplyr::group_by(gene, group, variant_class) %>%
  dplyr::summarise(
    n_categories = dplyr::n(),
    observed_sum = sum(observed_proportion),
    expected_sum = sum(expected_proportion),
    centred_sum = sum(AN_centred_proportion),
    .groups = "drop"
  )

stopifnot(
  all(singleton_totals$n_categories == 9L),
  max(abs(singleton_totals$observed_sum - 1)) < 1e-10,
  max(abs(singleton_totals$expected_sum - 1)) < 1e-10,
  max(abs(singleton_totals$centred_sum)) < 1e-10
)

singleton_pooled <- singleton_long %>%
  dplyr::group_by(
    variant_class, group, ancestry
  ) %>%
  dplyr::summarise(
    n_singletons = dplyr::n(),
    observed_count = sum(observed),
    expected_count = sum(expected),
    observed_proportion = mean(observed),
    expected_proportion = mean(expected),
    AN_centred_proportion =
      mean(observed - expected),
    .groups = "drop"
  )

cat("\nCHECK 2: POOLED SINGLETON REPRESENTATION\n")

print(
  singleton_pooled %>%
    dplyr::filter(variant_class == "pLoF"),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 2. Within-gene synonymous singleton reference
# ------------------------------------------------------------

singleton_reference <- singleton_gene %>%
  dplyr::select(
    gene, group, ancestry, variant_class,
    n_singletons, observed_proportion,
    expected_proportion, AN_centred_proportion
  ) %>%
  tidyr::pivot_wider(
    names_from = variant_class,
    values_from = c(
      n_singletons,
      observed_proportion,
      expected_proportion,
      AN_centred_proportion
    )
  ) %>%
  dplyr::mutate(
    evaluable =
      !is.na(n_singletons_pLoF) &
      !is.na(n_singletons_Synonymous),
    
    observed_plof_minus_syn =
      observed_proportion_pLoF -
      observed_proportion_Synonymous,
    
    AN_centred_plof_minus_syn =
      AN_centred_proportion_pLoF -
      AN_centred_proportion_Synonymous
  )

singleton_reference_qc <- singleton_reference %>%
  dplyr::filter(evaluable) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene),
    n_gene_ancestry_records = dplyr::n(),
    .groups = "drop"
  )

stopifnot(
  all(
    singleton_reference_qc$n_gene_ancestry_records ==
      9L * singleton_reference_qc$n_genes
  )
)

cat("\nCHECK 3: SINGLETON REFERENCE DENOMINATORS\n")

print(singleton_reference_qc, width = Inf)

# ------------------------------------------------------------
# 3. Gene-level comparison helper
# ------------------------------------------------------------

compare_groups <- function(data, field) {
  
  d <- data[[field]][data$group == "Discordant"]
  b <- data[[field]][data$group == "Background"]
  
  d <- d[is.finite(d)]
  b <- b[is.finite(b)]
  
  stopifnot(
    length(d) > 0L,
    length(b) > 0L
  )
  
  if (length(unique(c(d, b))) == 1L) {
    
    U <- length(d) * length(b) / 2
    p_value <- 1
    
  } else {
    
    test <- stats::wilcox.test(
      d, b,
      exact = FALSE,
      correct = TRUE,
      alternative = "two.sided"
    )
    
    U <- unname(test$statistic)
    p_value <- test$p.value
  }
  
  tibble::tibble(
    endpoint = field,
    n_discordant = length(d),
    n_background = length(b),
    discordant_median = median(d),
    background_median = median(b),
    median_difference = median(d) - median(b),
    discordant_mean = mean(d),
    background_mean = mean(b),
    mean_difference = mean(d) - mean(b),
    rank_biserial =
      2 * U / (length(d) * length(b)) - 1,
    nominal_p = p_value
  )
}

# ------------------------------------------------------------
# 4. Singleton ancestry comparisons
#
# Nine categories are compositional and not independent.
# BH adjustment within each endpoint family.
# ------------------------------------------------------------

singleton_comparisons <- dplyr::bind_rows(
  lapply(anc, function(a) {
    
    q <- singleton_reference %>%
      dplyr::filter(
        ancestry == a,
        evaluable
      )
    
    dplyr::bind_rows(
      compare_groups(
        q, "observed_plof_minus_syn"
      ),
      compare_groups(
        q, "AN_centred_plof_minus_syn"
      )
    ) %>%
      dplyr::mutate(ancestry = a)
  })
) %>%
  dplyr::group_by(endpoint) %>%
  dplyr::mutate(
    BH_p = stats::p.adjust(
      nominal_p,
      method = "BH"
    )
  ) %>%
  dplyr::ungroup()

stopifnot(nrow(singleton_comparisons) == 18L)

cat("\nCHECK 4: GENE-LEVEL SINGLETON COMPARISONS\n")

print(
  singleton_comparisons,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Exact-AC ancestry breadth expectation
#
# Probability that a category is not represented:
# choose(AN - AN_category, AC) / choose(AN, AC).
#
# dhyper avoids direct evaluation of large binomial
# coefficients and associated numerical overflow.
# ------------------------------------------------------------

ni <- which(z$AC >= 2)

non_singleton <- z[ni, ] %>%
  dplyr::select(
    gene, group, variant_class,
    variant_id, AC, AN
  )

breadth_observed <- rowSums(
  ac[ni, , drop = FALSE] > 0
)

expected_presence <- vapply(
  seq_along(anc),
  function(j) {
    
    stats::phyper(
      q = 0,
      m = an[ni, j],
      n = z$AN[ni] - an[ni, j],
      k = z$AC[ni],
      lower.tail = FALSE
    )
  },
  numeric(length(ni))
)

breadth_expected <- rowSums(expected_presence)

non_singleton <- non_singleton %>%
  dplyr::mutate(
    observed_breadth = breadth_observed,
    expected_breadth = breadth_expected,
    AN_AC_centred_breadth =
      observed_breadth - expected_breadth
  )

stopifnot(
  nrow(non_singleton) == 120821L,
  all(is.finite(breadth_expected)),
  all(breadth_expected >= 1 - 1e-10),
  all(breadth_expected <= 9 + 1e-10),
  all(
    breadth_expected <= non_singleton$AC + 1e-10
  ),
  all(
    non_singleton$observed_breadth <= non_singleton$AC
  )
)

cat("\nCHECK 5: EXACT-AC BREADTH VALIDATION\n")

print(
  non_singleton %>%
    dplyr::group_by(variant_class, group) %>%
    dplyr::summarise(
      n_variants = dplyr::n(),
      n_genes = dplyr::n_distinct(gene),
      mean_observed_breadth = mean(observed_breadth),
      mean_expected_breadth = mean(expected_breadth),
      mean_centred_breadth = mean(AN_AC_centred_breadth),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 6. Within-gene exact-AC synonymous reference
#
# Do not extrapolate where a gene has no synonymous
# variant with the same exact overall AC.
# ------------------------------------------------------------

syn_reference <- non_singleton %>%
  dplyr::filter(variant_class == "Synonymous") %>%
  dplyr::group_by(gene, AC) %>%
  dplyr::summarise(
    n_syn_reference = dplyr::n(),
    syn_mean_observed_breadth =
      mean(observed_breadth),
    syn_mean_centred_breadth =
      mean(AN_AC_centred_breadth),
    .groups = "drop"
  )

plof_breadth <- non_singleton %>%
  dplyr::filter(variant_class == "pLoF") %>%
  dplyr::left_join(
    syn_reference,
    by = c("gene", "AC")
  ) %>%
  dplyr::mutate(
    synonymous_reference_available =
      !is.na(n_syn_reference),
    
    observed_minus_syn_breadth =
      observed_breadth -
      syn_mean_observed_breadth,
    
    centred_minus_syn_breadth =
      AN_AC_centred_breadth -
      syn_mean_centred_breadth
  )

stopifnot(
  nrow(plof_breadth) == 869L,
  !anyDuplicated(plof_breadth$variant_id)
)

breadth_reference_qc <- plof_breadth %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_with_reference =
      sum(synonymous_reference_available),
    n_without_reference =
      sum(!synonymous_reference_available),
    n_with_at_least_5_reference =
      sum(n_syn_reference >= 5, na.rm = TRUE),
    n_genes = dplyr::n_distinct(gene),
    .groups = "drop"
  )

cat("\nCHECK 6: EXACT-AC SYNONYMOUS REFERENCE COVERAGE\n")

print(breadth_reference_qc, width = Inf)

# ------------------------------------------------------------
# 7. Gene-level breadth summaries
#
# Preserve all genes, including those without
# evaluable non-singleton pLoF variants.
# ------------------------------------------------------------

safe_mean <- function(x) {
  
  if (all(is.na(x)) || length(x) == 0L) {
    return(NA_real_)
  }
  
  mean(x, na.rm = TRUE)
}

breadth_gene <- e$gene_reference %>%
  dplyr::select(gene, group) %>%
  dplyr::left_join(
    plof_breadth %>%
      dplyr::group_by(gene, group) %>%
      dplyr::summarise(
        n_non_singletons = dplyr::n(),
        n_with_syn_reference =
          sum(synonymous_reference_available),
        n_with_5_syn_reference =
          sum(n_syn_reference >= 5, na.rm = TRUE),
        
        mean_observed_breadth =
          mean(observed_breadth),
        
        mean_expected_breadth =
          mean(expected_breadth),
        
        mean_AN_AC_centred_breadth =
          mean(AN_AC_centred_breadth),
        
        mean_observed_minus_syn_breadth =
          safe_mean(observed_minus_syn_breadth),
        
        mean_centred_minus_syn_breadth =
          safe_mean(centred_minus_syn_breadth),
        
        mean_centred_minus_syn_breadth_min5 =
          safe_mean(
            centred_minus_syn_breadth[
              !is.na(n_syn_reference) &
                n_syn_reference >= 5
            ]
          ),
        
        .groups = "drop"
      ),
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    dplyr::across(
      c(
        n_non_singletons,
        n_with_syn_reference,
        n_with_5_syn_reference
      ),
      function(x) dplyr::coalesce(x, 0L)
    )
  )

stopifnot(
  nrow(breadth_gene) == 360L,
  sum(breadth_gene$n_non_singletons) == 869L,
  sum(breadth_gene$n_with_syn_reference) ==
    sum(plof_breadth$synonymous_reference_available)
)

breadth_fields <- c(
  "mean_AN_AC_centred_breadth",
  "mean_observed_minus_syn_breadth",
  "mean_centred_minus_syn_breadth",
  "mean_centred_minus_syn_breadth_min5"
)

breadth_comparisons <- dplyr::bind_rows(
  lapply(breadth_fields, function(field) {
    compare_groups(breadth_gene, field)
  })
)

cat("\nCHECK 7: GENE-LEVEL ANCESTRY BREADTH COMPARISONS\n")

print(
  breadth_comparisons,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Supplementary tables
# ------------------------------------------------------------

table_paths <- c(
  S38 = file.path(
    TABLES, "Table_S38_singleton_ancestry_reference.csv"
  ),
  S39 = file.path(
    TABLES, "Table_S39_singleton_ancestry_comparisons.csv"
  ),
  S40 = file.path(
    TABLES, "Table_S40_gene_level_ancestry_breadth.csv"
  ),
  S41 = file.path(
    TABLES, "Table_S41_ancestry_breadth_comparisons.csv"
  )
)

readr::write_csv(
  singleton_reference, table_paths[["S38"]]
)

readr::write_csv(
  singleton_comparisons, table_paths[["S39"]]
)

readr::write_csv(
  breadth_gene, table_paths[["S40"]]
)

readr::write_csv(
  breadth_comparisons, table_paths[["S41"]]
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_observed_alleles = nrow(z),
  n_singletons = nrow(singleton),
  n_non_singletons = nrow(non_singleton),
  n_non_singleton_plof = nrow(plof_breadth),
  n_ancestry_categories = length(anc),
  n_singleton_comparisons =
    nrow(singleton_comparisons),
  n_breadth_gene_records = nrow(breadth_gene),
  n_breadth_comparisons =
    nrow(breadth_comparisons),
  n_supplementary_tables =
    sum(file.exists(table_paths)),
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  new_variant_retrieval = FALSE,
  gene_membership_changed = FALSE
)

validation_summary$ancestry_representation_complete <-
  validation_summary$n_singletons == 97348L &
  validation_summary$n_non_singletons == 120821L &
  validation_summary$n_non_singleton_plof == 869L &
  validation_summary$n_singleton_comparisons == 18L &
  validation_summary$n_breadth_gene_records == 360L &
  validation_summary$n_breadth_comparisons == 4L &
  validation_summary$n_supplementary_tables == 4L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$ancestry_representation_complete
  )
)

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "11e1_singleton_pooled_summary.csv" =
    singleton_pooled,
  "11e1_singleton_reference_qc.csv" =
    singleton_reference_qc,
  "11e1_breadth_reference_qc.csv" =
    breadth_reference_qc,
  "11e1_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]], file.path(QC, nm)
  )
}

result <- list(
  analytical_population = paste(
    "Frozen globally rare observed pLoF",
    "and synonymous SNVs."
  ),
  
  interpretation = paste(
    "Exploratory ancestry representation comparisons.",
    "AN-based expectations assume exchangeable alleles",
    "and do not model demographic history or relatedness.",
    "Synonymous references provide empirical comparisons",
    "within genes and, for ancestry breadth, exact AC."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  singleton_pooled = singleton_pooled,
  singleton_gene = singleton_gene,
  singleton_reference = singleton_reference,
  singleton_reference_qc = singleton_reference_qc,
  singleton_comparisons = singleton_comparisons,
  
  non_singleton = non_singleton,
  synonymous_breadth_reference = syn_reference,
  plof_breadth = plof_breadth,
  breadth_reference_qc = breadth_reference_qc,
  breadth_gene = breadth_gene,
  breadth_comparisons = breadth_comparisons,
  
  table_paths = table_paths,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE, fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("ANCESTRY REPRESENTATION ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("Singleton variants: 97348\n")
cat("Non-singleton variants: 120821\n")
cat("Non-singleton pLoF variants: 869\n")
cat("Singleton ancestry comparisons: 18\n")
cat("Gene-level breadth comparisons: 4\n")
cat("Original inputs unchanged: TRUE\n")
cat("New variant retrieval: FALSE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
