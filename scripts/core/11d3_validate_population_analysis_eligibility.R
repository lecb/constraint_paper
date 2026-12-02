#!/usr/bin/env Rscript

# ============================================================
# MODULE 11d3: POPULATION ANALYSIS ELIGIBILITY
#
# Validate population-frequency annotations.
# Investigate published grpmax missingness.
# Construct explicit ancestry-frequency endpoints.
# Prepare population-related retention populations.
#
# No regression models or hypothesis tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  population = file.path(
    CACHE, "11_archived_population_annotations.rds"
  ),
  technical = file.path(
    CACHE, "11_validated_technical_annotations.rds"
  )
)

OUT <- file.path(
  CACHE, "11_population_analysis_eligibility.rds"
)

AF_THRESHOLD <- 0.001
MIN_AN <- 10000L

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

p <- readRDS(INPUTS[["population"]])
t <- readRDS(INPUTS[["technical"]])

stopifnot(
  isTRUE(
    p$validation_summary$population_annotation_recovery_complete
  ),
  isTRUE(
    t$validation_summary$technical_annotation_validation_complete
  ),
  nrow(p$annotations) == 218169L,
  nrow(t$gene_reference) == 360L,
  all(p$frequency_qc$n_AF_disagreements == 0L),
  all(p$ancestry_reconciliation$n_nonzero_difference == 0L),
  all(p$ancestry_reconciliation$n_missing == 0L),
  all(p$grpmax_qc$n_disagreements == 0L)
)

z <- p$annotations

ancestries <- p$ancestry_groups

observed_grpmax_groups <- sort(
  unique(stats::na.omit(z$grpmax))
)

other_groups <- setdiff(
  ancestries,
  observed_grpmax_groups
)

stopifnot(
  length(ancestries) == 9L,
  length(observed_grpmax_groups) == 6L,
  setequal(
    observed_grpmax_groups,
    c("afr", "amr", "eas", "mid", "nfe", "sas")
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

cat("Observed published grpmax categories:\n")
print(observed_grpmax_groups)

cat("Other categories:\n")
print(other_groups)

# ------------------------------------------------------------
# 1. Construct ancestry count and frequency matrices
# ------------------------------------------------------------

make_matrix <- function(metric, prefix = "") {
  
  fields <- paste0(
    metric, "_", prefix, ancestries
  )
  
  stopifnot(all(fields %in% names(z)))
  
  mat <- as.matrix(z[fields])
  colnames(mat) <- ancestries
  
  mat
}

ac <- make_matrix("AC")
an <- make_matrix("AN")
af <- make_matrix("AF")

ac_non_ukb <- make_matrix("AC", "non_ukb_")
an_non_ukb <- make_matrix("AN", "non_ukb_")
af_non_ukb <- make_matrix("AF", "non_ukb_")

stopifnot(
  !anyNA(ac),
  !anyNA(an),
  !anyNA(ac_non_ukb),
  !anyNA(an_non_ukb),
  all(an > 0),
  all(rowSums(ac) == z$AC),
  all(rowSums(an) == z$AN),
  all(rowSums(ac_non_ukb) == z$AC_non_ukb),
  all(rowSums(an_non_ukb) == z$AN_non_ukb)
)

# Calculate frequencies directly from integer counts.
# Avoid threshold effects from published AF rounding.

af_calculated <- ac / an

af_non_ukb_calculated <- matrix(
  NA_real_,
  nrow = nrow(z),
  ncol = length(ancestries),
  dimnames = list(NULL, ancestries)
)

valid_non_ukb <- an_non_ukb > 0

af_non_ukb_calculated[valid_non_ukb] <-
  ac_non_ukb[valid_non_ukb] /
  an_non_ukb[valid_non_ukb]

stopifnot(
  all(
    ac_non_ukb[!valid_non_ukb] == 0
  )
)

cat("\nCHECK 2: ANCESTRY DENOMINATOR INVENTORY\n")

denominator_inventory <- dplyr::bind_rows(
  lapply(ancestries, function(a) {
    
    tibble::tibble(
      ancestry = a,
      minimum_AN = min(an[, a]),
      median_AN = median(an[, a]),
      maximum_AN = max(an[, a]),
      
      n_AN_below_10000 =
        sum(an[, a] < MIN_AN),
      
      non_ukb_minimum_AN =
        min(an_non_ukb[, a]),
      
      non_ukb_median_AN =
        median(an_non_ukb[, a]),
      
      non_ukb_zero_AN =
        sum(an_non_ukb[, a] == 0)
    )
  })
)

print(denominator_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Investigate published grpmax missingness
#
# Six-category reconstruction is empirical.
# It is not assumed to reproduce the complete official
# gnomAD grpmax eligibility algorithm.
# ------------------------------------------------------------

ac_observed_groups <- rowSums(
  ac[, observed_grpmax_groups, drop = FALSE]
)

ac_other_groups <- rowSums(
  ac[, other_groups, drop = FALSE]
)

ac_non_ukb_observed_groups <- rowSums(
  ac_non_ukb[, observed_grpmax_groups, drop = FALSE]
)

row_max <- function(mat) {
  
  out <- do.call(
    pmax,
    c(
      lapply(
        seq_len(ncol(mat)),
        function(i) mat[, i]
      ),
      list(na.rm = TRUE)
    )
  )
  
  out[rowSums(!is.na(mat)) == 0L] <- NA_real_
  
  out
}

max_six_published <- row_max(
  af[, observed_grpmax_groups, drop = FALSE]
)

max_six_non_ukb_published <- row_max(
  af_non_ukb[
    , observed_grpmax_groups, drop = FALSE
  ]
)

grpmax_inventory <- tibble::tibble(
  variant_class = z$variant_class,
  group = z$group,
  overall_AC = z$AC,
  grpmax_missing = is.na(z$grpmax),
  AC_six_categories = ac_observed_groups,
  AC_other_categories = ac_other_groups,
  max_six_AF = max_six_published,
  published_grpmax_AF = z$AF_grpmax,
  
  non_ukb_AC = z$AC_non_ukb,
  non_ukb_grpmax_missing =
    is.na(z$grpmax_non_ukb),
  
  non_ukb_AC_six_categories =
    ac_non_ukb_observed_groups,
  
  non_ukb_max_six_AF =
    max_six_non_ukb_published,
  
  published_non_ukb_grpmax_AF =
    z$AF_grpmax_non_ukb
)

grpmax_missingness_qc <- grpmax_inventory %>%
  dplyr::group_by(variant_class, group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    
    n_grpmax_missing =
      sum(grpmax_missing),
    
    n_missing_with_zero_six_AC =
      sum(
        grpmax_missing &
          AC_six_categories == 0
      ),
    
    n_missing_with_positive_six_AC =
      sum(
        grpmax_missing &
          AC_six_categories > 0
      ),
    
    n_present_with_zero_six_AC =
      sum(
        !grpmax_missing &
          AC_six_categories == 0
      ),
    
    n_present_not_matching_six_max =
      sum(
        !grpmax_missing &
          abs(
            published_grpmax_AF - max_six_AF
          ) > 1e-12,
        na.rm = TRUE
      ),
    
    n_non_ukb_grpmax_missing =
      sum(non_ukb_grpmax_missing),
    
    n_non_ukb_missing_AC_zero =
      sum(
        non_ukb_grpmax_missing &
          non_ukb_AC == 0
      ),
    
    n_non_ukb_missing_AC_positive =
      sum(
        non_ukb_grpmax_missing &
          non_ukb_AC > 0
      ),
    
    n_non_ukb_missing_positive_six_AC =
      sum(
        non_ukb_grpmax_missing &
          non_ukb_AC_six_categories > 0
      ),
    
    n_non_ukb_present_not_matching_six_max =
      sum(
        !non_ukb_grpmax_missing &
          abs(
            published_non_ukb_grpmax_AF -
              non_ukb_max_six_AF
          ) > 1e-12,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 3: GRPMAX MISSINGNESS MECHANISM\n")

print(grpmax_missingness_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Explicit maximum-frequency definitions
# ------------------------------------------------------------

max_nine_AF <- row_max(af_calculated)

max_six_AF <- row_max(
  af_calculated[
    , observed_grpmax_groups, drop = FALSE
  ]
)

af_min_an <- af_calculated

af_min_an[an < MIN_AN] <- NA_real_

max_min_AN_AF <- row_max(af_min_an)

n_min_AN_categories <- rowSums(an >= MIN_AN)

stopifnot(
  !anyNA(max_nine_AF),
  !anyNA(max_six_AF),
  all(max_nine_AF >= max_six_AF),
  all(
    max_nine_AF >= max_min_AN_AF,
    na.rm = TRUE
  )
)

frequency_endpoints <- z %>%
  dplyr::select(
    gene, transcript, group, variant_class,
    variant_id, allele_key, chrom,
    AC, AN, AF, nhomalt,
    AC_raw, AN_raw, nhomalt_raw,
    AC_non_ukb, AN_non_ukb,
    AF_non_ukb, nhomalt_non_ukb,
    grpmax, AF_grpmax,
    grpmax_non_ukb, AF_grpmax_non_ukb
  ) %>%
  dplyr::mutate(
    max_nine_AF = max_nine_AF,
    max_six_AF = max_six_AF,
    max_min_AN_AF = max_min_AN_AF,
    
    n_min_AN_categories =
      n_min_AN_categories,
    
    n_ancestries_present =
      rowSums(ac > 0),
    
    n_non_ukb_ancestries_present =
      rowSums(ac_non_ukb > 0),
    
    AC_six_categories =
      ac_observed_groups,
    
    AC_other_categories =
      ac_other_groups,
    
    ancestry_AF_above_threshold =
      max_nine_AF > AF_THRESHOLD,
    
    min_AN_AF_above_threshold =
      max_min_AN_AF > AF_THRESHOLD,
    
    published_grpmax_above_threshold =
      AF_grpmax > AF_THRESHOLD,
    
    non_ukb_observed =
      AC_non_ukb > 0,
    
    non_ukb_rare_observed =
      AC_non_ukb > 0 &
      AN_non_ukb > 0 &
      AC_non_ukb / AN_non_ukb <= AF_THRESHOLD
  )

stopifnot(
  all(
    frequency_endpoints$n_ancestries_present >= 1L
  ),
  all(
    frequency_endpoints$n_ancestries_present <= z$AC
  ),
  all(
    frequency_endpoints$n_ancestries_present[
      z$AC == 1
    ] == 1L
  ),
  all(
    frequency_endpoints$n_non_ukb_ancestries_present <=
      z$AC_non_ukb
  )
)

frequency_summary <- frequency_endpoints %>%
  dplyr::group_by(variant_class, group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    
    n_published_grpmax_missing =
      sum(is.na(AF_grpmax)),
    
    n_published_grpmax_above_threshold =
      sum(
        published_grpmax_above_threshold,
        na.rm = TRUE
      ),
    
    n_nine_AF_above_threshold =
      sum(ancestry_AF_above_threshold),
    
    n_min_AN_AF_above_threshold =
      sum(
        min_AN_AF_above_threshold,
        na.rm = TRUE
      ),
    
    n_min_AN_AF_unavailable =
      sum(is.na(max_min_AN_AF)),
    
    n_non_ukb_observed =
      sum(non_ukb_observed),
    
    n_non_ukb_rare_observed =
      sum(non_ukb_rare_observed),
    
    median_max_nine_AF =
      median(max_nine_AF),
    
    median_max_min_AN_AF =
      median(max_min_AN_AF, na.rm = TRUE),
    
    .groups = "drop"
  )

cat("\nCHECK 4: POPULATION FREQUENCY ENDPOINTS\n")

print(frequency_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 4. Ancestry breadth conditional on overall allele count
#
# Descriptive only. No pooled hypothesis tests.
# ------------------------------------------------------------

frequency_endpoints <- frequency_endpoints %>%
  dplyr::mutate(
    AC_stratum = dplyr::case_when(
      AC == 1 ~ "1",
      AC == 2 ~ "2",
      AC == 3 ~ "3",
      AC >= 4 & AC <= 5 ~ "4-5",
      AC >= 6 & AC <= 10 ~ "6-10",
      AC > 10 ~ ">10"
    )
  )

breadth_inventory <- frequency_endpoints %>%
  dplyr::group_by(
    variant_class, group, AC_stratum
  ) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    median_AC =
      median(AC),
    
    mean_ancestry_breadth =
      mean(n_ancestries_present),
    
    median_ancestry_breadth =
      median(n_ancestries_present),
    
    n_multiple_ancestries =
      sum(n_ancestries_present > 1L),
    
    proportion_multiple_ancestries =
      mean(n_ancestries_present > 1L),
    
    .groups = "drop"
  )

cat("\nCHECK 5: AC-STRATIFIED ANCESTRY BREADTH\n")

print(
  breadth_inventory %>%
    dplyr::filter(variant_class == "pLoF"),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Singleton ancestry inventory
#
# Each singleton has one alternate allele in exactly
# one of the nine ancestry categories.
# ------------------------------------------------------------

singleton_idx <- which(z$AC == 1)

singleton_ancestry <- ancestries[
  max.col(
    ac[singleton_idx, , drop = FALSE],
    ties.method = "first"
  )
]

singleton_data <- frequency_endpoints[
  singleton_idx, , drop = FALSE
]

singleton_data$ancestry <- singleton_ancestry

singleton_data$ancestry_AN <- an[
  cbind(
    singleton_idx,
    match(singleton_ancestry, ancestries)
  )
]

stopifnot(
  all(
    ac[
      cbind(
        singleton_idx,
        match(singleton_ancestry, ancestries)
      )
    ] == 1
  )
)

singleton_inventory <- singleton_data %>%
  dplyr::count(
    variant_class, group, ancestry,
    name = "n_singletons"
  ) %>%
  dplyr::group_by(variant_class, group) %>%
  dplyr::mutate(
    proportion =
      n_singletons / sum(n_singletons)
  ) %>%
  dplyr::ungroup()

cat("\nCHECK 6: SINGLETON ANCESTRY INVENTORY\n")

print(
  singleton_inventory %>%
    dplyr::filter(variant_class == "pLoF"),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Define fixed ascertainment sensitivity populations
#
# Both variant classes use equivalent frequency rules.
# These are subsets of the original globally rare
# variant population, not newly ascertained populations.
# ------------------------------------------------------------

designs <- list(
  
  Baseline = rep(TRUE, nrow(z)),
  
  Nine_category_rare =
    frequency_endpoints$max_nine_AF <=
    AF_THRESHOLD,
  
  Minimum_AN_rare =
    !is.na(frequency_endpoints$max_min_AN_AF) &
    frequency_endpoints$max_min_AN_AF <=
    AF_THRESHOLD,
  
  Non_UKB_observed =
    frequency_endpoints$non_ukb_observed,
  
  Non_UKB_rare_observed =
    frequency_endpoints$non_ukb_rare_observed
)

stopifnot(
  length(designs) == 5L,
  all(
    vapply(
      designs,
      function(x) !anyNA(x),
      logical(1)
    )
  ),
  all(
    !designs$Non_UKB_rare_observed |
      designs$Non_UKB_observed
  )
)

design_spec <- tibble::tribble(
  ~design, ~definition,
  
  "Baseline",
  "Original globally rare observed variants",
  
  "Nine_category_rare",
  "Maximum AC/AN across nine categories <= 0.001",
  
  "Minimum_AN_rare",
  "Maximum AC/AN across categories with AN >= 10000 <= 0.001; at least one evaluable category required",
  
  "Non_UKB_observed",
  "Positive adjusted non-UKB allele count",
  
  "Non_UKB_rare_observed",
  "Positive adjusted non-UKB allele count and non-UKB AC/AN <= 0.001"
)

retention_summary <- dplyr::bind_rows(
  lapply(names(designs), function(design_name) {
    
    q <- frequency_endpoints
    
    q$retained <- designs[[design_name]]
    
    q %>%
      dplyr::group_by(variant_class, group) %>%
      dplyr::summarise(
        design = design_name,
        n_original = dplyr::n(),
        n_retained = sum(retained),
        n_removed = sum(!retained),
        proportion_retained = mean(retained),
        .groups = "drop"
      )
  })
)

cat("\nCHECK 7: POPULATION SENSITIVITY RETENTION\n")

print(retention_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 7. Construct complete frozen gene-level counts
# ------------------------------------------------------------

gene_reference <- t$gene_reference

gene_counts <- dplyr::bind_rows(
  lapply(names(designs), function(design_name) {
    
    q <- frequency_endpoints[
      designs[[design_name]], , drop = FALSE
    ]
    
    plof_counts <- q %>%
      dplyr::filter(variant_class == "pLoF") %>%
      dplyr::count(
        gene, group,
        name = "plof_retained"
      )
    
    syn_counts <- q %>%
      dplyr::filter(
        variant_class == "Synonymous"
      ) %>%
      dplyr::count(
        gene, group,
        name = "syn_retained"
      )
    
    gene_reference %>%
      dplyr::left_join(
        plof_counts,
        by = c("gene", "group")
      ) %>%
      dplyr::left_join(
        syn_counts,
        by = c("gene", "group")
      ) %>%
      dplyr::mutate(
        design = design_name,
        
        plof_retained =
          dplyr::coalesce(plof_retained, 0L),
        
        syn_retained =
          dplyr::coalesce(syn_retained, 0L),
        
        plof_removed =
          plof_obs - plof_retained,
        
        syn_removed =
          syn_obs - syn_retained
      )
  })
)

stopifnot(
  nrow(gene_counts) == 1800L,
  !anyDuplicated(
    gene_counts[c("design", "gene")]
  ),
  all(gene_counts$plof_removed >= 0L),
  all(gene_counts$syn_removed >= 0L)
)

baseline <- gene_counts %>%
  dplyr::filter(design == "Baseline")

stopifnot(
  all(baseline$plof_retained == baseline$plof_obs),
  all(baseline$syn_retained == baseline$syn_obs)
)

gene_count_summary <- gene_counts %>%
  dplyr::group_by(design, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    n_plof_retained =
      sum(plof_retained),
    
    n_syn_retained =
      sum(syn_retained),
    
    median_plof_retained =
      median(plof_retained),
    
    median_syn_retained =
      median(syn_retained),
    
    n_zero_plof =
      sum(plof_retained == 0),
    
    n_zero_syn =
      sum(syn_retained == 0),
    
    n_genes_losing_all_plof =
      sum(
        plof_obs > 0 &
          plof_retained == 0
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 8: GENE-LEVEL POPULATION DENOMINATORS\n")

print(gene_count_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Reconcile gene-level and allele-level counts
# ------------------------------------------------------------

count_qc <- dplyr::bind_rows(
  lapply(
    c("pLoF", "Synonymous"),
    function(class_name) {
      
      field <- if (class_name == "pLoF") {
        "n_plof_retained"
      } else {
        "n_syn_retained"
      }
      
      gene_count_summary %>%
        dplyr::transmute(
          design, group,
          variant_class = class_name,
          gene_count_total = .data[[field]]
        )
    }
  )
) %>%
  dplyr::left_join(
    retention_summary %>%
      dplyr::select(
        design, group, variant_class,
        n_retained
      ),
    by = c(
      "design", "group", "variant_class"
    )
  ) %>%
  dplyr::mutate(
    exact_match =
      gene_count_total == n_retained
  )

stopifnot(
  nrow(count_qc) == 20L,
  all(count_qc$exact_match)
)

cat("\nCHECK 9: RETAINED COUNT RECONCILIATION\n")

print(count_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_observed_alleles = nrow(z),
  n_primary_plof =
    sum(z$variant_class == "pLoF"),
  
  n_primary_synonymous =
    sum(z$variant_class == "Synonymous"),
  
  n_ancestry_categories =
    length(ancestries),
  
  n_observed_grpmax_categories =
    length(observed_grpmax_groups),
  
  n_singletons =
    nrow(singleton_data),
  
  n_sensitivity_designs =
    length(designs),
  
  n_gene_design_records =
    nrow(gene_counts),
  
  n_retained_counts_reconciled =
    sum(count_qc$exact_match),
  
  n_baseline_gene_counts_reconciled =
    sum(
      baseline$plof_retained ==
        baseline$plof_obs
    ) +
    sum(
      baseline$syn_retained ==
        baseline$syn_obs
    ),
  
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  
  gene_membership_changed = FALSE,
  new_variant_retrieval = FALSE,
  regression_models_fitted = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$population_eligibility_complete <-
  validation_summary$n_observed_alleles == 218169L &
  validation_summary$n_sensitivity_designs == 5L &
  validation_summary$n_gene_design_records == 1800L &
  validation_summary$n_retained_counts_reconciled == 20L &
  validation_summary$n_baseline_gene_counts_reconciled == 720L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$population_eligibility_complete
  )
)

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 10. Save QC and authoritative cache
# ------------------------------------------------------------

qc_outputs <- list(
  "11d3_ancestry_denominators.csv" =
    denominator_inventory,
  
  "11d3_grpmax_missingness.csv" =
    grpmax_missingness_qc,
  
  "11d3_frequency_summary.csv" =
    frequency_summary,
  
  "11d3_ancestry_breadth_inventory.csv" =
    breadth_inventory,
  
  "11d3_singleton_ancestry_inventory.csv" =
    singleton_inventory,
  
  "11d3_retention_summary.csv" =
    retention_summary,
  
  "11d3_gene_count_summary.csv" =
    gene_count_summary,
  
  "11d3_count_reconciliation.csv" =
    count_qc,
  
  "11d3_validation_summary.csv" =
    validation_summary
)

dir.create(
  QC, recursive = TRUE, showWarnings = FALSE
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

result <- list(
  
  parameters = list(
    AF_threshold = AF_THRESHOLD,
    minimum_ancestry_AN = MIN_AN,
    ancestry_groups = ancestries,
    observed_grpmax_groups =
      observed_grpmax_groups,
    other_groups = other_groups
  ),
  
  analytical_population = paste(
    "Frozen globally rare observed variants;",
    "4394 pLoF and 213775 synonymous SNVs."
  ),
  
  interpretation = paste(
    "Population sensitivity within original ascertainment.",
    "Not newly ascertained ancestry-specific",
    "or non-UKB constraint populations."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  frequency_endpoints = frequency_endpoints,
  
  denominator_inventory =
    denominator_inventory,
  
  grpmax_inventory = grpmax_inventory,
  
  grpmax_missingness_qc =
    grpmax_missingness_qc,
  
  frequency_summary = frequency_summary,
  
  breadth_inventory = breadth_inventory,
  
  singleton_data = singleton_data,
  
  singleton_inventory = singleton_inventory,
  
  design_spec = design_spec,
  
  retention_membership = designs,
  
  retention_summary = retention_summary,
  
  gene_reference = gene_reference,
  
  gene_counts = gene_counts,
  
  gene_count_summary = gene_count_summary,
  
  count_qc = count_qc,
  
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
cat("POPULATION ANALYSIS ELIGIBILITY COMPLETE\n")
cat("============================================\n")

cat("Observed alleles: 218169\n")
cat("Population sensitivity designs: 5\n")
cat("Frozen representative genes: 360\n")
cat("Gene-design records: 1800\n")
cat("Baseline gene counts reconciled: 720/720\n")
cat("Retained counts reconciled: 20/20\n")
cat("Original inputs unchanged: TRUE\n")
cat("Regression models fitted: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")