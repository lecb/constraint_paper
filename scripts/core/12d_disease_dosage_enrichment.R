
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12d: DISEASE AND DOSAGE-SENSITIVITY ENRICHMENT
#
# Frozen 32 discordant and 328 background genes.
# Prespecified evidence-set membership comparisons.
# Conditional curation sensitivity analyses.
# No new matching, regression or resource retrieval.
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

INPUT <- file.path(
  CACHE, "12_primary_clinical_evidence.rds"
)

OUT <- file.path(
  CACHE, "12_disease_dosage_enrichment.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)
genes <- x$clinical_genes
spec <- x$endpoint_spec

stopifnot(
  isTRUE(
    x$validation_summary$clinical_evidence_dataset_complete
  ),
  nrow(genes) == 360L,
  !anyDuplicated(genes$hgnc_id),
  sum(genes$group == "Discordant") == 32L,
  sum(genes$group == "Background") == 328L,
  nrow(spec) == 9L,
  !anyDuplicated(spec$field),
  all(spec$field %in% names(genes))
)

cat("\nCHECK 1: AUTHORITATIVE INPUT VERIFIED\n")

# ------------------------------------------------------------
# 1. Exact binary enrichment comparison
#
# Rows: discordant, background
# Columns: positive, negative
#
# OR > 1 indicates greater evidence-set membership
# among discordant genes.
# ------------------------------------------------------------

compare_binary <- function(
    z, field, endpoint, priority, population
) {
  
  v <- z[[field]]
  
  stopifnot(
    is.logical(v),
    !anyNA(v)
  )
  
  d <- v[z$group == "Discordant"]
  b <- v[z$group == "Background"]
  
  a <- sum(d)
  b_pos <- sum(b)
  
  nd <- length(d)
  nb <- length(b)
  
  tab <- matrix(
    c(
      a, nd - a,
      b_pos, nb - b_pos
    ),
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(
      c("Discordant", "Background"),
      c("Positive", "Negative")
    )
  )
  
  evaluable <-
    all(rowSums(tab) > 0L) &&
    all(colSums(tab) > 0L)
  
  if (evaluable) {
    
    fit <- stats::fisher.test(
      tab,
      alternative = "two.sided",
      conf.level = 0.95
    )
    
    or <- unname(fit$estimate)
    lower <- unname(fit$conf.int[1L])
    upper <- unname(fit$conf.int[2L])
    p <- fit$p.value
    
  } else {
    
    or <- lower <- upper <- p <- NA_real_
  }
  
  prop_d <- if (nd > 0L) a / nd else NA_real_
  prop_b <- if (nb > 0L) b_pos / nb else NA_real_
  
  tibble::tibble(
    endpoint = endpoint,
    field = field,
    priority = priority,
    population = population,
    
    n_discordant = nd,
    n_background = nb,
    
    discordant_positive = a,
    discordant_negative = nd - a,
    
    background_positive = b_pos,
    background_negative = nb - b_pos,
    
    discordant_proportion = prop_d,
    background_proportion = prop_b,
    
    difference_pp =
      100 * (prop_d - prop_b),
    
    odds_ratio = or,
    CI_lower = lower,
    CI_upper = upper,
    
    nominal_p = p,
    test_evaluable = evaluable,
    zero_cell = any(tab == 0L)
  )
}

# ------------------------------------------------------------
# 2. Prespecified full-population comparisons
# ------------------------------------------------------------

comparisons <- dplyr::bind_rows(
  lapply(seq_len(nrow(spec)), function(j) {
    
    compare_binary(
      genes,
      field = spec$field[j],
      endpoint = spec$endpoint[j],
      priority = spec$priority[j],
      population = "All_360"
    )
  })
)

stopifnot(
  nrow(comparisons) == 9L,
  all(comparisons$n_discordant == 32L),
  all(comparisons$n_background == 328L),
  all(comparisons$test_evaluable)
)

# Separate multiplicity families.
# Sensitivity endpoints remain nominal.

comparisons$BH_p <- NA_real_

for (family in c("Primary", "Secondary")) {
  
  idx <- which(comparisons$priority == family)
  
  comparisons$BH_p[idx] <- stats::p.adjust(
    comparisons$nominal_p[idx],
    method = "BH"
  )
}

cat("\nCHECK 2: PRIMARY ENRICHMENT RESULTS\n")

display_fields <- c(
  "endpoint",
  "n_discordant",
  "discordant_positive",
  "n_background",
  "background_positive",
  "difference_pp",
  "odds_ratio",
  "CI_lower",
  "CI_upper",
  "nominal_p",
  "BH_p"
)

print(
  comparisons %>%
    dplyr::filter(priority == "Primary") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

cat("\nCHECK 3: SECONDARY ENRICHMENT RESULTS\n")

print(
  comparisons %>%
    dplyr::filter(priority == "Secondary") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

cat("\nCHECK 4: PRESPECIFIED SENSITIVITY RESULTS\n")

print(
  comparisons %>%
    dplyr::filter(priority == "Sensitivity") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 3. Conditional curation comparisons
#
# These address different questions from evidence-set
# membership in the full 360-gene population.
#
# All P-values nominal and exploratory.
# ------------------------------------------------------------

conditional_spec <- tibble::tribble(
  ~field, ~endpoint, ~denominator,
  
  "HI3",
  "HI3 among evaluated ClinGen genes",
  "HI_evaluated",
  
  "HI3",
  "HI3 among genes on the HI 0-3 evidence scale",
  "HI_evidence_scale_evaluable",
  
  "G2P_established",
  "Established G2P association among annotated genes",
  "G2P_record_available",
  
  "G2P_monoallelic_LoF",
  "Monoallelic LoF among established G2P genes",
  "G2P_established",
  
  "G2P_monoallelic_LoF",
  "Monoallelic LoF among established monoallelic genes",
  "G2P_monoallelic",
  
  "G2P_monoallelic_GOF_DN",
  "Monoallelic GOF/DN among established monoallelic genes",
  "G2P_monoallelic"
)

conditional_comparisons <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(conditional_spec)),
    function(j) {
      
      s <- conditional_spec[j, ]
      
      eligible <- genes[[s$denominator]]
      
      stopifnot(
        is.logical(eligible),
        !anyNA(eligible)
      )
      
      compare_binary(
        genes[eligible, , drop = FALSE],
        field = s$field,
        endpoint = s$endpoint,
        priority = "Exploratory",
        population = s$denominator
      )
    }
  )
)

cat("\nCHECK 5: CONDITIONAL CURATION COMPARISONS\n")

print(
  conditional_comparisons %>%
    dplyr::select(
      endpoint, population,
      n_discordant, discordant_positive,
      n_background, background_positive,
      difference_pp, odds_ratio,
      CI_lower, CI_upper, nominal_p,
      test_evaluable
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 4. Annotation coverage by gene group
#
# Descriptive only.
# No additional hypothesis tests.
# ------------------------------------------------------------

coverage_fields <- c(
  "clingen_record_available",
  "HI_evaluated",
  "HI_evidence_scale_evaluable",
  "G2P_record_available",
  "PanelApp_record_available",
  "G2P_monoallelic_LoF_evidence",
  "G2P_monoallelic_GOF_DN_evidence",
  "TS_evaluated",
  "TS3"
)

coverage_by_group <- dplyr::bind_rows(
  lapply(coverage_fields, function(f) {
    
    genes %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        field = f,
        n_genes = dplyr::n(),
        n_positive = sum(.data[[f]]),
        proportion_positive = mean(.data[[f]]),
        .groups = "drop"
      )
  })
)

cat("\nCHECK 6: ANNOTATION COVERAGE BY GROUP\n")

print(
  coverage_by_group,
  n = Inf, width = Inf
)

score_categories <- dplyr::bind_rows(
  genes %>%
    dplyr::count(group, HI_category) %>%
    dplyr::rename(category = HI_category) %>%
    dplyr::mutate(annotation = "HI"),
  
  genes %>%
    dplyr::count(group, TS_category) %>%
    dplyr::rename(category = TS_category) %>%
    dplyr::mutate(annotation = "TS")
)

cat("\nCHECK 7: CLINGEN CATEGORIES BY GROUP\n")

print(
  score_categories,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 5. Descriptive evidence overlap
# ------------------------------------------------------------

overlap_by_group <- genes %>%
  dplyr::count(
    group,
    G2P_established,
    HI3,
    PanelApp_green,
    name = "n_genes"
  )

cat("\nCHECK 8: EVIDENCE OVERLAP BY GROUP\n")

print(
  overlap_by_group,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 6. Identical endpoint sensitivity checks
# ------------------------------------------------------------

identical_endpoint_qc <- tibble::tibble(
  comparison = c(
    "HI3 versus HI2plus",
    "Primary versus current-RD PanelApp"
  ),
  
  identical_gene_membership = c(
    identical(
      genes$HI3,
      genes$HI2plus
    ),
    
    identical(
      genes$PanelApp_green,
      genes$PanelApp_green_current_RD
    )
  ),
  
  n_changed_genes = c(
    sum(genes$HI3 != genes$HI2plus),
    
    sum(
      genes$PanelApp_green !=
        genes$PanelApp_green_current_RD
    )
  )
)

stopifnot(
  all(
    identical_endpoint_qc$identical_gene_membership
  ),
  all(
    identical_endpoint_qc$n_changed_genes == 0L
  )
)

cat("\nCHECK 9: IDENTICAL ENDPOINT DEFINITIONS\n")

print(
  identical_endpoint_qc,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 7. Reconcile against frozen endpoint counts
# ------------------------------------------------------------

expected_counts <- c(
  G2P_established = 162L,
  HI3 = 105L,
  G2P_broader = 181L,
  HI2plus = 105L,
  G2P_monoallelic = 159L,
  G2P_biallelic = 6L,
  G2P_monoallelic_LoF = 123L,
  G2P_monoallelic_GOF_DN = 21L,
  PanelApp_green = 203L
)

count_qc <- comparisons %>%
  dplyr::transmute(
    field,
    expected_positive =
      unname(expected_counts[field]),
    
    actual_positive =
      discordant_positive +
      background_positive,
    
    positive_counts_exact =
      expected_positive == actual_positive,
    
    discordant_denominator_exact =
      discordant_positive +
      discordant_negative == 32L,
    
    background_denominator_exact =
      background_positive +
      background_negative == 328L
  )

stopifnot(
  !anyNA(count_qc),
  all(count_qc$positive_counts_exact),
  all(count_qc$discordant_denominator_exact),
  all(count_qc$background_denominator_exact),
  sum(overlap_by_group$n_genes) == 360L,
  sum(score_categories$n) == 720L
)

# Confirm OR direction from the observed proportions.

direction_qc <- with(
  comparisons,
  
  (difference_pp > 0 & odds_ratio > 1) |
    (difference_pp < 0 & odds_ratio < 1) |
    (
      abs(difference_pp) < 1e-12 &
        abs(odds_ratio - 1) < 1e-6
    )
)

stopifnot(all(direction_qc))

cat("\nCHECK 10: ENDPOINT COUNT RECONCILIATION\n")

print(
  count_qc,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 8. Export supplementary tables
# ------------------------------------------------------------

table_paths <- c(
  S50 = file.path(
    TABLES,
    "Table_S50_clinical_evidence_enrichment.csv"
  ),
  
  S51 = file.path(
    TABLES,
    "Table_S51_conditional_curation_comparisons.csv"
  ),
  
  S52 = file.path(
    TABLES,
    "Table_S52_clinical_annotation_coverage.csv"
  ),
  
  S53 = file.path(
    TABLES,
    "Table_S53_clingen_score_categories.csv"
  ),
  
  S54 = file.path(
    TABLES,
    "Table_S54_clinical_evidence_overlap.csv"
  )
)

tables <- list(
  S50 = comparisons,
  S51 = conditional_comparisons,
  S52 = coverage_by_group,
  S53 = score_categories,
  S54 = overlap_by_group
)

for (nm in names(tables)) {
  
  readr::write_csv(
    tables[[nm]],
    table_paths[[nm]]
  )
}

# Independently reconcile written tables.

table_qc <- dplyr::bind_rows(
  lapply(names(tables), function(nm) {
    
    original <- tables[[nm]]
    
    types <- lapply(original, function(v) {
      
      if (is.character(v)) {
        readr::col_character()
      } else if (is.logical(v)) {
        readr::col_logical()
      } else {
        readr::col_double()
      }
    })
    
    recovered <- readr::read_csv(
      table_paths[[nm]],
      col_types = do.call(readr::cols, types),
      show_col_types = FALSE
    )
    
    tibble::tibble(
      table = nm,
      n_rows = nrow(recovered),
      
      reconciled = isTRUE(
        all.equal(
          as.data.frame(original),
          as.data.frame(recovered),
          check.attributes = FALSE,
          tolerance = 1e-12
        )
      )
    )
  })
)

stopifnot(
  nrow(table_qc) == 5L,
  all(table_qc$reconciled)
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_primary_genes = nrow(genes),
  
  n_prespecified_comparisons =
    nrow(comparisons),
  
  n_primary_comparisons =
    sum(comparisons$priority == "Primary"),
  
  n_secondary_comparisons =
    sum(comparisons$priority == "Secondary"),
  
  n_sensitivity_comparisons =
    sum(comparisons$priority == "Sensitivity"),
  
  n_conditional_comparisons =
    nrow(conditional_comparisons),
  
  n_conditional_tests_evaluable =
    sum(conditional_comparisons$test_evaluable),
  
  n_endpoint_counts_reconciled =
    sum(count_qc$positive_counts_exact),
  
  n_OR_directions_verified =
    sum(direction_qc),
  
  n_identical_endpoints_verified =
    sum(
      identical_endpoint_qc$identical_gene_membership
    ),
  
  n_supplementary_tables_reconciled =
    sum(table_qc$reconciled),
  
  original_input_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUT))
  ),
  
  new_matching_performed = FALSE,
  regression_models_fitted = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$disease_dosage_enrichment_complete <-
  validation_summary$n_primary_genes == 360L &
  validation_summary$n_prespecified_comparisons == 9L &
  validation_summary$n_endpoint_counts_reconciled == 9L &
  validation_summary$n_OR_directions_verified == 9L &
  validation_summary$n_identical_endpoints_verified == 2L &
  validation_summary$n_supplementary_tables_reconciled == 5L &
  validation_summary$original_input_unchanged

stopifnot(
  isTRUE(
    validation_summary$disease_dosage_enrichment_complete
  )
)

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12d_endpoint_count_reconciliation.csv" =
    count_qc,
  
  "12d_identical_endpoint_qc.csv" =
    identical_endpoint_qc,
  
  "12d_table_reconciliation.csv" =
    table_qc,
  
  "12d_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

result <- list(
  input_path = INPUT,
  input_md5 = input_md5,
  
  clinical_genes = genes,
  endpoint_spec = spec,
  conditional_spec = conditional_spec,
  
  comparisons = comparisons,
  conditional_comparisons = conditional_comparisons,
  
  coverage_by_group = coverage_by_group,
  score_categories = score_categories,
  overlap_by_group = overlap_by_group,
  
  identical_endpoint_qc = identical_endpoint_qc,
  count_qc = count_qc,
  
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
cat("DISEASE AND DOSAGE ENRICHMENT COMPLETE\n")
cat("============================================\n")

cat("Primary population: 360 genes\n")
cat("Prespecified comparisons: 9\n")
cat("Exploratory conditional comparisons: 6\n")
cat("Endpoint counts reconciled: 9/9\n")
cat("OR directions verified: 9/9\n")
cat("Supplementary tables reconciled: 5/5\n")
cat("Original input unchanged: TRUE\n")
cat("New matching performed: FALSE\n")
cat("Regression models fitted: FALSE\n")
cat("Output cache:", OUT, "\n")
