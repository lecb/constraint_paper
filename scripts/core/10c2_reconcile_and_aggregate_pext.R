
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10c2: RECONCILE AND AGGREGATE PEXT
#
# Primary: all stop-gained annotation strata.
# Sensitivity: HC stop-gained strata, retaining all flags.
#
# No missing-value imputation.
# No between-group hypothesis testing.
# No genome-wide resource restreaming.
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
  keys = file.path(
    CACHE, "10_pext_annotation_keys.rds"
  ),
  extraction = file.path(
    CACHE, "10_targeted_pext_annotations.rds"
  )
)

OUT_PATH <- file.path(
  CACHE, "10_reconciled_pext_annotations.rds"
)

LOW_PEXT <- 0.2

# TSV values are rounded during export.
# Allow a small tolerance for summed proportions.

ROUNDING_TOL <- 0.00015

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

keys <- readRDS(INPUTS[["keys"]])
extraction <- readRDS(INPUTS[["extraction"]])

stopifnot(
  isTRUE(
    keys$validation_summary$pext_annotation_keys_complete
  ),
  isTRUE(
    extraction$validation_summary$pext_targeted_extraction_complete
  ),
  nrow(keys$observed_keys) == 4394L,
  nrow(keys$opportunity_keys) == 180577L,
  nrow(extraction$annotations) == 187171L,
  length(extraction$tissue_columns) == 50L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Select stop-specific annotation strata
# ------------------------------------------------------------

stop_rows <- extraction$annotations %>%
  dplyr::filter(
    source_theoretical,
    most_severe_consequence == "stop_gained"
  )

stopifnot(
  nrow(stop_rows) == 186015L,
  dplyr::n_distinct(stop_rows$annotation_key) == 180577L,
  all(stop_rows$lof %in% c("HC", "LC")),
  all(stop_rows$gene_id_matches)
)

stratum_key <- stop_rows %>%
  dplyr::select(
    annotation_key,
    most_severe_consequence,
    lof,
    lof_flags
  )

stopifnot(!anyDuplicated(stratum_key))

cat("\nCHECK 2: STOP ANNOTATION STRATA\n")

print(
  stop_rows %>%
    dplyr::group_by(group, lof) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_keys = dplyr::n_distinct(annotation_key),
      n_usable = sum(pext_usable),
      .groups = "drop"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 2. Strict numeric parsing
#
# NA/NaN = undefined expression.
# Zero remains a valid expression proportion.
# Invalid numeric strings cause the script to stop.
# ------------------------------------------------------------

parse_pext <- function(x) {
  
  x <- trimws(as.character(x))
  
  missing <- is.na(x) |
    tolower(x) %in% c("", "na", "nan")
  
  z <- suppressWarnings(as.numeric(x))
  
  invalid <- !missing & (
    is.na(z) |
      !is.finite(z) |
      z < -ROUNDING_TOL |
      z > 1 + ROUNDING_TOL
  )
  
  if (any(invalid)) {
    
    print(utils::head(unique(x[invalid]), 20L))
    
    stop("Invalid expression proportion encountered.")
  }
  
  z[missing] <- NA_real_
  
  z
}

tissue_columns <- extraction$tissue_columns

numeric_columns <- c(
  "exp_prop_mean",
  tissue_columns
)

numeric_rows <- stop_rows %>%
  dplyr::select(
    annotation_key,
    expected_gene,
    group,
    lof,
    lof_flags,
    dplyr::all_of(numeric_columns)
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(numeric_columns),
      parse_pext
    )
  )

stopifnot(
  nrow(numeric_rows) == nrow(stop_rows),
  sum(is.na(numeric_rows$exp_prop_mean)) == 184L
)

# ------------------------------------------------------------
# 3. Inspect tissue-specific missingness
# ------------------------------------------------------------

tissue_missingness <- dplyr::bind_rows(
  lapply(
    numeric_columns,
    function(nm) {
      
      x <- numeric_rows[[nm]]
      
      tibble::tibble(
        field = nm,
        n_missing = sum(is.na(x)),
        n_finite = sum(is.finite(x)),
        n_zero = sum(x == 0, na.rm = TRUE),
        minimum = if (any(is.finite(x))) {
          min(x, na.rm = TRUE)
        } else {
          NA_real_
        },
        maximum = if (any(is.finite(x))) {
          max(x, na.rm = TRUE)
        } else {
          NA_real_
        }
      )
    }
  )
)

cat("\nCHECK 3: TISSUE-SPECIFIC NUMERIC INTEGRITY\n")

print(tissue_missingness, n = Inf, width = Inf)

# ------------------------------------------------------------
# 4. Check missingness consistency across strata
#
# Do not combine partially undefined strata as
# though missing values represented zero.
# ------------------------------------------------------------

multiple_keys <- numeric_rows %>%
  dplyr::count(
    annotation_key,
    name = "n_rows"
  ) %>%
  dplyr::filter(n_rows > 1L) %>%
  dplyr::pull(annotation_key)

stopifnot(length(multiple_keys) == 5351L)

multiple_rows <- numeric_rows %>%
  dplyr::filter(annotation_key %in% multiple_keys)

missingness_by_key <- multiple_rows %>%
  dplyr::group_by(annotation_key) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(numeric_columns),
      ~ any(is.na(.x)) && any(!is.na(.x))
    ),
    .groups = "drop"
  )

partial_missingness_qc <- tibble::tibble(
  field = numeric_columns,
  n_keys_with_partial_missingness = vapply(
    missingness_by_key[numeric_columns],
    sum,
    integer(1)
  )
)

cat("\nCHECK 4: MISSINGNESS ACROSS ANNOTATION STRATA\n")

print(
  partial_missingness_qc %>%
    dplyr::filter(
      n_keys_with_partial_missingness > 0L |
        field == "exp_prop_mean"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Aggregate expression contributions
#
# Strict sums:
# - All finite strata: sum.
# - Any undefined stratum: undefined aggregate.
#
# This avoids imputing unavailable expression as zero.
# ------------------------------------------------------------

strict_sum <- function(x) {
  
  if (anyNA(x)) {
    return(NA_real_)
  }
  
  sum(x)
}

aggregate_strata <- function(x) {
  
  x %>%
    dplyr::group_by(annotation_key) %>%
    dplyr::summarise(
      n_strata = dplyr::n(),
      n_undefined_mean_strata =
        sum(is.na(exp_prop_mean)),
      
      max_individual_mean = if (
        any(is.finite(exp_prop_mean))
      ) {
        max(exp_prop_mean, na.rm = TRUE)
      } else {
        NA_real_
      },
      
      dplyr::across(
        dplyr::all_of(numeric_columns),
        strict_sum
      ),
      
      .groups = "drop"
    )
}

all_stop <- aggregate_strata(numeric_rows)

hc_stop <- aggregate_strata(
  numeric_rows %>%
    dplyr::filter(lof == "HC")
)

stopifnot(
  nrow(all_stop) == 180577L,
  nrow(hc_stop) == 180089L,
  !anyDuplicated(all_stop$annotation_key),
  !anyDuplicated(hc_stop$annotation_key)
)

cat("\nCHECK 5: AGGREGATED ANNOTATION INVENTORY\n")

print(
  tibble::tibble(
    definition = c("All_stop", "HC_stop"),
    n_keys = c(nrow(all_stop), nrow(hc_stop)),
    n_usable_mean = c(
      sum(is.finite(all_stop$exp_prop_mean)),
      sum(is.finite(hc_stop$exp_prop_mean))
    ),
    n_undefined_mean = c(
      sum(is.na(all_stop$exp_prop_mean)),
      sum(is.na(hc_stop$exp_prop_mean))
    ),
    n_multiple_strata = c(
      sum(all_stop$n_strata > 1L),
      sum(hc_stop$n_strata > 1L)
    )
  ),
  width = Inf
)

# ------------------------------------------------------------
# 6. Validate aggregate bounds
#
# Retain unrounded aggregate values.
# Clip only minor boundary deviations attributable
# to the permitted TSV rounding tolerance.
# ------------------------------------------------------------

check_bounds <- function(x, definition) {
  
  dplyr::bind_rows(
    lapply(
      numeric_columns,
      function(nm) {
        
        z <- x[[nm]]
        
        tibble::tibble(
          definition = definition,
          field = nm,
          n_finite = sum(is.finite(z)),
          n_missing = sum(is.na(z)),
          n_below_zero = sum(z < 0, na.rm = TRUE),
          n_above_one = sum(z > 1, na.rm = TRUE),
          n_material_violations = sum(
            z < -ROUNDING_TOL |
              z > 1 + ROUNDING_TOL,
            na.rm = TRUE
          ),
          maximum = if (any(is.finite(z))) {
            max(z, na.rm = TRUE)
          } else {
            NA_real_
          }
        )
      }
    )
  )
}

bounds_qc <- dplyr::bind_rows(
  check_bounds(all_stop, "All_stop"),
  check_bounds(hc_stop, "HC_stop")
)

cat("\nCHECK 6: AGGREGATED EXPRESSION BOUNDS\n")

print(
  bounds_qc %>%
    dplyr::group_by(definition) %>%
    dplyr::summarise(
      n_fields = dplyr::n(),
      n_below_zero = sum(n_below_zero),
      n_above_one = sum(n_above_one),
      n_material_violations =
        sum(n_material_violations),
      maximum = max(maximum, na.rm = TRUE),
      .groups = "drop"
    ),
  width = Inf
)

if (any(bounds_qc$n_material_violations > 0L)) {
  
  readr::write_csv(
    bounds_qc,
    file.path(QC, "10c2_aggregate_bounds_problems.csv")
  )
  
  print(
    bounds_qc %>%
      dplyr::filter(n_material_violations > 0L),
    n = Inf,
    width = Inf
  )
  
  stop("Aggregated pext exceeds permitted bounds.")
}

# Preserve original sums before boundary correction.

all_stop$mean_pext_raw_sum <- all_stop$exp_prop_mean

hc_stop$mean_pext_raw_sum <- hc_stop$exp_prop_mean

clip_rounding <- function(x) {
  pmin(1, pmax(0, x))
}

all_stop <- all_stop %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(numeric_columns),
      clip_rounding
    )
  )

hc_stop <- hc_stop %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(numeric_columns),
      clip_rounding
    )
  )

# ------------------------------------------------------------
# 7. Reconcile HC and all-stop definitions
#
# HC contribution must not exceed all-stop contribution
# for the same allele-gene key.
# ------------------------------------------------------------

definition_check <- all_stop %>%
  dplyr::transmute(
    annotation_key,
    all_stop_pext = exp_prop_mean,
    n_all_strata = n_strata,
    max_individual_mean
  ) %>%
  dplyr::left_join(
    hc_stop %>%
      dplyr::transmute(
        annotation_key,
        hc_stop_pext = exp_prop_mean,
        n_hc_strata = n_strata
      ),
    by = "annotation_key"
  ) %>%
  dplyr::mutate(
    hc_annotation_present = !is.na(n_hc_strata),
    comparable =
      is.finite(all_stop_pext) &
      is.finite(hc_stop_pext),
    hc_exceeds_all =
      comparable &
      hc_stop_pext > all_stop_pext + ROUNDING_TOL,
    non_hc_contribution =
      all_stop_pext - hc_stop_pext
  )

stopifnot(
  nrow(definition_check) == 180577L,
  sum(!definition_check$hc_annotation_present) == 488L,
  !any(definition_check$hc_exceeds_all)
)

cat("\nCHECK 7: HC VERSUS ALL-STOP RECONCILIATION\n")

print(
  definition_check %>%
    dplyr::summarise(
      n_keys = dplyr::n(),
      n_hc_annotation_present =
        sum(hc_annotation_present),
      n_hc_annotation_absent =
        sum(!hc_annotation_present),
      n_comparable = sum(comparable),
      n_hc_exceeds_all = sum(hc_exceeds_all),
      n_positive_non_hc_contribution = sum(
        non_hc_contribution > ROUNDING_TOL,
        na.rm = TRUE
      )
    ),
  width = Inf
)

# ------------------------------------------------------------
# 8. Annotate all theoretical opportunities
#
# Use one row per theoretical allele-gene key.
# No annotation-stratum pseudoreplication.
# ------------------------------------------------------------

opportunities <- keys$opportunity_keys %>%
  dplyr::left_join(
    definition_check,
    by = "annotation_key"
  ) %>%
  dplyr::mutate(
    all_stop_usable = is.finite(all_stop_pext),
    hc_stop_usable = is.finite(hc_stop_pext),
    
    all_stop_low_pext = dplyr::if_else(
      all_stop_usable,
      all_stop_pext < LOW_PEXT,
      NA
    ),
    
    hc_stop_low_pext = dplyr::if_else(
      hc_stop_usable,
      hc_stop_pext < LOW_PEXT,
      NA
    )
  )

stopifnot(
  nrow(opportunities) == 180577L,
  !anyDuplicated(opportunities$annotation_key),
  !anyNA(opportunities$n_all_strata),
  all(opportunities$all_stop_pext >= 0, na.rm = TRUE),
  all(opportunities$all_stop_pext <= 1, na.rm = TRUE)
)

opportunity_qc <- opportunities %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_opportunities = dplyr::n(),
    n_genes = dplyr::n_distinct(gene),
    n_all_stop_usable = sum(all_stop_usable),
    n_all_stop_undefined = sum(!all_stop_usable),
    n_hc_annotation_present =
      sum(hc_annotation_present),
    n_hc_stop_usable = sum(hc_stop_usable),
    n_multiple_strata = sum(n_all_strata > 1L),
    .groups = "drop"
  )

cat("\nCHECK 8: THEORETICAL OPPORTUNITY ANNOTATION\n")

print(opportunity_qc, width = Inf)

# ------------------------------------------------------------
# 9. Annotate frozen observed stop-gained SNVs
#
# Use precisely the same aggregate pext values as
# the theoretical opportunity universe.
# ------------------------------------------------------------

observed <- keys$observed_keys %>%
  dplyr::filter(has_stop_gained) %>%
  dplyr::left_join(
    opportunities %>%
      dplyr::select(
        annotation_key,
        opportunity_id,
        all_stop_pext,
        hc_stop_pext,
        all_stop_usable,
        hc_stop_usable,
        all_stop_low_pext,
        hc_stop_low_pext,
        n_all_strata,
        n_hc_strata,
        max_individual_mean,
        non_hc_contribution
      ),
    by = "annotation_key"
  )

stopifnot(
  nrow(observed) == 2912L,
  !anyDuplicated(observed$annotation_key),
  !anyNA(observed$opportunity_id),
  sum(observed$group == "Discordant") == 709L,
  sum(observed$group == "Background") == 2203L,
  all(observed$all_stop_usable),
  all(observed$hc_stop_usable),
  dplyr::n_distinct(observed$gene) == 324L
)

observed_qc <- observed %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_genes = dplyr::n_distinct(gene),
    n_opportunities_recovered =
      sum(!is.na(opportunity_id)),
    n_all_stop_usable = sum(all_stop_usable),
    n_hc_stop_usable = sum(hc_stop_usable),
    n_multiple_strata = sum(n_all_strata > 1L),
    .groups = "drop"
  )

cat("\nCHECK 9: OBSERVED STOP-SNV ANNOTATION\n")

print(observed_qc, width = Inf)

# ------------------------------------------------------------
# 10. Preserve excluded essential splice SNVs
# ------------------------------------------------------------

excluded_splice <- extraction$observed_inventory %>%
  dplyr::filter(
    expected_consequence %in% c(
      "splice_acceptor_variant",
      "splice_donor_variant"
    )
  )

stopifnot(
  nrow(excluded_splice) == 1482L,
  all(excluded_splice$n_matching_consequence_rows == 0L)
)

cat("\nCHECK 10: ESSENTIAL SPLICE EXCLUSION INVENTORY\n")

print(
  excluded_splice %>%
    dplyr::count(
      group,
      expected_consequence,
      annotation_status,
      name = "n_variants"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Impact of aggregation on low-pext classification
#
# Descriptive methodological QC only.
# ------------------------------------------------------------

aggregation_qc <- function(x, population) {
  
  x %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      population = population,
      n_keys = dplyr::n(),
      
      n_multiple_strata =
        sum(n_all_strata > 1L),
      
      n_usable_all_stop =
        sum(is.finite(all_stop_pext)),
      
      n_usable_hc_stop =
        sum(is.finite(hc_stop_pext)),
      
      n_low_to_nonlow_after_aggregation = sum(
        max_individual_mean < LOW_PEXT &
          all_stop_pext >= LOW_PEXT,
        na.rm = TRUE
      ),
      
      n_hc_low_but_all_stop_nonlow = sum(
        hc_stop_pext < LOW_PEXT &
          all_stop_pext >= LOW_PEXT,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    )
}

aggregation_impact <- dplyr::bind_rows(
  aggregation_qc(observed, "Observed"),
  aggregation_qc(opportunities, "Theoretical")
)

cat("\nCHECK 11: IMPACT OF ANNOTATION AGGREGATION\n")

print(aggregation_impact, width = Inf)

# ------------------------------------------------------------
# 12. Descriptive population summaries
#
# Pooled values are descriptive, not independent
# variant-level hypothesis tests.
# ------------------------------------------------------------

summarise_population <- function(x, population) {
  
  dplyr::bind_rows(
    lapply(
      c("all_stop_pext", "hc_stop_pext"),
      function(field) {
        
        x %>%
          dplyr::group_by(group) %>%
          dplyr::summarise(
            population = population,
            definition = field,
            n_total = dplyr::n(),
            n_usable = sum(is.finite(.data[[field]])),
            n_missing = sum(is.na(.data[[field]])),
            n_zero = sum(
              .data[[field]] == 0,
              na.rm = TRUE
            ),
            n_low = sum(
              .data[[field]] < LOW_PEXT,
              na.rm = TRUE
            ),
            proportion_low = mean(
              .data[[field]] < LOW_PEXT,
              na.rm = TRUE
            ),
            mean_pext = mean(
              .data[[field]],
              na.rm = TRUE
            ),
            median_pext = median(
              .data[[field]],
              na.rm = TRUE
            ),
            .groups = "drop"
          )
      }
    )
  )
}

descriptive_summary <- dplyr::bind_rows(
  summarise_population(observed, "Observed"),
  summarise_population(opportunities, "Theoretical")
)

cat("\nCHECK 12: DESCRIPTIVE PEXT SUMMARIES\n")

print(descriptive_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 13. Complete gene denominator inventory
# ------------------------------------------------------------

gene_inventory <- opportunities %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    n_opportunities = dplyr::n(),
    n_all_stop_usable = sum(all_stop_usable),
    n_hc_stop_usable = sum(hc_stop_usable),
    n_all_stop_missing = sum(!all_stop_usable),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    observed %>%
      dplyr::count(
        gene, group,
        name = "n_observed"
      ),
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    n_observed = dplyr::coalesce(n_observed, 0L),
    observed_gene_evaluable = n_observed > 0L,
    all_stop_reference_evaluable =
      n_all_stop_usable > 0L,
    complete_all_stop_reference =
      n_all_stop_usable == n_opportunities,
    hc_reference_evaluable =
      n_hc_stop_usable > 0L
  )

stopifnot(
  nrow(gene_inventory) == 360L,
  sum(gene_inventory$n_observed) == 2912L,
  sum(gene_inventory$n_opportunities) == 180577L,
  sum(gene_inventory$observed_gene_evaluable) == 324L
)

gene_inventory_summary <- gene_inventory %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_observed_evaluable =
      sum(observed_gene_evaluable),
    n_all_stop_reference_evaluable =
      sum(all_stop_reference_evaluable),
    n_complete_all_stop_reference =
      sum(complete_all_stop_reference),
    n_hc_reference_evaluable =
      sum(hc_reference_evaluable),
    .groups = "drop"
  )

cat("\nCHECK 13: COMPLETE GENE DENOMINATORS\n")

print(gene_inventory_summary, width = Inf)

cat("\nIncomplete all-stop reference genes:\n")

print(
  gene_inventory %>%
    dplyr::filter(!complete_all_stop_reference),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 14. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_raw_stop_annotation_rows = nrow(stop_rows),
  n_all_stop_keys = nrow(all_stop),
  n_hc_stop_keys = nrow(hc_stop),
  
  n_observed_stop_snvs = nrow(observed),
  n_observed_all_stop_usable =
    sum(observed$all_stop_usable),
  n_observed_hc_stop_usable =
    sum(observed$hc_stop_usable),
  
  n_theoretical_opportunities =
    nrow(opportunities),
  n_theoretical_all_stop_usable =
    sum(opportunities$all_stop_usable),
  n_theoretical_hc_stop_usable =
    sum(opportunities$hc_stop_usable),
  
  n_excluded_splice_snvs =
    nrow(excluded_splice),
  n_representative_genes =
    nrow(gene_inventory),
  n_observed_evaluable_genes =
    sum(gene_inventory$observed_gene_evaluable),
  
  n_material_aggregate_bound_violations =
    sum(bounds_qc$n_material_violations),
  
  n_hc_exceeds_all =
    sum(definition_check$hc_exceeds_all),
  
  n_tissue_fields_retained =
    length(tissue_columns),
  
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUTS)),
      input_md5
    ),
  
  missing_expression_imputed = FALSE,
  genomewide_resource_restreamed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$pext_reconciliation_complete <-
  validation_summary$n_all_stop_keys == 180577L &
  validation_summary$n_observed_all_stop_usable == 2912L &
  validation_summary$n_observed_hc_stop_usable == 2912L &
  validation_summary$n_excluded_splice_snvs == 1482L &
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_observed_evaluable_genes == 324L &
  validation_summary$n_material_aggregate_bound_violations == 0L &
  validation_summary$n_hc_exceeds_all == 0L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(validation_summary$pext_reconciliation_complete)
)

cat("\nCHECK 14: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 15. Export QC evidence
# ------------------------------------------------------------

dir.create(QC, recursive = TRUE, showWarnings = FALSE)

qc_outputs <- list(
  "10c2_tissue_missingness.csv" =
    tissue_missingness,
  
  "10c2_partial_stratum_missingness.csv" =
    partial_missingness_qc,
  
  "10c2_aggregate_bounds_qc.csv" =
    bounds_qc,
  
  "10c2_opportunity_annotation_qc.csv" =
    opportunity_qc,
  
  "10c2_observed_annotation_qc.csv" =
    observed_qc,
  
  "10c2_excluded_splice_variants.csv" =
    excluded_splice,
  
  "10c2_aggregation_impact.csv" =
    aggregation_impact,
  
  "10c2_descriptive_summary.csv" =
    descriptive_summary,
  
  "10c2_gene_inventory.csv" =
    gene_inventory,
  
  "10c2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 16. Save authoritative reconciled annotation cache
# ------------------------------------------------------------

result <- list(
  
  resource_md5 = extraction$resource_md5,
  
  analytical_population = paste(
    "2912 observed stop-gained SNVs;",
    "180577 theoretical stop-SNV opportunities;",
    "360 representative genes."
  ),
  
  primary_definition = paste(
    "Sum of published exp_prop_mean across",
    "all stop-gained annotation strata",
    "for an exact allele-gene key."
  ),
  
  sensitivity_definition = paste(
    "Sum of published exp_prop_mean across",
    "HC stop-gained annotation strata",
    "retaining all LOFTEE flag categories."
  ),
  
  missingness_definition = paste(
    "Undefined expression remains missing;",
    "absent HC annotations are not assigned zero;",
    "partially undefined annotation strata",
    "produce undefined aggregate values."
  ),
  
  parameters = list(
    low_pext_threshold = LOW_PEXT,
    rounding_tolerance = ROUNDING_TOL,
    tissue_columns = tissue_columns
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  all_stop_annotations = all_stop,
  hc_stop_annotations = hc_stop,
  
  definition_check = definition_check,
  
  observed = observed,
  opportunities = opportunities,
  excluded_splice = excluded_splice,
  
  tissue_missingness = tissue_missingness,
  partial_missingness_qc = partial_missingness_qc,
  bounds_qc = bounds_qc,
  
  opportunity_qc = opportunity_qc,
  observed_qc = observed_qc,
  
  aggregation_impact = aggregation_impact,
  descriptive_summary = descriptive_summary,
  
  gene_inventory = gene_inventory,
  gene_inventory_summary = gene_inventory_summary,
  
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT_PATH),
  file.exists(OUT_PATH),
  file.info(OUT_PATH)$size > 0
)

cat("\n============================================\n")
cat("PEXT RECONCILIATION AND AGGREGATION COMPLETE\n")
cat("============================================\n")

cat("\nObserved stop-gained SNVs:", nrow(observed), "\n")

cat(
  "Observed usable all-stop pext:",
  sum(observed$all_stop_usable),
  "\n"
)

cat(
  "Observed usable HC-stop pext:",
  sum(observed$hc_stop_usable),
  "\n"
)

cat(
  "Theoretical stop opportunities:",
  nrow(opportunities),
  "\n"
)

cat(
  "Usable theoretical all-stop pext:",
  sum(opportunities$all_stop_usable),
  "\n"
)

cat(
  "Usable theoretical HC-stop pext:",
  sum(opportunities$hc_stop_usable),
  "\n"
)

cat("Essential splice SNVs excluded: 1482\n")
cat("Representative genes retained: 360\n")
cat("Observed evaluable genes: 324\n")
cat("Material aggregate bound violations: 0\n")
cat("Missing expression imputed: FALSE\n")
cat("Genome-wide resource restreamed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUT_PATH, "\n")
