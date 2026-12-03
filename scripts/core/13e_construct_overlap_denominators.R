
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13e: CLINVAR OVERLAP DENOMINATORS
#
# Construct allele-level and gene-level datasets.
# Reconcile both directions of overlap.
# Pooled comparisons are descriptive only.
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

INPUTS <- c(
  eligibility = file.path(
    CACHE, "13_clinvar_clinical_eligibility.rds"
  ),
  genes = file.path(
    CACHE, "primary_burden_scores.rds"
  ),
  matched = file.path(
    CACHE, "loeuf_matched_membership.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["eligibility"]])
genes <- readRDS(INPUTS[["genes"]])
matched <- readRDS(INPUTS[["matched"]])

cv <- x$clinvar_alleles
pop <- x$population_alleles
spec <- x$endpoint_spec

stopifnot(
  isTRUE(
    x$validation_summary$clinvar_eligibility_complete
  ),
  nrow(cv) == 13618L,
  nrow(pop) == 4394L,
  nrow(genes) == 360L,
  nrow(matched) == 102L,
  nrow(spec) == 4L,
  !anyDuplicated(cv$variant_id),
  !anyDuplicated(pop$variant_id),
  !anyDuplicated(genes$gene)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Validate gene and transcript assignments
# ------------------------------------------------------------

gene_keys <- genes %>%
  dplyr::select(gene, transcript, group)

validate_assignments <- function(z) {
  
  keys <- z %>%
    dplyr::distinct(
      gene = requested_gene,
      transcript = requested_transcript,
      group
    )
  
  missing <- dplyr::anti_join(
    keys,
    gene_keys,
    by = c("gene", "transcript", "group")
  )
  
  stopifnot(nrow(missing) == 0L)
  
  TRUE
}

stopifnot(
  validate_assignments(cv),
  validate_assignments(pop)
)

# ------------------------------------------------------------
# 2. Construct complete gene-level denominators
#
# Retain all 360 genes for each eligibility definition.
# Undefined proportions remain NA.
# ------------------------------------------------------------

safe_prop <- function(numerator, denominator) {
  
  result <- rep(NA_real_, length(denominator))
  
  ok <- denominator > 0
  
  result[ok] <-
    numerator[ok] / denominator[ok]
  
  result
}

make_gene_denominators <- function(i) {
  
  field <- spec$field[i]
  
  cv_counts <- cv %>%
    dplyr::group_by(
      gene = requested_gene
    ) %>%
    dplyr::summarise(
      n_reconstructed_ClinVar = dplyr::n(),
      
      n_eligible_ClinVar =
        sum(.data[[field]]),
      
      n_overlap_from_ClinVar =
        sum(
          .data[[field]] &
            in_primary_gnomAD
        ),
      
      .groups = "drop"
    )
  
  pop_counts <- pop %>%
    dplyr::group_by(
      gene = requested_gene
    ) %>%
    dplyr::summarise(
      n_primary_gnomAD = dplyr::n(),
      
      n_any_ClinVar_record =
        sum(ClinVar_record_available),
      
      n_overlap_from_gnomAD =
        sum(.data[[field]]),
      
      .groups = "drop"
    )
  
  count_fields <- c(
    "n_reconstructed_ClinVar",
    "n_eligible_ClinVar",
    "n_overlap_from_ClinVar",
    "n_primary_gnomAD",
    "n_any_ClinVar_record",
    "n_overlap_from_gnomAD"
  )
  
  genes %>%
    dplyr::select(
      gene, transcript, group,
      loeuf, oe_lof, cds_length,
      plof_obs, syn_obs,
      plof_excess_score
    ) %>%
    dplyr::left_join(
      cv_counts,
      by = "gene"
    ) %>%
    dplyr::left_join(
      pop_counts,
      by = "gene"
    ) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(count_fields),
        ~ dplyr::coalesce(.x, 0L)
      ),
      
      definition = spec$definition[i],
      field = field,
      priority = spec$priority[i],
      
      n_overlap = n_overlap_from_gnomAD,
      
      population_to_ClinVar =
        safe_prop(
          n_overlap,
          n_primary_gnomAD
        ),
      
      ClinVar_to_population =
        safe_prop(
          n_overlap,
          n_eligible_ClinVar
        ),
      
      population_to_ClinVar_evaluable =
        n_primary_gnomAD > 0L,
      
      ClinVar_to_population_evaluable =
        n_eligible_ClinVar > 0L
    )
}

gene_denominators <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(spec)),
    make_gene_denominators
  )
)

stopifnot(
  nrow(gene_denominators) == 1440L,
  
  !anyDuplicated(
    gene_denominators[c("gene", "field")]
  ),
  
  all(
    gene_denominators$n_primary_gnomAD ==
      gene_denominators$plof_obs
  ),
  
  all(
    gene_denominators$n_overlap_from_ClinVar ==
      gene_denominators$n_overlap_from_gnomAD
  ),
  
  all(
    gene_denominators$n_overlap <=
      gene_denominators$n_primary_gnomAD
  ),
  
  all(
    gene_denominators$n_overlap <=
      gene_denominators$n_eligible_ClinVar
  ),
  
  all(
    is.na(gene_denominators$population_to_ClinVar) ==
      !gene_denominators$population_to_ClinVar_evaluable
  ),
  
  all(
    is.na(gene_denominators$ClinVar_to_population) ==
      !gene_denominators$ClinVar_to_population_evaluable
  )
)

cat("\nCHECK 2: GENE-LEVEL DENOMINATORS\n")

cat("Gene-definition records:", nrow(gene_denominators), "\n")
cat("Exact per-gene intersection reconciliation: TRUE\n")
cat("Frozen pLoF counts reconciled: TRUE\n")

# ------------------------------------------------------------
# 3. Reconcile pooled counts against Module 13d
# ------------------------------------------------------------

pooled_counts <- gene_denominators %>%
  dplyr::group_by(
    field, definition, priority, group
  ) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    n_primary_gnomAD =
      sum(n_primary_gnomAD),
    
    n_eligible_ClinVar =
      sum(n_eligible_ClinVar),
    
    n_overlap = sum(n_overlap),
    
    .groups = "drop"
  )

count_qc <- pooled_counts %>%
  dplyr::left_join(
    x$intersection_qc %>%
      dplyr::transmute(
        field, group,
        
        expected_gnomAD =
          n_primary_gnomAD,
        
        expected_ClinVar =
          n_eligible_ClinVar,
        
        expected_overlap =
          n_overlap_from_gnomAD
      ),
    by = c("field", "group")
  ) %>%
  dplyr::mutate(
    counts_exact =
      n_primary_gnomAD == expected_gnomAD &
      n_eligible_ClinVar == expected_ClinVar &
      n_overlap == expected_overlap
  )

stopifnot(
  nrow(count_qc) == 8L,
  all(count_qc$counts_exact)
)

cat("\nCHECK 3: POOLED COUNT RECONCILIATION\n")

print(
  count_qc %>%
    dplyr::select(
      field, group,
      n_primary_gnomAD,
      n_eligible_ClinVar,
      n_overlap,
      counts_exact
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 4. Evaluable genes and denominator distributions
# ------------------------------------------------------------

direction_spec <- tibble::tribble(
  ~direction, ~denominator_field, ~proportion_field,
  
  "Population-to-ClinVar",
  "n_primary_gnomAD",
  "population_to_ClinVar",
  
  "ClinVar-to-population",
  "n_eligible_ClinVar",
  "ClinVar_to_population"
)

gene_distribution <- dplyr::bind_rows(
  lapply(seq_len(nrow(direction_spec)), function(i) {
    
    denom <- direction_spec$denominator_field[i]
    prop <- direction_spec$proportion_field[i]
    
    gene_denominators %>%
      dplyr::group_by(field, priority, group) %>%
      dplyr::summarise(
        n_genes = dplyr::n(),
        
        n_evaluable =
          sum(.data[[denom]] > 0L),
        
        n_undefined =
          sum(.data[[denom]] == 0L),
        
        n_genes_with_overlap =
          sum(n_overlap > 0L),
        
        median_denominator =
          median(
            .data[[denom]][.data[[denom]] > 0L]
          ),
        
        maximum_denominator =
          max(.data[[denom]]),
        
        median_gene_proportion =
          median(.data[[prop]], na.rm = TRUE),
        
        mean_gene_proportion =
          mean(.data[[prop]], na.rm = TRUE),
        
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        direction = direction_spec$direction[i]
      )
  })
)

cat("\nCHECK 4: PRIMARY GENE-LEVEL DISTRIBUTIONS\n")

print(
  gene_distribution %>%
    dplyr::filter(priority == "Primary"),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 5. Pooled descriptive overlap comparisons
#
# No independence assumption used for inference.
# No P-values or confidence intervals calculated.
# ------------------------------------------------------------

make_pooled_comparison <- function(i, j) {
  
  z <- pooled_counts %>%
    dplyr::filter(field == spec$field[i])
  
  d <- z[z$group == "Discordant", ]
  b <- z[z$group == "Background", ]
  
  stopifnot(nrow(d) == 1L, nrow(b) == 1L)
  
  denom <- direction_spec$denominator_field[j]
  
  nd <- d[[denom]]
  nb <- b[[denom]]
  
  kd <- d$n_overlap
  kb <- b$n_overlap
  
  stopifnot(
    nd > 0L, nb > 0L,
    kd <= nd, kb <= nb
  )
  
  pd <- kd / nd
  pb <- kb / nb
  
  OR_numerator <- kd * (nb - kb)
  OR_denominator <- kb * (nd - kd)
  
  crude_OR <- if (
    OR_numerator == 0 &&
    OR_denominator == 0
  ) {
    NA_real_
  } else {
    OR_numerator / OR_denominator
  }
  
  tibble::tibble(
    definition = spec$definition[i],
    field = spec$field[i],
    priority = spec$priority[i],
    
    direction = direction_spec$direction[j],
    
    discordant_denominator = nd,
    background_denominator = nb,
    
    discordant_overlap = kd,
    background_overlap = kb,
    
    discordant_proportion = pd,
    background_proportion = pb,
    
    difference_pp = 100 * (pd - pb),
    
    crude_OR = crude_OR,
    
    interpretation = "Pooled descriptive estimate"
  )
}

pooled_comparisons <- dplyr::bind_rows(
  lapply(seq_len(nrow(spec)), function(i) {
    
    dplyr::bind_rows(
      lapply(
        seq_len(nrow(direction_spec)),
        function(j) {
          make_pooled_comparison(i, j)
        }
      )
    )
  })
)

stopifnot(nrow(pooled_comparisons) == 8L)

cat("\nCHECK 5: POOLED DESCRIPTIVE COMPARISONS\n")

print(
  pooled_comparisons,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 6. Inspect concentration of the primary ClinVar denominator
# ------------------------------------------------------------

primary_gene_counts <- gene_denominators %>%
  dplyr::filter(field == "eligible_ge2")

concentration_inventory <- primary_gene_counts %>%
  dplyr::group_by(group) %>%
  dplyr::arrange(
    desc(n_eligible_ClinVar),
    gene,
    .by_group = TRUE
  ) %>%
  dplyr::mutate(
    denominator_rank = dplyr::row_number(),
    
    denominator_share =
      n_eligible_ClinVar /
      sum(n_eligible_ClinVar),
    
    cumulative_denominator_share =
      cumsum(denominator_share)
  ) %>%
  dplyr::ungroup()

cat("\nCHECK 6: CLINVAR DENOMINATOR CONCENTRATION\n")

print(
  concentration_inventory %>%
    dplyr::filter(denominator_rank <= 10L) %>%
    dplyr::select(
      group, gene,
      n_eligible_ClinVar,
      n_overlap,
      denominator_share,
      cumulative_denominator_share
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 7. Frozen matched population evaluability
#
# No new matching.
# No imputation of undefined gene proportions.
# ------------------------------------------------------------

matched_data <- matched %>%
  dplyr::select(
    design, pair_id, gene,
    partner_gene, group
  ) %>%
  dplyr::inner_join(
    gene_denominators,
    by = c("gene", "group"),
    relationship = "many-to-many"
  )

stopifnot(
  nrow(matched_data) == 408L
)

matched_pair_qc <- matched_data %>%
  dplyr::group_by(
    design, pair_id, field
  ) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    n_discordant =
      sum(group == "Discordant"),
    
    n_background =
      sum(group == "Background"),
    
    population_to_ClinVar_pair_evaluable =
      all(population_to_ClinVar_evaluable),
    
    ClinVar_to_population_pair_evaluable =
      all(ClinVar_to_population_evaluable),
    
    .groups = "drop"
  )

stopifnot(
  nrow(matched_pair_qc) == 204L,
  all(matched_pair_qc$n_genes == 2L),
  all(matched_pair_qc$n_discordant == 1L),
  all(matched_pair_qc$n_background == 1L)
)

matched_inventory <- matched_pair_qc %>%
  dplyr::group_by(design, field) %>%
  dplyr::summarise(
    n_frozen_pairs = dplyr::n(),
    
    n_population_to_ClinVar_pairs =
      sum(population_to_ClinVar_pair_evaluable),
    
    n_ClinVar_to_population_pairs =
      sum(ClinVar_to_population_pair_evaluable),
    
    .groups = "drop"
  )

cat("\nCHECK 7: MATCHED POPULATION EVALUABILITY\n")

print(
  matched_inventory,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 8. Construct complete eligible ClinVar allele table
#
# Include population annotations only where the
# allele belongs to the frozen primary population.
# Missing population values do not imply AF = 0.
# ------------------------------------------------------------

population_fields <- c(
  "variant_id",
  "AC", "AN", "AF", "nhomalt",
  "Consequence", "LoF",
  "LoF_filter", "LoF_flags",
  "median_depth", "segdup", "lcr"
)

stopifnot(
  all(population_fields %in% names(pop))
)

population_index <- pop %>%
  dplyr::select(
    dplyr::all_of(population_fields)
  ) %>%
  dplyr::rename_with(
    ~ paste0("gnomAD_", .x),
    -variant_id
  )

allele_table <- cv %>%
  dplyr::filter(eligible_ge2) %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    archived_transcript_id,
    group,
    variant_id,
    chrom, pos, ref, alt,
    consequence_class,
    ALLELEID, variation_id,
    CLNSIG, CLNREVSTAT,
    classification_category,
    review_stars,
    CLNDN, CLNDISDB, CLNSIGSCV,
    CLNHGVS, GENEINFO, MC, ORIGIN,
    expected_entrez_id,
    GENEINFO_entrez_match,
    eligible_ge2,
    in_primary_gnomAD
  ) %>%
  dplyr::left_join(
    population_index,
    by = "variant_id"
  ) %>%
  dplyr::arrange(
    group, requested_gene,
    chrom, pos, ref, alt
  )

overlapping_alleles <- allele_table %>%
  dplyr::filter(in_primary_gnomAD)

stopifnot(
  nrow(allele_table) == 2605L,
  nrow(overlapping_alleles) == 149L,
  
  !anyDuplicated(allele_table$variant_id),
  
  all(
    !is.na(allele_table$gnomAD_AC) ==
      allele_table$in_primary_gnomAD
  ),
  
  setequal(
    overlapping_alleles$variant_id,
    pop$variant_id[pop$eligible_ge2]
  )
)

cat("\nCHECK 8: PRIMARY OVERLAPPING ALLELES\n")

overlap_gene_inventory <- overlapping_alleles %>%
  dplyr::count(
    group, requested_gene,
    name = "n_overlapping_alleles",
    sort = TRUE
  )

print(
  overlap_gene_inventory,
  n = Inf, width = Inf
)

cat("\nPrimary overlapping allele characteristics:\n")

overlap_characteristics <- overlapping_alleles %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_alleles = dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(requested_gene),
    
    median_AF = median(gnomAD_AF),
    minimum_AF = min(gnomAD_AF),
    maximum_AF = max(gnomAD_AF),
    
    n_singletons =
      sum(gnomAD_AC == 1L),
    
    n_observed_homozygotes =
      sum(gnomAD_nhomalt > 0L),
    
    n_LOFTEE_flagged =
      sum(
        !is.na(gnomAD_LoF_flags) &
          !gnomAD_LoF_flags %in% c("", ".")
      ),
    
    n_segdup =
      sum(gnomAD_segdup),
    
    n_lcr =
      sum(gnomAD_lcr),
    
    .groups = "drop"
  )

print(overlap_characteristics, width = Inf)

# ------------------------------------------------------------
# 9. Export and independently reconcile supplementary tables
# ------------------------------------------------------------

table_data <- list(
  S56 = allele_table,
  S57 = gene_denominators,
  S58 = pooled_comparisons
)

table_paths <- c(
  S56 = file.path(
    TABLES,
    "Table_S56_primary_ClinVar_PLP_alleles.csv"
  ),
  
  S57 = file.path(
    TABLES,
    "Table_S57_gene_level_ClinVar_denominators.csv"
  ),
  
  S58 = file.path(
    TABLES,
    "Table_S58_pooled_ClinVar_overlap.csv"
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

cat("\nCHECK 9: SUPPLEMENTARY TABLE RECONCILIATION\n")

print(table_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 10. Final validation and cache
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_frozen_genes = nrow(genes),
  n_eligibility_definitions = nrow(spec),
  
  n_gene_definition_records =
    nrow(gene_denominators),
  
  n_pooled_count_reconciliations =
    sum(count_qc$counts_exact),
  
  n_pooled_comparisons =
    nrow(pooled_comparisons),
  
  n_frozen_pairs =
    nrow(matched) / 2L,
  
  n_matched_pair_definition_records =
    nrow(matched_pair_qc),
  
  n_primary_eligible_ClinVar =
    nrow(allele_table),
  
  n_primary_overlapping_alleles =
    nrow(overlapping_alleles),
  
  n_reconciled_supplementary_tables =
    sum(table_qc$reconciled),
  
  original_inputs_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUTS))
    ),
  
  hypothesis_tests_performed = FALSE,
  regression_models_fitted = FALSE,
  new_matching_performed = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinvar_denominators_complete <-
  validation_summary$n_frozen_genes == 360L &
  validation_summary$n_gene_definition_records == 1440L &
  validation_summary$n_pooled_count_reconciliations == 8L &
  validation_summary$n_pooled_comparisons == 8L &
  validation_summary$n_frozen_pairs == 51L &
  validation_summary$n_matched_pair_definition_records == 204L &
  validation_summary$n_primary_eligible_ClinVar == 2605L &
  validation_summary$n_primary_overlapping_alleles == 149L &
  validation_summary$n_reconciled_supplementary_tables == 3L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$clinvar_denominators_complete
  )
)

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "13e_pooled_count_reconciliation.csv" =
    count_qc,
  
  "13e_gene_distribution.csv" =
    gene_distribution,
  
  "13e_denominator_concentration.csv" =
    concentration_inventory,
  
  "13e_matched_pair_qc.csv" =
    matched_pair_qc,
  
  "13e_matched_evaluability.csv" =
    matched_inventory,
  
  "13e_primary_overlapping_alleles.csv" =
    overlapping_alleles,
  
  "13e_overlap_gene_inventory.csv" =
    overlap_gene_inventory,
  
  "13e_overlap_characteristics.csv" =
    overlap_characteristics,
  
  "13e_table_reconciliation.csv" =
    table_qc,
  
  "13e_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

OUT <- file.path(
  CACHE,
  "13_clinvar_overlap_denominators.rds"
)

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  endpoint_spec = spec,
  direction_spec = direction_spec,
  
  gene_denominators = gene_denominators,
  
  pooled_counts = pooled_counts,
  count_qc = count_qc,
  pooled_comparisons = pooled_comparisons,
  
  gene_distribution = gene_distribution,
  
  concentration_inventory =
    concentration_inventory,
  
  matched_data = matched_data,
  matched_pair_qc = matched_pair_qc,
  matched_inventory = matched_inventory,
  
  allele_table = allele_table,
  overlapping_alleles = overlapping_alleles,
  
  overlap_gene_inventory =
    overlap_gene_inventory,
  
  overlap_characteristics =
    overlap_characteristics,
  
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
cat("CLINVAR OVERLAP DENOMINATORS COMPLETE\n")
cat("============================================\n")

cat("Frozen genes: 360\n")
cat("Gene-definition records: 1440\n")
cat("Pooled count reconciliations: 8/8\n")
cat("Pooled descriptive comparisons: 8\n")
cat("Frozen matched pairs: 51\n")
cat("Matched pair-definition records: 204\n")
cat("Primary eligible ClinVar alleles: 2605\n")
cat("Primary overlapping alleles: 149\n")
cat("Supplementary tables reconciled: 3/3\n")
cat("Original inputs unchanged: TRUE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Regression models fitted: FALSE\n")
cat("New matching performed: FALSE\n")
cat("Output cache:", OUT, "\n")
