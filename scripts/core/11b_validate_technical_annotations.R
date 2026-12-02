
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11b: VALIDATE TECHNICAL ANNOTATIONS
#
# Frozen gnomAD v4.1 constraint-aligned variant populations.
# Reconcile pLoF and synonymous counts.
# Validate technical-region and LOFTEE annotations.
# Construct six fixed-membership sensitivity populations.
#
# No hypothesis tests.
# No regression model fitting.
# No new variant retrieval.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(tidyr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  ),
  burden = file.path(
    CACHE, "primary_burden_scores.rds"
  )
)

OUT <- file.path(
  CACHE, "11_validated_technical_annotations.rds"
)

dir.create(QC, recursive = TRUE, showWarnings = FALSE)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

v <- readRDS(INPUTS[["variants"]])
burden <- readRDS(INPUTS[["burden"]])

plof <- v$primary_plof
syn <- v$primary_synonymous

required_gene_fields <- c(
  "gene", "group", "transcript",
  "plof_obs", "syn_obs",
  "cds_length", "loeuf",
  "plof_residual", "plof_excess_score"
)

stopifnot(
  nrow(plof) == 4394L,
  nrow(syn) == 213775L,
  is.data.frame(burden),
  nrow(burden) == 360L,
  all(required_gene_fields %in% names(burden)),
  !anyDuplicated(burden$gene),
  sum(burden$group == "Discordant") == 32L,
  sum(burden$group == "Background") == 328L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

cat("Primary pLoF variants:", nrow(plof), "\n")
cat("Primary synonymous variants:", nrow(syn), "\n")
cat("Frozen representative genes:", nrow(burden), "\n")

# ------------------------------------------------------------
# 1. Validate required variant fields
# ------------------------------------------------------------

required_fields <- c(
  "requested_gene",
  "requested_transcript",
  "group",
  "variant_id",
  "chrom", "pos", "ref", "alt",
  "AC", "AN", "AF", "nhomalt",
  "segdup", "lcr",
  "LoF", "LoF_flags", "LoF_filter",
  "loftee_flagged",
  "sequencing_pass",
  "positive_AC",
  "is_SNV",
  "rare_001",
  "median_depth",
  "depth_pass"
)

validate_variants <- function(x, population) {
  
  stopifnot(
    all(required_fields %in% names(x))
  )
  
  missing_qc <- tibble::tibble(
    population = population,
    field = required_fields,
    n_missing = vapply(
      x[required_fields],
      function(z) sum(is.na(z)),
      integer(1)
    )
  )
  
  stopifnot(
    all(missing_qc$n_missing == 0L),
    is.logical(x$segdup),
    is.logical(x$lcr),
    is.logical(x$loftee_flagged),
    all(x$sequencing_pass),
    all(x$positive_AC),
    all(x$is_SNV),
    all(x$rare_001),
    all(x$depth_pass),
    all(x$median_depth >= 30),
    all(is.finite(x$AC)),
    all(is.finite(x$AN)),
    all(is.finite(x$AF)),
    all(x$AC > 0),
    all(x$AN > 0),
    all(x$AC <= x$AN),
    all(x$AF > 0),
    all(x$AF <= 0.001),
    all(x$AC == floor(x$AC)),
    all(x$AN == floor(x$AN)),
    all(x$nhomalt >= 0),
    all(x$nhomalt == floor(x$nhomalt)),
    all(2 * x$nhomalt <= x$AC)
  )
  
  key <- paste(
    x$requested_gene,
    x$requested_transcript,
    x$variant_id,
    sep = "|"
  )
  
  stopifnot(!anyDuplicated(key))
  
  missing_qc
}

field_qc <- dplyr::bind_rows(
  validate_variants(plof, "pLoF"),
  validate_variants(syn, "Synonymous")
)

cat("\nCHECK 2: REQUIRED FIELD COMPLETENESS\n")

print(
  field_qc %>%
    dplyr::group_by(population) %>%
    dplyr::summarise(
      n_fields_verified = dplyr::n(),
      n_missing_values = sum(n_missing),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Validate frozen gene and transcript membership
# ------------------------------------------------------------

gene_reference <- burden %>%
  dplyr::select(
    gene, group, transcript,
    plof_obs, syn_obs
  )

check_membership <- function(x, population) {
  
  idx <- match(
    x$requested_gene,
    gene_reference$gene
  )
  
  stopifnot(!anyNA(idx))
  
  gene_matches <-
    x$requested_gene == gene_reference$gene[idx]
  
  group_matches <-
    x$group == gene_reference$group[idx]
  
  transcript_matches <-
    x$requested_transcript ==
    gene_reference$transcript[idx]
  
  stopifnot(
    all(gene_matches),
    all(group_matches),
    all(transcript_matches)
  )
  
  tibble::tibble(
    population = population,
    n_variants = nrow(x),
    n_gene_matches = sum(gene_matches),
    n_group_matches = sum(group_matches),
    n_transcript_matches = sum(transcript_matches)
  )
}

membership_qc <- dplyr::bind_rows(
  check_membership(plof, "pLoF"),
  check_membership(syn, "Synonymous")
)

cat("\nCHECK 3: FROZEN MEMBERSHIP RECONCILIATION\n")

print(membership_qc, width = Inf)

# ------------------------------------------------------------
# 3. Reconcile original gene-level counts
# ------------------------------------------------------------

count_reconciliation <- gene_reference %>%
  dplyr::left_join(
    plof %>%
      dplyr::count(
        requested_gene,
        name = "reconstructed_plof"
      ),
    by = c("gene" = "requested_gene")
  ) %>%
  dplyr::left_join(
    syn %>%
      dplyr::count(
        requested_gene,
        name = "reconstructed_syn"
      ),
    by = c("gene" = "requested_gene")
  ) %>%
  dplyr::mutate(
    reconstructed_plof =
      dplyr::coalesce(reconstructed_plof, 0L),
    reconstructed_syn =
      dplyr::coalesce(reconstructed_syn, 0L),
    plof_exact =
      reconstructed_plof == plof_obs,
    syn_exact =
      reconstructed_syn == syn_obs
  )

stopifnot(
  nrow(count_reconciliation) == 360L,
  all(count_reconciliation$plof_exact),
  all(count_reconciliation$syn_exact)
)

count_qc <- count_reconciliation %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_plof = sum(reconstructed_plof),
    n_synonymous = sum(reconstructed_syn),
    n_exact_plof_counts = sum(plof_exact),
    n_exact_synonymous_counts = sum(syn_exact),
    .groups = "drop"
  )

cat("\nCHECK 4: ORIGINAL COUNT RECONCILIATION\n")

print(count_qc, width = Inf)

# ------------------------------------------------------------
# 4. Construct compact technical annotation datasets
# ------------------------------------------------------------

technical_fields <- c(
  "requested_gene",
  "requested_transcript",
  "group",
  "variant_id",
  "chrom", "pos", "ref", "alt",
  "AC", "AN", "AF", "nhomalt",
  "segdup", "lcr",
  "median_depth",
  "Consequence",
  "LoF", "LoF_filter", "LoF_flags",
  "loftee_flagged"
)

prepare_annotations <- function(x, population) {
  
  x %>%
    dplyr::select(
      dplyr::all_of(technical_fields)
    ) %>%
    dplyr::rename(
      gene = requested_gene,
      transcript = requested_transcript
    ) %>%
    dplyr::mutate(
      variant_class = population,
      technical_region_flag = segdup | lcr,
      any_loftee_flag = nzchar(trimws(LoF_flags)),
      combined_flag =
        technical_region_flag | any_loftee_flag
    )
}

plof_technical <- prepare_annotations(plof, "pLoF")
syn_technical <- prepare_annotations(syn, "Synonymous")

stopifnot(
  all(plof_technical$LoF == "HC"),
  all(plof_technical$LoF_filter == ""),
  all(
    plof_technical$any_loftee_flag ==
      plof_technical$loftee_flagged
  ),
  all(
    syn_technical$any_loftee_flag ==
      syn_technical$loftee_flagged
  )
)

annotations <- dplyr::bind_rows(
  plof_technical,
  syn_technical
)

stopifnot(nrow(annotations) == 218169L)

# ------------------------------------------------------------
# 5. Reconcile allele-level technical annotations
#
# Technical-region flags describe genomic location.
# They should not vary by transcript or gene assignment.
#
# Do not require LOFTEE flag agreement across transcripts.
# ------------------------------------------------------------

allele_qc <- annotations %>%
  dplyr::group_by(variant_id) %>%
  dplyr::summarise(
    n_records = dplyr::n(),
    n_segdup_values =
      dplyr::n_distinct(segdup),
    n_lcr_values =
      dplyr::n_distinct(lcr),
    n_depth_values =
      dplyr::n_distinct(median_depth),
    .groups = "drop"
  )

allele_disagreements <- allele_qc %>%
  dplyr::filter(
    n_segdup_values > 1L |
      n_lcr_values > 1L |
      n_depth_values > 1L
  )

cat("\nCHECK 5: ALLELE-LEVEL ANNOTATION CONSISTENCY\n")

print(
  tibble::tibble(
    n_annotation_records = nrow(annotations),
    n_unique_alleles = nrow(allele_qc),
    n_alleles_with_multiple_records =
      sum(allele_qc$n_records > 1L),
    n_alleles_with_annotation_disagreements =
      nrow(allele_disagreements)
  ),
  width = Inf
)

stopifnot(nrow(allele_disagreements) == 0L)

# ------------------------------------------------------------
# 6. Technical-region and LOFTEE flag inventory
# ------------------------------------------------------------

flag_inventory <- annotations %>%
  dplyr::group_by(variant_class, group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_segdup = sum(segdup),
    n_lcr = sum(lcr),
    n_both_regions = sum(segdup & lcr),
    n_either_region = sum(technical_region_flag),
    n_loftee_flagged = sum(any_loftee_flag),
    n_combined_flagged = sum(combined_flag),
    proportion_segdup = mean(segdup),
    proportion_lcr = mean(lcr),
    proportion_either_region =
      mean(technical_region_flag),
    .groups = "drop"
  )

cat("\nCHECK 6: TECHNICAL ANNOTATION INVENTORY\n")

print(flag_inventory, n = Inf, width = Inf)

flag_categories <- annotations %>%
  dplyr::count(
    variant_class,
    group,
    LoF_flags,
    name = "n_variants"
  )

cat("\nCHECK 7: LOFTEE FLAG CATEGORIES\n")

print(flag_categories, n = Inf, width = Inf)

flag_overlap <- annotations %>%
  dplyr::count(
    variant_class,
    group,
    segdup,
    lcr,
    any_loftee_flag,
    name = "n_variants"
  )

cat("\nCHECK 8: TECHNICAL FLAG OVERLAP\n")

print(flag_overlap, n = Inf, width = Inf)

# ------------------------------------------------------------
# 7. Define six sensitivity populations
#
# Region exclusions apply to both variant classes.
# LOFTEE exclusions apply only to pLoF variants.
# ------------------------------------------------------------

design_spec <- tibble::tribble(
  ~design, ~exclude_segdup, ~exclude_lcr,
  ~exclude_loftee,
  
  "Baseline", FALSE, FALSE, FALSE,
  "No_segdup", TRUE, FALSE, FALSE,
  "No_lcr", FALSE, TRUE, FALSE,
  "No_technical_regions", TRUE, TRUE, FALSE,
  "No_LOFTEE_flags", FALSE, FALSE, TRUE,
  "Combined_conservative", TRUE, TRUE, TRUE
)

get_retained <- function(x, specification) {
  
  keep <- rep(TRUE, nrow(x))
  
  if (specification$exclude_segdup) {
    keep <- keep & !x$segdup
  }
  
  if (specification$exclude_lcr) {
    keep <- keep & !x$lcr
  }
  
  if (specification$exclude_loftee) {
    keep <- keep & !(
      x$variant_class == "pLoF" &
        x$any_loftee_flag
    )
  }
  
  stopifnot(!anyNA(keep))
  
  keep
}

retention_membership <- lapply(
  seq_len(nrow(design_spec)),
  function(i) {
    get_retained(
      annotations,
      design_spec[i, ]
    )
  }
)

names(retention_membership) <- design_spec$design

stopifnot(
  all(retention_membership$Baseline),
  length(retention_membership) == 6L,
  all(
    vapply(
      retention_membership,
      length,
      integer(1)
    ) == nrow(annotations)
  )
)

# Verify nested exclusion populations.

stopifnot(
  all(
    !retention_membership$No_technical_regions |
      retention_membership$No_segdup
  ),
  all(
    !retention_membership$No_technical_regions |
      retention_membership$No_lcr
  ),
  all(
    !retention_membership$Combined_conservative |
      retention_membership$No_technical_regions
  ),
  all(
    !retention_membership$Combined_conservative |
      retention_membership$No_LOFTEE_flags
  )
)

# ------------------------------------------------------------
# 8. Group-level retention summaries
# ------------------------------------------------------------

retention_summary <- dplyr::bind_rows(
  lapply(design_spec$design, function(design) {
    
    z <- annotations
    
    z$retained <- retention_membership[[design]]
    
    z %>%
      dplyr::group_by(variant_class, group) %>%
      dplyr::summarise(
        design = design,
        n_original = dplyr::n(),
        n_retained = sum(retained),
        n_excluded = sum(!retained),
        proportion_retained = mean(retained),
        AC_original = sum(AC),
        AC_retained = sum(AC[retained]),
        .groups = "drop"
      )
  })
)

stopifnot(
  nrow(retention_summary) == 24L,
  all(
    retention_summary$n_original ==
      retention_summary$n_retained +
      retention_summary$n_excluded
  )
)

# Independently reconcile known pLoF retention counts.

expected_plof <- tibble::tibble(
  design = design_spec$design,
  Discordant = c(
    1052L, 1041L, 1041L,
    1030L, 980L, 961L
  ),
  Background = c(
    3342L, 3271L, 3317L,
    3246L, 3117L, 3026L
  )
) %>%
  tidyr::pivot_longer(
    cols = c(Discordant, Background),
    names_to = "group",
    values_to = "expected_retained"
  )

plof_retention_qc <- retention_summary %>%
  dplyr::filter(variant_class == "pLoF") %>%
  dplyr::left_join(
    expected_plof,
    by = c("design", "group")
  ) %>%
  dplyr::mutate(
    exact_match =
      n_retained == expected_retained
  )

stopifnot(
  nrow(plof_retention_qc) == 12L,
  all(plof_retention_qc$exact_match)
)

cat("\nCHECK 9: PLOF RETENTION RECONCILIATION\n")

print(
  plof_retention_qc %>%
    dplyr::select(
      design, group,
      n_original,
      n_retained,
      expected_retained,
      exact_match
    ),
  n = Inf,
  width = Inf
)

cat("\nCHECK 10: SYNONYMOUS RETENTION\n")

print(
  retention_summary %>%
    dplyr::filter(
      variant_class == "Synonymous"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Construct complete gene-level sensitivity counts
#
# Retain all 360 genes in all six designs.
# No reselection or rematching.
# ------------------------------------------------------------

gene_counts <- dplyr::bind_rows(
  lapply(design_spec$design, function(design) {
    
    z <- annotations[
      retention_membership[[design]],
      ,
      drop = FALSE
    ]
    
    retained_plof <- z %>%
      dplyr::filter(variant_class == "pLoF") %>%
      dplyr::group_by(gene, group) %>%
      dplyr::summarise(
        plof_retained = dplyr::n(),
        plof_AC_retained = sum(AC),
        .groups = "drop"
      )
    
    retained_syn <- z %>%
      dplyr::filter(
        variant_class == "Synonymous"
      ) %>%
      dplyr::count(
        gene, group,
        name = "syn_retained"
      )
    
    burden %>%
      dplyr::left_join(
        retained_plof,
        by = c("gene", "group")
      ) %>%
      dplyr::left_join(
        retained_syn,
        by = c("gene", "group")
      ) %>%
      dplyr::mutate(
        design = design,
        plof_retained =
          dplyr::coalesce(plof_retained, 0L),
        plof_AC_retained =
          dplyr::coalesce(plof_AC_retained, 0),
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
  nrow(gene_counts) == 2160L,
  !anyDuplicated(
    gene_counts[c("design", "gene")]
  ),
  all(gene_counts$plof_removed >= 0),
  all(gene_counts$syn_removed >= 0)
)

baseline <- gene_counts %>%
  dplyr::filter(design == "Baseline")

stopifnot(
  nrow(baseline) == 360L,
  all(baseline$plof_retained == baseline$plof_obs),
  all(baseline$syn_retained == baseline$syn_obs)
)

gene_count_summary <- gene_counts %>%
  dplyr::group_by(design, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_plof_retained = sum(plof_retained),
    n_syn_retained = sum(syn_retained),
    n_genes_zero_plof = sum(plof_retained == 0),
    n_genes_zero_syn = sum(syn_retained == 0),
    n_genes_losing_all_plof = sum(
      plof_obs > 0 & plof_retained == 0
    ),
    median_plof_retained = median(plof_retained),
    median_syn_retained = median(syn_retained),
    .groups = "drop"
  )

stopifnot(
  nrow(gene_count_summary) == 12L,
  all(
    gene_count_summary$n_genes[
      gene_count_summary$group == "Discordant"
    ] == 32L
  ),
  all(
    gene_count_summary$n_genes[
      gene_count_summary$group == "Background"
    ] == 328L
  )
)

cat("\nCHECK 11: GENE-LEVEL SENSITIVITY DENOMINATORS\n")

print(gene_count_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# 10. Verify equivalent technical-region exclusions
# ------------------------------------------------------------

syn_baseline <- annotations$variant_class == "Synonymous"

stopifnot(
  identical(
    retention_membership$Baseline[syn_baseline],
    retention_membership$No_LOFTEE_flags[syn_baseline]
  ),
  identical(
    retention_membership$No_technical_regions[syn_baseline],
    retention_membership$Combined_conservative[syn_baseline]
  )
)

# Reconcile gene-level and variant-level retained totals.

gene_variant_qc <- gene_count_summary %>%
  dplyr::select(
    design, group,
    n_plof_retained,
    n_syn_retained
  ) %>%
  tidyr::pivot_longer(
    cols = c(n_plof_retained, n_syn_retained),
    names_to = "variant_class",
    values_to = "gene_count_total"
  ) %>%
  dplyr::mutate(
    variant_class = dplyr::if_else(
      variant_class == "n_plof_retained",
      "pLoF",
      "Synonymous"
    )
  ) %>%
  dplyr::left_join(
    retention_summary %>%
      dplyr::select(
        design, group,
        variant_class,
        n_retained
      ),
    by = c("design", "group", "variant_class")
  ) %>%
  dplyr::mutate(
    exact_match = gene_count_total == n_retained
  )

stopifnot(
  nrow(gene_variant_qc) == 24L,
  all(gene_variant_qc$exact_match)
)

cat("\nCHECK 12: GENE AND VARIANT TOTAL RECONCILIATION\n")

print(gene_variant_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 11. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes = nrow(burden),
  n_primary_plof = nrow(plof),
  n_primary_synonymous = nrow(syn),
  n_combined_annotation_records = nrow(annotations),
  n_exact_plof_gene_counts =
    sum(count_reconciliation$plof_exact),
  n_exact_syn_gene_counts =
    sum(count_reconciliation$syn_exact),
  n_missing_required_values = sum(field_qc$n_missing),
  n_allele_annotation_disagreements =
    nrow(allele_disagreements),
  n_sensitivity_designs = nrow(design_spec),
  n_gene_design_records = nrow(gene_counts),
  n_known_plof_retention_counts_reconciled =
    sum(plof_retention_qc$exact_match),
  n_gene_variant_totals_reconciled =
    sum(gene_variant_qc$exact_match),
  equivalent_technical_region_exclusions = TRUE,
  synonymous_counts_unchanged_by_loftee_only = TRUE,
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  gene_membership_changed = FALSE,
  new_variant_retrieval_performed = FALSE,
  regression_models_fitted = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$technical_annotation_validation_complete <-
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_exact_plof_gene_counts == 360L &
  validation_summary$n_exact_syn_gene_counts == 360L &
  validation_summary$n_missing_required_values == 0L &
  validation_summary$n_allele_annotation_disagreements == 0L &
  validation_summary$n_sensitivity_designs == 6L &
  validation_summary$n_gene_design_records == 2160L &
  validation_summary$n_known_plof_retention_counts_reconciled == 12L &
  validation_summary$n_gene_variant_totals_reconciled == 24L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$technical_annotation_validation_complete
  )
)

cat("\nCHECK 13: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 12. Save QC records
# ------------------------------------------------------------

qc_outputs <- list(
  "11b_required_field_qc.csv" = field_qc,
  "11b_membership_qc.csv" = membership_qc,
  "11b_count_reconciliation.csv" = count_reconciliation,
  "11b_flag_inventory.csv" = flag_inventory,
  "11b_loftee_flag_categories.csv" = flag_categories,
  "11b_flag_overlap.csv" = flag_overlap,
  "11b_retention_summary.csv" = retention_summary,
  "11b_plof_retention_reconciliation.csv" = plof_retention_qc,
  "11b_gene_count_summary.csv" = gene_count_summary,
  "11b_gene_variant_reconciliation.csv" = gene_variant_qc,
  "11b_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 13. Save authoritative technical annotation cache
# ------------------------------------------------------------

result <- list(
  analytical_population = paste(
    "4394 constraint-aligned pLoF SNVs;",
    "213775 constraint-aligned synonymous SNVs;",
    "360 representative genes."
  ),
  
  interpretation = paste(
    "Technical-region exclusions are distinct from",
    "LOFTEE annotation-confidence exclusions.",
    "Filtered counts do not redefine constraint",
    "estimates or discordant gene membership."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  annotations = annotations,
  plof_annotations = plof_technical,
  synonymous_annotations = syn_technical,
  
  gene_reference = burden,
  
  field_qc = field_qc,
  membership_qc = membership_qc,
  count_reconciliation = count_reconciliation,
  allele_qc = allele_qc,
  flag_inventory = flag_inventory,
  flag_categories = flag_categories,
  flag_overlap = flag_overlap,
  
  design_spec = design_spec,
  retention_membership = retention_membership,
  retention_summary = retention_summary,
  plof_retention_qc = plof_retention_qc,
  
  gene_counts = gene_counts,
  gene_count_summary = gene_count_summary,
  gene_variant_qc = gene_variant_qc,
  
  validation_summary = validation_summary
)

tmp <- tempfile(tmpdir = CACHE, fileext = ".rds")

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("TECHNICAL ANNOTATION VALIDATION COMPLETE\n")
cat("============================================\n")

cat("Representative genes: 360\n")
cat("Primary pLoF SNVs: 4394\n")
cat("Primary synonymous SNVs: 213775\n")
cat("Combined annotation records: 218169\n")
cat("Original gene counts reconciled: 720/720\n")
cat("Sensitivity designs: 6\n")
cat("Gene-design records: 2160\n")
cat("Known pLoF retention counts reconciled: 12/12\n")
cat("Gene and variant totals reconciled: 24/24\n")
cat("Original inputs unchanged: TRUE\n")
cat("New variant retrieval: FALSE\n")
cat("Regression models fitted: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")
