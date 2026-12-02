
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10c1: TARGETED PEXT ANNOTATION EXTRACTION
#
# Stream the frozen GTEx v10 annotation-level resource once.
# Retain all 58 fields for matching allele-gene keys.
# Preserve consequence and LOFTEE annotation strata.
#
# No pext aggregation.
# No missing-value imputation.
# No hypothesis testing.
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
})

BASE <- "gnomad_lof_discordance_out/revised"

CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

KEY_PATH <- file.path(
  CACHE, "10_pext_annotation_keys.rds"
)

RESOURCE_CACHE <- file.path(
  CACHE, "10_pext_resource_inspection.rds"
)

OUT_PATH <- file.path(
  CACHE, "10_targeted_pext_annotations.rds"
)

CHUNK_SIZE <- 100000L
EXPECTED_MD5 <- "ab9e06558baed06bc0fe6b6eb6f64aec"

dir.create(QC, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Verify authoritative inputs
# ------------------------------------------------------------

input_paths <- c(KEY_PATH, RESOURCE_CACHE)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(tools::md5sum(input_paths))

keys <- readRDS(KEY_PATH)
resource <- readRDS(RESOURCE_CACHE)

stopifnot(
  isTRUE(
    keys$validation_summary$pext_annotation_keys_complete
  ),
  isTRUE(
    resource$validation_summary$pext_resource_inspection_complete
  )
)

raw_path <- resource$resource_path

stopifnot(
  file.exists(raw_path),
  identical(
    unname(tools::md5sum(raw_path)),
    EXPECTED_MD5
  ),
  identical(keys$resource_md5, EXPECTED_MD5),
  file.info(raw_path)$size == 729242796
)

targets <- keys$target_keys

stopifnot(
  nrow(targets) == 182059L,
  !anyDuplicated(targets$resource_key),
  sum(targets$source_observed) == 4394L,
  sum(targets$source_theoretical) == 180577L,
  sum(
    targets$source_observed &
      targets$source_theoretical
  ) == 2912L
)

target_gene_ids <- unique(targets$gene_id)
target_resource_keys <- targets$resource_key

stopifnot(
  length(target_gene_ids) == 360L,
  length(resource$header) == 58L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

cat("Target genes:", length(target_gene_ids), "\n")
cat("Target keys:", nrow(targets), "\n")
cat("Resource MD5:", EXPECTED_MD5, "\n")

# ------------------------------------------------------------
# 2. Define resource key normalisation
#
# Preserve original resource strings.
# Normalise only the matching representation.
# ------------------------------------------------------------

stable_id <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

normalise_alleles <- function(x) {
  gsub("[[:space:]]+", "", x)
}

make_resource_key <- function(locus, alleles, gene_id) {
  paste(
    locus,
    normalise_alleles(alleles),
    stable_id(gene_id),
    sep = "|"
  )
}

stopifnot(
  identical(
    make_resource_key(
      "chr1:100",
      '["A", "T"]',
      "ENSG00000123456.2"
    ),
    'chr1:100|["A","T"]|ENSG00000123456'
  ),
  identical(
    make_resource_key(
      targets$locus,
      targets$alleles,
      targets$gene_id
    ),
    targets$resource_key
  )
)

# ------------------------------------------------------------
# 3. Streaming state and callback
#
# Read all fields as character.
# Filter target genes before constructing allele keys.
# Retain all annotation rows for exact target keys.
# ------------------------------------------------------------

state <- new.env(parent = emptyenv())

state$n_chunks <- 0L
state$n_rows <- 0
state$n_target_gene_rows <- 0
state$n_matched_rows <- 0
state$matches <- list()
state$chunk_qc <- list()

callback <- function(x, pos) {
  
  state$n_chunks <- state$n_chunks + 1L
  
  stopifnot(
    identical(names(x), resource$header)
  )
  
  parse_issues <- readr::problems(x)
  
  if (nrow(parse_issues) > 0L) {
    
    print(utils::head(parse_issues, 20L))
    
    stop(
      "Parsing problems encountered during pext streaming."
    )
  }
  
  n_chunk_rows <- nrow(x)
  
  state$n_rows <- state$n_rows + n_chunk_rows
  
  gene_match <-
    !is.na(x$gene_id) &
    stable_id(x$gene_id) %in% target_gene_ids
  
  y <- x[gene_match, , drop = FALSE]
  
  n_gene_rows <- nrow(y)
  
  state$n_target_gene_rows <-
    state$n_target_gene_rows + n_gene_rows
  
  n_matched <- 0L
  
  if (n_gene_rows > 0L) {
    
    y$resource_key <- make_resource_key(
      y$locus,
      y$alleles,
      y$gene_id
    )
    
    y <- y[
      y$resource_key %in% target_resource_keys,
      ,
      drop = FALSE
    ]
    
    n_matched <- nrow(y)
    
    if (n_matched > 0L) {
      
      y$source_chunk <- state$n_chunks
      
      state$matches[[length(state$matches) + 1L]] <- y
    }
  }
  
  state$n_matched_rows <-
    state$n_matched_rows + n_matched
  
  state$chunk_qc[[state$n_chunks]] <- tibble::tibble(
    chunk = state$n_chunks,
    source_position = pos,
    n_rows = n_chunk_rows,
    n_target_gene_rows = n_gene_rows,
    n_matched_annotation_rows = n_matched,
    cumulative_rows = state$n_rows,
    cumulative_matched_rows = state$n_matched_rows
  )
  
  if (state$n_chunks %% 25L == 0L) {
    
    cat(
      "[STREAM]",
      "Chunks:", state$n_chunks,
      "| Rows:", format(state$n_rows, scientific = FALSE),
      "| Matched annotations:", state$n_matched_rows,
      "\n"
    )
  }
  
  invisible(NULL)
}

# ------------------------------------------------------------
# 4. Stream the complete resource
#
# No early termination.
# No full decompressed copy.
# No writes to the immutable raw resource.
# ------------------------------------------------------------

cat("\nCHECK 2: STREAMING COMPLETE PEXT RESOURCE\n")

stream_start <- Sys.time()

invisible(
  readr::read_tsv_chunked(
    file = raw_path,
    callback = readr::SideEffectChunkCallback$new(
      callback
    ),
    chunk_size = CHUNK_SIZE,
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    na = c("", "NA"),
    progress = interactive()
  )
)

stream_end <- Sys.time()

chunk_qc <- dplyr::bind_rows(state$chunk_qc)

stopifnot(
  state$n_chunks > 0L,
  state$n_rows > 0,
  state$n_matched_rows > 0,
  length(state$matches) > 0L
)

annotations <- dplyr::bind_rows(state$matches)

stopifnot(
  nrow(annotations) == state$n_matched_rows,
  all(
    annotations$resource_key %in%
      targets$resource_key
  ),
  all(
    resource$header %in% names(annotations)
  )
)

stream_qc <- tibble::tibble(
  n_chunks = state$n_chunks,
  n_resource_rows = state$n_rows,
  n_target_gene_rows = state$n_target_gene_rows,
  n_matched_annotation_rows = nrow(annotations),
  n_matched_target_keys =
    dplyr::n_distinct(annotations$resource_key),
  elapsed_seconds = as.numeric(
    difftime(stream_end, stream_start, units = "secs")
  ),
  complete_stream_pass = TRUE
)

cat("\nCHECK 3: STREAMING SUMMARY\n")

print(stream_qc, width = Inf)

rm(state)
invisible(gc())

# ------------------------------------------------------------
# 5. Attach frozen target metadata
#
# Preserve original annotation gene symbols and IDs.
# ------------------------------------------------------------

target_metadata <- targets %>%
  dplyr::transmute(
    resource_key,
    annotation_key,
    allele_key,
    expected_gene = gene,
    expected_gene_id = gene_id,
    group,
    source_observed,
    source_theoretical
  )

annotations <- annotations %>%
  dplyr::left_join(
    target_metadata,
    by = "resource_key"
  ) %>%
  dplyr::mutate(
    gene_id_matches =
      stable_id(gene_id) == expected_gene_id,
    gene_symbol_matches =
      gene_symbol == expected_gene
  )

stopifnot(
  nrow(annotations) ==
    stream_qc$n_matched_annotation_rows,
  all(annotations$gene_id_matches),
  !anyNA(annotations$expected_gene),
  !anyNA(annotations$group)
)

symbol_disagreements <- annotations %>%
  dplyr::filter(
    is.na(gene_symbol_matches) |
      !gene_symbol_matches
  ) %>%
  dplyr::distinct(
    expected_gene,
    gene_symbol,
    gene_id,
    expected_gene_id,
    group
  )

cat("\nCHECK 4: GENE IDENTITY RECONCILIATION\n")

cat(
  "Exact stable gene ID matches:",
  sum(annotations$gene_id_matches),
  "/",
  nrow(annotations),
  "\n"
)

cat(
  "Gene symbol disagreements:",
  nrow(symbol_disagreements),
  "\n"
)

print(symbol_disagreements, n = Inf, width = Inf)

# ------------------------------------------------------------
# 6. Classify numeric pext availability
#
# Preserve exp_prop_mean as its original string.
# Do not clip or aggregate numeric values.
#
# Allow tiny floating-point deviations for QC purposes,
# but retain their original values for later inspection.
# ------------------------------------------------------------

classify_pext <- function(x) {
  
  value <- suppressWarnings(as.numeric(x))
  
  undefined <-
    is.na(x) |
    tolower(trimws(x)) %in% c("nan", "na", "")
  
  dplyr::case_when(
    undefined ~ "Undefined_expression",
    is.na(value) ~ "Invalid_numeric_string",
    !is.finite(value) ~ "Nonfinite_value",
    value < -1e-8 | value > 1 + 1e-8 ~
      "Outside_valid_range",
    value < 0 | value > 1 ~
      "Floating_point_boundary",
    value == 0 ~ "Valid_zero",
    TRUE ~ "Valid_positive"
  )
}

annotations <- annotations %>%
  dplyr::mutate(
    pext_numeric =
      suppressWarnings(as.numeric(exp_prop_mean)),
    pext_status = classify_pext(exp_prop_mean),
    pext_finite = is.finite(pext_numeric),
    pext_usable = pext_status %in% c(
      "Valid_zero",
      "Valid_positive",
      "Floating_point_boundary"
    )
  )

numeric_qc <- annotations %>%
  dplyr::count(
    group,
    pext_status,
    name = "n_annotation_rows"
  )

numeric_problems <- annotations %>%
  dplyr::filter(
    pext_status %in% c(
      "Invalid_numeric_string",
      "Nonfinite_value",
      "Outside_valid_range"
    )
  )

cat("\nCHECK 5: MEAN PEXT NUMERIC INTEGRITY\n")

print(numeric_qc, n = Inf, width = Inf)

cat(
  "Invalid or materially out-of-range annotations:",
  nrow(numeric_problems),
  "\n"
)

# ------------------------------------------------------------
# 7. Quantify annotation multiplicity
#
# Do not remove duplicate or multi-stratum records.
# First establish the actual resource structure.
# ------------------------------------------------------------

allele_gene_counts <- annotations %>%
  dplyr::count(
    resource_key,
    name = "n_annotation_rows"
  )

consequence_counts <- annotations %>%
  dplyr::count(
    resource_key,
    most_severe_consequence,
    name = "n_annotation_rows"
  )

full_stratum_counts <- annotations %>%
  dplyr::count(
    resource_key,
    most_severe_consequence,
    lof,
    lof_flags,
    name = "n_annotation_rows"
  )

multiplicity_qc <- tibble::tibble(
  key_definition = c(
    "Allele-gene",
    "Allele-gene-consequence",
    "Allele-gene-consequence-LOFTEE-flags"
  ),
  n_distinct_keys = c(
    nrow(allele_gene_counts),
    nrow(consequence_counts),
    nrow(full_stratum_counts)
  ),
  n_repeated_keys = c(
    sum(allele_gene_counts$n_annotation_rows > 1L),
    sum(consequence_counts$n_annotation_rows > 1L),
    sum(full_stratum_counts$n_annotation_rows > 1L)
  ),
  maximum_rows_per_key = c(
    max(allele_gene_counts$n_annotation_rows),
    max(consequence_counts$n_annotation_rows),
    max(full_stratum_counts$n_annotation_rows)
  )
)

exact_annotation_duplicates <- sum(
  duplicated(
    as.data.frame(
      annotations[, resource$header, drop = FALSE]
    )
  )
)

cat("\nCHECK 6: ANNOTATION KEY MULTIPLICITY\n")

print(multiplicity_qc, width = Inf)

cat(
  "Exact duplicate raw annotation rows:",
  exact_annotation_duplicates,
  "\n"
)

# ------------------------------------------------------------
# 8. Build allele-gene annotation inventory
#
# Every target key is retained, including unmatched keys.
# ------------------------------------------------------------

key_summary <- annotations %>%
  dplyr::group_by(resource_key) %>%
  dplyr::summarise(
    n_annotation_rows = dplyr::n(),
    n_consequences =
      dplyr::n_distinct(most_severe_consequence),
    n_usable_pext_rows = sum(pext_usable),
    n_stop_rows = sum(
      most_severe_consequence == "stop_gained",
      na.rm = TRUE
    ),
    n_usable_stop_rows = sum(
      most_severe_consequence == "stop_gained" &
        pext_usable,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

key_inventory <- targets %>%
  dplyr::left_join(
    key_summary,
    by = "resource_key"
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(c(
        "n_annotation_rows",
        "n_consequences",
        "n_usable_pext_rows",
        "n_stop_rows",
        "n_usable_stop_rows"
      )),
      ~ dplyr::coalesce(.x, 0L)
    ),
    any_annotation = n_annotation_rows > 0L,
    any_usable_pext = n_usable_pext_rows > 0L,
    stop_annotation = n_stop_rows > 0L,
    usable_stop_annotation = n_usable_stop_rows > 0L
  )

stopifnot(
  nrow(key_inventory) == 182059L,
  !anyDuplicated(key_inventory$resource_key),
  sum(key_inventory$n_annotation_rows) ==
    nrow(annotations)
)

key_coverage <- key_inventory %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_target_keys = dplyr::n(),
    n_matched_keys = sum(any_annotation),
    n_unmatched_keys = sum(!any_annotation),
    n_keys_with_usable_pext = sum(any_usable_pext),
    n_multistratum_keys = sum(n_annotation_rows > 1L),
    annotation_coverage = mean(any_annotation),
    .groups = "drop"
  )

cat("\nCHECK 7: OVERALL TARGET ANNOTATION COVERAGE\n")

print(key_coverage, width = Inf)

# ------------------------------------------------------------
# 9. Observed consequence-specific coverage
#
# Use the frozen representative-transcript consequence.
# Do not require matching LOFTEE strata at this stage.
# ------------------------------------------------------------

observed_expected <- keys$observed_keys %>%
  dplyr::transmute(
    annotation_key,
    gene,
    group,
    variant_id,
    archived_consequence,
    expected_consequence = dplyr::case_when(
      has_stop_gained ~ "stop_gained",
      has_splice_acceptor ~ "splice_acceptor_variant",
      has_splice_donor ~ "splice_donor_variant",
      TRUE ~ NA_character_
    ),
    archived_lof,
    archived_lof_flags
  )

stopifnot(
  nrow(observed_expected) == 4394L,
  !anyNA(observed_expected$expected_consequence),
  !anyDuplicated(observed_expected$annotation_key)
)

observed_annotation_rows <- annotations %>%
  dplyr::filter(source_observed) %>%
  dplyr::inner_join(
    observed_expected %>%
      dplyr::select(
        annotation_key,
        expected_consequence,
        archived_lof,
        archived_lof_flags
      ),
    by = "annotation_key"
  ) %>%
  dplyr::mutate(
    consequence_matches =
      most_severe_consequence == expected_consequence,
    lof_matches =
      !is.na(lof) & lof == archived_lof
  )

observed_annotation_summary <- observed_annotation_rows %>%
  dplyr::group_by(annotation_key) %>%
  dplyr::summarise(
    n_annotation_rows = dplyr::n(),
    n_matching_consequence_rows =
      sum(consequence_matches, na.rm = TRUE),
    n_usable_matching_rows =
      sum(
        consequence_matches & pext_usable,
        na.rm = TRUE
      ),
    n_matching_consequence_hc_rows =
      sum(
        consequence_matches & lof_matches,
        na.rm = TRUE
      ),
    n_usable_matching_hc_rows =
      sum(
        consequence_matches &
          lof_matches &
          pext_usable,
        na.rm = TRUE
      ),
    .groups = "drop"
  )

observed_inventory <- observed_expected %>%
  dplyr::left_join(
    observed_annotation_summary,
    by = "annotation_key"
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::starts_with("n_"),
      ~ dplyr::coalesce(.x, 0L)
    ),
    annotation_status = dplyr::case_when(
      n_annotation_rows == 0L ~
        "No_allele_gene_annotation",
      n_matching_consequence_rows == 0L ~
        "Alternative_consequence_only",
      n_usable_matching_rows == 0L ~
        "Matching_consequence_no_usable_pext",
      TRUE ~ "Matching_consequence_usable_pext"
    )
  )

stopifnot(
  nrow(observed_inventory) == 4394L,
  !anyDuplicated(observed_inventory$annotation_key)
)

observed_coverage <- observed_inventory %>%
  dplyr::group_by(group, expected_consequence) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_allele_gene_matches =
      sum(n_annotation_rows > 0L),
    n_consequence_matches =
      sum(n_matching_consequence_rows > 0L),
    n_usable_consequence_matches =
      sum(n_usable_matching_rows > 0L),
    n_hc_consequence_matches =
      sum(n_matching_consequence_hc_rows > 0L),
    n_usable_hc_matches =
      sum(n_usable_matching_hc_rows > 0L),
    n_multiple_consequence_rows =
      sum(n_matching_consequence_rows > 1L),
    .groups = "drop"
  )

observed_status_counts <- observed_inventory %>%
  dplyr::count(
    group,
    expected_consequence,
    annotation_status,
    name = "n_variants"
  )

cat("\nCHECK 8: OBSERVED CONSEQUENCE-SPECIFIC COVERAGE\n")

print(observed_coverage, n = Inf, width = Inf)

cat("\nObserved annotation status counts:\n")

print(observed_status_counts, n = Inf, width = Inf)

# ------------------------------------------------------------
# 10. Theoretical stop-SNV annotation coverage
#
# Preserve all 180577 theoretical opportunities.
# ------------------------------------------------------------

opportunity_inventory <- key_inventory %>%
  dplyr::filter(source_theoretical) %>%
  dplyr::mutate(
    annotation_status = dplyr::case_when(
      !any_annotation ~
        "No_allele_gene_annotation",
      !stop_annotation ~
        "Alternative_consequence_only",
      !usable_stop_annotation ~
        "Matching_consequence_no_usable_pext",
      TRUE ~ "Matching_consequence_usable_pext"
    )
  )

stopifnot(
  nrow(opportunity_inventory) == 180577L,
  sum(opportunity_inventory$source_observed) == 2912L
)

opportunity_coverage <- opportunity_inventory %>%
  dplyr::group_by(group, source_observed) %>%
  dplyr::summarise(
    n_opportunities = dplyr::n(),
    n_allele_gene_matches = sum(any_annotation),
    n_stop_matches = sum(stop_annotation),
    n_usable_stop_matches =
      sum(usable_stop_annotation),
    n_multiple_stop_rows = sum(n_stop_rows > 1L),
    stop_annotation_coverage =
      mean(stop_annotation),
    usable_stop_coverage =
      mean(usable_stop_annotation),
    .groups = "drop"
  )

cat("\nCHECK 9: THEORETICAL STOP-SNV COVERAGE\n")

print(opportunity_coverage, n = Inf, width = Inf)

# ------------------------------------------------------------
# 11. Gene-level coverage inventory
#
# Include genes with zero observed primary variants.
# ------------------------------------------------------------

gene_reference <- keys$transcript_reference %>%
  dplyr::transmute(
    gene,
    group = expected_group
  )

gene_observed_coverage <- observed_inventory %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_observed_usable =
      sum(n_usable_matching_rows > 0L),
    .groups = "drop"
  )

gene_opportunity_coverage <- opportunity_inventory %>%
  dplyr::group_by(gene, group) %>%
  dplyr::summarise(
    n_opportunities = dplyr::n(),
    n_opportunities_usable =
      sum(usable_stop_annotation),
    .groups = "drop"
  )

gene_coverage <- gene_reference %>%
  dplyr::left_join(
    gene_observed_coverage,
    by = c("gene", "group")
  ) %>%
  dplyr::left_join(
    gene_opportunity_coverage,
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::starts_with("n_"),
      ~ dplyr::coalesce(.x, 0L)
    ),
    observed_coverage = dplyr::if_else(
      n_observed > 0L,
      n_observed_usable / n_observed,
      NA_real_
    ),
    opportunity_coverage =
      n_opportunities_usable / n_opportunities
  )

stopifnot(
  nrow(gene_coverage) == 360L,
  sum(gene_coverage$n_observed) == 4394L,
  sum(gene_coverage$n_opportunities) == 180577L,
  all(gene_coverage$n_opportunities > 0L)
)

gene_coverage_summary <- gene_coverage %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_observed_variant_bearing_genes =
      sum(n_observed > 0L),
    n_genes_with_usable_observed_pext =
      sum(n_observed_usable > 0L),
    n_genes_with_usable_opportunities =
      sum(n_opportunities_usable > 0L),
    n_genes_complete_opportunity_coverage =
      sum(opportunity_coverage == 1),
    median_opportunity_coverage =
      median(opportunity_coverage),
    minimum_opportunity_coverage =
      min(opportunity_coverage),
    .groups = "drop"
  )

cat("\nCHECK 10: GENE-LEVEL COVERAGE\n")

print(gene_coverage_summary, width = Inf)

cat("\nGenes without usable theoretical pext:\n")

print(
  gene_coverage %>%
    dplyr::filter(n_opportunities_usable == 0L),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 12. Consequence and LOFTEE strata inventory
# ------------------------------------------------------------

strata_inventory <- annotations %>%
  dplyr::group_by(
    most_severe_consequence,
    lof
  ) %>%
  dplyr::summarise(
    n_rows = dplyr::n(),
    n_keys = dplyr::n_distinct(resource_key),
    n_usable_pext = sum(pext_usable),
    .groups = "drop"
  ) %>%
  dplyr::arrange(
    most_severe_consequence,
    lof
  )

cat("\nCHECK 11: CONSEQUENCE AND LOFTEE STRATA\n")

print(strata_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 13. Examples of repeated stop annotations
#
# Show complete mean pext and selected tissue fields
# without combining the annotation rows.
# ------------------------------------------------------------

multiple_stop_keys <- consequence_counts %>%
  dplyr::filter(
    most_severe_consequence == "stop_gained",
    n_annotation_rows > 1L
  ) %>%
  dplyr::pull(resource_key)

example_keys <- utils::head(
  sort(multiple_stop_keys),
  10L
)

multistratum_examples <- annotations %>%
  dplyr::filter(
    resource_key %in% example_keys,
    most_severe_consequence == "stop_gained"
  ) %>%
  dplyr::select(
    expected_gene,
    locus,
    alleles,
    gene_id,
    most_severe_consequence,
    lof,
    lof_flags,
    exp_prop_mean,
    Brain_Cortex,
    Heart_LeftVentricle,
    WholeBlood,
    pext_status
  ) %>%
  dplyr::arrange(
    expected_gene,
    locus,
    alleles,
    lof,
    lof_flags
  )

cat("\nCHECK 12: REPEATED STOP ANNOTATION EXAMPLES\n")

cat(
  "Allele-gene keys with multiple stop annotations:",
  length(multiple_stop_keys),
  "\n"
)

print(
  multistratum_examples,
  n = 60,
  width = Inf
)

# ------------------------------------------------------------
# 14. Validate extraction and preserve inputs
#
# Incomplete annotation coverage is a scientific result
# to investigate, not a failed extraction by itself.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_target_keys = nrow(targets),
  n_resource_rows = stream_qc$n_resource_rows,
  n_matched_annotation_rows = nrow(annotations),
  n_matched_target_keys =
    sum(key_inventory$any_annotation),
  n_unmatched_target_keys =
    sum(!key_inventory$any_annotation),
  n_observed_inventory_rows =
    nrow(observed_inventory),
  n_theoretical_inventory_rows =
    nrow(opportunity_inventory),
  n_gene_coverage_rows = nrow(gene_coverage),
  n_gene_id_disagreements =
    sum(!annotations$gene_id_matches),
  n_gene_symbol_disagreements =
    nrow(symbol_disagreements),
  n_invalid_numeric_rows =
    nrow(numeric_problems),
  n_exact_duplicate_annotation_rows =
    exact_annotation_duplicates,
  n_multiple_stop_annotation_keys =
    length(multiple_stop_keys),
  n_raw_resource_fields_retained =
    sum(resource$header %in% names(annotations)),
  complete_stream_pass = TRUE,
  raw_resource_unchanged =
    identical(
      unname(tools::md5sum(raw_path)),
      EXPECTED_MD5
    ),
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(input_paths)),
      input_md5
    ),
  pext_aggregation_performed = FALSE,
  missing_pext_imputed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$pext_targeted_extraction_complete <-
  validation_summary$n_target_keys == 182059L &
  validation_summary$n_matched_annotation_rows > 0L &
  validation_summary$n_observed_inventory_rows == 4394L &
  validation_summary$n_theoretical_inventory_rows == 180577L &
  validation_summary$n_gene_coverage_rows == 360L &
  validation_summary$n_gene_id_disagreements == 0L &
  validation_summary$n_raw_resource_fields_retained == 58L &
  validation_summary$complete_stream_pass &
  validation_summary$raw_resource_unchanged &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$pext_targeted_extraction_complete
  )
)

cat("\nCHECK 13: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 15. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "10c1_streaming_summary.csv" = stream_qc,
  "10c1_chunk_qc.csv" = chunk_qc,
  "10c1_gene_symbol_disagreements.csv" =
    symbol_disagreements,
  "10c1_pext_numeric_qc.csv" = numeric_qc,
  "10c1_annotation_multiplicity.csv" =
    multiplicity_qc,
  "10c1_key_coverage.csv" = key_coverage,
  "10c1_observed_coverage.csv" = observed_coverage,
  "10c1_observed_status_counts.csv" =
    observed_status_counts,
  "10c1_opportunity_coverage.csv" =
    opportunity_coverage,
  "10c1_gene_coverage.csv" = gene_coverage,
  "10c1_gene_coverage_summary.csv" =
    gene_coverage_summary,
  "10c1_consequence_loftee_strata.csv" =
    strata_inventory,
  "10c1_multistratum_examples.csv" =
    multistratum_examples,
  "10c1_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 16. Save targeted annotation cache
#
# All original annotation strata and tissue fields retained.
# No duplicate resolution or pext aggregation.
# ------------------------------------------------------------

result <- list(
  resource_path = raw_path,
  resource_md5 = EXPECTED_MD5,
  resource_header = resource$header,
  tissue_columns = resource$header[9:58],
  input_provenance = tibble::tibble(
    path = input_paths,
    md5 = input_md5
  ),
  annotations = annotations,
  stream_qc = stream_qc,
  chunk_qc = chunk_qc,
  symbol_disagreements = symbol_disagreements,
  numeric_qc = numeric_qc,
  numeric_problems = numeric_problems,
  multiplicity_qc = multiplicity_qc,
  allele_gene_counts = allele_gene_counts,
  consequence_counts = consequence_counts,
  full_stratum_counts = full_stratum_counts,
  key_inventory = key_inventory,
  key_coverage = key_coverage,
  observed_inventory = observed_inventory,
  observed_coverage = observed_coverage,
  observed_status_counts = observed_status_counts,
  opportunity_inventory = opportunity_inventory,
  opportunity_coverage = opportunity_coverage,
  gene_coverage = gene_coverage,
  gene_coverage_summary = gene_coverage_summary,
  strata_inventory = strata_inventory,
  multistratum_examples = multistratum_examples,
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
cat("TARGETED PEXT EXTRACTION COMPLETE\n")
cat("============================================\n")

cat(
  "\nResource rows streamed:",
  format(stream_qc$n_resource_rows, scientific = FALSE),
  "\n"
)

cat("Target keys: 182059\n")
cat("Matched annotation rows:", nrow(annotations), "\n")

cat(
  "Matched target keys:",
  sum(key_inventory$any_annotation),
  "\n"
)

cat(
  "Unmatched target keys:",
  sum(!key_inventory$any_annotation),
  "\n"
)

cat("Observed inventory: 4394\n")
cat("Theoretical inventory: 180577\n")
cat("Gene coverage inventory: 360\n")
cat("Resource fields retained: 58/58\n")
cat("PEXT aggregation performed: FALSE\n")
cat("Missing pext imputed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUT_PATH, "\n")
