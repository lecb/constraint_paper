
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06mb: REVALIDATE COMPLETED EXTRACTION CHECKPOINTS
#
# Reparse saved raw candidate records using parser v2.
# Compare all extraction-level annotations against
# the original completed checkpoints.
#
# Preserve original checkpoints and their provenance.
# No remote requests.
# No modification of original variant data.
# ============================================================

suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(IRanges)
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")

QC_DIR <- file.path(BASE_DIR, "qc")

CHECKPOINT_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_full_population",
  "checkpoints"
)

V1_PATH <-
  "scripts/core/06e_parse_archived_vep.R"

V2_PATH <-
  "scripts/core/06e_v2_parse_archived_vep.R"

EXTRACTION_FILE <-
  "scripts/core/06g_extract_archived_three_gene_pilot.R"

VALIDATION_FILE <-
  "scripts/core/06l_validate_optimised_pilot_retrieval.R"

V2_VALIDATION_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_vep_parser_v2_validation.rds"
)

stopifnot(
  
  dir.exists(CHECKPOINT_DIR),
  
  file.exists(V1_PATH),
  
  file.exists(V2_PATH),
  
  file.exists(EXTRACTION_FILE),
  
  file.exists(VALIDATION_FILE),
  
  file.exists(V2_VALIDATION_CACHE)
)

# ------------------------------------------------------------
# 2. Load validated resources
# ------------------------------------------------------------

v2_validation <- readRDS(
  V2_VALIDATION_CACHE
)

optimised_pilot <- readRDS(
  
  file.path(
    CACHE_DIR,
    "06_archived_optimised_pilot.rds"
  )
)

interval_cache <- readRDS(
  
  file.path(
    CACHE_DIR,
    "06_archived_extraction_intervals.rds"
  )
)

v1_md5 <- unname(
  tools::md5sum(V1_PATH)
)

v2_md5 <- unname(
  tools::md5sum(V2_PATH)
)

extraction_md5 <- unname(
  tools::md5sum(EXTRACTION_FILE)
)

validation_md5 <- unname(
  tools::md5sum(VALIDATION_FILE)
)

fields <- v2_validation$vep_fields

expected_columns <- names(
  optimised_pilot$variants
)

stopifnot(
  
  isTRUE(
    
    v2_validation$validation_summary$
      parser_v2_validated
  ),
  
  identical(
    
    v1_md5,
    
    v2_validation$original_parser_md5
  ),
  
  identical(
    
    v2_md5,
    
    v2_validation$revised_parser_md5
  ),
  
  identical(
    
    extraction_md5,
    
    optimised_pilot$extraction_md5
  ),
  
  length(fields) == 46L,
  
  length(expected_columns) == 63L
)

cat("\nCHECK 1: PARSER PROVENANCE\n")

cat("Original parser MD5:", v1_md5, "\n")

cat("Revised parser MD5:", v2_md5, "\n")

# ------------------------------------------------------------
# 3. Load revised parser and validated extraction helpers
# ------------------------------------------------------------

helper_env <- new.env(
  parent = globalenv()
)

sys.source(
  
  V2_PATH,
  
  envir = helper_env
)

load_helpers <- function(
    path,
    required,
    envir
) {
  
  loaded <- character()
  
  for (expr in parse(file = path)) {
    
    if (
      
      is.call(expr) &&
      
      length(expr) == 3L &&
      
      identical(
        expr[[1]],
        as.name("<-")
      ) &&
      
      is.symbol(expr[[2]]) &&
      
      as.character(expr[[2]]) %in%
      required &&
      
      is.call(expr[[3]]) &&
      
      identical(
        expr[[3]][[1]],
        as.name("function")
      )
      
    ) {
      
      eval(
        expr,
        envir = envir
      )
      
      loaded <- c(
        
        loaded,
        
        as.character(expr[[2]])
      )
    }
  }
  
  stopifnot(
    
    setequal(
      loaded,
      required
    ),
    
    !anyDuplicated(loaded)
  )
  
  loaded
}

loaded_extraction_helpers <- load_helpers(
  
  path = EXTRACTION_FILE,
  
  required = c(
    
    "strip_version",
    
    "save_checkpoint",
    
    "make_vcf_url",
    
    "get_source_metadata",
    
    "get_index",
    
    "get_vep_fields",
    
    "has_consequence",
    
    "parse_chunk"
  ),
  
  envir = helper_env
)

loaded_validation_helpers <- load_helpers(
  
  path = VALIDATION_FILE,
  
  required =
    "validate_checkpoint_batch_qc",
  
  envir = helper_env
)

helper_env$EXPECTED_VEP_FIELDS <-
  fields

helper_env$PLOF_CSQS <- c(
  
  "stop_gained",
  
  "frameshift_variant",
  
  "splice_acceptor_variant",
  
  "splice_donor_variant"
)

stopifnot(
  
  identical(
    helper_env$PARSER_VERSION,
    "2.0"
  )
)

cat("\nCHECK 2: REVISED PARSER AND HELPERS\n")

print(loaded_extraction_helpers)

print(loaded_validation_helpers)

# ------------------------------------------------------------
# 4. Inventory existing completed checkpoints
# ------------------------------------------------------------

checkpoint_paths <- sort(
  
  list.files(
    
    CHECKPOINT_DIR,
    
    pattern = "\\.rds$",
    
    full.names = TRUE
  )
)

stopifnot(
  
  length(checkpoint_paths) == 6L
)

cat("\nCHECK 3: EXISTING CHECKPOINTS\n")

print(
  
  basename(checkpoint_paths)
)

# Preserve original checksums so that we can
# demonstrate that no checkpoint was modified.

original_checkpoint_md5 <- unname(
  
  tools::md5sum(checkpoint_paths)
)

stopifnot(
  
  !anyNA(original_checkpoint_md5)
)

# ------------------------------------------------------------
# 5. Revalidate one completed checkpoint
# ------------------------------------------------------------

revalidate_checkpoint <- function(path) {
  
  checkpoint <- readRDS(path)
  
  manifest <- checkpoint$manifest
  
  target <- manifest$target
  
  gene_symbol <- manifest$gene
  
  original <- checkpoint$variants
  
  raw <- checkpoint$raw_candidate_records
  
  stopifnot(
    
    isTRUE(checkpoint$complete),
    
    nrow(target) == 1L,
    
    identical(
      
      target$gene[[1]],
      
      gene_symbol
    ),
    
    identical(
      
      manifest$parser_md5,
      
      v1_md5
    ),
    
    identical(
      
      manifest$extraction_md5,
      
      extraction_md5
    ),
    
    identical(
      
      manifest$validation_md5,
      
      validation_md5
    ),
    
    identical(
      
      manifest$interval_cache_md5,
      
      unname(
        
        tools::md5sum(
          
          file.path(
            
            CACHE_DIR,
            
            "06_archived_extraction_intervals.rds"
          )
        )
      )
    ),
    
    identical(
      
      names(original),
      
      expected_columns
    ),
    
    length(raw) == nrow(original),
    
    !anyDuplicated(raw),
    
    !anyDuplicated(original$variant_id)
  )
  
  # ----------------------------------------------------------
  # Validate original interval bookkeeping.
  # Do not repair or overwrite any existing checkpoint.
  # ----------------------------------------------------------
  
  checked <-
    helper_env$validate_checkpoint_batch_qc(
      
      checkpoint = checkpoint,
      
      gene_symbol = gene_symbol
    )
  
  stopifnot(
    
    !checked$repaired,
    
    checked$n_intervals ==
      nrow(manifest$intervals)
  )
  
  expected_intervals <- interval_cache$intervals %>%
    
    dplyr::filter(
      
      gene == gene_symbol
    ) %>%
    
    dplyr::arrange(
      interval_start
    )
  
  stopifnot(
    
    identical(
      
      expected_intervals,
      
      manifest$intervals
    )
  )
  
  cat(
    
    "\n[REVALIDATE]",
    
    gene_symbol,
    
    "| original candidates:",
    
    nrow(original),
    
    "\n"
  )
  
  # ----------------------------------------------------------
  # Reparse original raw candidate records.
  #
  # Use the complete observed POS range so that
  # boundary-spanning deletions remain included.
  #
  # No biological eligibility restriction is applied.
  # ----------------------------------------------------------
  
  if (length(raw) == 0L) {
    
    revised <- original
    
    revised_raw <- character()
    
  } else {
    
    parts <- strsplit(
      
      raw,
      
      "\t",
      
      fixed = TRUE
    )
    
    stopifnot(
      
      all(lengths(parts) >= 8L)
    )
    
    positions <- vapply(
      
      parts,
      
      function(x) as.integer(x[2]),
      
      integer(1),
      
      USE.NAMES = FALSE
    )
    
    stopifnot(
      
      all(!is.na(positions)),
      
      all(positions > 0L)
    )
    
    parsed <- helper_env$parse_chunk(
      
      records = raw,
      
      target = target,
      
      vep_fields = fields,
      
      chunk_start = min(positions),
      
      chunk_end = max(positions)
    )
    
    stopifnot(
      
      parsed$qc$n_boundary_overlap_records ==
        0L,
      
      parsed$qc$n_owned_records ==
        length(raw)
    )
    
    revised <- parsed$variants
    
    revised_raw <- parsed$raw_candidate_records
  }
  
  stopifnot(
    
    identical(
      
      names(revised),
      
      expected_columns
    ),
    
    !anyDuplicated(revised$variant_id),
    
    !anyDuplicated(revised_raw)
  )
  
  # ----------------------------------------------------------
  # Compare individual variant identities.
  # ----------------------------------------------------------
  
  missing_ids <- setdiff(
    
    original$variant_id,
    
    revised$variant_id
  )
  
  unexpected_ids <- setdiff(
    
    revised$variant_id,
    
    original$variant_id
  )
  
  stopifnot(
    
    length(missing_ids) == 0L,
    
    length(unexpected_ids) == 0L,
    
    nrow(original) == nrow(revised),
    
    setequal(raw, revised_raw)
  )
  
  # ----------------------------------------------------------
  # Compare all 63 extraction-level fields exactly.
  # ----------------------------------------------------------
  
  original_sorted <- original %>%
    
    dplyr::arrange(
      variant_id
    )
  
  revised_sorted <- revised %>%
    
    dplyr::arrange(
      variant_id
    )
  
  field_qc <- tibble::tibble(
    
    gene = gene_symbol,
    
    field = expected_columns,
    
    identical_values = vapply(
      
      expected_columns,
      
      function(field) {
        
        identical(
          
          original_sorted[[field]],
          
          revised_sorted[[field]]
        )
      },
      
      logical(1),
      
      USE.NAMES = FALSE
    )
  )
  
  mismatches <- field_qc %>%
    
    dplyr::filter(
      
      !identical_values
    )
  
  if (nrow(mismatches) > 0L) {
    
    print(
      
      mismatches,
      
      n = Inf
    )
    
    stop(
      
      "Parser v2 annotation mismatch for ",
      
      gene_symbol,
      
      call. = FALSE
    )
  }
  
  stopifnot(
    
    nrow(field_qc) == 63L,
    
    all(field_qc$identical_values),
    
    identical(
      
      original_sorted,
      
      revised_sorted
    )
  )
  
  summary <- tibble::tibble(
    
    gene = gene_symbol,
    
    transcript =
      target$transcript[[1]],
    
    group =
      target$group[[1]],
    
    chromosome =
      target$chromosome[[1]],
    
    n_intervals =
      checked$n_intervals,
    
    n_original_candidates =
      nrow(original),
    
    n_reparsed_candidates =
      nrow(revised),
    
    n_missing =
      length(missing_ids),
    
    n_unexpected =
      length(unexpected_ids),
    
    n_annotation_fields =
      nrow(field_qc),
    
    n_annotation_mismatches =
      nrow(mismatches),
    
    raw_candidates_identical =
      setequal(raw, revised_raw),
    
    original_parser_md5 =
      v1_md5,
    
    revalidation_parser_md5 =
      v2_md5,
    
    checkpoint_path =
      path,
    
    checkpoint_md5 =
      unname(tools::md5sum(path)),
    
    exact_candidate_equivalence =
      TRUE
  )
  
  cat(
    
    "  Candidates reproduced:",
    
    nrow(revised),
    
    "| Identical fields:",
    
    sum(field_qc$identical_values),
    
    "/ 63\n"
  )
  
  list(
    
    summary = summary,
    
    field_qc = field_qc
  )
}

# ------------------------------------------------------------
# 6. Revalidate all completed genes
# ------------------------------------------------------------

results <- lapply(
  
  checkpoint_paths,
  
  revalidate_checkpoint
)

checkpoint_qc <- dplyr::bind_rows(
  
  lapply(
    
    results,
    
    function(x) x$summary
  )
)

annotation_qc <- dplyr::bind_rows(
  
  lapply(
    
    results,
    
    function(x) x$field_qc
  )
)

stopifnot(
  
  nrow(checkpoint_qc) == 6L,
  
  !anyDuplicated(checkpoint_qc$gene),
  
  nrow(annotation_qc) == 378L,
  
  all(checkpoint_qc$exact_candidate_equivalence),
  
  all(checkpoint_qc$raw_candidates_identical),
  
  all(annotation_qc$identical_values),
  
  sum(checkpoint_qc$n_missing) == 0L,
  
  sum(checkpoint_qc$n_unexpected) == 0L,
  
  sum(checkpoint_qc$n_annotation_mismatches) ==
    0L
)

cat("\nCHECK 4: CHECKPOINT REVALIDATION\n")

print(
  
  checkpoint_qc %>%
    
    dplyr::select(
      
      gene,
      
      transcript,
      
      n_intervals,
      
      n_original_candidates,
      
      n_reparsed_candidates,
      
      n_missing,
      
      n_unexpected,
      
      n_annotation_fields,
      
      n_annotation_mismatches,
      
      exact_candidate_equivalence
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Verify that original checkpoints remain unchanged
# ------------------------------------------------------------

final_checkpoint_md5 <- unname(
  
  tools::md5sum(checkpoint_paths)
)

checkpoint_integrity <- tibble::tibble(
  
  checkpoint_path =
    checkpoint_paths,
  
  original_md5 =
    original_checkpoint_md5,
  
  final_md5 =
    final_checkpoint_md5,
  
  unchanged =
    
    original_checkpoint_md5 ==
    final_checkpoint_md5
)

stopifnot(
  
  all(checkpoint_integrity$unchanged)
)

cat("\nCHECK 5: ORIGINAL CHECKPOINT INTEGRITY\n")

print(
  
  checkpoint_integrity %>%
    
    dplyr::select(
      
      checkpoint_path,
      
      unchanged
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Final validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  original_parser_md5 =
    v1_md5,
  
  revised_parser_md5 =
    v2_md5,
  
  n_completed_checkpoints =
    length(checkpoint_paths),
  
  n_genes_revalidated =
    nrow(checkpoint_qc),
  
  n_original_candidates =
    sum(checkpoint_qc$n_original_candidates),
  
  n_reparsed_candidates =
    sum(checkpoint_qc$n_reparsed_candidates),
  
  n_missing_candidates =
    sum(checkpoint_qc$n_missing),
  
  n_unexpected_candidates =
    sum(checkpoint_qc$n_unexpected),
  
  n_annotation_field_comparisons =
    nrow(annotation_qc),
  
  n_annotation_field_mismatches =
    
    sum(
      
      !annotation_qc$identical_values
    ),
  
  n_checkpoints_modified =
    
    sum(
      
      !checkpoint_integrity$unchanged
    ),
  
  all_completed_checkpoints_revalidated =
    TRUE,
  
  original_checkpoints_preserved =
    TRUE
)

cat("\nCHECK 6: OVERALL CHECKPOINT REVALIDATION\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Save permanent validation outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_parser_v2_completed_checkpoint_qc.csv" =
    checkpoint_qc,
  
  "06_parser_v2_completed_checkpoint_annotation_qc.csv" =
    annotation_qc,
  
  "06_parser_v2_checkpoint_integrity.csv" =
    checkpoint_integrity,
  
  "06_parser_v2_checkpoint_validation_summary.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(
      
      QC_DIR,
      
      nm
    )
  )
}

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_parser_v2_checkpoint_revalidation.rds"
)

helper_env$save_checkpoint(
  
  list(
    
    original_parser_md5 =
      v1_md5,
    
    revised_parser_md5 =
      v2_md5,
    
    extraction_md5 =
      extraction_md5,
    
    checkpoint_qc =
      checkpoint_qc,
    
    annotation_qc =
      annotation_qc,
    
    checkpoint_integrity =
      checkpoint_integrity,
    
    validation_summary =
      validation_summary
  ),
  
  output_cache
)

stopifnot(
  
  file.exists(output_cache),
  
  all(
    
    file.exists(
      
      file.path(
        
        QC_DIR,
        
        names(outputs)
      )
    )
  ),
  
  identical(
    
    unname(tools::md5sum(checkpoint_paths)),
    
    original_checkpoint_md5
  )
)

cat("\n============================================\n")

cat("PARSER V2 CHECKPOINT REVALIDATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nGenes revalidated:",
  
  nrow(checkpoint_qc),
  
  "\n"
)

cat(
  
  "Candidate records reproduced:",
  
  sum(checkpoint_qc$n_reparsed_candidates),
  
  "\n"
)

cat(
  
  "Annotation field discrepancies:",
  
  sum(!annotation_qc$identical_values),
  
  "\n"
)

cat(
  
  "Original checkpoints modified:",
  
  sum(!checkpoint_integrity$unchanged),
  
  "\n"
)

cat(
  
  "Output cache:",
  
  output_cache,
  
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
