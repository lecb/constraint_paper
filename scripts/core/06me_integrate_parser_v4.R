
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06me: INTEGRATE VALIDATED PARSER V4
#
# 1. Verify parser lineage.
# 2. Reuse checksum-verified historical validation.
# 3. Directly revalidate newly completed checkpoints.
# 4. Preserve original checkpoint files.
# 5. Generate updated production extraction script.
#
# No remote retrieval.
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

PARSER_PATHS <- c(
  
  v1 = "scripts/core/06e_parse_archived_vep.R",
  
  v2 = "scripts/core/06e_v2_parse_archived_vep.R",
  
  v3 = "scripts/core/06e_v3_parse_archived_vep.R",
  
  v4 = "scripts/core/06e_v4_parse_archived_vep.R"
)

EXTRACTION_FILE <-
  "scripts/core/06g_extract_archived_three_gene_pilot.R"

VALIDATION_FILE <-
  "scripts/core/06l_validate_optimised_pilot_retrieval.R"

SOURCE_PATH <-
  "scripts/core/06m_v3_extract_archived_full_population.R"

DESTINATION_PATH <-
  "scripts/core/06m_v4_extract_archived_full_population.R"

V3_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_vep_parser_v3_validation.rds"
)

V4_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_vep_parser_v4_validation.rds"
)

stopifnot(
  
  all(file.exists(PARSER_PATHS)),
  
  all(file.exists(c(
    EXTRACTION_FILE,
    VALIDATION_FILE,
    SOURCE_PATH,
    V3_CACHE,
    V4_CACHE
  ))),
  
  dir.exists(CHECKPOINT_DIR)
)

# ------------------------------------------------------------
# 2. Validate parser lineage
# ------------------------------------------------------------

prior <- readRDS(V3_CACHE)

current <- readRDS(V4_CACHE)

optimised_pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_optimised_pilot.rds"
  )
)

interval_cache_path <- file.path(
  CACHE_DIR,
  "06_archived_extraction_intervals.rds"
)

interval_cache <- readRDS(
  interval_cache_path
)

parser_lineage <- setNames(
  
  unname(
    tools::md5sum(PARSER_PATHS)
  ),
  
  names(PARSER_PATHS)
)

extraction_md5 <- unname(
  tools::md5sum(EXTRACTION_FILE)
)

validation_md5 <- unname(
  tools::md5sum(VALIDATION_FILE)
)

interval_cache_md5 <- unname(
  tools::md5sum(interval_cache_path)
)

active_parser_md5 <-
  parser_lineage[["v4"]]

stopifnot(
  
  identical(
    parser_lineage,
    current$parser_lineage
  ),
  
  identical(
    parser_lineage[c("v1", "v2", "v3")],
    prior$parser_lineage
  ),
  
  isTRUE(
    prior$validation_summary$
      parser_v3_validated
  ),
  
  isTRUE(
    prior$validation_summary$
      all_completed_checkpoints_revalidated
  ),
  
  isTRUE(
    current$validation_summary$
      parser_v4_validated
  ),
  
  isTRUE(
    current$validation_summary$
      original_algorithm_unchanged
  ),
  
  isTRUE(
    current$validation_summary$
      unknown_token_rejected
  ),
  
  current$validation_summary$
    n_roundtrip_failures == 0L,
  
  identical(
    extraction_md5,
    prior$extraction_md5
  ),
  
  identical(
    prior$vep_fields,
    current$vep_fields
  )
)

cat("\nCHECK 1: VERIFIED PARSER LINEAGE\n")

print(parser_lineage)

# ------------------------------------------------------------
# 3. Load parser environments independently
# ------------------------------------------------------------

v3 <- new.env(parent = globalenv())

v4 <- new.env(parent = globalenv())

sys.source(
  PARSER_PATHS[["v3"]],
  envir = v3
)

sys.source(
  PARSER_PATHS[["v4"]],
  envir = v4
)

stopifnot(
  
  identical(
    v3$PARSER_VERSION,
    "3.0"
  ),
  
  identical(
    v4$PARSER_VERSION,
    "4.0"
  ),
  
  all(
    v3$KNOWN_LOF_FILTERS %in%
      v4$KNOWN_LOF_FILTERS
  ),
  
  all(
    v3$KNOWN_LOF_FLAGS %in%
      v4$KNOWN_LOF_FLAGS
  )
)

# Verify all reconstruction functions are unchanged.
# Only the accepted vocabulary may have expanded.

algorithm_functions <- c(
  
  "parse_vep_value",
  
  "parse_vep_value_v1",
  
  "protect_loftee_commas",
  
  "valid_annotation_prefix",
  
  "valid_protected_tokens",
  
  "split_vep_fields",
  
  "is_lof_info_fragment",
  
  "get_info_value",
  
  "has_info_flag",
  
  "numeric_info"
)

algorithm_qc <- tibble::tibble(
  
  function_name = algorithm_functions,
  
  identical_body = vapply(
    
    algorithm_functions,
    
    function(nm) {
      
      identical(
        body(v3[[nm]]),
        body(v4[[nm]])
      ) &&
        
        identical(
          formals(v3[[nm]]),
          formals(v4[[nm]])
        )
    },
    
    logical(1),
    
    USE.NAMES = FALSE
  )
)

stopifnot(
  all(algorithm_qc$identical_body)
)

cat("\nCHECK 2: RECONSTRUCTION ALGORITHM INTEGRITY\n")

print(algorithm_qc, n = Inf)

# ------------------------------------------------------------
# 4. Load validated extraction helpers
# ------------------------------------------------------------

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
      
      eval(expr, envir = envir)
      
      loaded <- c(
        loaded,
        as.character(expr[[2]])
      )
    }
  }
  
  stopifnot(
    
    setequal(loaded, required),
    
    !anyDuplicated(loaded)
  )
}

load_helpers(
  
  EXTRACTION_FILE,
  
  c(
    "strip_version",
    "save_checkpoint",
    "make_vcf_url",
    "get_source_metadata",
    "get_index",
    "get_vep_fields",
    "has_consequence",
    "parse_chunk"
  ),
  
  v4
)

load_helpers(
  
  VALIDATION_FILE,
  
  "validate_checkpoint_batch_qc",
  
  v4
)

fields <- current$vep_fields

EXPECTED_COLUMNS <- names(
  optimised_pilot$variants
)

v4$EXPECTED_VEP_FIELDS <- fields

v4$PLOF_CSQS <- c(
  
  "stop_gained",
  
  "frameshift_variant",
  
  "splice_acceptor_variant",
  
  "splice_donor_variant"
)

stopifnot(
  
  length(fields) == 46L,
  
  length(EXPECTED_COLUMNS) == 63L
)

# ------------------------------------------------------------
# 5. Inventory completed checkpoints
# ------------------------------------------------------------

checkpoint_paths <- sort(
  
  list.files(
    
    CHECKPOINT_DIR,
    
    pattern = "\\.rds$",
    
    full.names = TRUE
  )
)

stopifnot(
  length(checkpoint_paths) == 79L
)

original_md5 <- unname(
  tools::md5sum(checkpoint_paths)
)

stopifnot(
  !anyNA(original_md5)
)

previous_qc <- prior$checkpoint_qc

stopifnot(
  
  nrow(previous_qc) == 50L,
  
  !anyDuplicated(previous_qc$gene),
  
  all(
    previous_qc$exact_candidate_equivalence
  ),
  
  all(
    previous_qc$raw_candidates_identical
  ),
  
  all(
    previous_qc$n_annotation_mismatches == 0L
  ),
  
  all(
    previous_qc$revalidation_parser_md5 ==
      parser_lineage[["v3"]]
  )
)

cat("\nCHECK 3: CHECKPOINT INVENTORY\n")

cat(
  "Current completed checkpoints:",
  length(checkpoint_paths),
  "\n"
)

cat(
  "Previously validated checkpoints:",
  nrow(previous_qc),
  "\n"
)

# ------------------------------------------------------------
# 6. Validate checkpoint structure and provenance
# ------------------------------------------------------------

validate_structure <- function(x) {
  
  m <- x$manifest
  
  target <- m$target
  
  gene_symbol <- m$gene
  
  stopifnot(
    
    isTRUE(x$complete),
    
    nrow(target) == 1L,
    
    identical(
      target$gene[[1]],
      gene_symbol
    ),
    
    m$parser_md5 %in%
      parser_lineage[c("v1", "v2", "v3")],
    
    identical(
      m$extraction_md5,
      extraction_md5
    ),
    
    identical(
      m$validation_md5,
      validation_md5
    ),
    
    identical(
      m$interval_cache_md5,
      interval_cache_md5
    ),
    
    identical(
      names(x$variants),
      EXPECTED_COLUMNS
    ),
    
    length(x$raw_candidate_records) ==
      nrow(x$variants),
    
    !anyDuplicated(x$raw_candidate_records),
    
    !anyDuplicated(x$variants$variant_id)
  )
  
  checked <- v4$validate_checkpoint_batch_qc(
    
    checkpoint = x,
    
    gene_symbol = gene_symbol
  )
  
  stopifnot(
    !checked$repaired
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
      m$intervals
    ),
    
    checked$n_intervals ==
      nrow(expected_intervals)
  )
  
  invisible(TRUE)
}

# ------------------------------------------------------------
# 7. Directly revalidate newly completed checkpoints
# ------------------------------------------------------------

direct_revalidation <- function(x) {
  
  raw <- x$raw_candidate_records
  
  original <- x$variants
  
  target <- x$manifest$target
  
  if (length(raw) == 0L) {
    
    revised <- original
    
    revised_raw <- character()
    
  } else {
    
    positions <- vapply(
      
      strsplit(
        raw,
        "\t",
        fixed = TRUE
      ),
      
      function(p) as.integer(p[2]),
      
      integer(1),
      
      USE.NAMES = FALSE
    )
    
    stopifnot(
      
      !anyNA(positions),
      
      all(positions > 0L)
    )
    
    result <- v4$parse_chunk(
      
      records = raw,
      
      target = target,
      
      vep_fields = fields,
      
      chunk_start = min(positions),
      
      chunk_end = max(positions)
    )
    
    stopifnot(
      
      result$qc$n_owned_records ==
        length(raw),
      
      result$qc$n_boundary_overlap_records ==
        0L
    )
    
    revised <- result$variants
    
    revised_raw <- result$raw_candidate_records
  }
  
  stopifnot(
    
    identical(
      names(revised),
      EXPECTED_COLUMNS
    ),
    
    !anyDuplicated(revised$variant_id),
    
    !anyDuplicated(revised_raw),
    
    nrow(revised) == nrow(original),
    
    setequal(
      original$variant_id,
      revised$variant_id
    ),
    
    setequal(
      raw,
      revised_raw
    )
  )
  
  a <- original %>%
    
    dplyr::arrange(variant_id)
  
  b <- revised %>%
    
    dplyr::arrange(variant_id)
  
  field_qc <- tibble::tibble(
    
    gene = x$manifest$gene,
    
    field = EXPECTED_COLUMNS,
    
    identical_values = vapply(
      
      EXPECTED_COLUMNS,
      
      function(field) {
        
        identical(
          a[[field]],
          b[[field]]
        )
      },
      
      logical(1),
      
      USE.NAMES = FALSE
    ),
    
    comparison_mode =
      "Direct parser v4 regression"
  )
  
  stopifnot(
    
    all(field_qc$identical_values),
    
    identical(a, b)
  )
  
  field_qc
}

# ------------------------------------------------------------
# 8. Revalidate or inherit each checkpoint
#
# Inherited validation requires:
#   - An unchanged checkpoint file checksum
#   - Matching transcript and original parser
#   - Successful direct v3 regression
#   - Identical v3/v4 reconstruction functions
#   - Monotonic expansion of the token vocabulary
#
# Do not silently accept altered historical files.
# ------------------------------------------------------------

validate_one <- function(path) {
  
  x <- readRDS(path)
  
  validate_structure(x)
  
  m <- x$manifest
  
  gene_symbol <- m$gene
  
  target <- m$target
  
  checksum <- unname(
    tools::md5sum(path)
  )
  
  old <- previous_qc[
    
    previous_qc$gene == gene_symbol &
      
      previous_qc$transcript ==
      target$transcript[[1]],
    
    ,
    
    drop = FALSE
  ]
  
  if (nrow(old) > 0L) {
    
    stopifnot(
      
      nrow(old) == 1L,
      
      identical(
        checksum,
        old$checkpoint_md5[[1]]
      ),
      
      identical(
        m$parser_md5,
        old$original_parser_md5[[1]]
      ),
      
      identical(
        
        normalizePath(
          path,
          mustWork = TRUE
        ),
        
        normalizePath(
          old$checkpoint_path[[1]],
          mustWork = TRUE
        )
      ),
      
      old$n_original_candidates ==
        nrow(x$variants),
      
      old$n_reparsed_candidates ==
        nrow(x$variants),
      
      old$n_missing == 0L,
      
      old$n_unexpected == 0L,
      
      old$n_annotation_fields == 63L,
      
      old$n_annotation_mismatches == 0L
    )
    
    field_qc <- prior$annotation_qc %>%
      
      dplyr::filter(
        gene == gene_symbol
      )
    
    stopifnot(
      
      nrow(field_qc) == 63L,
      
      setequal(
        field_qc$field,
        EXPECTED_COLUMNS
      ),
      
      all(field_qc$identical_values)
    )
    
    field_qc$comparison_mode <-
      "Inherited v3 regression"
    
    validation_mode <-
      "Inherited v3 regression"
    
    directly_revalidated <- FALSE
    
    directly_validated_parser <-
      parser_lineage[["v3"]]
    
    cat(
      
      "[INHERITED]",
      
      gene_symbol,
      
      "| candidates:", nrow(x$variants),
      
      "\n"
    )
    
  } else {
    
    field_qc <- direct_revalidation(x)
    
    validation_mode <-
      "Direct parser v4 regression"
    
    directly_revalidated <- TRUE
    
    directly_validated_parser <-
      active_parser_md5
    
    cat(
      
      "[DIRECT V4]",
      
      gene_symbol,
      
      "| candidates:", nrow(x$variants),
      
      "| identical fields: 63 / 63\n"
    )
  }
  
  summary <- tibble::tibble(
    
    gene = gene_symbol,
    
    transcript =
      target$transcript[[1]],
    
    group =
      target$group[[1]],
    
    n_original_candidates =
      nrow(x$variants),
    
    n_reparsed_candidates =
      nrow(x$variants),
    
    n_missing = 0L,
    
    n_unexpected = 0L,
    
    n_annotation_fields = 63L,
    
    n_annotation_mismatches =
      sum(!field_qc$identical_values),
    
    raw_candidates_identical = TRUE,
    
    original_parser_md5 =
      m$parser_md5,
    
    revalidation_parser_md5 =
      active_parser_md5,
    
    directly_validated_parser_md5 =
      directly_validated_parser,
    
    checkpoint_path = path,
    
    checkpoint_md5 = checksum,
    
    validation_mode = validation_mode,
    
    directly_revalidated_with_v4 =
      directly_revalidated,
    
    exact_candidate_equivalence = TRUE
  )
  
  list(
    
    summary = summary,
    
    field_qc = field_qc
  )
}

# ------------------------------------------------------------
# 9. Validate all existing checkpoints
# ------------------------------------------------------------

results <- lapply(
  
  checkpoint_paths,
  
  validate_one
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
  
  nrow(checkpoint_qc) == 79L,
  
  !anyDuplicated(checkpoint_qc$gene),
  
  sum(
    checkpoint_qc$directly_revalidated_with_v4
  ) == 29L,
  
  sum(
    !checkpoint_qc$directly_revalidated_with_v4
  ) == 50L,
  
  nrow(annotation_qc) == 79L * 63L,
  
  all(annotation_qc$identical_values),
  
  all(checkpoint_qc$exact_candidate_equivalence)
)

validation_mode_qc <- checkpoint_qc %>%
  
  dplyr::group_by(
    validation_mode
  ) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_candidates =
      sum(n_original_candidates),
    
    n_annotation_mismatches =
      sum(n_annotation_mismatches),
    
    .groups = "drop"
  )

cat("\nCHECK 4: INCREMENTAL CHECKPOINT VALIDATION\n")

print(
  validation_mode_qc,
  width = Inf
)

# ------------------------------------------------------------
# 10. Verify original checkpoint integrity
# ------------------------------------------------------------

final_md5 <- unname(
  tools::md5sum(checkpoint_paths)
)

checkpoint_integrity <- tibble::tibble(
  
  checkpoint_path =
    checkpoint_paths,
  
  original_md5 =
    original_md5,
  
  final_md5 =
    final_md5,
  
  unchanged =
    original_md5 == final_md5
)

stopifnot(
  
  all(checkpoint_integrity$unchanged)
)

validation_summary <- tibble::tibble(
  
  active_parser_version = "4.0",
  
  active_parser_md5 =
    active_parser_md5,
  
  n_completed_checkpoints =
    nrow(checkpoint_qc),
  
  n_inherited_validations =
    
    sum(
      !checkpoint_qc$directly_revalidated_with_v4
    ),
  
  n_direct_v4_validations =
    
    sum(
      checkpoint_qc$directly_revalidated_with_v4
    ),
  
  n_original_candidates =
    sum(checkpoint_qc$n_original_candidates),
  
  n_directly_reparsed_candidates =
    
    sum(
      
      checkpoint_qc$n_reparsed_candidates[
        checkpoint_qc$directly_revalidated_with_v4
      ]
    ),
  
  n_annotation_field_comparisons =
    nrow(annotation_qc),
  
  n_direct_v4_field_comparisons =
    sum(
      checkpoint_qc$directly_revalidated_with_v4
    ) * 63L,
  
  n_annotation_field_mismatches =
    sum(!annotation_qc$identical_values),
  
  n_checkpoints_modified =
    sum(!checkpoint_integrity$unchanged),
  
  reconstruction_algorithm_unchanged =
    all(algorithm_qc$identical_body),
  
  all_completed_checkpoints_validated =
    TRUE,
  
  original_checkpoints_preserved =
    TRUE
)

cat("\nCHECK 5: CHECKPOINT VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 11. Preserve incremental validation resources
# ------------------------------------------------------------

outputs <- list(
  
  "06_parser_v4_algorithm_integrity.csv" =
    algorithm_qc,
  
  "06_parser_v4_checkpoint_qc.csv" =
    checkpoint_qc,
  
  "06_parser_v4_checkpoint_annotation_qc.csv" =
    annotation_qc,
  
  "06_parser_v4_checkpoint_integrity.csv" =
    checkpoint_integrity,
  
  "06_parser_v4_validation_mode_qc.csv" =
    validation_mode_qc,
  
  "06_parser_v4_checkpoint_validation_summary.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

integration_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_vep_parser_v4_integration.rds"
)

v4$save_checkpoint(
  
  list(
    
    parser_version = "4.0",
    
    parser_lineage = parser_lineage,
    
    original_parser_md5 =
      parser_lineage[["v1"]],
    
    revised_parser_md5 =
      active_parser_md5,
    
    extraction_md5 =
      extraction_md5,
    
    validation_md5 =
      validation_md5,
    
    interval_cache_md5 =
      interval_cache_md5,
    
    vep_fields = fields,
    
    algorithm_qc =
      algorithm_qc,
    
    checkpoint_qc =
      checkpoint_qc,
    
    annotation_qc =
      annotation_qc,
    
    checkpoint_integrity =
      checkpoint_integrity,
    
    validation_mode_qc =
      validation_mode_qc,
    
    validation_summary =
      validation_summary
  ),
  
  integration_cache
)

stopifnot(
  file.exists(integration_cache)
)

# ------------------------------------------------------------
# 12. Generate production extraction script v4
#
# Preserve previous production script.
# Modify parser configuration and lineage checks.
# Retain extraction, filtering and checkpoint logic.
# ------------------------------------------------------------

source_md5 <- unname(
  tools::md5sum(SOURCE_PATH)
)

script <- paste(
  
  readLines(
    SOURCE_PATH,
    warn = FALSE
  ),
  
  collapse = "\n"
)

replace_once <- function(
    text,
    pattern,
    replacement
) {
  
  matches <- gregexpr(
    
    pattern,
    
    text,
    
    perl = TRUE
    
  )[[1]]
  
  if (
    
    length(matches) != 1L ||
    
    matches[1] < 1L
    
  ) {
    
    stop(
      
      "Expected exactly one replacement match.\n",
      
      "Pattern: ", pattern,
      
      call. = FALSE
    )
  }
  
  start <- matches[1]
  
  end <- start +
    attr(matches, "match.length")[1] - 1L
  
  paste0(
    
    substr(
      text,
      1L,
      start - 1L
    ),
    
    replacement,
    
    substr(
      text,
      end + 1L,
      nchar(text)
    )
  )
}

# ------------------------------------------------------------
# 13. Select active parser v4
# ------------------------------------------------------------

script <- replace_once(
  
  script,
  
  paste0(
    
    'PARSER_V3_FILE <-\\s*',
    
    '"scripts/core/06e_v3_parse_archived_vep.R"'
  ),
  
  paste(
    
    'PARSER_V4_FILE <-',
    
    '  "scripts/core/06e_v4_parse_archived_vep.R"',
    
    sep = "\n"
  )
)

script <- gsub(
  
  "PARSER_V3_FILE",
  
  "PARSER_V4_FILE",
  
  script,
  
  fixed = TRUE
)

# ------------------------------------------------------------
# 14. Replace production lineage configuration
# ------------------------------------------------------------

lineage_code <- '
active_parser_md5 <- unname(
  tools::md5sum(PARSER_V4_FILE)
)

parser_v4_validation <- readRDS(

  file.path(

    CACHE_DIR,

    "06_archived_vep_parser_v4_validation.rds"
  )
)

checkpoint_revalidation <- readRDS(

  file.path(

    CACHE_DIR,

    "06_archived_vep_parser_v4_integration.rds"
  )
)

parser_lineage <-
  checkpoint_revalidation$parser_lineage

historical_parser_md5 <- unname(

  parser_lineage[c("v1", "v2", "v3")]
)

parser_paths <- c(

  v1 = "scripts/core/06e_parse_archived_vep.R",

  v2 = "scripts/core/06e_v2_parse_archived_vep.R",

  v3 = "scripts/core/06e_v3_parse_archived_vep.R",

  v4 = PARSER_V4_FILE
)

observed_lineage <- setNames(

  unname(tools::md5sum(parser_paths)),

  names(parser_paths)
)

stopifnot(

  identical(
    helper_env$PARSER_VERSION,
    "4.0"
  ),

  identical(
    observed_lineage,
    parser_lineage
  ),

  identical(
    parser_lineage,
    parser_v4_validation$parser_lineage
  ),

  identical(
    active_parser_md5,
    parser_lineage[["v4"]]
  ),

  identical(
    parser_md5,
    parser_lineage[["v1"]]
  ),

  isTRUE(
    parser_v4_validation$validation_summary$
      parser_v4_validated
  ),

  isTRUE(
    parser_v4_validation$validation_summary$
      original_algorithm_unchanged
  ),

  isTRUE(
    checkpoint_revalidation$validation_summary$
      all_completed_checkpoints_validated
  ),

  isTRUE(
    checkpoint_revalidation$validation_summary$
      original_checkpoints_preserved
  ),

  identical(

    unname(tools::md5sum(EXTRACTION_FILE)),

    checkpoint_revalidation$extraction_md5
  ),

  identical(

    unname(tools::md5sum(VALIDATION_FILE)),

    checkpoint_revalidation$validation_md5
  ),

  parser_v4_validation$validation_summary$
    n_roundtrip_failures == 0L,

  checkpoint_revalidation$validation_summary$
    n_annotation_field_mismatches == 0L,

  checkpoint_revalidation$validation_summary$
    n_checkpoints_modified == 0L,

  nrow(checkpoint_revalidation$checkpoint_qc) == 79L,

  !anyDuplicated(
    checkpoint_revalidation$checkpoint_qc$gene
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      exact_candidate_equivalence
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      raw_candidates_identical
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      original_parser_md5 %in%
      historical_parser_md5
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      revalidation_parser_md5 ==
      active_parser_md5
  )
)

cat("\\nPARSER V4 LINEAGE VALIDATED\\n")

print(parser_lineage)

cat(

  "Historical checkpoints validated:",

  nrow(checkpoint_revalidation$checkpoint_qc),

  "\\n"
)

'

script <- replace_once(
  
  script,
  
  paste0(
    
    '(?s)active_parser_md5 <- unname\\(',
    
    '.*?',
    
    '(?=extraction_md5 <- unname\\()'
  ),
  
  lineage_code
)

# ------------------------------------------------------------
# 15. Update consolidated cache metadata
# ------------------------------------------------------------

script <- replace_once(
  
  script,
  
  'parser_version = "3\\.0",',
  
  'parser_version = "4.0",'
)

script <- replace_once(
  
  script,
  
  paste0(
    
    'parser_v3_validation =\\s*',
    
    'parser_v3_validation\\$validation_summary,'
  ),
  
  paste(
    
    'parser_v4_validation =',
    
    '  parser_v4_validation$validation_summary,',
    
    sep = "\n"
  )
)

# The existing resume validator already accepts
# multiple historical parser checksums.
#
# Update its displayed validation version.

script <- replace_once(
  
  script,
  
  '"\\| validated against: v3"',
  
  '"| validated against: v4"'
)

# ------------------------------------------------------------
# 16. Confirm all historical checkpoint validations
# remain accurately represented in provenance
# ------------------------------------------------------------

script <- replace_once(
  
  script,
  
  'parser_version_used = character\\(\\),',
  
  paste(
    
    'parser_version_used = character(),',
    
    '',
    
    'checkpoint_validation_mode = character(),',
    
    sep = "\n"
  )
)

validation_mode_code <- '
checkpoint_validation_mode = {

  if (

    identical(

      result$manifest$parser_md5,

      active_parser_md5
    )

  ) {

    "Direct extraction with v4"

  } else if (

    result$retrieval_origin ==
      "Independently validated pilot"

  ) {

    "Independent pilot regression"

  } else {

    q <- checkpoint_revalidation$checkpoint_qc

    mode <- q$validation_mode[

      q$gene == gene_symbol &

        q$transcript ==
          target$transcript[[1]]
    ]

    stopifnot(length(mode) == 1L)

    mode
  }
},

'

script <- replace_once(
  
  script,
  
  paste0(
    
    'n_intervals =\\s*',
    
    'as.integer\\(\\s*',
    
    'sum\\(result\\$batch_qc\\$n_intervals\\)',
    
    '\\s*\\),'
  ),
  
  paste0(
    
    validation_mode_code,
    
    'n_intervals = as.integer(',
    
    '\n  sum(result$batch_qc$n_intervals)',
    
    '\n),'
  )
)

# ------------------------------------------------------------
# 17. Verify previous extraction corrections
# ------------------------------------------------------------

matches <- gregexpr(
  
  "n_intervals = length(batches[[j]])",
  
  script,
  
  fixed = TRUE
  
)[[1]]

stopifnot(
  
  length(matches) == 2L,
  
  all(matches > 0L),
  
  !grepl(
    
    "n_intervals = nrow(batch)",
    
    script,
    
    fixed = TRUE
  ),
  
  !grepl(
    
    "PARSER_V3_FILE",
    
    script,
    
    fixed = TRUE
  ),
  
  !grepl(
    
    "parser_v3_validation",
    
    script,
    
    fixed = TRUE
  ),
  
  grepl(
    
    "06e_v4_parse_archived_vep.R",
    
    script,
    
    fixed = TRUE
  ),
  
  grepl(
    
    "06_archived_vep_parser_v4_integration.rds",
    
    script,
    
    fixed = TRUE
  )
)

# ------------------------------------------------------------
# 18. Syntax validation and save
# ------------------------------------------------------------

invisible(
  parse(text = script)
)

if (file.exists(DESTINATION_PATH)) {
  
  existing <- paste(
    
    readLines(
      
      DESTINATION_PATH,
      
      warn = FALSE
    ),
    
    collapse = "\n"
  )
  
  stopifnot(
    identical(existing, script)
  )
  
} else {
  
  writeLines(
    
    script,
    
    DESTINATION_PATH
  )
}

invisible(
  parse(file = DESTINATION_PATH)
)

stopifnot(
  
  identical(
    
    unname(tools::md5sum(SOURCE_PATH)),
    
    source_md5
  ),
  
  identical(
    
    unname(tools::md5sum(checkpoint_paths)),
    
    original_md5
  )
)

cat("\n============================================\n")

cat("PARSER V4 PRODUCTION INTEGRATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nHistorical checkpoints validated:",
  
  nrow(checkpoint_qc),
  
  "\n"
)

cat(
  
  "Inherited v3 validations:",
  
  sum(
    !checkpoint_qc$directly_revalidated_with_v4
  ),
  
  "\n"
)

cat(
  
  "Direct v4 validations:",
  
  sum(
    checkpoint_qc$directly_revalidated_with_v4
  ),
  
  "\n"
)

cat(
  
  "Original checkpoints modified: 0\n"
)

cat(
  
  "Production script syntax: VALID\n"
)

cat(
  
  "Production script:",
  
  DESTINATION_PATH,
  
  "\n"
)

cat(
  
  "Integration cache:",
  
  integration_cache,
  
  "\n"
)

cat(
  
  "Remote retrieval performed: NO\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
