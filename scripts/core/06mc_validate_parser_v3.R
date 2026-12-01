
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06mc: PARSER V3 VALIDATION
#
# Regression testing against:
#   Original pilot candidate records
#   AHDC1 preserved failed batch
#   XPO1 preserved failed batch
#   All completed full-population checkpoints
#
# Validate original checkpoint integrity.
# No remote retrieval.
# No modification of extraction checkpoints.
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

PILOT_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_optimised_pilot"
)

FULL_RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_full_population"
)

CHECKPOINT_DIR <- file.path(
  FULL_RAW_DIR,
  "checkpoints"
)

FAILED_DIR <- file.path(
  FULL_RAW_DIR,
  "failed_batches"
)

V1_PATH <-
  "scripts/core/06e_parse_archived_vep.R"

V2_PATH <-
  "scripts/core/06e_v2_parse_archived_vep.R"

V3_PATH <-
  "scripts/core/06e_v3_parse_archived_vep.R"

EXTRACTION_PATH <-
  "scripts/core/06g_extract_archived_three_gene_pilot.R"

AHDC1_PATH <- file.path(
  FAILED_DIR,
  "AHDC1_ENST00000673934_batch_1.rds"
)

XPO1_PATH <- file.path(
  FAILED_DIR,
  "XPO1_ENST00000401558_batch_3.rds"
)

stopifnot(
  all(file.exists(c(
    V1_PATH,
    V2_PATH,
    V3_PATH,
    EXTRACTION_PATH,
    AHDC1_PATH,
    XPO1_PATH
  ))),
  dir.exists(CHECKPOINT_DIR)
)

# ------------------------------------------------------------
# 2. Load reference caches and parser versions
# ------------------------------------------------------------

validated <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_validated_pilot.rds"
  )
)

optimised_pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_optimised_pilot.rds"
  )
)

v2_validation <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_parser_v2_validation.rds"
  )
)

fields <- validated$vep_fields

EXPECTED_COLUMNS <- names(
  optimised_pilot$variants
)

parser_paths <- c(
  v1 = V1_PATH,
  v2 = V2_PATH,
  v3 = V3_PATH
)

parser_md5 <- setNames(
  unname(tools::md5sum(parser_paths)),
  names(parser_paths)
)

extraction_md5 <- unname(
  tools::md5sum(EXTRACTION_PATH)
)

stopifnot(
  
  identical(
    parser_md5[["v1"]],
    v2_validation$original_parser_md5
  ),
  
  identical(
    parser_md5[["v2"]],
    v2_validation$revised_parser_md5
  ),
  
  identical(
    extraction_md5,
    optimised_pilot$extraction_md5
  ),
  
  isTRUE(
    v2_validation$validation_summary$
      parser_v2_validated
  ),
  
  length(fields) == 46L,
  
  length(EXPECTED_COLUMNS) == 63L
)

v1 <- new.env(parent = globalenv())
v2 <- new.env(parent = globalenv())
v3 <- new.env(parent = globalenv())

sys.source(V1_PATH, envir = v1)
sys.source(V2_PATH, envir = v2)
sys.source(V3_PATH, envir = v3)

stopifnot(
  identical(v3$PARSER_VERSION, "3.0")
)

cat("\nCHECK 1: PARSER PROVENANCE\n")

print(parser_md5)

# ------------------------------------------------------------
# 3. Load previously validated extraction helpers into v3
# ------------------------------------------------------------

required_helpers <- c(
  "strip_version",
  "save_checkpoint",
  "make_vcf_url",
  "get_source_metadata",
  "get_index",
  "get_vep_fields",
  "has_consequence",
  "parse_chunk"
)

loaded <- character()

for (expr in parse(file = EXTRACTION_PATH)) {
  
  if (
    
    is.call(expr) &&
    
    length(expr) == 3L &&
    
    identical(
      expr[[1]],
      as.name("<-")
    ) &&
    
    is.symbol(expr[[2]]) &&
    
    as.character(expr[[2]]) %in%
    required_helpers &&
    
    is.call(expr[[3]]) &&
    
    identical(
      expr[[3]][[1]],
      as.name("function")
    )
    
  ) {
    
    eval(expr, envir = v3)
    
    loaded <- c(
      loaded,
      as.character(expr[[2]])
    )
  }
}

stopifnot(
  setequal(loaded, required_helpers),
  !anyDuplicated(loaded)
)

v3$EXPECTED_VEP_FIELDS <- fields

v3$PLOF_CSQS <- c(
  "stop_gained",
  "frameshift_variant",
  "splice_acceptor_variant",
  "splice_donor_variant"
)

# ------------------------------------------------------------
# 4. Raw record helper
# ------------------------------------------------------------

get_record <- function(raw) {
  
  p <- strsplit(
    raw,
    "\t",
    fixed = TRUE
  )[[1]]
  
  stopifnot(length(p) >= 8L)
  
  list(
    
    variant_id = paste(
      sub("^chr", "", p[1]),
      p[2],
      p[4],
      p[5],
      sep = ":"
    ),
    
    pos = as.integer(p[2]),
    
    value = v1$get_info_value(
      p[8],
      "vep"
    )
  )
}

# ------------------------------------------------------------
# 5. Compare v3 with v2 for a raw record collection
#
# Previously valid records must remain identical.
# Previously invalid records must contain an explicitly
# reconstructed new flag continuation.
# ------------------------------------------------------------

validate_raw_collection <- function(
    raw,
    collection,
    allow_new_flags = FALSE
) {
  
  summary_parts <- vector(
    "list",
    length(raw)
  )
  
  repaired_parts <- vector(
    "list",
    length(raw)
  )
  
  cat(
    "\n[VALIDATE]", collection,
    "| records:", length(raw),
    "\n"
  )
  
  for (i in seq_along(raw)) {
    
    record <- get_record(raw[i])
    
    a <- tryCatch(
      v2$parse_vep_value(
        record$value,
        fields,
        record$variant_id
      ),
      error = function(e) e
    )
    
    b <- v3$parse_vep_value(
      record$value,
      fields,
      record$variant_id
    )
    
    stopifnot(
      isTRUE(b$roundtrip_ok),
      ncol(b$annotations) == 46L
    )
    
    v2_failed <- inherits(a, "error")
    
    if (!v2_failed) {
      
      stopifnot(
        
        identical(
          a$annotations,
          b$annotations
        ),
        
        identical(
          a$n_annotations,
          b$n_annotations
        ),
        
        identical(
          a$n_continuations,
          b$n_continuations
        ),
        
        identical(
          a$continuation_keys,
          b$continuation_keys
        ),
        
        b$n_filter_repairs ==
          a$n_filter_repairs,
        
        b$n_flag_repairs == 0L
      )
      
    } else {
      
      stopifnot(
        allow_new_flags,
        b$n_flag_repairs > 0L
      )
    }
    
    summary_parts[[i]] <- tibble::tibble(
      
      collection = collection,
      
      variant_id = record$variant_id,
      
      n_annotations = b$n_annotations,
      
      n_info_continuations =
        b$n_continuations,
      
      n_filter_repairs =
        b$n_filter_repairs,
      
      n_flag_repairs =
        b$n_flag_repairs,
      
      v2_failed = v2_failed,
      
      roundtrip_ok =
        b$roundtrip_ok
    )
    
    if (b$n_loftee_repairs > 0L) {
      
      repaired_parts[[i]] <-
        
        tibble::as_tibble(
          b$annotations,
          .name_repair = "minimal"
        ) %>%
        
        dplyr::filter(
          grepl(
            ",",
            LoF_filter,
            fixed = TRUE
          ) |
            grepl(
              ",",
              LoF_flags,
              fixed = TRUE
            )
        ) %>%
        
        dplyr::mutate(
          collection = collection,
          variant_id = record$variant_id,
          .before = 1
        )
    }
  }
  
  qc <- dplyr::bind_rows(
    summary_parts
  )
  
  repairs <- dplyr::bind_rows(
    repaired_parts
  )
  
  list(
    qc = qc,
    repairs = repairs
  )
}

# ------------------------------------------------------------
# 6. Validate the original three-gene pilot
# ------------------------------------------------------------

pilot_genes <- c(
  "CHD4",
  "KMT2C",
  "HDAC4"
)

pilot_parts <- lapply(
  pilot_genes,
  function(g) {
    
    checkpoint <- readRDS(
      file.path(
        PILOT_DIR,
        paste0(g, "_optimised_pilot.rds")
      )
    )
    
    validate_raw_collection(
      raw = checkpoint$raw_candidate_records,
      collection = g,
      allow_new_flags = FALSE
    )
  }
)

pilot_qc <- dplyr::bind_rows(
  lapply(pilot_parts, function(x) x$qc)
)

stopifnot(
  nrow(pilot_qc) == 5106L,
  all(pilot_qc$roundtrip_ok),
  !any(pilot_qc$v2_failed),
  sum(pilot_qc$n_filter_repairs) == 0L,
  sum(pilot_qc$n_flag_repairs) == 0L
)

cat("\nCHECK 2: PILOT REGRESSION\n")

print(
  
  pilot_qc %>%
    
    dplyr::group_by(collection) %>%
    
    dplyr::summarise(
      
      n_records = dplyr::n(),
      
      n_annotations =
        sum(n_annotations),
      
      n_filter_repairs =
        sum(n_filter_repairs),
      
      n_flag_repairs =
        sum(n_flag_repairs),
      
      all_roundtrips =
        all(roundtrip_ok),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Revalidate complete AHDC1 batch
# ------------------------------------------------------------

ahdc1 <- readRDS(AHDC1_PATH)

ahdc1_result <- validate_raw_collection(
  raw = ahdc1$raw_records,
  collection = "AHDC1_failed_batch",
  allow_new_flags = FALSE
)

stopifnot(
  
  nrow(ahdc1_result$qc) == 6198L,
  
  sum(ahdc1_result$qc$n_filter_repairs) == 3L,
  
  sum(ahdc1_result$qc$n_flag_repairs) == 0L,
  
  !any(ahdc1_result$qc$v2_failed),
  
  all(ahdc1_result$qc$roundtrip_ok)
)

cat("\nCHECK 3: AHDC1 REGRESSION\n")

cat(
  "All 6198 records reproduced.",
  "\n"
)

# ------------------------------------------------------------
# 8. Validate complete XPO1 batch
# ------------------------------------------------------------

xpo1 <- readRDS(XPO1_PATH)

xpo1_result <- validate_raw_collection(
  raw = xpo1$raw_records,
  collection = "XPO1_failed_batch",
  allow_new_flags = TRUE
)

stopifnot(
  
  nrow(xpo1_result$qc) == 1723L,
  
  sum(xpo1_result$qc$n_filter_repairs) == 1L,
  
  sum(xpo1_result$qc$n_flag_repairs) == 2L,
  
  sum(xpo1_result$qc$v2_failed) == 2L,
  
  all(xpo1_result$qc$roundtrip_ok)
)

flag_repairs <- xpo1_result$repairs %>%
  
  dplyr::filter(
    LoF_flags == "NON_CAN_SPLICE,NAGNAG_SITE"
  )

stopifnot(
  
  nrow(flag_repairs) == 2L,
  
  setequal(
    flag_repairs$variant_id,
    c(
      "2:61526506:C:A",
      "2:61526507:T:C"
    )
  ),
  
  all(flag_repairs$LoF == "LC"),
  
  all(flag_repairs$LoF_filter == "5UTR_SPLICE"),
  
  all(
    flag_repairs$LoF_info ==
      "INTRON_SIZE:11686"
  )
)

cat("\nCHECK 4: XPO1 RECONSTRUCTED ANNOTATIONS\n")

print(
  
  xpo1_result$repairs %>%
    
    dplyr::select(
      variant_id,
      Feature,
      HGVSc,
      LoF,
      LoF_filter,
      LoF_flags,
      LoF_info
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Synthetic parser regression tests
#
# Test simultaneous filter and flag continuations.
# Reject unknown tokens and incomplete annotations.
# ------------------------------------------------------------

test_raw <- xpo1$raw_records[
  
  match(
    "2:61526506:C:A",
    xpo1_result$qc$variant_id
  )
]

test_record <- get_record(test_raw)

parsed <- v3$parse_vep_value(
  test_record$value,
  fields,
  test_record$variant_id
)

template <- parsed$annotations[
  
  parsed$annotations[, "Feature"] ==
    "ENST00000677803" &
    
    parsed$annotations[, "LoF_flags"] ==
    "NON_CAN_SPLICE,NAGNAG_SITE",
  
  ,
  
  drop = FALSE
]

stopifnot(nrow(template) == 1L)

# Synthetic annotation containing commas within
# all three terminal LOFTEE fields.

template[1, "LoF_filter"] <-
  "GC_TO_GT_DONOR,5UTR_SPLICE"

template[1, "LoF_flags"] <-
  "NON_CAN_SPLICE,NAGNAG_SITE"

template[1, "LoF_info"] <-
  "INTRON_SIZE:11686,BP_DIST:100"

synthetic <- paste(
  template[1, ],
  collapse = "|"
)

synthetic_result <- v3$parse_vep_value(
  synthetic,
  fields,
  "synthetic_all_three_fields"
)

stopifnot(
  
  nrow(synthetic_result$annotations) == 1L,
  
  identical(
    unname(synthetic_result$annotations[1, ]),
    unname(template[1, ])
  ),
  
  synthetic_result$n_filter_repairs == 1L,
  
  synthetic_result$n_flag_repairs == 1L,
  
  synthetic_result$n_continuations == 1L,
  
  isTRUE(synthetic_result$roundtrip_ok)
)

# Synthetic multiple continuations in one field.

template[1, "LoF_flags"] <-
  "NON_CAN_SPLICE,NAGNAG_SITE,NON_CAN_SPLICE"

synthetic_multiple <- paste(
  template[1, ],
  collapse = "|"
)

multiple_result <- v3$parse_vep_value(
  synthetic_multiple,
  fields,
  "synthetic_multiple_flags"
)

stopifnot(
  multiple_result$n_flag_repairs == 2L,
  identical(
    unname(multiple_result$annotations[1, ]),
    unname(template[1, ])
  ),
  isTRUE(multiple_result$roundtrip_ok)
)

# Negative tests.

unknown_flag <- sub(
  ",NAGNAG_SITE|",
  ",UNKNOWN_FLAG|",
  synthetic,
  fixed = TRUE
)

unknown_filter <- sub(
  ",5UTR_SPLICE|",
  ",UNKNOWN_FILTER|",
  synthetic,
  fixed = TRUE
)

incomplete <- sub(
  ",NAGNAG_SITE\\|.*$",
  "",
  synthetic
)

negative_tests <- c(
  unknown_flag = unknown_flag,
  unknown_filter = unknown_filter,
  incomplete_annotation = incomplete
)

negative_qc <- tibble::tibble(
  
  test = names(negative_tests),
  
  correctly_rejected = vapply(
    
    negative_tests,
    
    function(value) {
      
      inherits(
        
        tryCatch(
          v3$parse_vep_value(
            value,
            fields,
            "negative_test"
          ),
          error = function(e) e
        ),
        
        "error"
      )
    },
    
    logical(1),
    
    USE.NAMES = FALSE
  )
)

stopifnot(
  all(negative_qc$correctly_rejected)
)

cat("\nCHECK 5: SYNTHETIC REGRESSION TESTS\n")

cat(
  "Combined filter, flag and info continuations: PASS\n"
)

cat(
  "Multiple flag continuations: PASS\n"
)

print(negative_qc)

# ------------------------------------------------------------
# 10. Discover all completed full-population checkpoints
# ------------------------------------------------------------

checkpoint_paths <- sort(
  list.files(
    CHECKPOINT_DIR,
    pattern = "\\.rds$",
    full.names = TRUE
  )
)

stopifnot(
  length(checkpoint_paths) == 50L
)

original_checkpoint_md5 <- unname(
  tools::md5sum(checkpoint_paths)
)

stopifnot(
  !anyNA(original_checkpoint_md5)
)

cat("\nCHECK 6: COMPLETED CHECKPOINT INVENTORY\n")

cat(
  "Completed checkpoints:",
  length(checkpoint_paths),
  "\n"
)

# ------------------------------------------------------------
# 11. Revalidate one complete candidate checkpoint
#
# Compare all 63 extraction-level fields.
# Retain original checkpoint provenance.
# ------------------------------------------------------------

revalidate_checkpoint <- function(path) {
  
  checkpoint <- readRDS(path)
  
  manifest <- checkpoint$manifest
  
  target <- manifest$target
  
  original <- checkpoint$variants
  
  raw <- checkpoint$raw_candidate_records
  
  gene_symbol <- manifest$gene
  
  stopifnot(
    
    isTRUE(checkpoint$complete),
    
    nrow(target) == 1L,
    
    manifest$parser_md5 %in%
      parser_md5[c("v1", "v2")],
    
    identical(
      manifest$extraction_md5,
      extraction_md5
    ),
    
    identical(
      names(original),
      EXPECTED_COLUMNS
    ),
    
    length(raw) == nrow(original),
    
    !anyDuplicated(raw),
    
    !anyDuplicated(original$variant_id),
    
    "n_intervals" %in%
      names(checkpoint$batch_qc),
    
    sum(checkpoint$batch_qc$n_intervals) ==
      nrow(manifest$intervals)
  )
  
  cat(
    
    "\n[CHECKPOINT]", gene_symbol,
    
    "| candidates:", nrow(original),
    
    "\n"
  )
  
  if (length(raw) == 0L) {
    
    revised <- original
    
    revised_raw <- character()
    
  } else {
    
    positions <- vapply(
      
      strsplit(raw, "\t", fixed = TRUE),
      
      function(p) as.integer(p[2]),
      
      integer(1),
      
      USE.NAMES = FALSE
    )
    
    stopifnot(
      all(!is.na(positions)),
      all(positions > 0L)
    )
    
    result <- v3$parse_chunk(
      
      records = raw,
      
      target = target,
      
      vep_fields = fields,
      
      chunk_start = min(positions),
      
      chunk_end = max(positions)
    )
    
    stopifnot(
      
      result$qc$n_boundary_overlap_records ==
        0L,
      
      result$qc$n_owned_records ==
        length(raw)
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
    
    setequal(
      original$variant_id,
      revised$variant_id
    ),
    
    setequal(raw, revised_raw),
    
    nrow(original) == nrow(revised)
  )
  
  original_sorted <- original %>%
    dplyr::arrange(variant_id)
  
  revised_sorted <- revised %>%
    dplyr::arrange(variant_id)
  
  field_qc <- tibble::tibble(
    
    gene = gene_symbol,
    
    field = EXPECTED_COLUMNS,
    
    identical_values = vapply(
      
      EXPECTED_COLUMNS,
      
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
  
  if (!all(field_qc$identical_values)) {
    
    print(
      field_qc %>%
        dplyr::filter(!identical_values),
      n = Inf
    )
    
    stop(
      "Annotation discrepancies for ",
      gene_symbol
    )
  }
  
  stopifnot(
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
    
    n_original_candidates =
      nrow(original),
    
    n_reparsed_candidates =
      nrow(revised),
    
    n_missing =
      length(setdiff(
        original$variant_id,
        revised$variant_id
      )),
    
    n_unexpected =
      length(setdiff(
        revised$variant_id,
        original$variant_id
      )),
    
    n_annotation_fields =
      nrow(field_qc),
    
    n_annotation_mismatches =
      sum(!field_qc$identical_values),
    
    raw_candidates_identical =
      setequal(raw, revised_raw),
    
    original_parser_md5 =
      manifest$parser_md5,
    
    revalidation_parser_md5 =
      parser_md5[["v3"]],
    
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
    "| Identical fields: 63 / 63\n"
  )
  
  list(
    summary = summary,
    field_qc = field_qc
  )
}

# ------------------------------------------------------------
# 12. Revalidate all existing gene checkpoints
# ------------------------------------------------------------

checkpoint_results <- lapply(
  checkpoint_paths,
  revalidate_checkpoint
)

checkpoint_qc <- dplyr::bind_rows(
  lapply(
    checkpoint_results,
    function(x) x$summary
  )
)

annotation_qc <- dplyr::bind_rows(
  lapply(
    checkpoint_results,
    function(x) x$field_qc
  )
)

stopifnot(
  
  nrow(checkpoint_qc) ==
    length(checkpoint_paths),
  
  !anyDuplicated(checkpoint_qc$gene),
  
  all(checkpoint_qc$exact_candidate_equivalence),
  
  all(checkpoint_qc$raw_candidates_identical),
  
  all(annotation_qc$identical_values),
  
  nrow(annotation_qc) ==
    length(checkpoint_paths) * 63L,
  
  sum(checkpoint_qc$n_missing) == 0L,
  
  sum(checkpoint_qc$n_unexpected) == 0L
)

cat("\nCHECK 7: CHECKPOINT REGRESSION\n")

print(
  
  checkpoint_qc %>%
    
    dplyr::group_by(original_parser_md5) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_original =
        sum(n_original_candidates),
      
      n_reparsed =
        sum(n_reparsed_candidates),
      
      n_mismatches =
        sum(n_annotation_mismatches),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Verify checkpoint integrity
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

# ------------------------------------------------------------
# 14. Overall validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  original_parser_md5 =
    parser_md5[["v1"]],
  
  previous_parser_md5 =
    parser_md5[["v2"]],
  
  revised_parser_md5 =
    parser_md5[["v3"]],
  
  n_pilot_records =
    nrow(pilot_qc),
  
  n_AHDC1_records =
    nrow(ahdc1_result$qc),
  
  n_XPO1_records =
    nrow(xpo1_result$qc),
  
  n_XPO1_filter_repairs =
    sum(xpo1_result$qc$n_filter_repairs),
  
  n_XPO1_flag_repairs =
    sum(xpo1_result$qc$n_flag_repairs),
  
  n_XPO1_v2_failed_records =
    sum(xpo1_result$qc$v2_failed),
  
  n_roundtrip_failures =
    
    sum(!pilot_qc$roundtrip_ok) +
    
    sum(!ahdc1_result$qc$roundtrip_ok) +
    
    sum(!xpo1_result$qc$roundtrip_ok),
  
  n_completed_checkpoints =
    nrow(checkpoint_qc),
  
  n_original_checkpoint_candidates =
    sum(checkpoint_qc$n_original_candidates),
  
  n_reparsed_checkpoint_candidates =
    sum(checkpoint_qc$n_reparsed_candidates),
  
  n_missing_candidates =
    sum(checkpoint_qc$n_missing),
  
  n_unexpected_candidates =
    sum(checkpoint_qc$n_unexpected),
  
  n_annotation_field_comparisons =
    nrow(annotation_qc),
  
  n_annotation_field_mismatches =
    sum(!annotation_qc$identical_values),
  
  n_checkpoints_modified =
    sum(!checkpoint_integrity$unchanged),
  
  synthetic_tests_passed =
    TRUE,
  
  unknown_structures_rejected =
    all(negative_qc$correctly_rejected),
  
  all_completed_checkpoints_revalidated =
    TRUE,
  
  original_checkpoints_preserved =
    TRUE,
  
  parser_v3_validated =
    TRUE
)

cat("\nCHECK 8: OVERALL PARSER V3 VALIDATION\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 15. Save QC outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_parser_v3_pilot_regression.csv" =
    pilot_qc,
  
  "06_parser_v3_AHDC1_batch_qc.csv" =
    ahdc1_result$qc,
  
  "06_parser_v3_XPO1_batch_qc.csv" =
    xpo1_result$qc,
  
  "06_parser_v3_XPO1_reconstructed_annotations.csv" =
    xpo1_result$repairs,
  
  "06_parser_v3_negative_tests.csv" =
    negative_qc,
  
  "06_parser_v3_checkpoint_qc.csv" =
    checkpoint_qc,
  
  "06_parser_v3_checkpoint_annotation_qc.csv" =
    annotation_qc,
  
  "06_parser_v3_checkpoint_integrity.csv" =
    checkpoint_integrity,
  
  "06_parser_v3_validation_summary.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

output_cache <- file.path(
  CACHE_DIR,
  "06_archived_vep_parser_v3_validation.rds"
)

v3$save_checkpoint(
  
  list(
    
    parser_version = "3.0",
    
    parser_lineage = parser_md5,
    
    original_parser_md5 =
      parser_md5[["v1"]],
    
    previous_parser_md5 =
      parser_md5[["v2"]],
    
    revised_parser_md5 =
      parser_md5[["v3"]],
    
    extraction_md5 =
      extraction_md5,
    
    vep_fields =
      fields,
    
    known_lof_filters =
      v3$KNOWN_LOF_FILTERS,
    
    known_lof_flags =
      v3$KNOWN_LOF_FLAGS,
    
    pilot_qc =
      pilot_qc,
    
    AHDC1_batch_qc =
      ahdc1_result$qc,
    
    XPO1_batch_qc =
      xpo1_result$qc,
    
    XPO1_reconstructed_annotations =
      xpo1_result$repairs,
    
    negative_qc =
      negative_qc,
    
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
  
  identical(
    unname(tools::md5sum(checkpoint_paths)),
    original_checkpoint_md5
  ),
  
  validation_summary$parser_v3_validated,
  
  validation_summary$n_roundtrip_failures == 0L,
  
  validation_summary$n_annotation_field_mismatches == 0L,
  
  validation_summary$n_checkpoints_modified == 0L
)

cat("\n============================================\n")
cat("ARCHIVED VEP PARSER V3 VALIDATION COMPLETE\n")
cat("============================================\n")

cat(
  "\nPilot records:",
  nrow(pilot_qc),
  "\n"
)

cat(
  "AHDC1 records:",
  nrow(ahdc1_result$qc),
  "\n"
)

cat(
  "XPO1 records:",
  nrow(xpo1_result$qc),
  "\n"
)

cat(
  "Completed genes revalidated:",
  nrow(checkpoint_qc),
  "\n"
)

cat(
  "Checkpoint candidates reproduced:",
  sum(checkpoint_qc$n_reparsed_candidates),
  "\n"
)

cat(
  "Annotation discrepancies:",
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
