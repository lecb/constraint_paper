
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06ma: PARSER VERSION 2 VALIDATION
#
# Validate the newly recognised embedded LoF_filter
# comma structure against the preserved AHDC1 batch.
#
# Regression-test against all raw candidate records
# from the original optimised pilot.
#
# No network requests.
# No modification of existing extraction checkpoints.
# ============================================================

suppressPackageStartupMessages({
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

V1_PATH <-
  "scripts/core/06e_parse_archived_vep.R"

V2_PATH <-
  "scripts/core/06e_v2_parse_archived_vep.R"

FAILED_PATH <- file.path(
  
  BASE_DIR,
  
  "raw",
  
  "gnomad_v4.1_full_population",
  
  "failed_batches",
  
  "AHDC1_ENST00000673934_batch_1.rds"
)

PILOT_DIR <- file.path(
  
  BASE_DIR,
  
  "raw",
  
  "gnomad_v4.1_optimised_pilot"
)

stopifnot(
  
  file.exists(V1_PATH),
  
  file.exists(V2_PATH),
  
  file.exists(FAILED_PATH)
)

# ------------------------------------------------------------
# 2. Load both parser versions independently
# ------------------------------------------------------------

v1 <- new.env(
  parent = globalenv()
)

v2 <- new.env(
  parent = globalenv()
)

sys.source(
  
  V1_PATH,
  
  envir = v1
)

sys.source(
  
  V2_PATH,
  
  envir = v2
)

validated <- readRDS(
  
  file.path(
    
    CACHE_DIR,
    
    "06_archived_vep_validated_pilot.rds"
  )
)

pilot <- readRDS(
  
  file.path(
    
    CACHE_DIR,
    
    "06_archived_three_gene_pilot.rds"
  )
)

fields <- validated$vep_fields

v1_md5 <- unname(
  
  tools::md5sum(V1_PATH)
)

v2_md5 <- unname(
  
  tools::md5sum(V2_PATH)
)

stopifnot(
  
  length(fields) == 46L,
  
  identical(
    
    v1_md5,
    
    pilot$parser_md5
  ),
  
  identical(
    
    fields[43:46],
    
    c(
      
      "LoF",
      
      "LoF_filter",
      
      "LoF_flags",
      
      "LoF_info"
    )
  )
)

cat("\nCHECK 1: PARSER PROVENANCE\n")

cat("Version 1 MD5:", v1_md5, "\n")

cat("Version 2 MD5:", v2_md5, "\n")

# ------------------------------------------------------------
# 3. Helper for parsing original VCF records
# ------------------------------------------------------------

get_record <- function(raw_record) {
  
  p <- strsplit(
    
    raw_record,
    
    "\t",
    
    fixed = TRUE
    
  )[[1]]
  
  stopifnot(
    
    length(p) >= 8L
  )
  
  variant_id <- paste(
    
    sub("^chr", "", p[1]),
    
    p[2],
    
    p[4],
    
    p[5],
    
    sep = ":"
  )
  
  value <- v1$get_info_value(
    
    p[8],
    
    "vep"
  )
  
  list(
    
    variant_id = variant_id,
    
    value = value
  )
}

# ------------------------------------------------------------
# 4. Regression test against original pilot records
#
# Require exact equality of every annotation field.
# ------------------------------------------------------------

pilot_genes <- c(
  
  "CHD4",
  
  "KMT2C",
  
  "HDAC4"
)

regression_parts <- vector(
  
  "list",
  
  length(pilot_genes)
)

for (g in seq_along(pilot_genes)) {
  
  gene_symbol <- pilot_genes[g]
  
  checkpoint <- readRDS(
    
    file.path(
      
      PILOT_DIR,
      
      paste0(
        
        gene_symbol,
        
        "_optimised_pilot.rds"
      )
    )
  )
  
  raw <- checkpoint$raw_candidate_records
  
  n_annotations <- 0L
  
  n_original_continuations <- 0L
  
  n_filter_repairs <- 0L
  
  cat(
    
    "\n[REGRESSION TEST]",
    
    gene_symbol,
    
    "| records:",
    
    length(raw),
    
    "\n"
  )
  
  for (i in seq_along(raw)) {
    
    record <- get_record(
      raw[i]
    )
    
    a <- v1$parse_vep_value(
      
      record$value,
      
      fields,
      
      record$variant_id
    )
    
    b <- v2$parse_vep_value(
      
      record$value,
      
      fields,
      
      record$variant_id
    )
    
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
      
      isTRUE(a$roundtrip_ok),
      
      isTRUE(b$roundtrip_ok),
      
      b$n_filter_repairs == 0L
    )
    
    n_annotations <-
      
      n_annotations +
      
      a$n_annotations
    
    n_original_continuations <-
      
      n_original_continuations +
      
      a$n_continuations
    
    n_filter_repairs <-
      
      n_filter_repairs +
      
      b$n_filter_repairs
  }
  
  regression_parts[[g]] <- tibble::tibble(
    
    gene = gene_symbol,
    
    n_records = length(raw),
    
    n_annotations = n_annotations,
    
    n_original_continuations =
      n_original_continuations,
    
    n_filter_repairs =
      n_filter_repairs,
    
    exact_annotation_equivalence = TRUE
  )
}

regression <- dplyr::bind_rows(
  
  regression_parts
)

stopifnot(
  
  sum(regression$n_records) ==
    5106L,
  
  all(
    
    regression$
      exact_annotation_equivalence
  )
)

cat("\nCHECK 2: ORIGINAL PILOT REGRESSION\n")

print(
  
  regression,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 5. Parse the complete AHDC1 failed batch
# ------------------------------------------------------------

failed <- readRDS(
  FAILED_PATH
)

raw <- failed$raw_records

stopifnot(
  
  length(raw) > 0L
)

qc_parts <- vector(
  
  "list",
  
  length(raw)
)

repair_parts <- vector(
  
  "list",
  
  length(raw)
)

for (i in seq_along(raw)) {
  
  record <- get_record(
    
    raw[i]
  )
  
  result <- v2$parse_vep_value(
    
    record$value,
    
    fields,
    
    record$variant_id
  )
  
  stopifnot(
    
    isTRUE(result$roundtrip_ok),
    
    ncol(result$annotations) ==
      length(fields)
  )
  
  # For previously valid records, require
  # exact annotation equivalence to version 1.
  
  original_result <- tryCatch(
    
    v1$parse_vep_value(
      
      record$value,
      
      fields,
      
      record$variant_id
    ),
    
    error = function(e) e
  )
  
  v1_failed <- inherits(
    
    original_result,
    
    "error"
  )
  
  if (!v1_failed) {
    
    stopifnot(
      
      identical(
        
        original_result$annotations,
        
        result$annotations
      ),
      
      result$n_filter_repairs == 0L
    )
    
  } else {
    
    stopifnot(
      
      result$n_filter_repairs > 0L
    )
  }
  
  qc_parts[[i]] <- tibble::tibble(
    
    variant_id =
      record$variant_id,
    
    n_annotations =
      result$n_annotations,
    
    n_original_continuations =
      result$n_continuations,
    
    n_filter_repairs =
      result$n_filter_repairs,
    
    original_parser_failed =
      v1_failed,
    
    roundtrip_ok =
      result$roundtrip_ok
  )
  
  if (result$n_filter_repairs > 0L) {
    
    annotations <- tibble::as_tibble(
      
      result$annotations,
      
      .name_repair = "minimal"
    )
    
    repaired <- annotations %>%
      
      dplyr::filter(
        
        LoF_filter ==
          
          "GC_TO_GT_DONOR,5UTR_SPLICE"
      ) %>%
      
      dplyr::mutate(
        
        variant_id =
          record$variant_id,
        
        .before = 1
      )
    
    stopifnot(
      
      nrow(repaired) ==
        result$n_filter_repairs,
      
      all(repaired$LoF == "LC"),
      
      all(
        
        repaired$LoF_flags ==
          "NON_CAN_SPLICE"
      ),
      
      all(
        
        grepl(
          
          "^INTRON_SIZE:[0-9]+$",
          
          repaired$LoF_info
        )
      )
    )
    
    repair_parts[[i]] <- repaired
  }
}

batch_qc <- dplyr::bind_rows(
  
  qc_parts
)

repairs <- dplyr::bind_rows(
  
  repair_parts
)

cat("\nCHECK 3: AHDC1 RECONSTRUCTED ANNOTATIONS\n")

print(
  
  repairs %>%
    
    dplyr::select(
      
      variant_id,
      
      SYMBOL,
      
      Feature,
      
      HGVSc,
      
      Consequence,
      
      LoF,
      
      LoF_filter,
      
      LoF_flags,
      
      LoF_info
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 6. Validate the specific expected repairs
# ------------------------------------------------------------

stopifnot(
  
  nrow(batch_qc) ==
    length(raw),
  
  all(batch_qc$roundtrip_ok),
  
  sum(batch_qc$n_filter_repairs) ==
    3L,
  
  sum(batch_qc$original_parser_failed) ==
    2L,
  
  nrow(repairs) ==
    3L,
  
  setequal(
    
    repairs$variant_id,
    
    c(
      
      "1:27604104:G:A",
      
      "1:27604108:G:A"
    )
  )
)

target_repair <- repairs %>%
  
  dplyr::filter(
    
    variant_id == "1:27604104:G:A",
    
    Feature == "ENST00000673934"
  )

stopifnot(
  
  nrow(target_repair) == 1L,
  
  target_repair$LoF == "LC",
  
  target_repair$LoF_filter ==
    "GC_TO_GT_DONOR,5UTR_SPLICE",
  
  target_repair$LoF_flags ==
    "NON_CAN_SPLICE",
  
  target_repair$LoF_info ==
    "INTRON_SIZE:242"
)

# ------------------------------------------------------------
# 7. Negative regression test
#
# Ensure an unknown filter continuation still
# triggers an explicit parser failure.
# ------------------------------------------------------------

test_record <- get_record(
  
  raw[
    
    match(
      
      "1:27604104:G:A",
      
      batch_qc$variant_id
    )
  ]
)

bad_value <- sub(
  
  "GC_TO_GT_DONOR,5UTR_SPLICE|",
  
  "GC_TO_GT_DONOR,UNKNOWN_FILTER|",
  
  test_record$value,
  
  fixed = TRUE
)

stopifnot(
  
  !identical(
    
    bad_value,
    
    test_record$value
  )
)

bad_result <- tryCatch(
  
  v2$parse_vep_value(
    
    bad_value,
    
    fields,
    
    "synthetic_unknown_filter"
    
  ),
  
  error = function(e) e
)

stopifnot(
  
  inherits(bad_result, "error")
)

cat(
  
  "\nCHECK 4: UNKNOWN STRUCTURE REJECTION\n"
)

cat(
  
  "PASS: Unrecognised filter continuation rejected.\n"
)

# ------------------------------------------------------------
# 8. Overall validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  original_parser_md5 =
    v1_md5,
  
  revised_parser_md5 =
    v2_md5,
  
  n_pilot_records_tested =
    
    sum(regression$n_records),
  
  all_pilot_annotations_identical =
    
    all(
      
      regression$
        exact_annotation_equivalence
    ),
  
  n_AHDC1_raw_records =
    length(raw),
  
  n_AHDC1_annotations =
    
    sum(batch_qc$n_annotations),
  
  n_original_parser_failed_records =
    
    sum(
      
      batch_qc$
        original_parser_failed
    ),
  
  n_filter_repairs =
    
    sum(
      
      batch_qc$
        n_filter_repairs
    ),
  
  n_roundtrip_failures =
    
    sum(
      
      !batch_qc$roundtrip_ok
    ),
  
  unknown_structure_rejected =
    TRUE,
  
  completed_full_population_checkpoints_revalidated =
    FALSE,
  
  parser_v2_validated =
    TRUE
)

cat("\nCHECK 5: PARSER V2 VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Preserve validation outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_parser_v2_pilot_regression.csv" =
    regression,
  
  "06_parser_v2_AHDC1_batch_qc.csv" =
    batch_qc,
  
  "06_parser_v2_AHDC1_reconstructed_annotations.csv" =
    repairs,
  
  "06_parser_v2_validation_summary.csv" =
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
  
  "06_archived_vep_parser_v2_validation.rds"
)

saveRDS(
  
  list(
    
    parser_version = "2.0",
    
    original_parser_md5 =
      v1_md5,
    
    revised_parser_md5 =
      v2_md5,
    
    vep_fields =
      fields,
    
    regression =
      regression,
    
    AHDC1_batch_qc =
      batch_qc,
    
    reconstructed_annotations =
      repairs,
    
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
  )
)

cat("\n============================================\n")

cat("ARCHIVED VEP PARSER V2 VALIDATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nPilot records regression-tested:",
  
  sum(regression$n_records),
  
  "\n"
)

cat(
  
  "AHDC1 raw records validated:",
  
  length(raw),
  
  "\n"
)

cat(
  
  "New filter reconstructions:",
  
  nrow(repairs),
  
  "\n"
)

cat(
  
  "Round-trip failures:",
  
  sum(!batch_qc$roundtrip_ok),
  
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
