
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06md: PARSER V4 VOCABULARY VALIDATION
#
# Validate all historical failed batches.
# Compare parser v3 and v4 annotations.
# Reject unrecognised structures.
# Preserve all existing checkpoints.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

PILOT_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_optimised_pilot"
)

FAILED_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_full_population",
  "failed_batches"
)

PARSER_PATHS <- c(
  
  v1 = "scripts/core/06e_parse_archived_vep.R",
  
  v2 = "scripts/core/06e_v2_parse_archived_vep.R",
  
  v3 = "scripts/core/06e_v3_parse_archived_vep.R",
  
  v4 = "scripts/core/06e_v4_parse_archived_vep.R"
)

stopifnot(all(file.exists(PARSER_PATHS)))

parser_lineage <- setNames(
  unname(tools::md5sum(PARSER_PATHS)),
  names(PARSER_PATHS)
)

prior_validation <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_parser_v3_validation.rds"
  )
)

stopifnot(
  
  isTRUE(
    prior_validation$validation_summary$
      parser_v3_validated
  ),
  
  identical(
    parser_lineage[c("v1", "v2", "v3")],
    prior_validation$parser_lineage
  )
)

fields <- prior_validation$vep_fields

v3 <- new.env(parent = globalenv())
v4 <- new.env(parent = globalenv())

sys.source(PARSER_PATHS[["v3"]], envir = v3)
sys.source(PARSER_PATHS[["v4"]], envir = v4)

stopifnot(
  
  identical(v4$PARSER_VERSION, "4.0"),
  
  all(
    v3$KNOWN_LOF_FILTERS %in%
      v4$KNOWN_LOF_FILTERS
  ),
  
  all(
    v3$KNOWN_LOF_FLAGS %in%
      v4$KNOWN_LOF_FLAGS
  ),
  
  identical(
    body(v3$parse_vep_value),
    body(v4$parse_vep_value)
  ),
  
  identical(
    body(v3$protect_loftee_commas),
    body(v4$protect_loftee_commas)
  )
)

cat("\nCHECK 1: PARSER LINEAGE\n")

print(parser_lineage)

cat("\nExpanded filters:\n")
print(v4$KNOWN_LOF_FILTERS)

cat("\nExpanded flags:\n")
print(v4$KNOWN_LOF_FLAGS)

# ------------------------------------------------------------
# Parse and compare raw records
# ------------------------------------------------------------

validate_collection <- function(
    raw,
    collection,
    allow_new = FALSE
) {
  
  stopifnot(length(raw) > 0L)
  
  qc_parts <- vector("list", length(raw))
  
  repair_parts <- vector("list", length(raw))
  
  cat(
    "\n[VALIDATE]", collection,
    "| records:", length(raw),
    "\n"
  )
  
  for (i in seq_along(raw)) {
    
    p <- strsplit(
      raw[i],
      "\t",
      fixed = TRUE
    )[[1]]
    
    stopifnot(length(p) >= 8L)
    
    variant_id <- paste(
      sub("^chr", "", p[1]),
      p[2],
      p[4],
      p[5],
      sep = ":"
    )
    
    value <- v4$get_info_value(
      p[8],
      "vep"
    )
    
    old <- tryCatch(
      
      v3$parse_vep_value(
        value,
        fields,
        variant_id
      ),
      
      error = function(e) e
    )
    
    new <- v4$parse_vep_value(
      value,
      fields,
      variant_id
    )
    
    stopifnot(
      
      isTRUE(new$roundtrip_ok),
      
      ncol(new$annotations) == 46L
    )
    
    previously_failed <- inherits(
      old,
      "error"
    )
    
    if (!previously_failed) {
      
      stopifnot(
        
        identical(
          old$annotations,
          new$annotations
        ),
        
        identical(
          old$n_annotations,
          new$n_annotations
        ),
        
        identical(
          old$n_continuations,
          new$n_continuations
        ),
        
        identical(
          old$continuation_keys,
          new$continuation_keys
        ),
        
        identical(
          old$n_filter_repairs,
          new$n_filter_repairs
        ),
        
        identical(
          old$n_flag_repairs,
          new$n_flag_repairs
        )
      )
      
    } else {
      
      stopifnot(
        
        allow_new,
        
        new$n_loftee_repairs > 0L
      )
      
      repair_parts[[i]] <-
        
        tibble::as_tibble(
          new$annotations,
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
          
          variant_id = variant_id,
          
          .before = 1
        )
    }
    
    qc_parts[[i]] <- tibble::tibble(
      
      collection = collection,
      
      variant_id = variant_id,
      
      n_annotations =
        new$n_annotations,
      
      n_filter_repairs =
        new$n_filter_repairs,
      
      n_flag_repairs =
        new$n_flag_repairs,
      
      previously_failed =
        previously_failed,
      
      previous_error =
        
        if (previously_failed) {
          conditionMessage(old)
        } else {
          NA_character_
        },
      
      roundtrip_ok =
        new$roundtrip_ok
    )
  }
  
  list(
    
    qc = dplyr::bind_rows(qc_parts),
    
    repairs = dplyr::bind_rows(repair_parts)
  )
}

# ------------------------------------------------------------
# Original pilot regression
# ------------------------------------------------------------

pilot_results <- lapply(
  
  c("CHD4", "KMT2C", "HDAC4"),
  
  function(g) {
    
    checkpoint <- readRDS(
      file.path(
        PILOT_DIR,
        paste0(g, "_optimised_pilot.rds")
      )
    )
    
    validate_collection(
      
      raw = checkpoint$raw_candidate_records,
      
      collection = paste0("pilot_", g),
      
      allow_new = FALSE
    )
  }
)

pilot_qc <- dplyr::bind_rows(
  lapply(pilot_results, function(x) x$qc)
)

stopifnot(
  
  nrow(pilot_qc) == 5106L,
  
  !any(pilot_qc$previously_failed),
  
  all(pilot_qc$roundtrip_ok)
)

cat("\nCHECK 2: PILOT REGRESSION PASSED\n")

# ------------------------------------------------------------
# Revalidate all preserved failed batches
# ------------------------------------------------------------

failed_paths <- sort(
  
  list.files(
    
    FAILED_DIR,
    
    pattern = "\\.rds$",
    
    full.names = TRUE
  )
)

stopifnot(
  
  length(failed_paths) >= 3L,
  
  any(
    startsWith(
      basename(failed_paths),
      "DCAF1_"
    )
  )
)

failed_results <- lapply(
  
  failed_paths,
  
  function(path) {
    
    checkpoint <- readRDS(path)
    
    validate_collection(
      
      raw = checkpoint$raw_records,
      
      collection = basename(path),
      
      allow_new = TRUE
    )
  }
)

failed_qc <- dplyr::bind_rows(
  lapply(failed_results, function(x) x$qc)
)

new_repairs <- dplyr::bind_rows(
  lapply(failed_results, function(x) x$repairs)
)

stopifnot(
  all(failed_qc$roundtrip_ok)
)

batch_summary <- failed_qc %>%
  
  dplyr::group_by(collection) %>%
  
  dplyr::summarise(
    
    n_records = dplyr::n(),
    
    n_annotations =
      sum(n_annotations),
    
    n_filter_repairs =
      sum(n_filter_repairs),
    
    n_flag_repairs =
      sum(n_flag_repairs),
    
    n_newly_recovered_records =
      sum(previously_failed),
    
    n_roundtrip_failures =
      sum(!roundtrip_ok),
    
    .groups = "drop"
  )

cat("\nCHECK 3: FAILED BATCH VALIDATION\n")

print(batch_summary, n = Inf, width = Inf)

# ------------------------------------------------------------
# Verify the known DCAF1 failure was recovered
# ------------------------------------------------------------

stopifnot(nrow(new_repairs) > 0L)

dcaf1_repairs <- new_repairs %>%
  
  dplyr::filter(
    
    startsWith(collection, "DCAF1_"),
    
    variant_id == "3:51398733:G:A",
    
    grepl(
      "3UTR_SPLICE",
      LoF_filter,
      fixed = TRUE
    )
  )

stopifnot(
  
  nrow(dcaf1_repairs) >= 1L,
  
  any(
    dcaf1_repairs$LoF_info ==
      "INTRON_SIZE:1610"
  )
)

cat("\nCHECK 4: NEWLY RECONSTRUCTED ANNOTATIONS\n")

print(
  
  new_repairs %>%
    
    dplyr::select(
      
      collection,
      
      variant_id,
      
      SYMBOL,
      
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
# Negative regression test
#
# Replace a recognised filter continuation with
# an invented token. It must still fail.
# ------------------------------------------------------------

dcaf1_path <- failed_paths[
  startsWith(
    basename(failed_paths),
    "DCAF1_"
  )
][1]

dcaf1 <- readRDS(dcaf1_path)

record_index <- which(
  
  vapply(
    
    strsplit(
      dcaf1$raw_records,
      "\t",
      fixed = TRUE
    ),
    
    function(p) {
      
      p[1] == "chr3" &&
        p[2] == "51398733" &&
        p[4] == "G" &&
        p[5] == "A"
    },
    
    logical(1)
  )
)

stopifnot(length(record_index) == 1L)

record <- strsplit(
  
  dcaf1$raw_records[record_index],
  
  "\t",
  
  fixed = TRUE
  
)[[1]]

value <- v4$get_info_value(
  record[8],
  "vep"
)

bad_value <- sub(
  
  ",3UTR_SPLICE|",
  
  ",UNKNOWN_FILTER_TEST|",
  
  value,
  
  fixed = TRUE
)

stopifnot(!identical(value, bad_value))

negative_result <- tryCatch(
  
  v4$parse_vep_value(
    
    bad_value,
    
    fields,
    
    "synthetic_unknown_filter"
  ),
  
  error = function(e) e
)

stopifnot(
  inherits(negative_result, "error")
)

cat("\nCHECK 5: UNKNOWN TOKEN REJECTION PASSED\n")

# ------------------------------------------------------------
# Final validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  active_parser_version = "4.0",
  
  active_parser_md5 =
    parser_lineage[["v4"]],
  
  n_pilot_records =
    nrow(pilot_qc),
  
  n_failed_batches =
    length(failed_paths),
  
  n_failed_batch_records =
    nrow(failed_qc),
  
  n_newly_recovered_records =
    sum(failed_qc$previously_failed),
  
  n_roundtrip_failures =
    
    sum(!pilot_qc$roundtrip_ok) +
    
    sum(!failed_qc$roundtrip_ok),
  
  original_algorithm_unchanged =
    TRUE,
  
  unknown_token_rejected =
    TRUE,
  
  completed_checkpoints_revalidated =
    FALSE,
  
  parser_v4_validated =
    TRUE
)

cat("\nCHECK 6: PARSER V4 VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# Save validation resources
# ------------------------------------------------------------

outputs <- list(
  
  "06_parser_v4_pilot_regression.csv" =
    pilot_qc,
  
  "06_parser_v4_failed_batch_qc.csv" =
    failed_qc,
  
  "06_parser_v4_failed_batch_summary.csv" =
    batch_summary,
  
  "06_parser_v4_new_reconstructed_annotations.csv" =
    new_repairs,
  
  "06_parser_v4_validation_summary.csv" =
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
  
  "06_archived_vep_parser_v4_validation.rds"
)

saveRDS(
  
  list(
    
    parser_version = "4.0",
    
    parser_lineage = parser_lineage,
    
    vep_fields = fields,
    
    known_lof_filters =
      v4$KNOWN_LOF_FILTERS,
    
    known_lof_flags =
      v4$KNOWN_LOF_FLAGS,
    
    pilot_qc = pilot_qc,
    
    failed_batch_qc = failed_qc,
    
    failed_batch_summary = batch_summary,
    
    newly_reconstructed_annotations =
      new_repairs,
    
    validation_summary =
      validation_summary
  ),
  
  output_cache
)

stopifnot(
  file.exists(output_cache)
)

cat("\n============================================\n")
cat("ARCHIVED VEP PARSER V4 VALIDATION COMPLETE\n")
cat("============================================\n")

cat(
  "\nPilot records validated:",
  nrow(pilot_qc),
  "\n"
)

cat(
  "Failed-batch records validated:",
  nrow(failed_qc),
  "\n"
)

cat(
  "Newly recovered records:",
  sum(failed_qc$previously_failed),
  "\n"
)

cat(
  "Round-trip failures:",
  validation_summary$n_roundtrip_failures,
  "\n"
)

cat(
  "Output cache:",
  output_cache,
  "\n"
)
