#!/usr/bin/env Rscript

# ============================================================
# MODULE 08d.4: TARGETED INTERPRO ACQUISITION COMPLETENESS
#
# Investigate the original InterPro batch returning
# exactly 1000 annotation rows.
#
# Re-query the same proteins in smaller batches.
# Compare all annotation fields and coordinates.
#
# No modification of original checkpoints.
# No modification of analytical caches.
# No hypothesis testing.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(biomaRt)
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
  "ensembl105_protein_features",
  "checkpoints"
)

CHECKPOINT_PATH <- file.path(
  CHECKPOINT_DIR,
  "interpro_batch_05.rds"
)

ANNOTATION_PATH <- file.path(
  CACHE_DIR,
  "08_archived_domain_annotations.rds"
)

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_interpro_batch_completeness_qc.rds"
)

input_paths <- c(
  CHECKPOINT_PATH,
  ANNOTATION_PATH,
  ARCHITECTURE_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load original batch and validated references
# ------------------------------------------------------------

checkpoint <- readRDS(
  CHECKPOINT_PATH
)

annotation <- readRDS(
  ANNOTATION_PATH
)

architecture <- readRDS(
  ARCHITECTURE_PATH
)

stopifnot(
  
  isTRUE(
    annotation$validation_summary$
      archived_annotation_acquisition_complete
  ),
  
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  
  isTRUE(checkpoint$success)
)

request <- checkpoint$request

original <- checkpoint$data

protein_ids <- request$protein_ids

requested_attributes <- request$attributes

requested_filter <- request$filter

stopifnot(
  
  is.data.frame(original),
  
  nrow(original) == 1000L,
  
  length(protein_ids) == 30L,
  
  !anyDuplicated(protein_ids),
  
  identical(
    names(original),
    requested_attributes
  ),
  
  identical(
    request$query_type,
    "interpro"
  )
)

cat("\nCHECK 1: ORIGINAL BATCH INVENTORY\n")

cat(
  "Requested proteins:",
  length(protein_ids),
  "\n"
)

cat(
  "Original annotation rows:",
  nrow(original),
  "\n"
)

cat(
  "Original filter:",
  requested_filter,
  "\n"
)

cat("\nOriginal attributes:\n")

print(requested_attributes)

cat("\nOriginal requested protein identifiers:\n")

print(protein_ids)

# ------------------------------------------------------------
# 3. Establish identical archived BioMart connection
# ------------------------------------------------------------

mart <- biomaRt::useEnsembl(
  
  biomart = "genes",
  
  dataset = "hsapiens_gene_ensembl",
  
  version = 105
)

cat("\nCHECK 2: ARCHIVED BIOMART CONNECTION\n")

print(mart)

# ------------------------------------------------------------
# 4. Divide original batch into three sub-batches
# ------------------------------------------------------------

SUB_BATCH_SIZE <- 10L

sub_batches <- split(
  
  protein_ids,
  
  ceiling(
    seq_along(protein_ids) /
      SUB_BATCH_SIZE
  )
)

stopifnot(
  
  length(sub_batches) == 3L,
  
  all(
    lengths(sub_batches) == 10L
  ),
  
  identical(
    
    unname(
      unlist(sub_batches)
    ),
    
    unname(protein_ids)
  )
)

# ------------------------------------------------------------
# 5. Retrieve each smaller batch
#
# Retain the same:
#   Archived Ensembl release
#   Dataset
#   Filter
#   Attributes
#   Requested versioned proteins
#
# No replacement of original checkpoints.
# ------------------------------------------------------------

query_sub_batch <- function(i, ids) {
  
  retrieved <- NULL
  
  last_error <- NULL
  
  for (attempt in seq_len(3L)) {
    
    cat(
      
      "\n[QUERY] Sub-batch:",
      
      i,
      
      "| proteins:",
      
      length(ids),
      
      "| attempt:",
      
      attempt,
      
      "\n"
    )
    
    candidate <- tryCatch({
      
      biomaRt::getBM(
        
        attributes =
          requested_attributes,
        
        filters =
          requested_filter,
        
        values = ids,
        
        mart = mart,
        
        uniqueRows = TRUE,
        
        useCache = FALSE
      )
      
    }, error = function(e) e)
    
    if (inherits(candidate, "error")) {
      
      last_error <- conditionMessage(
        candidate
      )
      
      cat(
        "Query error:",
        last_error,
        "\n"
      )
      
      if (attempt < 3L) {
        Sys.sleep(3)
      }
      
      next
    }
    
    stopifnot(
      
      is.data.frame(candidate),
      
      !anyDuplicated(names(candidate)),
      
      setequal(
        names(candidate),
        requested_attributes
      )
    )
    
    candidate <- candidate[
      ,
      requested_attributes,
      drop = FALSE
    ]
    
    expected_stable <- sub(
      "\\.[0-9]+$",
      "",
      ids
    )
    
    stopifnot(
      
      "ensembl_peptide_id" %in%
        names(candidate),
      
      all(
        
        candidate$ensembl_peptide_id %in%
          expected_stable
      )
    )
    
    retrieved <- candidate
    
    break
  }
  
  if (is.null(retrieved)) {
    
    stop(
      
      "Sub-batch retrieval failed: ",
      
      i,
      
      "\n",
      
      last_error
    )
  }
  
  list(
    
    data = retrieved,
    
    manifest = tibble::tibble(
      
      sub_batch = i,
      
      n_requested_proteins =
        length(ids),
      
      n_returned_rows =
        nrow(retrieved),
      
      n_returned_proteins =
        
        dplyr::n_distinct(
          
          retrieved$ensembl_peptide_id
        ),
      
      successful = TRUE
    )
  )
}

sub_batch_results <- lapply(
  
  seq_along(sub_batches),
  
  function(i) {
    
    query_sub_batch(
      
      i,
      
      sub_batches[[i]]
    )
  }
)

sub_batch_manifest <- dplyr::bind_rows(
  
  lapply(
    
    sub_batch_results,
    
    function(x) x$manifest
  )
)

reconstructed <- dplyr::bind_rows(
  
  lapply(
    
    sub_batch_results,
    
    function(x) x$data
  )
)

cat("\nCHECK 3: SMALLER QUERY RESULTS\n")

print(
  
  sub_batch_manifest,
  
  n = Inf,
  
  width = Inf
)

cat(
  
  "\nTotal reconstructed rows:",
  
  nrow(reconstructed),
  
  "\n"
)

# ------------------------------------------------------------
# 6. Standardise data types for exact comparison
#
# Do not modify descriptions or coordinates.
# Standardisation only removes potential differences
# in data-frame classes or column storage types.
# ------------------------------------------------------------

standardise <- function(x) {
  
  x <- x[
    ,
    requested_attributes,
    drop = FALSE
  ]
  
  dplyr::as_tibble(
    
    lapply(
      x,
      as.character
    )
  )
}

original_std <- standardise(
  original
)

reconstructed_std <- standardise(
  reconstructed
)

# ------------------------------------------------------------
# 7. Compare complete records
#
# Compare unique records and their multiplicities.
# No reliance on returned row ordering.
# ------------------------------------------------------------

original_only <- dplyr::anti_join(
  
  original_std,
  
  reconstructed_std,
  
  by = requested_attributes,
  
  na_matches = "na"
)

reconstructed_only <- dplyr::anti_join(
  
  reconstructed_std,
  
  original_std,
  
  by = requested_attributes,
  
  na_matches = "na"
)

original_counts <- original_std %>%
  
  dplyr::group_by(
    
    dplyr::across(
      dplyr::everything()
    )
  ) %>%
  
  dplyr::summarise(
    
    n_original =
      dplyr::n(),
    
    .groups = "drop"
  )

reconstructed_counts <- reconstructed_std %>%
  
  dplyr::group_by(
    
    dplyr::across(
      dplyr::everything()
    )
  ) %>%
  
  dplyr::summarise(
    
    n_reconstructed =
      dplyr::n(),
    
    .groups = "drop"
  )

multiplicity_comparison <- dplyr::full_join(
  
  original_counts,
  
  reconstructed_counts,
  
  by = requested_attributes,
  
  na_matches = "na"
) %>%
  
  dplyr::mutate(
    
    n_original =
      dplyr::coalesce(n_original, 0L),
    
    n_reconstructed =
      dplyr::coalesce(n_reconstructed, 0L),
    
    counts_identical =
      
      n_original == n_reconstructed
  )

multiplicity_discrepancies <-
  
  multiplicity_comparison %>%
  
  dplyr::filter(
    !counts_identical
  )

cat("\nCHECK 4: EXACT ANNOTATION RECORD RECONCILIATION\n")

cat(
  
  "Original rows:",
  
  nrow(original_std),
  
  "\n"
)

cat(
  
  "Reconstructed rows:",
  
  nrow(reconstructed_std),
  
  "\n"
)

cat(
  
  "Rows exclusive to original query:",
  
  nrow(original_only),
  
  "\n"
)

cat(
  
  "Rows exclusive to smaller queries:",
  
  nrow(reconstructed_only),
  
  "\n"
)

cat(
  
  "Record multiplicity discrepancies:",
  
  nrow(multiplicity_discrepancies),
  
  "\n"
)

if (nrow(reconstructed_only) > 0L) {
  
  cat("\nNewly recovered annotation records:\n")
  
  print(
    reconstructed_only,
    n = Inf,
    width = Inf
  )
}

if (nrow(original_only) > 0L) {
  
  cat("\nOriginal records not recovered:\n")
  
  print(
    original_only,
    n = Inf,
    width = Inf
  )
}

# ------------------------------------------------------------
# 8. Reconcile per-protein annotation counts
# ------------------------------------------------------------

original_protein_counts <- original_std %>%
  
  dplyr::count(
    
    ensembl_peptide_id,
    
    name = "n_original_rows"
  )

reconstructed_protein_counts <-
  
  reconstructed_std %>%
  
  dplyr::count(
    
    ensembl_peptide_id,
    
    name = "n_reconstructed_rows"
  )

protein_count_qc <- tibble::tibble(
  
  versioned_protein_id =
    protein_ids,
  
  ensembl_peptide_id = sub(
    
    "\\.[0-9]+$",
    
    "",
    
    protein_ids
  )
) %>%
  
  dplyr::left_join(
    
    original_protein_counts,
    
    by = "ensembl_peptide_id"
  ) %>%
  
  dplyr::left_join(
    
    reconstructed_protein_counts,
    
    by = "ensembl_peptide_id"
  ) %>%
  
  dplyr::left_join(
    
    annotation$protein_reference %>%
      
      dplyr::select(
        
        versioned_protein_id,
        
        gene,
        
        group
      ),
    
    by = "versioned_protein_id"
  ) %>%
  
  dplyr::mutate(
    
    n_original_rows =
      
      dplyr::coalesce(
        n_original_rows,
        0L
      ),
    
    n_reconstructed_rows =
      
      dplyr::coalesce(
        n_reconstructed_rows,
        0L
      ),
    
    difference =
      
      n_reconstructed_rows -
      n_original_rows,
    
    counts_identical =
      
      difference == 0L
  )

stopifnot(
  
  nrow(protein_count_qc) == 30L,
  
  !anyNA(protein_count_qc$gene)
)

cat("\nCHECK 5: PER-PROTEIN COUNT RECONCILIATION\n")

print(
  
  protein_count_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Final acquisition validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  ensembl_release = 105L,
  
  original_batch = 5L,
  
  n_requested_proteins =
    length(protein_ids),
  
  n_independent_sub_batches =
    length(sub_batches),
  
  n_original_rows =
    nrow(original_std),
  
  n_reconstructed_rows =
    nrow(reconstructed_std),
  
  n_original_only_rows =
    nrow(original_only),
  
  n_reconstructed_only_rows =
    nrow(reconstructed_only),
  
  n_record_multiplicity_discrepancies =
    nrow(multiplicity_discrepancies),
  
  n_proteins_with_identical_counts =
    
    sum(
      protein_count_qc$counts_identical
    ),
  
  all_sub_batches_below_1000_rows =
    
    all(
      sub_batch_manifest$n_returned_rows <
        1000L
    ),
  
  all_sub_batches_successful =
    
    all(
      sub_batch_manifest$successful
    ),
  
  original_inputs_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(input_paths)
      ),
      
      input_md5
    )
)

validation_summary$
  targeted_batch_completeness_verified <-
  
  validation_summary$
  n_requested_proteins == 30L &
  
  validation_summary$
  n_original_rows == 1000L &
  
  validation_summary$
  n_reconstructed_rows == 1000L &
  
  validation_summary$
  n_original_only_rows == 0L &
  
  validation_summary$
  n_reconstructed_only_rows == 0L &
  
  validation_summary$
  n_record_multiplicity_discrepancies == 0L &
  
  validation_summary$
  n_proteins_with_identical_counts == 30L &
  
  validation_summary$
  all_sub_batches_below_1000_rows &
  
  validation_summary$
  all_sub_batches_successful &
  
  validation_summary$
  original_inputs_unchanged

# ------------------------------------------------------------
# 10. Preserve QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08d4_interpro_sub_batch_manifest.csv" =
    sub_batch_manifest,
  
  "08d4_interpro_reconstructed_batch05.csv" =
    reconstructed,
  
  "08d4_interpro_original_only_records.csv" =
    original_only,
  
  "08d4_interpro_reconstructed_only_records.csv" =
    reconstructed_only,
  
  "08d4_interpro_multiplicity_discrepancies.csv" =
    multiplicity_discrepancies,
  
  "08d4_interpro_protein_count_reconciliation.csv" =
    protein_count_qc,
  
  "08d4_interpro_batch_validation.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(
      QC_DIR,
      nm
    )
  )
}

cat("\nCHECK 6: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Save independent acquisition QC cache
#
# This is a new QC cache, not a replacement of any
# existing annotation or architecture resource.
# ------------------------------------------------------------

result <- list(
  
  interpretation = paste(
    
    "Targeted assessment of potential response-size",
    
    "truncation in InterPro batch 5.",
    
    "This check does not independently establish",
    
    "global completeness of the archived database."
  ),
  
  original_request =
    request,
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  original_records =
    original,
  
  reconstructed_records =
    reconstructed,
  
  sub_batch_manifest =
    sub_batch_manifest,
  
  original_only =
    original_only,
  
  reconstructed_only =
    reconstructed_only,
  
  multiplicity_discrepancies =
    multiplicity_discrepancies,
  
  protein_count_qc =
    protein_count_qc,
  
  validation_summary =
    validation_summary
)

saveRDS(
  result,
  OUTPUT_PATH
)

stopifnot(
  
  file.exists(OUTPUT_PATH),
  
  identical(
    
    unname(
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

if (
  
  !isTRUE(
    
    validation_summary$
    targeted_batch_completeness_verified
  )
  
) {
  
  stop(
    
    "Targeted InterPro batch reconciliation failed.\n",
    
    "Inspect CHECKS 3-6 and exported QC records.\n",
    
    "Original annotation checkpoints and caches remain unchanged."
  )
}

cat("\n============================================\n")

cat("TARGETED INTERPRO BATCH VALIDATION COMPLETE\n")

cat("============================================\n")

cat("\nOriginal annotation rows: 1000\n")

cat("Independently reconstructed rows: 1000\n")

cat("Annotation record discrepancies: 0\n")

cat("Record multiplicity discrepancies: 0\n")

cat("Proteins with identical counts: 30/30\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("Targeted batch completeness verified: TRUE\n")

cat("\nOutput QC cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================