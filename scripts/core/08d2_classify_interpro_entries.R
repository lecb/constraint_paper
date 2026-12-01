
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08d.2: INTERPRO ENTRY CLASSIFICATION
#
# Coordinates:
#   Archived Ensembl release 105
#
# Entry classification:
#   InterPro release 86.0
#
# InterPro 86.0 is a contemporaneous classification
# reference, not an independently established source
# release for the Ensembl 105 feature coordinates.
#
# Primary inclusion:
#   Entries explicitly classified as Domain.
#
# Preserve all non-domain and unclassified entries.
# No merging of intervals.
# No hypothesis testing.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(stringr)
})

# ------------------------------------------------------------
# 1. Paths and parameters
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "interpro_86"
)

ANNOTATION_PATH <- file.path(
  CACHE_DIR,
  "08_archived_domain_annotations.rds"
)

SEQUENCE_PATH <- file.path(
  CACHE_DIR,
  "08_verified_protein_sequences.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_classified_interpro_entries.rds"
)

INTERPRO_RELEASE <- "86.0"

SOURCE_BASE <- paste0(
  
  "https://ftp.ebi.ac.uk/pub/databases/",
  
  "interpro/releases/",
  
  INTERPRO_RELEASE,
  
  "/"
)

SOURCE_URLS <- paste0(
  
  SOURCE_BASE,
  
  c(
    "entry.list",
    "entry.list.gz"
  )
)

PRIMARY_ENTRY_TYPE <- "domain"

input_paths <- c(
  ANNOTATION_PATH,
  SEQUENCE_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  RAW_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Verify authoritative inputs
# ------------------------------------------------------------

annotation <- readRDS(
  ANNOTATION_PATH
)

sequences <- readRDS(
  SEQUENCE_PATH
)

stopifnot(
  
  isTRUE(
    
    annotation$validation_summary$
      archived_annotation_acquisition_complete
  ),
  
  isTRUE(
    
    sequences$validation_summary$
      protein_sequence_verification_complete
  )
)

proteins <- annotation$protein_reference

interpro <- annotation$interpro_annotated

pfam <- annotation$pfam_annotated

stopifnot(
  
  nrow(proteins) == 360L,
  
  nrow(interpro) == 7074L,
  
  nrow(pfam) == 1431L,
  
  all(
    
    interpro$feature_status ==
      "Valid feature interval"
  ),
  
  all(
    
    interpro$gene %in%
      proteins$gene
  ),
  
  all(
    
    interpro$coordinates_in_bounds
  ),
  
  all(
    
    interpro$transcript_matches
  ),
  
  all(
    
    interpro$feature_id_valid
  ),
  
  nrow(
    
    sequences$protein_sequences
    
  ) == 360L,
  
  all(
    
    sequences$protein_sequences$
      sequence_verified
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Download archived InterPro entry classifications
#
# Do not silently substitute the current release.
# Validate the downloaded schema before accepting it.
# ------------------------------------------------------------

read_entry_list <- function(path) {
  
  d <- readr::read_tsv(
    
    path,
    
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    
    show_col_types = FALSE,
    
    progress = FALSE
  )
  
  stopifnot(
    
    nrow(d) > 10000L,
    
    ncol(d) == 3L,
    
    nrow(readr::problems(d)) == 0L
  )
  
  normalised_names <- tolower(
    
    gsub(
      "[^A-Za-z0-9]+",
      "_",
      trimws(names(d))
    )
  )
  
  names(d) <- normalised_names
  
  required <- c(
    
    "entry_ac",
    
    "entry_type",
    
    "entry_name"
  )
  
  if (!all(required %in% names(d))) {
    
    stop(
      
      "Unexpected InterPro entry-list schema: ",
      
      paste(names(d), collapse = ", ")
    )
  }
  
  d <- d %>%
    
    dplyr::select(
      dplyr::all_of(required)
    ) %>%
    
    dplyr::transmute(
      
      feature_id =
        trimws(entry_ac),
      
      entry_type_raw =
        trimws(entry_type),
      
      entry_type =
        tolower(trimws(entry_type)),
      
      entry_name =
        trimws(entry_name)
    )
  
  stopifnot(
    
    !anyNA(d$feature_id),
    
    !anyNA(d$entry_type),
    
    all(
      
      grepl(
        "^IPR[0-9]+$",
        d$feature_id
      )
    ),
    
    !anyDuplicated(d$feature_id),
    
    all(nzchar(d$entry_type)),
    
    all(nzchar(d$entry_name)),
    
    PRIMARY_ENTRY_TYPE %in%
      d$entry_type
  )
  
  d
}

download_attempts <- list()

entry_catalogue <- NULL

entry_path <- NULL

source_url <- NULL

for (url in SOURCE_URLS) {
  
  candidate_path <- file.path(
    
    RAW_DIR,
    
    basename(url)
  )
  
  if (file.exists(candidate_path)) {
    
    candidate <- tryCatch(
      
      read_entry_list(candidate_path),
      
      error = function(e) e
    )
    
    if (!inherits(candidate, "error")) {
      
      entry_catalogue <- candidate
      
      entry_path <- candidate_path
      
      source_url <- url
      
      download_attempts[[length(download_attempts) + 1L]] <-
        
        tibble::tibble(
          
          url = url,
          
          status = "Existing resource validated",
          
          error = NA_character_
        )
      
      break
    }
    
    stop(
      
      "Existing classification file failed validation: ",
      
      candidate_path,
      
      "\n",
      
      conditionMessage(candidate)
    )
  }
  
  cat("\nAttempting:", url, "\n")
  
  temp_path <- tempfile(
    
    pattern = "interpro86_",
    
    tmpdir = RAW_DIR,
    
    fileext = if (
      grepl("\\.gz$", url)
    ) ".tsv.gz" else ".tsv"
  )
  
  old_timeout <- getOption("timeout")
  
  options(
    
    timeout = max(
      old_timeout,
      300
    )
  )
  
  candidate <- tryCatch({
    
    download_status <- utils::download.file(
      
      url,
      
      destfile = temp_path,
      
      mode = "wb",
      
      method = "libcurl",
      
      quiet = TRUE
    )
    
    stopifnot(
      
      download_status == 0L,
      
      file.exists(temp_path),
      
      file.info(temp_path)$size > 0
    )
    
    read_entry_list(temp_path)
    
  }, error = function(e) e,
  
  finally = options(
    timeout = old_timeout
  ))
  
  if (inherits(candidate, "error")) {
    
    download_attempts[[length(download_attempts) + 1L]] <-
      
      tibble::tibble(
        
        url = url,
        
        status = "Failed",
        
        error = conditionMessage(candidate)
      )
    
    if (file.exists(temp_path)) {
      
      unlink(temp_path)
    }
    
    next
  }
  
  stopifnot(
    
    file.rename(
      
      temp_path,
      
      candidate_path
    )
  )
  
  entry_catalogue <- candidate
  
  entry_path <- candidate_path
  
  source_url <- url
  
  download_attempts[[length(download_attempts) + 1L]] <-
    
    tibble::tibble(
      
      url = url,
      
      status = "Downloaded and validated",
      
      error = NA_character_
    )
  
  break
}

download_log <- dplyr::bind_rows(
  download_attempts
)

cat("\nCHECK 2: CLASSIFICATION RESOURCE RETRIEVAL\n")

print(
  download_log,
  n = Inf,
  width = Inf
)

readr::write_csv(
  
  download_log,
  
  file.path(
    
    QC_DIR,
    
    "08d2_classification_download_log.csv"
  )
)

if (is.null(entry_catalogue)) {
  
  stop(
    
    "Unable to retrieve the archived InterPro 86.0 ",
    
    "entry classification resource.\n",
    
    "No current-release fallback has been used."
  )
}

# ------------------------------------------------------------
# 4. Record permanent resource provenance
# ------------------------------------------------------------

entry_md5 <- unname(
  
  tools::md5sum(entry_path)
)

provenance <- tibble::tibble(
  
  coordinate_release =
    "Ensembl release 105",
  
  classification_release =
    INTERPRO_RELEASE,
  
  classification_role =
    "Historically reconciled InterPro entry classification",
  
  exact_ensembl_interpro_release_established =
    FALSE,
  
  source_url = source_url,
  
  local_file = entry_path,
  
  size_bytes =
    file.info(entry_path)$size,
  
  md5 = entry_md5,
  
  n_catalogue_entries =
    nrow(entry_catalogue)
)

cat("\nCHECK 3: CLASSIFICATION RESOURCE PROVENANCE\n")

print(
  provenance,
  width = Inf
)

catalogue_type_qc <- entry_catalogue %>%
  
  dplyr::count(
    
    entry_type,
    
    name = "n_entries",
    
    sort = TRUE
  )

cat("\nCHECK 4: INTERPRO CATALOGUE ENTRY TYPES\n")

print(
  
  catalogue_type_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 5. Classify every archived InterPro interval
#
# Preserve original coordinates and all annotations.
# Classification is accession-based, not inferred
# from free-text descriptions.
# ------------------------------------------------------------

classified_interpro <- interpro %>%
  
  dplyr::mutate(
    
    original_interval_row =
      dplyr::row_number()
  ) %>%
  
  dplyr::left_join(
    
    entry_catalogue,
    
    by = "feature_id"
  ) %>%
  
  dplyr::mutate(
    
    classification_available =
      
      !is.na(entry_type),
    
    primary_domain_eligible =
      
      classification_available &
      
      entry_type == PRIMARY_ENTRY_TYPE,
    
    classification_status =
      dplyr::case_when(
        
        !classification_available ~
          
          "Unclassified accession",
        
        primary_domain_eligible ~
          
          "Primary domain entry",
        
        TRUE ~
          
          "Other InterPro entry type"
      )
  )

stopifnot(
  
  nrow(classified_interpro) == 7074L,
  
  !anyDuplicated(
    
    classified_interpro$
      original_interval_row
  ),
  
  identical(
    
    classified_interpro$feature_id,
    
    interpro$feature_id
  ),
  
  identical(
    
    classified_interpro$feature_start,
    
    interpro$feature_start
  ),
  
  identical(
    
    classified_interpro$feature_end,
    
    interpro$feature_end
  ),
  
  !anyNA(
    
    classified_interpro$
      primary_domain_eligible
  )
)

# ------------------------------------------------------------
# 6. Accession-level classification inventory
# ------------------------------------------------------------

accession_inventory <- classified_interpro %>%
  
  dplyr::group_by(
    
    feature_id,
    
    entry_type,
    
    entry_name,
    
    classification_available,
    
    primary_domain_eligible,
    
    classification_status
  ) %>%
  
  dplyr::summarise(
    
    n_intervals =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_discordant_genes =
      
      dplyr::n_distinct(
        
        gene[group == "Discordant"]
      ),
    
    n_background_genes =
      
      dplyr::n_distinct(
        
        gene[group == "Background"]
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::arrange(
    
    classification_available,
    
    entry_type,
    
    feature_id
  )

stopifnot(
  
  !anyDuplicated(
    accession_inventory$feature_id
  ),
  
  sum(
    accession_inventory$n_intervals
  ) == 7074L
)

accession_qc <- accession_inventory %>%
  
  dplyr::group_by(
    
    classification_status,
    
    entry_type
  ) %>%
  
  dplyr::summarise(
    
    n_distinct_accessions =
      dplyr::n(),
    
    n_intervals =
      sum(n_intervals),
    
    .groups = "drop"
  )

cat("\nCHECK 5: ARCHIVED ACCESSION CLASSIFICATION\n")

print(
  
  accession_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Identify unclassified archived accessions
#
# Do not silently discard or classify by description.
# ------------------------------------------------------------

unclassified_accessions <-
  
  accession_inventory %>%
  
  dplyr::filter(
    
    !classification_available
  )

unclassified_intervals <-
  
  classified_interpro %>%
  
  dplyr::filter(
    
    !classification_available
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    versioned_protein_id,
    
    feature_id,
    
    interpro_short_description,
    
    interpro_description,
    
    feature_start,
    
    feature_end
  )

cat("\nCHECK 6: UNCLASSIFIED ARCHIVED ACCESSIONS\n")

print(
  
  unclassified_accessions,
  
  n = Inf,
  
  width = Inf
)

print(
  
  unclassified_intervals,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Annotation description consistency
#
# Description differences are reported, not treated
# as evidence that protein coordinates are invalid.
# Entry type is determined by accession.
# ------------------------------------------------------------

normalise_description <- function(x) {
  
  stringr::str_squish(
    
    tolower(
      
      as.character(x)
    )
  )
}

description_qc <- classified_interpro %>%
  
  dplyr::mutate(
    
    description_matches =
      
      classification_available &
      
      !is.na(interpro_description) &
      
      normalise_description(
        interpro_description
      ) ==
      
      normalise_description(
        entry_name
      )
  ) %>%
  
  dplyr::distinct(
    
    feature_id,
    
    interpro_description,
    
    entry_name,
    
    entry_type,
    
    classification_available,
    
    description_matches
  )

description_disagreements <-
  
  description_qc %>%
  
  dplyr::filter(
    
    classification_available,
    
    is.na(description_matches) |
      
      !description_matches
  )

description_summary <- tibble::tibble(
  
  n_distinct_description_records =
    nrow(description_qc),
  
  n_classified_description_records =
    
    sum(
      
      description_qc$
        classification_available
    ),
  
  n_description_matches =
    
    sum(
      
      description_qc$
        description_matches,
      
      na.rm = TRUE
    ),
  
  n_description_disagreements =
    nrow(description_disagreements)
)

cat("\nCHECK 7: ANNOTATION DESCRIPTION CONSISTENCY\n")

print(
  
  description_summary,
  
  width = Inf
)

print(
  
  head(
    
    description_disagreements,
    
    20
  ),
  
  n = 20,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Interval classification counts by group
#
# Descriptive inventory only.
# No statistical comparisons.
# ------------------------------------------------------------

interval_type_qc <- classified_interpro %>%
  
  dplyr::group_by(
    
    group,
    
    classification_status,
    
    entry_type
  ) %>%
  
  dplyr::summarise(
    
    n_intervals =
      dplyr::n(),
    
    n_distinct_accessions =
      dplyr::n_distinct(feature_id),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    .groups = "drop"
  )

cat("\nCHECK 8: INTERVAL CLASSIFICATION BY GROUP\n")

print(
  
  interval_type_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Define candidate primary domain intervals
#
# Retain exact intervals as retrieved from Ensembl.
# Redundancy and overlap are handled in Module 08d.3.
# ------------------------------------------------------------

primary_domain_intervals <-
  
  classified_interpro %>%
  
  dplyr::filter(
    
    primary_domain_eligible
  )

other_interpro_intervals <-
  
  classified_interpro %>%
  
  dplyr::filter(
    
    !primary_domain_eligible
  )

stopifnot(
  
  nrow(primary_domain_intervals) +
    
    nrow(other_interpro_intervals) ==
    
    7074L,
  
  all(
    
    primary_domain_intervals$entry_type ==
      
      PRIMARY_ENTRY_TYPE
  ),
  
  all(
    
    primary_domain_intervals$
      coordinates_in_bounds
  ),
  
  nrow(primary_domain_intervals) > 0L
)

# ------------------------------------------------------------
# 11. Protein-level domain annotation completeness
#
# Preserve all 360 representative proteins.
#
# No domain-type entry is not equivalent to
# biological absence of protein domains.
# ------------------------------------------------------------

per_gene_inventory <-
  
  classified_interpro %>%
  
  dplyr::group_by(
    
    gene,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_interpro_intervals =
      dplyr::n(),
    
    n_classified_intervals =
      
      sum(
        classification_available
      ),
    
    n_unclassified_intervals =
      
      sum(
        !classification_available
      ),
    
    n_domain_intervals =
      
      sum(
        primary_domain_eligible
      ),
    
    n_distinct_domain_ids =
      
      dplyr::n_distinct(
        
        feature_id[
          primary_domain_eligible
        ]
      ),
    
    n_other_classified_intervals =
      
      sum(
        
        classification_available &
          
          !primary_domain_eligible
      ),
    
    .groups = "drop"
  )

gene_completeness <- proteins %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    primary_position_evaluable
  ) %>%
  
  dplyr::left_join(
    
    per_gene_inventory,
    
    by = c(
      "gene",
      "group"
    )
  ) %>%
  
  dplyr::mutate(
    
    has_domain_annotation =
      
      n_domain_intervals > 0L,
    
    classification_complete =
      
      n_unclassified_intervals == 0L,
    
    domain_annotation_status =
      dplyr::case_when(
        
        !classification_complete ~
          
          "Unclassified entries require review",
        
        has_domain_annotation ~
          
          "Domain-type annotations available",
        
        TRUE ~
          
          "No domain-type annotations returned"
      )
  )

stopifnot(
  
  nrow(gene_completeness) == 360L,
  
  !anyDuplicated(
    gene_completeness$gene
  ),
  
  !anyNA(
    
    gene_completeness$
      n_interpro_intervals
  ),
  
  sum(
    
    gene_completeness$
      n_interpro_intervals
    
  ) == 7074L,
  
  all(
    
    gene_completeness$
      n_classified_intervals +
      
      gene_completeness$
      n_unclassified_intervals ==
      
      gene_completeness$
      n_interpro_intervals
  ),
  
  all(
    
    gene_completeness$
      n_domain_intervals +
      
      gene_completeness$
      n_other_classified_intervals ==
      
      gene_completeness$
      n_classified_intervals
  )
)

gene_completeness_qc <- gene_completeness %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_original_genes =
      dplyr::n(),
    
    n_fully_classified =
      
      sum(
        classification_complete
      ),
    
    n_with_domain_annotations =
      
      sum(
        has_domain_annotation
      ),
    
    n_without_domain_annotations =
      
      sum(
        !has_domain_annotation
      ),
    
    n_primary_position_evaluable =
      
      sum(
        primary_position_evaluable
      ),
    
    n_position_and_domain_evaluable =
      
      sum(
        
        primary_position_evaluable &
          
          has_domain_annotation &
          
          classification_complete
      ),
    
    n_domain_intervals =
      
      sum(n_domain_intervals),
    
    median_distinct_domain_ids =
      
      stats::median(
        
        n_distinct_domain_ids
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 9: PRIMARY DOMAIN ANNOTATION COMPLETENESS\n")

print(
  
  gene_completeness_qc,
  
  width = Inf
)

genes_without_domains <- gene_completeness %>%
  
  dplyr::filter(
    
    !has_domain_annotation |
      
      !classification_complete
  )

cat("\nCHECK 10: PROTEINS REQUIRING DOMAIN ANNOTATION REVIEW\n")

print(
  
  genes_without_domains %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      versioned_protein_id,
      
      primary_position_evaluable,
      
      n_interpro_intervals,
      
      n_domain_intervals,
      
      n_unclassified_intervals,
      
      domain_annotation_status
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 12. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08d2_classification_provenance.csv" =
    provenance,
  
  "08d2_catalogue_entry_types.csv" =
    catalogue_type_qc,
  
  "08d2_accession_inventory.csv" =
    accession_inventory,
  
  "08d2_accession_classification_summary.csv" =
    accession_qc,
  
  "08d2_unclassified_accessions.csv" =
    unclassified_accessions,
  
  "08d2_unclassified_intervals.csv" =
    unclassified_intervals,
  
  "08d2_description_consistency.csv" =
    description_summary,
  
  "08d2_description_disagreements.csv" =
    description_disagreements,
  
  "08d2_interval_type_summary.csv" =
    interval_type_qc,
  
  "08d2_gene_annotation_completeness.csv" =
    gene_completeness,
  
  "08d2_gene_annotation_completeness_summary.csv" =
    gene_completeness_qc,
  
  "08d2_genes_without_domain_annotations.csv" =
    genes_without_domains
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

# ------------------------------------------------------------
# 13. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(proteins),
  
  n_original_interpro_intervals =
    nrow(interpro),
  
  n_classified_intervals =
    
    sum(
      
      classified_interpro$
        classification_available
    ),
  
  n_distinct_archived_accessions =
    nrow(accession_inventory),
  
  n_unclassified_accessions =
    nrow(unclassified_accessions),
  
  n_unclassified_intervals =
    nrow(unclassified_intervals),
  
  n_primary_domain_intervals =
    nrow(primary_domain_intervals),
  
  n_other_intervals =
    nrow(other_interpro_intervals),
  
  n_genes_with_domain_annotations =
    
    sum(
      
      gene_completeness$
        has_domain_annotation
    ),
  
  n_genes_without_domain_annotations =
    
    sum(
      
      !gene_completeness$
        has_domain_annotation
    ),
  
  n_position_and_domain_evaluable =
    
    sum(
      
      gene_completeness$
        primary_position_evaluable &
        
        gene_completeness$
        has_domain_annotation &
        
        gene_completeness$
        classification_complete
    ),
  
  all_original_intervals_preserved =
    TRUE,
  
  exact_ensembl_interpro_release_established =
    FALSE,
  
  external_sequence_identity_verified =
    TRUE,
  
  classification_by_accession =
    TRUE,
  
  classification_inferred_from_description =
    FALSE,
  
  overlapping_features_merged =
    FALSE,
  
  new_hypothesis_tests_performed =
    FALSE,
  
  original_inputs_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(input_paths)
      ),
      
      input_md5
    )
)

validation_summary$
  interpro_classification_complete <-
  
  validation_summary$n_original_genes == 360L &
  
  validation_summary$
  n_original_interpro_intervals == 7074L &
  
  validation_summary$
  n_classified_intervals == 7074L &
  
  validation_summary$
  n_unclassified_accessions == 0L &
  
  validation_summary$
  n_unclassified_intervals == 0L &
  
  validation_summary$
  n_distinct_archived_accessions == 1182L &
  
  validation_summary$
  n_primary_domain_intervals == 3498L &
  
  validation_summary$
  n_genes_with_domain_annotations == 330L &
  
  description_summary$
  n_description_matches == 1182L &
  
  description_summary$
  n_description_disagreements == 0L &
  
  validation_summary$
  all_original_intervals_preserved &
  
  validation_summary$
  original_inputs_unchanged

readr::write_csv(
  
  validation_summary,
  
  file.path(
    
    QC_DIR,
    
    "08d2_validation_summary.csv"
  )
)

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 14. Save classification cache
#
# Do not sign off unresolved classifications.
# Proteins without domain-type annotations are allowed.
# ------------------------------------------------------------

if (
  
  !isTRUE(
    
    validation_summary$
    interpro_classification_complete
  )
  
) {
  
  stop(
    
    "InterPro classification requires review.\n",
    
    "Inspect CHECKS 5-11.\n",
    
    "All original annotations remain unchanged."
  )
}

result <- list(
  
  coordinate_release =
    "Ensembl release 105",
  
  classification_release =
    INTERPRO_RELEASE,
  
  primary_entry_type =
    PRIMARY_ENTRY_TYPE,
  
  interpretation = paste(
    
    "Domain classification uses archived",
    
    "InterPro accessions and a contemporaneous",
    
    "versioned entry catalogue.",
    
    "No domain annotation does not establish",
    
    "absence of biological protein domains."
  ),
  
  input_provenance = tibble::tibble(
    
    input_file = input_paths,
    
    md5 = input_md5
  ),
  
  classification_provenance =
    provenance,
  
  download_log =
    download_log,
  
  entry_catalogue =
    entry_catalogue,
  
  catalogue_type_qc =
    catalogue_type_qc,
  
  classified_interpro =
    classified_interpro,
  
  primary_domain_intervals =
    primary_domain_intervals,
  
  other_interpro_intervals =
    other_interpro_intervals,
  
  accession_inventory =
    accession_inventory,
  
  accession_qc =
    accession_qc,
  
  unclassified_accessions =
    unclassified_accessions,
  
  unclassified_intervals =
    unclassified_intervals,
  
  description_qc =
    description_qc,
  
  description_disagreements =
    description_disagreements,
  
  description_summary =
    description_summary,
  
  interval_type_qc =
    interval_type_qc,
  
  protein_reference =
    proteins,
  
  gene_completeness =
    gene_completeness,
  
  gene_completeness_qc =
    gene_completeness_qc,
  
  genes_without_domains =
    genes_without_domains,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08d2_classification_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  
  result,
  
  temporary_cache
)

stopifnot(
  
  file.rename(
    
    temporary_cache,
    
    OUTPUT_PATH
  ),
  
  file.exists(OUTPUT_PATH),
  
  identical(
    
    unname(
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

cat("\n============================================\n")

cat("INTERPRO ENTRY CLASSIFICATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nClassification release:",
  
  INTERPRO_RELEASE,
  
  "\n"
)

cat("Coordinate release: Ensembl 105\n")

cat("Representative proteins: 360\n")

cat("Original InterPro intervals preserved: 7074\n")

cat(
  
  "Primary domain intervals:",
  
  nrow(primary_domain_intervals),
  
  "\n"
)

cat(
  
  "Other InterPro intervals:",
  
  nrow(other_interpro_intervals),
  
  "\n"
)

cat("Unclassified accessions: 0\n")

cat("Overlapping intervals merged: FALSE\n")

cat("New hypothesis tests performed: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
