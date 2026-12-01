
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08d2a: HISTORICAL INTERPRO RELEASE RECONCILIATION
#
# Compare InterPro releases:
#   84.0
#   85.0
#   86.0
#   87.0
#
# Objectives:
#   1. Establish archived accession completeness.
#   2. Compare annotation descriptions.
#   3. Recover previously unclassified accessions.
#   4. Identify changes in entry type across releases.
#   5. Compare interval-level classification completeness.
#   6. Document selection of InterPro 86.0.
#
# Coordinate source:
#   Archived Ensembl release 105
#
# Classification resource:
#   InterPro release 86.0, selected following historical
#   catalogue reconciliation.
#
# Complete accession and description agreement supports
# historical compatibility but does not independently
# establish the exact InterPro release incorporated into
# Ensembl 105.
#
# No modification of existing analytical caches.
# No modification of domain coordinates.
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
RAW_DIR <- file.path(BASE_DIR, "raw")

ANNOTATION_PATH <- file.path(
  CACHE_DIR,
  "08_archived_domain_annotations.rds"
)

RELEASES <- c(
  "87.0",
  "86.0",
  "85.0",
  "84.0"
)

SELECTED_RELEASE <- "86.0"

UNRESOLVED_IDS <- c(
  "IPR011259",
  "IPR016021",
  "IPR024582",
  "IPR041159"
)

stopifnot(
  file.exists(ANNOTATION_PATH)
)

input_md5 <- unname(
  tools::md5sum(ANNOTATION_PATH)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative archived annotations
# ------------------------------------------------------------

annotation <- readRDS(
  ANNOTATION_PATH
)

stopifnot(
  isTRUE(
    annotation$validation_summary$
      archived_annotation_acquisition_complete
  )
)

interpro <- annotation$interpro_annotated

stopifnot(
  nrow(interpro) == 7074L,
  
  dplyr::n_distinct(
    interpro$feature_id
  ) == 1182L,
  
  all(
    interpro$feature_status ==
      "Valid feature interval"
  ),
  
  all(
    interpro$coordinates_in_bounds
  ),
  
  all(
    interpro$transcript_matches
  ),
  
  all(
    UNRESOLVED_IDS %in%
      interpro$feature_id
  )
)

# ------------------------------------------------------------
# 3. Establish archived accession reference
# ------------------------------------------------------------

archived_accessions <- interpro %>%
  
  dplyr::distinct(
    feature_id,
    interpro_description
  )

stopifnot(
  nrow(archived_accessions) == 1182L,
  
  !anyDuplicated(
    archived_accessions$feature_id
  ),
  
  !anyNA(
    archived_accessions$feature_id
  ),
  
  !anyNA(
    archived_accessions$interpro_description
  )
)

# ------------------------------------------------------------
# 4. Download and validate historical entry catalogues
#
# Existing validated resources are reused.
# New downloads are written to temporary files before
# promotion to the permanent raw resource directory.
# ------------------------------------------------------------

retrieve_catalogue <- function(release) {
  
  raw_dir <- file.path(
    RAW_DIR,
    paste0(
      "interpro_",
      sub("\\.0$", "", release)
    )
  )
  
  dir.create(
    raw_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  path <- file.path(
    raw_dir,
    "entry.list"
  )
  
  url <- paste0(
    "https://ftp.ebi.ac.uk/pub/databases/",
    "interpro/releases/",
    release,
    "/entry.list"
  )
  
  if (!file.exists(path)) {
    
    cat(
      "\nDownloading InterPro",
      release,
      "\n"
    )
    
    tmp <- tempfile(
      tmpdir = raw_dir,
      fileext = ".tsv"
    )
    
    old_timeout <- getOption("timeout")
    
    options(
      timeout = max(
        old_timeout,
        300
      )
    )
    
    status <- tryCatch({
      
      utils::download.file(
        url = url,
        destfile = tmp,
        mode = "wb",
        method = "libcurl",
        quiet = TRUE
      )
      
    }, error = function(e) e,
    
    finally = options(
      timeout = old_timeout
    ))
    
    if (inherits(status, "error")) {
      
      stop(
        "Download failed for release ",
        release,
        ": ",
        conditionMessage(status)
      )
    }
    
    stopifnot(
      status == 0L,
      
      file.exists(tmp),
      
      file.info(tmp)$size > 0
    )
    
    path_to_read <- tmp
    
  } else {
    
    cat(
      "\nReusing InterPro",
      release,
      "\n"
    )
    
    path_to_read <- path
  }
  
  d <- readr::read_tsv(
    
    path_to_read,
    
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    
    show_col_types = FALSE,
    
    progress = FALSE
  )
  
  names(d) <- tolower(
    
    gsub(
      "[^A-Za-z0-9]+",
      "_",
      trimws(names(d))
    )
  )
  
  stopifnot(
    
    nrow(d) > 10000L,
    
    ncol(d) == 3L,
    
    nrow(readr::problems(d)) == 0L,
    
    all(
      
      c(
        "entry_ac",
        "entry_type",
        "entry_name"
      ) %in% names(d)
    )
  )
  
  catalogue <- d %>%
    
    dplyr::transmute(
      
      feature_id =
        trimws(entry_ac),
      
      entry_type =
        tolower(trimws(entry_type)),
      
      entry_name =
        trimws(entry_name),
      
      release =
        .env$release
    )
  
  stopifnot(
    
    !anyDuplicated(
      catalogue$feature_id
    ),
    
    !anyNA(
      catalogue$feature_id
    ),
    
    !anyNA(
      catalogue$entry_type
    ),
    
    !anyNA(
      catalogue$entry_name
    ),
    
    all(
      nzchar(catalogue$entry_type)
    ),
    
    all(
      nzchar(catalogue$entry_name)
    ),
    
    all(
      grepl(
        "^IPR[0-9]+$",
        catalogue$feature_id
      )
    )
  )
  
  if (!file.exists(path)) {
    
    stopifnot(
      
      file.rename(
        path_to_read,
        path
      )
    )
  }
  
  list(
    
    catalogue = catalogue,
    
    provenance = tibble::tibble(
      
      release = release,
      
      source_url = url,
      
      local_file = path,
      
      size_bytes =
        file.info(path)$size,
      
      md5 = unname(
        tools::md5sum(path)
      ),
      
      n_entries =
        nrow(catalogue)
    )
  )
}

# ------------------------------------------------------------
# 5. Retrieve all four historical catalogues
# ------------------------------------------------------------

results <- lapply(
  
  RELEASES,
  
  function(release) {
    
    tryCatch(
      
      retrieve_catalogue(release),
      
      error = function(e) {
        
        cat(
          
          "\nFAILED RELEASE:",
          
          release,
          
          "\n",
          
          conditionMessage(e),
          
          "\n"
        )
        
        NULL
      }
    )
  }
)

names(results) <- RELEASES

successful_results <- Filter(
  Negate(is.null),
  results
)

stopifnot(
  "87.0" %in%
    names(successful_results)
)

catalogue_provenance <- dplyr::bind_rows(
  
  lapply(
    
    successful_results,
    
    function(x) x$provenance
  )
)

cat("\nCHECK 1: AVAILABLE HISTORICAL CATALOGUES\n")

print(
  catalogue_provenance,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Compare all archived accessions against each release
#
# Description normalisation is restricted to case
# and whitespace.
#
# Classification is determined by accession, not
# inferred from free-text descriptions.
# ------------------------------------------------------------

normalise_description <- function(x) {
  
  stringr::str_squish(
    
    tolower(
      as.character(x)
    )
  )
}

release_comparisons <- dplyr::bind_rows(
  
  lapply(
    
    successful_results,
    
    function(x) {
      
      archived_accessions %>%
        
        dplyr::left_join(
          
          x$catalogue,
          
          by = "feature_id"
        ) %>%
        
        dplyr::mutate(
          
          classification_release =
            x$provenance$release[[1]],
          
          classification_available =
            !is.na(entry_type),
          
          description_matches =
            
            classification_available &
            
            normalise_description(
              interpro_description
            ) ==
            
            normalise_description(
              entry_name
            )
        )
    }
  )
)

release_summary <- release_comparisons %>%
  
  dplyr::group_by(
    classification_release
  ) %>%
  
  dplyr::summarise(
    
    n_archived_accessions =
      dplyr::n(),
    
    n_classified =
      sum(classification_available),
    
    n_missing =
      sum(!classification_available),
    
    n_description_matches =
      
      sum(
        description_matches,
        na.rm = TRUE
      ),
    
    n_description_disagreements =
      
      sum(
        
        classification_available &
          
          !dplyr::coalesce(
            description_matches,
            FALSE
          )
      ),
    
    n_domain_accessions =
      
      sum(
        entry_type == "domain",
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 2: RELEASE COMPATIBILITY\n")

print(
  release_summary,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Recover the four previously missing accessions
# ------------------------------------------------------------

missing_accession_history <- release_comparisons %>%
  
  dplyr::filter(
    
    feature_id %in%
      UNRESOLVED_IDS
  ) %>%
  
  dplyr::select(
    
    feature_id,
    
    classification_release,
    
    interpro_description,
    
    entry_type,
    
    entry_name,
    
    classification_available,
    
    description_matches
  ) %>%
  
  dplyr::arrange(
    
    feature_id,
    
    classification_release
  )

cat("\nCHECK 3: FOUR UNRESOLVED ACCESSIONS\n")

print(
  
  missing_accession_history,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Identify changes in entry type across releases
#
# Restrict comparisons to releases in which the
# corresponding accession is present.
# ------------------------------------------------------------

type_history <- release_comparisons %>%
  
  dplyr::filter(
    classification_available
  ) %>%
  
  dplyr::group_by(
    feature_id
  ) %>%
  
  dplyr::summarise(
    
    n_releases_present =
      dplyr::n(),
    
    n_distinct_entry_types =
      dplyr::n_distinct(entry_type),
    
    entry_types = paste(
      
      sort(
        unique(entry_type)
      ),
      
      collapse = ";"
    ),
    
    .groups = "drop"
  )

type_conflicts <- type_history %>%
  
  dplyr::filter(
    
    n_distinct_entry_types > 1L
  )

type_conflict_details <- release_comparisons %>%
  
  dplyr::filter(
    
    feature_id %in%
      type_conflicts$feature_id
  ) %>%
  
  dplyr::select(
    
    feature_id,
    
    classification_release,
    
    entry_type,
    
    entry_name
  ) %>%
  
  dplyr::arrange(
    
    feature_id,
    
    classification_release
  )

cat("\nCHECK 4: ENTRY TYPE CHANGES ACROSS RELEASES\n")

cat(
  
  "Accessions with changing entry types:",
  
  nrow(type_conflicts),
  
  "\n"
)

print(
  type_conflict_details,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Compare interval-level classification coverage
#
# All 7074 archived InterPro intervals are retained.
#
# Group-level summaries are descriptive QC only.
# No variant-domain associations are examined.
# ------------------------------------------------------------

interval_coverage <- dplyr::bind_rows(
  
  lapply(
    
    successful_results,
    
    function(x) {
      
      interpro %>%
        
        dplyr::select(
          
          gene,
          
          group,
          
          feature_id,
          
          feature_start,
          
          feature_end
        ) %>%
        
        dplyr::left_join(
          
          x$catalogue,
          
          by = "feature_id"
        ) %>%
        
        dplyr::mutate(
          
          classification_release =
            x$provenance$release[[1]]
        ) %>%
        
        dplyr::group_by(
          
          classification_release,
          
          group
        ) %>%
        
        dplyr::summarise(
          
          n_original_intervals =
            dplyr::n(),
          
          n_classified_intervals =
            sum(!is.na(entry_type)),
          
          n_unclassified_intervals =
            sum(is.na(entry_type)),
          
          n_domain_intervals =
            
            sum(
              entry_type == "domain",
              na.rm = TRUE
            ),
          
          n_genes_with_domains =
            
            dplyr::n_distinct(
              
              gene[
                
                !is.na(entry_type) &
                  
                  entry_type == "domain"
              ]
            ),
          
          .groups = "drop"
        )
    }
  )
)

cat("\nCHECK 5: INTERVAL CLASSIFICATION BY RELEASE\n")

print(
  interval_coverage,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Identify remaining unresolved accessions
# ------------------------------------------------------------

remaining_missing <- release_comparisons %>%
  
  dplyr::filter(
    
    !classification_available
  ) %>%
  
  dplyr::select(
    
    classification_release,
    
    feature_id,
    
    interpro_description
  ) %>%
  
  dplyr::arrange(
    
    classification_release,
    
    feature_id
  )

cat("\nCHECK 6: REMAINING UNCLASSIFIED ACCESSIONS\n")

print(
  remaining_missing,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Validate the historical reconciliation
#
# These expected values were established by the
# initial historical catalogue diagnostic.
# ------------------------------------------------------------

stopifnot(
  
  length(successful_results) == 4L,
  
  setequal(
    names(successful_results),
    RELEASES
  ),
  
  nrow(release_comparisons) == 4728L,
  
  !anyDuplicated(
    
    release_comparisons[
      c(
        "feature_id",
        "classification_release"
      )
    ]
  ),
  
  nrow(type_history) == 1182L,
  
  nrow(type_conflicts) == 0L,
  
  nrow(missing_accession_history) == 16L
)

selected_release <- release_summary %>%
  
  dplyr::filter(
    
    classification_release ==
      SELECTED_RELEASE
  )

stopifnot(
  
  nrow(selected_release) == 1L,
  
  selected_release$n_archived_accessions ==
    1182L,
  
  selected_release$n_classified ==
    1182L,
  
  selected_release$n_missing ==
    0L,
  
  selected_release$n_description_matches ==
    1182L,
  
  selected_release$n_description_disagreements ==
    0L,
  
  selected_release$n_domain_accessions ==
    578L
)

# ------------------------------------------------------------
# 12. Validate selected catalogue provenance
# ------------------------------------------------------------

selected_provenance <- catalogue_provenance %>%
  
  dplyr::filter(
    
    release ==
      SELECTED_RELEASE
  )

stopifnot(
  
  nrow(selected_provenance) == 1L,
  
  selected_provenance$n_entries ==
    38913L,
  
  selected_provenance$size_bytes ==
    2102658,
  
  selected_provenance$md5 ==
    "f4c991171cf4b744f0a0c931a50b8110"
)

# ------------------------------------------------------------
# 13. Validate recovered historical classifications
# ------------------------------------------------------------

expected_recovered_types <- tibble::tibble(
  
  feature_id = c(
    
    "IPR011259",
    
    "IPR016021",
    
    "IPR024582",
    
    "IPR041159"
  ),
  
  expected_entry_type = c(
    
    "domain",
    
    "homologous_superfamily",
    
    "domain",
    
    "domain"
  )
)

recovered_classifications <-
  
  missing_accession_history %>%
  
  dplyr::filter(
    
    classification_release ==
      SELECTED_RELEASE
  ) %>%
  
  dplyr::left_join(
    
    expected_recovered_types,
    
    by = "feature_id"
  ) %>%
  
  dplyr::mutate(
    
    expected_type_matches =
      
      entry_type ==
      expected_entry_type
  )

stopifnot(
  
  nrow(recovered_classifications) == 4L,
  
  all(
    
    recovered_classifications$
      classification_available
  ),
  
  all(
    
    recovered_classifications$
      description_matches
  ),
  
  all(
    
    recovered_classifications$
      expected_type_matches
  )
)

# ------------------------------------------------------------
# 14. Validate interval-level classification
# ------------------------------------------------------------

selected_interval_coverage <- interval_coverage %>%
  
  dplyr::filter(
    
    classification_release ==
      SELECTED_RELEASE
  )

stopifnot(
  
  nrow(selected_interval_coverage) == 2L,
  
  sum(
    
    selected_interval_coverage$
      n_original_intervals
    
  ) == 7074L,
  
  sum(
    
    selected_interval_coverage$
      n_classified_intervals
    
  ) == 7074L,
  
  sum(
    
    selected_interval_coverage$
      n_unclassified_intervals
    
  ) == 0L,
  
  sum(
    
    selected_interval_coverage$
      n_domain_intervals
    
  ) == 3498L,
  
  sum(
    
    selected_interval_coverage$
      n_genes_with_domains
    
  ) == 330L
)

stopifnot(
  
  selected_interval_coverage$
    n_domain_intervals[
      
      selected_interval_coverage$
        group == "Discordant"
      
    ] == 403L,
  
  selected_interval_coverage$
    n_domain_intervals[
      
      selected_interval_coverage$
        group == "Background"
      
    ] == 3095L,
  
  selected_interval_coverage$
    n_genes_with_domains[
      
      selected_interval_coverage$
        group == "Discordant"
      
    ] == 31L,
  
  selected_interval_coverage$
    n_genes_with_domains[
      
      selected_interval_coverage$
        group == "Background"
      
    ] == 299L
)

# ------------------------------------------------------------
# 15. Document definitive classification release selection
#
# Selection is based on historical annotation
# compatibility, not observed variant associations.
# ------------------------------------------------------------

selection_decision <- tibble::tibble(
  
  selected_classification_release =
    SELECTED_RELEASE,
  
  coordinate_release =
    "Ensembl 105",
  
  selection_rationale = paste(
    
    "Complete archived accession coverage;",
    
    "complete normalised description agreement;",
    
    "no observed entry-type conflicts across",
    
    "the four evaluated releases."
  ),
  
  n_releases_evaluated =
    length(successful_results),
  
  n_archived_accessions =
    nrow(archived_accessions),
  
  n_matching_descriptions =
    selected_release$n_description_matches,
  
  n_unresolved_accessions =
    selected_release$n_missing,
  
  n_entry_type_conflicts =
    nrow(type_conflicts),
  
  n_domain_accessions =
    selected_release$n_domain_accessions,
  
  n_classified_intervals =
    
    sum(
      
      selected_interval_coverage$
        n_classified_intervals
    ),
  
  n_domain_intervals =
    
    sum(
      
      selected_interval_coverage$
        n_domain_intervals
    ),
  
  n_proteins_with_domain_annotations =
    
    sum(
      
      selected_interval_coverage$
        n_genes_with_domains
    ),
  
  exact_ensembl_interpro_release_established =
    FALSE,
  
  variant_associations_used_for_selection =
    FALSE,
  
  original_annotation_cache_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(ANNOTATION_PATH)
      ),
      
      input_md5
    )
)

stopifnot(
  
  isTRUE(
    
    selection_decision$
      original_annotation_cache_unchanged
  )
)

# ------------------------------------------------------------
# 16. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08d2a_historical_catalogue_provenance.csv" =
    catalogue_provenance,
  
  "08d2a_historical_release_compatibility.csv" =
    release_summary,
  
  "08d2a_accession_release_comparisons.csv" =
    release_comparisons,
  
  "08d2a_missing_accession_history.csv" =
    missing_accession_history,
  
  "08d2a_entry_type_history.csv" =
    type_history,
  
  "08d2a_entry_type_conflicts.csv" =
    type_conflicts,
  
  "08d2a_interval_classification_by_release.csv" =
    interval_coverage,
  
  "08d2a_remaining_missing_accessions.csv" =
    remaining_missing,
  
  "08d2a_classification_release_decision.csv" =
    selection_decision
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

qc_paths <- file.path(
  
  QC_DIR,
  
  names(qc_outputs)
)

stopifnot(
  
  length(qc_paths) == 9L,
  
  all(file.exists(qc_paths)),
  
  all(
    file.info(qc_paths)$size > 0
  ),
  
  identical(
    
    unname(
      tools::md5sum(ANNOTATION_PATH)
    ),
    
    input_md5
  )
)

# ------------------------------------------------------------
# 17. Final release selection summary
# ------------------------------------------------------------

cat("\nCHECK 7: DEFINITIVE RELEASE SELECTION\n")

print(
  selection_decision,
  width = Inf
)

cat("\nSelected catalogue provenance:\n")

print(
  selected_provenance,
  width = Inf
)

cat("\nRecovered historical classifications:\n")

print(
  
  recovered_classifications %>%
    
    dplyr::select(
      
      feature_id,
      
      entry_type,
      
      expected_entry_type,
      
      expected_type_matches
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\nSelected interval classification:\n")

print(
  selected_interval_coverage,
  n = Inf,
  width = Inf
)

cat("\nQC output files:\n")

print(qc_paths)

# ------------------------------------------------------------
# 18. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("HISTORICAL RELEASE RECONCILIATION COMPLETE\n")

cat("============================================\n")

cat("\nHistorical releases evaluated: 4\n")

cat("Selected classification release: InterPro 86.0\n")

cat("Archived coordinate release: Ensembl 105\n")

cat("Archived accessions: 1182\n")

cat("Successfully classified accessions: 1182\n")

cat("Matching normalised descriptions: 1182\n")

cat("Unclassified accessions: 0\n")

cat("Entry-type conflicts across releases: 0\n")

cat("Original InterPro intervals: 7074\n")

cat("Successfully classified intervals: 7074\n")

cat("Primary domain accessions: 578\n")

cat("Primary domain intervals: 3498\n")

cat("Other InterPro intervals: 3576\n")

cat("Proteins with domain annotations: 330\n")

cat("Proteins without domain annotations: 30\n")

cat("Historical reconciliation QC files saved: 9\n")

cat("Exact Ensembl InterPro release established: FALSE\n")

cat("Variant associations used for selection: FALSE\n")

cat("Analytical caches modified: FALSE\n")

cat("Domain coordinates modified: FALSE\n")

cat("Hypothesis tests performed: FALSE\n")

cat("Original annotation cache unchanged: TRUE\n")

cat("Historical release reconciliation validated: TRUE\n")

# ============================================================
# END OF SCRIPT
# ============================================================
