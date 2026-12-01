
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08c: ARCHIVED PROTEIN DOMAIN ANNOTATION ACQUISITION
#
# Ensembl release 105 / December 2021 archive
#
# Retrieve:
#   1. Exact transcript/protein identities
#   2. InterPro annotations
#   3. Pfam annotations
#   4. Archived protein translation sequences
#
# Preserve raw annotation intervals.
# Checkpoint successful queries.
# No biological hypothesis testing.
# No gene-symbol fallback.
# ============================================================

suppressPackageStartupMessages({
  library(biomaRt)
  library(dplyr)
  library(tibble)
  library(readr)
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
  "ensembl105_protein_features"
)

CHECKPOINT_DIR <- file.path(
  RAW_DIR,
  "checkpoints"
)

REFERENCE_PATH <- file.path(
  CACHE_DIR,
  "08_representative_proteins.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_archived_domain_annotations.rds"
)

BATCH_SIZE <- 30L

MAX_ATTEMPTS <- 3L

ENSEMBL_RELEASE <- 105L

EXPECTED_HOST <- "dec2021.archive.ensembl.org"

stopifnot(
  file.exists(REFERENCE_PATH)
)

reference_md5 <- unname(
  tools::md5sum(REFERENCE_PATH)
)

for (path in c(
  RAW_DIR,
  CHECKPOINT_DIR,
  QC_DIR
)) {
  
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ------------------------------------------------------------
# 2. Load authoritative protein reference
# ------------------------------------------------------------

reference <- readRDS(
  REFERENCE_PATH
)

stopifnot(
  
  isTRUE(
    reference$validation_summary$
      protein_reference_preparation_complete
  )
)

proteins <- reference$protein_reference %>%
  
  dplyr::arrange(gene)

stopifnot(
  
  nrow(proteins) == 360L,
  
  !anyDuplicated(proteins$gene),
  
  !anyDuplicated(proteins$protein_id),
  
  !anyDuplicated(
    proteins$versioned_protein_id
  ),
  
  !anyNA(
    proteins$versioned_protein_id
  ),
  
  all(
    proteins$versioned_identity_resolved
  ),
  
  sum(
    proteins$group == "Discordant"
  ) == 32L,
  
  sum(
    proteins$group == "Background"
  ) == 328L
)

cat("\nCHECK 1: PROTEIN REFERENCE VERIFIED\n")

# ------------------------------------------------------------
# 3. Connect to archived Ensembl release
# ------------------------------------------------------------

mart <- biomaRt::useEnsembl(
  
  biomart = "genes",
  
  dataset = "hsapiens_gene_ensembl",
  
  version = ENSEMBL_RELEASE
)

stopifnot(
  
  grepl(
    EXPECTED_HOST,
    mart@host,
    fixed = TRUE
  )
)

attributes <- biomaRt::listAttributes(
  mart
)

filters <- biomaRt::listFilters(
  mart
)

cat("\nCHECK 2: ARCHIVED SERVICE VERIFIED\n")

cat("Host:", mart@host, "\n")

cat(
  "biomaRt version:",
  as.character(
    packageVersion("biomaRt")
  ),
  "\n"
)

# ------------------------------------------------------------
# 4. Define independent query types
#
# Keep InterPro and Pfam queries separate to prevent
# Cartesian products between annotation resources.
# ------------------------------------------------------------

query_specs <- list(
  
  identity = c(
    
    "ensembl_gene_id",
    
    "ensembl_transcript_id",
    
    "ensembl_transcript_id_version",
    
    "ensembl_peptide_id",
    
    "ensembl_peptide_id_version"
  ),
  
  interpro = c(
    
    "ensembl_peptide_id",
    
    "ensembl_transcript_id",
    
    "interpro",
    
    "interpro_short_description",
    
    "interpro_description",
    
    "interpro_start",
    
    "interpro_end"
  ),
  
  pfam = c(
    
    "ensembl_peptide_id",
    
    "ensembl_transcript_id",
    
    "pfam",
    
    "pfam_start",
    
    "pfam_end"
  ),
  
  peptide = c(
    
    "ensembl_peptide_id",
    
    "ensembl_peptide_id_version",
    
    "peptide"
  )
)

stopifnot(
  
  all(
    unique(
      unlist(query_specs)
    ) %in% attributes$name
  ),
  
  "ensembl_peptide_id_version" %in%
    filters$name
)

# ------------------------------------------------------------
# 5. Build deterministic protein batches
# ------------------------------------------------------------

batch_number <- ceiling(
  
  seq_len(nrow(proteins)) /
    BATCH_SIZE
)

batches <- split(
  
  proteins$versioned_protein_id,
  
  batch_number
)

stopifnot(
  
  length(batches) == 12L,
  
  sum(lengths(batches)) == 360L,
  
  all(lengths(batches) == 30L),
  
  !anyDuplicated(
    unlist(batches)
  )
)

batch_manifest <- tibble::tibble(
  
  batch = seq_along(batches),
  
  n_proteins = lengths(batches),
  
  requested_proteins = vapply(
    
    batches,
    
    paste,
    
    collapse = ";",
    
    FUN.VALUE = character(1)
  )
)

cat("\nCHECK 3: QUERY BATCH MANIFEST\n")

print(
  
  batch_manifest %>%
    
    dplyr::select(
      batch,
      n_proteins
    ),
  
  n = Inf
)

# ------------------------------------------------------------
# 6. Checkpointed query helper
#
# Checkpoints are reused only when the protein IDs,
# attributes, archive host, query type and reference
# checksum match the current request exactly.
# ------------------------------------------------------------

query_batch <- function(
    query_type,
    batch_id,
    protein_ids
) {
  
  requested_attributes <-
    query_specs[[query_type]]
  
  checkpoint_path <- file.path(
    
    CHECKPOINT_DIR,
    
    sprintf(
      
      "%s_batch_%02d.rds",
      
      query_type,
      
      batch_id
    )
  )
  
  request <- list(
    
    query_type = query_type,
    
    batch = batch_id,
    
    protein_ids = protein_ids,
    
    attributes = requested_attributes,
    
    filter =
      "ensembl_peptide_id_version",
    
    release = ENSEMBL_RELEASE,
    
    host = mart@host,
    
    reference_md5 = reference_md5
  )
  
  if (file.exists(checkpoint_path)) {
    
    previous <- tryCatch(
      
      readRDS(checkpoint_path),
      
      error = function(e) NULL
    )
    
    if (
      
      !is.null(previous) &&
      
      identical(
        previous$request,
        request
      ) &&
      
      isTRUE(previous$success) &&
      
      is.data.frame(previous$data) &&
      
      identical(
        
        names(previous$data),
        
        requested_attributes
      )
    ) {
      
      cat(
        
        "[CHECKPOINT]",
        
        query_type,
        
        "batch", batch_id,
        
        "| rows:",
        
        nrow(previous$data),
        
        "\n"
      )
      
      return(previous)
    }
    
    stop(
      
      "Existing checkpoint is incompatible: ",
      
      checkpoint_path,
      
      "\nReview before replacing it."
    )
  }
  
  last_error <- NULL
  
  for (attempt in seq_len(MAX_ATTEMPTS)) {
    
    cat(
      
      "[QUERY]", query_type,
      
      "| batch", batch_id,
      
      "of", length(batches),
      
      "| attempt", attempt,
      
      "\n"
    )
    
    retrieved <- tryCatch(
      
      biomaRt::getBM(
        
        attributes =
          requested_attributes,
        
        filters =
          "ensembl_peptide_id_version",
        
        values = protein_ids,
        
        mart = mart,
        
        uniqueRows = TRUE,
        
        useCache = FALSE
      ),
      
      error = function(e) e
    )
    
    if (!inherits(retrieved, "error")) {
      
      stopifnot(is.data.frame(retrieved))
      
      if (!identical(
        names(retrieved),
        requested_attributes
      )) {
        
        cat("\nQUERY SCHEMA DISCREPANCY\n")
        
        cat("\nQuery type:", query_type, "\n")
        
        cat("Batch:", batch_id, "\n")
        
        cat("\nRequested attributes:\n")
        print(requested_attributes)
        
        cat("\nReturned column names:\n")
        print(names(retrieved))
        
        cat("\nMissing attributes:\n")
        print(
          setdiff(
            requested_attributes,
            names(retrieved)
          )
        )
        
        cat("\nUnexpected attributes:\n")
        print(
          setdiff(
            names(retrieved),
            requested_attributes
          )
        )
        
        cat("\nReturned dimensions:\n")
        print(dim(retrieved))
        
        if (
          
          !anyDuplicated(names(retrieved)) &&
          
          length(names(retrieved)) ==
          length(requested_attributes) &&
          
          setequal(
            names(retrieved),
            requested_attributes
          )
          
        ) {
          
          retrieved <- retrieved[
            ,
            requested_attributes,
            drop = FALSE
          ]
          
          cat(
            "\nColumn order corrected successfully.\n"
          )
          
        } else {
          
          stop(
            "Unexpected BioMart response schema. ",
            "Manual review required."
          )
        }
      }
      
      stopifnot(
        identical(
          names(retrieved),
          requested_attributes
        )
      )
      
      expected_stable <- sub(
        
        "\\.[0-9]+$",
        
        "",
        
        protein_ids
      )
      
      stopifnot(
        
        all(
          
          retrieved$ensembl_peptide_id %in%
            
            expected_stable
        )
      )
      
      result <- list(
        
        request = request,
        
        success = TRUE,
        
        retrieved_at =
          format(
            
            Sys.time(),
            
            tz = "UTC",
            
            usetz = TRUE
          ),
        
        attempts = attempt,
        
        data =
          tibble::as_tibble(retrieved)
      )
      
      temp_path <- tempfile(
        
        pattern = "query_",
        
        tmpdir = CHECKPOINT_DIR,
        
        fileext = ".rds"
      )
      
      saveRDS(result, temp_path)
      
      stopifnot(
        
        file.rename(
          
          temp_path,
          
          checkpoint_path
        )
      )
      
      cat(
        
        "[SUCCESS]", query_type,
        
        "| batch", batch_id,
        
        "| rows:", nrow(retrieved),
        
        "\n"
      )
      
      return(result)
    }
    
    last_error <- conditionMessage(
      retrieved
    )
    
    cat(
      "[ERROR]", last_error, "\n"
    )
    
    if (attempt < MAX_ATTEMPTS) {
      
      Sys.sleep(
        3 * attempt
      )
    }
  }
  
  stop(
    
    "Query failed after ",
    
    MAX_ATTEMPTS,
    
    " attempts: ",
    
    query_type,
    
    ", batch ",
    
    batch_id,
    
    "\n",
    
    last_error,
    
    "\nSuccessful earlier batches are preserved."
  )
}

# ------------------------------------------------------------
# 7. Execute one query type
# ------------------------------------------------------------

retrieve_resource <- function(query_type) {
  
  result <- lapply(
    
    seq_along(batches),
    
    function(i) {
      
      query_batch(
        
        query_type,
        
        i,
        
        batches[[i]]
      )
    }
  )
  
  data <- dplyr::bind_rows(
    
    lapply(
      
      result,
      
      function(x) x$data
    )
  )
  
  query_log <- dplyr::bind_rows(
    
    lapply(
      
      result,
      
      function(x) {
        
        tibble::tibble(
          
          query_type =
            x$request$query_type,
          
          batch =
            x$request$batch,
          
          n_requested_proteins =
            length(
              x$request$protein_ids
            ),
          
          n_returned_rows =
            nrow(x$data),
          
          n_returned_proteins =
            dplyr::n_distinct(
              
              x$data$ensembl_peptide_id
            ),
          
          successful =
            x$success,
          
          attempts =
            x$attempts,
          
          retrieved_at =
            x$retrieved_at
        )
      }
    )
  )
  
  stopifnot(
    
    nrow(query_log) ==
      length(batches),
    
    all(query_log$successful),
    
    sum(
      query_log$n_requested_proteins
    ) == 360L
  )
  
  list(
    
    data = data,
    
    query_log = query_log
  )
}

# ------------------------------------------------------------
# 8. Retrieve exact protein identities first
# ------------------------------------------------------------

cat("\nRETRIEVING ARCHIVED PROTEIN IDENTITIES\n")

identity_result <- retrieve_resource(
  "identity"
)

identity_raw <- identity_result$data

stopifnot(
  
  nrow(identity_raw) == 360L,
  
  !anyDuplicated(
    identity_raw$ensembl_peptide_id
  ),
  
  !anyDuplicated(
    identity_raw$ensembl_peptide_id_version
  )
)

identity_reconciliation <- proteins %>%
  
  dplyr::select(
    
    gene,
    
    gene_id,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    protein_id,
    
    versioned_protein_id,
    
    protein_length_aa
  ) %>%
  
  dplyr::left_join(
    
    identity_raw,
    
    by = c(
      
      "protein_id" =
        "ensembl_peptide_id"
    )
  ) %>%
  
  dplyr::mutate(
    
    gene_matches =
      
      sub(
        "\\.[0-9]+$",
        "",
        gene_id
      ) == ensembl_gene_id,
    
    transcript_matches =
      
      transcript ==
      ensembl_transcript_id,
    
    transcript_version_matches =
      
      archived_transcript_id ==
      ensembl_transcript_id_version,
    
    protein_version_matches =
      
      versioned_protein_id ==
      ensembl_peptide_id_version,
    
    all_identifiers_match =
      
      gene_matches &
      
      transcript_matches &
      
      transcript_version_matches &
      
      protein_version_matches
  )

identity_qc <- identity_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_gene_matches =
      sum(gene_matches),
    
    n_transcript_matches =
      sum(transcript_matches),
    
    n_transcript_version_matches =
      sum(transcript_version_matches),
    
    n_protein_version_matches =
      sum(protein_version_matches),
    
    n_all_identifiers_match =
      sum(all_identifiers_match),
    
    .groups = "drop"
  )

cat("\nCHECK 4: FULL IDENTIFIER RECONCILIATION\n")

print(
  identity_qc,
  width = Inf
)

readr::write_csv(
  
  identity_reconciliation,
  
  file.path(
    
    QC_DIR,
    
    "08c_archived_identity_reconciliation.csv"
  )
)

stopifnot(
  
  nrow(identity_reconciliation) ==
    360L,
  
  all(
    identity_reconciliation$
      all_identifiers_match
  )
)

# ------------------------------------------------------------
# 9. Retrieve InterPro and Pfam annotations
# ------------------------------------------------------------

cat("\nRETRIEVING INTERPRO FEATURES\n")

interpro_result <- retrieve_resource(
  "interpro"
)

cat("\nRETRIEVING PFAM FEATURES\n")

pfam_result <- retrieve_resource(
  "pfam"
)

interpro_raw <- interpro_result$data

pfam_raw <- pfam_result$data

stopifnot(
  
  nrow(interpro_raw) > 0L,
  
  nrow(pfam_raw) > 0L
)

# ------------------------------------------------------------
# 10. Retrieve archived peptide sequences
#
# These will be compared with the official
# GENCODE v39 FASTA in Module 08d.
# ------------------------------------------------------------

cat("\nRETRIEVING ARCHIVED PEPTIDE SEQUENCES\n")

peptide_result <- retrieve_resource(
  "peptide"
)

peptide_raw <- peptide_result$data

stopifnot(
  
  nrow(peptide_raw) == 360L,
  
  !anyDuplicated(
    peptide_raw$ensembl_peptide_id
  ),
  
  !anyDuplicated(
    peptide_raw$ensembl_peptide_id_version
  )
)

# ------------------------------------------------------------
# 11. Validate archived peptide lengths
# ------------------------------------------------------------

sequence_reference <- proteins %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    protein_id,
    
    versioned_protein_id,
    
    protein_length_aa
  ) %>%
  
  dplyr::left_join(
    
    peptide_raw,
    
    by = c(
      
      "protein_id" =
        "ensembl_peptide_id"
    )
  ) %>%
  
  dplyr::mutate(
    
    peptide_sequence =
      
      toupper(
        trimws(peptide)
      ),
    
    terminal_stop_present =
      
      grepl(
        "\\*$",
        peptide_sequence
      ),
    
    # Remove a single terminal stop symbol
    # if included in the exported translation.
    
    peptide_sequence =
      
      sub(
        
        "\\*$",
        
        "",
        
        peptide_sequence
      ),
    
    retrieved_protein_length =
      
      nchar(peptide_sequence),
    
    protein_version_matches =
      
      versioned_protein_id ==
      ensembl_peptide_id_version,
    
    protein_length_matches =
      
      protein_length_aa ==
      retrieved_protein_length,
    
    sequence_available =
      
      !is.na(peptide_sequence) &
      
      nzchar(peptide_sequence) &
      
      grepl(
        
        "^[A-Z]+$",
        
        peptide_sequence
      ),
    
    internal_stop_present =
      
      grepl(
        
        "\\*",
        
        peptide_sequence
      ),
    
    sequence_check_pass =
      
      sequence_available &
      
      protein_version_matches &
      
      protein_length_matches &
      
      !internal_stop_present
  )

sequence_qc <- sequence_reference %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_sequences_available =
      sum(sequence_available),
    
    n_version_matches =
      sum(protein_version_matches),
    
    n_length_matches =
      sum(protein_length_matches),
    
    n_terminal_stop_symbols =
      sum(terminal_stop_present),
    
    n_internal_stop_symbols =
      sum(internal_stop_present),
    
    n_sequence_checks_pass =
      sum(sequence_check_pass),
    
    .groups = "drop"
  )

cat("\nCHECK 5: ARCHIVED PEPTIDE LENGTH VALIDATION\n")

print(
  sequence_qc,
  width = Inf
)

sequence_problems <- sequence_reference %>%
  
  dplyr::filter(
    
    is.na(sequence_check_pass) |
      
      !sequence_check_pass
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    retrieved_protein_length,
    
    sequence_available,
    
    protein_version_matches,
    
    protein_length_matches,
    
    internal_stop_present
  )

readr::write_csv(
  
  sequence_problems,
  
  file.path(
    
    QC_DIR,
    
    "08c_peptide_sequence_problems.csv"
  )
)

# ------------------------------------------------------------
# 12. Annotate returned features with target identities
#
# No merging, clipping, reversing, imputation,
# or removal of raw annotation records.
# ------------------------------------------------------------

validate_features <- function(
    raw_data,
    resource
) {
  
  if (resource == "InterPro") {
    
    id_col <- "interpro"
    
    start_col <- "interpro_start"
    
    end_col <- "interpro_end"
    
  } else if (resource == "Pfam") {
    
    id_col <- "pfam"
    
    start_col <- "pfam_start"
    
    end_col <- "pfam_end"
    
  } else {
    
    stop("Unknown annotation resource.")
  }
  
  feature_pattern <- if (resource == "InterPro") {
    
    "^IPR[0-9]+$"
    
  } else {
    
    "^PF[0-9]+(\\.[0-9]+)?$"
  }
  
  annotated <- raw_data %>%
    
    dplyr::left_join(
      
      proteins %>%
        
        dplyr::select(
          
          gene,
          
          group,
          
          transcript,
          
          protein_id,
          
          versioned_protein_id,
          
          protein_length_aa
        ),
      
      by = c(
        
        "ensembl_peptide_id" =
          "protein_id"
      )
    ) %>%
    
    dplyr::mutate(
      
      resource = resource,
      
      feature_id =
        
        as.character(.data[[id_col]]),
      
      feature_start =
        
        suppressWarnings(
          
          as.numeric(
            .data[[start_col]]
          )
        ),
      
      feature_end =
        
        suppressWarnings(
          
          as.numeric(
            .data[[end_col]]
          )
        ),
      
      feature_present =
        
        !is.na(feature_id) &
        
        nzchar(trimws(feature_id)),
      
      feature_id_valid =
        
        feature_present &
        
        grepl(
          
          .env$feature_pattern,
          
          feature_id
        ),
      
      transcript_matches =
        
        !is.na(transcript) &
        
        transcript ==
        ensembl_transcript_id,
      
      coordinates_integer =
        
        is.finite(feature_start) &
        
        is.finite(feature_end) &
        
        feature_start ==
        floor(feature_start) &
        
        feature_end ==
        floor(feature_end),
      
      coordinates_in_bounds =
        
        coordinates_integer &
        
        feature_start >= 1 &
        
        feature_end >= feature_start &
        
        feature_end <= protein_length_aa,
      
      feature_status = dplyr::case_when(
        
        is.na(gene) ~
          
          "Unknown protein identity",
        
        !transcript_matches ~
          
          "Transcript identity mismatch",
        
        !feature_present &
          
          is.na(feature_start) &
          
          is.na(feature_end) ~
          
          "Empty annotation row",
        
        !feature_present ~
          
          "Missing feature identifier",
        
        !feature_id_valid ~
          
          "Invalid feature identifier",
        
        !coordinates_in_bounds ~
          
          "Invalid feature coordinates",
        
        TRUE ~
          
          "Valid feature interval"
      )
    )
  
  stopifnot(
    
    nrow(annotated) == nrow(raw_data),
    
    !anyNA(
      annotated$feature_status
    )
  )
  
  annotated
}

interpro_annotated <- validate_features(
  
  interpro_raw,
  
  "InterPro"
)

pfam_annotated <- validate_features(
  
  pfam_raw,
  
  "Pfam"
)

feature_inventory <- dplyr::bind_rows(
  
  interpro_annotated %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      resource,
      
      feature_id,
      
      feature_start,
      
      feature_end,
      
      feature_status
    ),
  
  pfam_annotated %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      resource,
      
      feature_id,
      
      feature_start,
      
      feature_end,
      
      feature_status
    )
)

feature_status_qc <- feature_inventory %>%
  
  dplyr::count(
    
    resource,
    
    group,
    
    feature_status,
    
    name = "n_rows"
  )

cat("\nCHECK 6: FEATURE INTERVAL VALIDATION\n")

print(
  
  feature_status_qc,
  
  n = Inf,
  
  width = Inf
)

invalid_features <- feature_inventory %>%
  
  dplyr::filter(
    
    !feature_status %in%
      
      c(
        
        "Valid feature interval",
        
        "Empty annotation row"
      )
  )

# ------------------------------------------------------------
# 13. Annotation completeness for all 360 proteins
#
# A completed query with no returned feature is NOT
# equivalent to evidence that the protein has no
# biological domains.
# ------------------------------------------------------------

resource_completeness <- function(
    annotated,
    resource
) {
  
  counts <- annotated %>%
    
    dplyr::group_by(gene) %>%
    
    dplyr::summarise(
      
      n_returned_rows =
        dplyr::n(),
      
      n_valid_intervals =
        
        sum(
          
          feature_status ==
            "Valid feature interval"
        ),
      
      n_empty_rows =
        
        sum(
          
          feature_status ==
            "Empty annotation row"
        ),
      
      n_invalid_rows =
        
        sum(
          
          !feature_status %in%
            
            c(
              
              "Valid feature interval",
              
              "Empty annotation row"
            )
        ),
      
      n_distinct_feature_ids =
        
        dplyr::n_distinct(
          
          feature_id[
            
            feature_status ==
              "Valid feature interval"
          ]
        ),
      
      .groups = "drop"
    )
  
  proteins %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      transcript,
      
      protein_id,
      
      versioned_protein_id,
      
      protein_length_aa,
      
      primary_position_evaluable
    ) %>%
    
    dplyr::left_join(
      
      counts,
      
      by = "gene"
    ) %>%
    
    dplyr::mutate(
      
      dplyr::across(
        
        c(
          
          n_returned_rows,
          
          n_valid_intervals,
          
          n_empty_rows,
          
          n_invalid_rows,
          
          n_distinct_feature_ids
        ),
        
        ~ dplyr::coalesce(.x, 0L)
      ),
      
      resource = resource,
      
      query_completed = TRUE,
      
      annotation_status =
        dplyr::case_when(
          
          n_invalid_rows > 0L ~
            
            "Annotation requires review",
          
          n_valid_intervals > 0L ~
            
            "Feature intervals retrieved",
          
          TRUE ~
            
            "No feature intervals returned"
        )
    )
}

completeness <- dplyr::bind_rows(
  
  resource_completeness(
    
    interpro_annotated,
    
    "InterPro"
  ),
  
  resource_completeness(
    
    pfam_annotated,
    
    "Pfam"
  )
)

stopifnot(
  
  nrow(completeness) == 720L,
  
  !anyDuplicated(
    
    completeness[
      c("gene", "resource")
    ]
  )
)

completeness_qc <- completeness %>%
  
  dplyr::group_by(
    
    resource,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_original_genes =
      dplyr::n(),
    
    n_with_features =
      
      sum(
        n_valid_intervals > 0L
      ),
    
    n_without_returned_features =
      
      sum(
        
        annotation_status ==
          "No feature intervals returned"
      ),
    
    n_requiring_review =
      
      sum(
        
        annotation_status ==
          "Annotation requires review"
      ),
    
    n_valid_intervals =
      sum(n_valid_intervals),
    
    n_distinct_feature_ids_per_gene_median =
      
      stats::median(
        n_distinct_feature_ids
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 7: ANNOTATION COMPLETENESS\n")

print(
  completeness_qc,
  width = Inf
)

missing_features <- completeness %>%
  
  dplyr::filter(
    
    annotation_status !=
      "Feature intervals retrieved"
  )

cat("\nCHECK 8: PROTEINS REQUIRING ANNOTATION REVIEW\n")

print(
  
  missing_features %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      resource,
      
      versioned_protein_id,
      
      primary_position_evaluable,
      
      annotation_status
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 14. Reconcile pilot results
#
# The original successful pilot yielded:
#   InterPro: 99 rows
#   Pfam: 18 rows
#
# Compare these counts against the full acquisition.
# Full interval-level equality can additionally be
# checked if the original pilot objects remain
# available in the R session.
# ------------------------------------------------------------

PILOT_GENES <- c(
  
  "CHD4",
  
  "KMT2C",
  
  "HDAC4"
)

pilot_qc <- tibble::tibble(
  
  resource = c(
    
    "InterPro",
    
    "Pfam"
  ),
  
  expected_pilot_rows = c(
    
    99L,
    
    18L
  ),
  
  retrieved_pilot_rows = c(
    
    sum(
      
      interpro_annotated$gene %in%
        PILOT_GENES
    ),
    
    sum(
      
      pfam_annotated$gene %in%
        PILOT_GENES
    )
  )
) %>%
  
  dplyr::mutate(
    
    pilot_count_matches =
      
      expected_pilot_rows ==
      retrieved_pilot_rows
  )

cat("\nCHECK 9: PILOT COUNT RECONCILIATION\n")

print(
  pilot_qc,
  width = Inf
)

# ------------------------------------------------------------
# 15. Preserve raw annotation records
# ------------------------------------------------------------

raw_outputs <- list(
  
  "ensembl105_protein_identity.csv" =
    identity_raw,
  
  "ensembl105_interpro_features.csv" =
    interpro_raw,
  
  "ensembl105_pfam_features.csv" =
    pfam_raw,
  
  "ensembl105_peptide_sequences.csv" =
    peptide_raw
)

for (nm in names(raw_outputs)) {
  
  readr::write_csv(
    
    raw_outputs[[nm]],
    
    file.path(
      RAW_DIR,
      nm
    )
  )
}

raw_paths <- file.path(
  
  RAW_DIR,
  
  names(raw_outputs)
)

stopifnot(
  
  all(file.exists(raw_paths)),
  
  all(
    file.info(raw_paths)$size > 0
  )
)

raw_provenance <- tibble::tibble(
  
  resource_file =
    raw_paths,
  
  archive_host =
    mart@host,
  
  ensembl_release =
    ENSEMBL_RELEASE,
  
  file_size_bytes =
    file.info(raw_paths)$size,
  
  md5 =
    unname(
      tools::md5sum(raw_paths)
    )
)

# ------------------------------------------------------------
# 16. Query log
# ------------------------------------------------------------

query_log <- dplyr::bind_rows(
  
  identity_result$query_log,
  
  interpro_result$query_log,
  
  pfam_result$query_log,
  
  peptide_result$query_log
)

stopifnot(
  
  nrow(query_log) == 48L,
  
  all(query_log$successful),
  
  sum(
    query_log$n_requested_proteins
  ) == 1440L
)

cat("\nCHECK 10: QUERY COMPLETION\n")

print(
  
  query_log %>%
    
    dplyr::group_by(query_type) %>%
    
    dplyr::summarise(
      
      n_batches =
        dplyr::n(),
      
      n_requested_proteins =
        sum(n_requested_proteins),
      
      n_returned_rows =
        sum(n_returned_rows),
      
      n_successful_batches =
        sum(successful),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 17. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  ensembl_release =
    ENSEMBL_RELEASE,
  
  n_original_genes =
    nrow(proteins),
  
  n_exact_identity_matches =
    
    sum(
      
      identity_reconciliation$
        all_identifiers_match,
      
      na.rm = TRUE
    ),
  
  n_archived_peptides =
    nrow(peptide_raw),
  
  n_peptide_checks_pass =
    
    sum(
      
      sequence_reference$
        sequence_check_pass,
      
      na.rm = TRUE
    ),
  
  n_interpro_raw_rows =
    nrow(interpro_raw),
  
  n_pfam_raw_rows =
    nrow(pfam_raw),
  
  n_invalid_feature_rows =
    nrow(invalid_features),
  
  n_completeness_records =
    nrow(completeness),
  
  n_successful_queries =
    sum(query_log$successful),
  
  n_expected_queries =
    48L,
  
  all_pilot_counts_match =
    all(pilot_qc$pilot_count_matches),
  
  feature_entry_types_classified =
    FALSE,
  
  overlapping_features_merged =
    FALSE,
  
  external_sequence_identity_verified =
    FALSE,
  
  gene_symbol_fallback_used =
    FALSE,
  
  new_hypothesis_tests_performed =
    FALSE,
  
  original_reference_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(REFERENCE_PATH)
      ),
      
      reference_md5
    )
)

validation_summary$
  archived_annotation_acquisition_complete <-
  
  validation_summary$
  n_original_genes == 360L &
  
  validation_summary$
  n_exact_identity_matches == 360L &
  
  validation_summary$
  n_archived_peptides == 360L &
  
  validation_summary$
  n_peptide_checks_pass == 360L &
  
  validation_summary$
  n_invalid_feature_rows == 0L &
  
  validation_summary$
  n_completeness_records == 720L &
  
  validation_summary$
  n_successful_queries == 48L &
  
  validation_summary$
  all_pilot_counts_match &
  
  validation_summary$
  original_reference_unchanged

# ------------------------------------------------------------
# 18. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08c_batch_manifest.csv" =
    batch_manifest,
  
  "08c_identity_summary.csv" =
    identity_qc,
  
  "08c_peptide_sequence_qc.csv" =
    sequence_qc,
  
  "08c_feature_status_qc.csv" =
    feature_status_qc,
  
  "08c_invalid_feature_intervals.csv" =
    invalid_features,
  
  "08c_annotation_completeness.csv" =
    completeness,
  
  "08c_annotation_completeness_summary.csv" =
    completeness_qc,
  
  "08c_proteins_without_features.csv" =
    missing_features,
  
  "08c_pilot_reconciliation.csv" =
    pilot_qc,
  
  "08c_query_log.csv" =
    query_log,
  
  "08c_raw_resource_provenance.csv" =
    raw_provenance,
  
  "08c_validation_summary.csv" =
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

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 19. Require complete acquisition validation
#
# Proteins without returned annotations are allowed.
# Failed queries, conflicting identities, invalid
# intervals and peptide-length mismatches are not
# silently accepted.
# ------------------------------------------------------------

if (
  
  !isTRUE(
    
    validation_summary$
    archived_annotation_acquisition_complete
  )
) {
  
  stop(
    
    "Archived annotation acquisition requires review.\n",
    
    "Inspect CHECKS 4-11 and exported QC records.\n",
    
    "Raw resources and successful checkpoints preserved."
  )
}

# ------------------------------------------------------------
# 20. Save acquisition cache
# ------------------------------------------------------------

result <- list(
  
  annotation_release =
    "Ensembl release 105 / December 2021",
  
  archive_host =
    mart@host,
  
  biomaRt_version =
    
    as.character(
      
      packageVersion("biomaRt")
    ),
  
  analytical_population =
    "All 360 primary representative proteins",
  
  interpretation = paste(
    
    "Archived protein features retrieved",
    
    "without classification or interval merging.",
    
    "No returned features does not establish",
    
    "absence of biological protein domains."
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      REFERENCE_PATH,
    
    md5 =
      reference_md5
  ),
  
  raw_provenance =
    raw_provenance,
  
  parameters = list(
    
    batch_size =
      BATCH_SIZE,
    
    max_attempts =
      MAX_ATTEMPTS,
    
    query_specs =
      query_specs
  ),
  
  protein_reference =
    proteins,
  
  identity_raw =
    identity_raw,
  
  identity_reconciliation =
    identity_reconciliation,
  
  identity_qc =
    identity_qc,
  
  peptide_raw =
    peptide_raw,
  
  sequence_reference =
    sequence_reference,
  
  sequence_qc =
    sequence_qc,
  
  sequence_problems =
    sequence_problems,
  
  interpro_raw =
    interpro_raw,
  
  pfam_raw =
    pfam_raw,
  
  interpro_annotated =
    interpro_annotated,
  
  pfam_annotated =
    pfam_annotated,
  
  feature_status_qc =
    feature_status_qc,
  
  invalid_features =
    invalid_features,
  
  completeness =
    completeness,
  
  completeness_qc =
    completeness_qc,
  
  missing_features =
    missing_features,
  
  pilot_qc =
    pilot_qc,
  
  batch_manifest =
    batch_manifest,
  
  query_log =
    query_log,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08c_archived_annotations_",
  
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
      tools::md5sum(REFERENCE_PATH)
    ),
    
    reference_md5
  )
)

cat("\n============================================\n")

cat("ARCHIVED DOMAIN ANNOTATION ACQUISITION COMPLETE\n")

cat("============================================\n")

cat("\nRepresentative proteins: 360\n")

cat("Exact archived identity matches: 360\n")

cat("Archived peptide checks passed: 360\n")

cat(
  
  "InterPro raw annotation rows:",
  
  nrow(interpro_raw),
  
  "\n"
)

cat(
  
  "Pfam raw annotation rows:",
  
  nrow(pfam_raw),
  
  "\n"
)

cat("Successful archived queries: 48\n")

cat("Invalid annotation rows: 0\n")

cat("Feature classification performed: FALSE\n")

cat("Overlapping features merged: FALSE\n")

cat("External sequence identity verified: FALSE\n")

cat("New hypothesis tests performed: FALSE\n")

cat("Original protein reference unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
