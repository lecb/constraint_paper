
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08d.1: EXACT PROTEIN SEQUENCE VERIFICATION
#
# Compare:
#   Archived Ensembl release 105 peptide sequences
#   Official GENCODE v39 translation FASTA
#
# Additionally verify reference amino acids for all
# 2912 primary stop-gained SNVs.
#
# No domain filtering.
# No new statistical comparisons.
# No modification of existing analytical caches.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(stringr)
  library(Biostrings)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gencode_v39"
)

ANNOTATION_PATH <- file.path(
  CACHE_DIR,
  "08_archived_domain_annotations.rds"
)

POSITION_PATH <- file.path(
  CACHE_DIR,
  "07_primary_truncation_positions.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_verified_protein_sequences.rds"
)

FASTA_URL <- paste0(
  
  "https://ftp.ebi.ac.uk/pub/databases/",
  
  "gencode/Gencode_human/release_39/",
  
  "gencode.v39.pc_translations.fa.gz"
)

FASTA_PATH <- file.path(
  
  RAW_DIR,
  
  "gencode.v39.pc_translations.fa.gz"
)

input_paths <- c(
  ANNOTATION_PATH,
  POSITION_PATH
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
# 2. Load validated analytical inputs
# ------------------------------------------------------------

annotation <- readRDS(
  ANNOTATION_PATH
)

positions <- readRDS(
  POSITION_PATH
)

stopifnot(
  
  isTRUE(
    
    annotation$validation_summary$
      archived_annotation_acquisition_complete
  )
)

reference <- annotation$sequence_reference

primary_variants <- positions$validated_variants

stopifnot(
  
  nrow(reference) == 360L,
  
  nrow(primary_variants) == 2912L,
  
  !anyDuplicated(reference$gene),
  
  !anyDuplicated(
    reference$versioned_protein_id
  ),
  
  all(
    reference$sequence_check_pass
  ),
  
  all(
    
    c(
      
      "requested_gene",
      
      "requested_transcript",
      
      "variant_id",
      
      "ENSP_stable",
      
      "aa_position",
      
      "hgvs_reference_aa",
      
      "protein_length_aa"
      
    ) %in% names(primary_variants)
  )
)

cat("\nCHECK 1: ANALYTICAL INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Download official GENCODE v39 translations
#
# Existing files are reused.
# New downloads are written to a temporary location.
# ------------------------------------------------------------

if (!file.exists(FASTA_PATH)) {
  
  cat("\nDownloading GENCODE v39 translations...\n")
  
  temporary_fasta <- tempfile(
    
    pattern = "gencode_v39_",
    
    tmpdir = RAW_DIR,
    
    fileext = ".fa.gz"
  )
  
  old_timeout <- getOption("timeout")
  
  options(
    timeout = max(
      old_timeout,
      600
    )
  )
  
  download_status <- tryCatch(
    
    utils::download.file(
      
      url = FASTA_URL,
      
      destfile = temporary_fasta,
      
      mode = "wb",
      
      method = "libcurl"
    ),
    
    finally = options(
      timeout = old_timeout
    )
  )
  
  stopifnot(
    
    download_status == 0L,
    
    file.exists(temporary_fasta),
    
    file.info(temporary_fasta)$size > 0
  )
  
  # Confirm that the file can be parsed before
  # promoting it to the permanent raw resource.
  
  fasta <- Biostrings::readAAStringSet(
    
    temporary_fasta,
    
    format = "fasta",
    
    use.names = TRUE
  )
  
  stopifnot(
    length(fasta) > 360L
  )
  
  stopifnot(
    
    file.rename(
      
      temporary_fasta,
      
      FASTA_PATH
    )
  )
  
} else {
  
  cat("\nReusing existing GENCODE v39 FASTA.\n")
  
  fasta <- Biostrings::readAAStringSet(
    
    FASTA_PATH,
    
    format = "fasta",
    
    use.names = TRUE
  )
}

stopifnot(
  
  length(fasta) > 360L,
  
  !is.null(names(fasta)),
  
  all(nzchar(names(fasta)))
)

fasta_md5 <- unname(
  tools::md5sum(FASTA_PATH)
)

fasta_provenance <- tibble::tibble(
  
  release = "GENCODE v39",
  
  reference = "GRCh38.p13",
  
  resource = "Protein-coding transcript translations",
  
  source_url = FASTA_URL,
  
  local_file = FASTA_PATH,
  
  size_bytes =
    file.info(FASTA_PATH)$size,
  
  md5 = fasta_md5,
  
  n_fasta_records = length(fasta)
)

cat("\nCHECK 2: GENCODE TRANSLATION RESOURCE\n")

print(
  fasta_provenance,
  width = Inf
)

cat("\nExample FASTA headers:\n")

print(
  head(
    names(fasta),
    5
  )
)

# ------------------------------------------------------------
# 4. Parse identifiers from FASTA headers
#
# Extract explicit versioned identifiers.
# Do not assume a particular column order within
# pipe-delimited FASTA headers.
# ------------------------------------------------------------

headers <- names(fasta)

protein_matches <- stringr::str_extract_all(
  
  headers,
  
  "ENSP[0-9]+\\.[0-9]+"
)

transcript_matches <- stringr::str_extract_all(
  
  headers,
  
  "ENST[0-9]+\\.[0-9]+"
)

gene_matches <- stringr::str_extract_all(
  
  headers,
  
  "ENSG[0-9]+\\.[0-9]+"
)

extract_unique <- function(x) {
  
  x <- unique(x)
  
  if (length(x) == 1L) {
    
    return(x[[1]])
  }
  
  NA_character_
}

fasta_index <- tibble::tibble(
  
  fasta_row =
    seq_along(fasta),
  
  fasta_header =
    headers,
  
  versioned_protein_id = vapply(
    
    protein_matches,
    
    extract_unique,
    
    character(1)
  ),
  
  versioned_transcript_id = vapply(
    
    transcript_matches,
    
    extract_unique,
    
    character(1)
  ),
  
  versioned_gene_id = vapply(
    
    gene_matches,
    
    extract_unique,
    
    character(1)
  ),
  
  fasta_length =
    Biostrings::width(fasta)
)

header_qc <- tibble::tibble(
  
  n_fasta_records =
    nrow(fasta_index),
  
  n_versioned_protein_ids =
    
    sum(
      
      !is.na(
        fasta_index$versioned_protein_id
      )
    ),
  
  n_versioned_transcript_ids =
    
    sum(
      
      !is.na(
        fasta_index$versioned_transcript_id
      )
    ),
  
  n_versioned_gene_ids =
    
    sum(
      
      !is.na(
        fasta_index$versioned_gene_id
      )
    )
)

cat("\nCHECK 3: FASTA IDENTIFIER SCHEMA\n")

print(
  header_qc,
  width = Inf
)

# ------------------------------------------------------------
# 5. Extract exact representative protein/transcript pairs
#
# No fallback to stable-only identifiers.
# No fallback to gene symbols.
# ------------------------------------------------------------

target_index <- fasta_index %>%
  
  dplyr::filter(
    
    versioned_protein_id %in%
      reference$versioned_protein_id
  )

target_mappings <- reference %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    protein_id,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    peptide_sequence
  ) %>%
  
  dplyr::left_join(
    
    target_index,
    
    by = c(
      
      "versioned_protein_id",
      
      "archived_transcript_id" =
        "versioned_transcript_id"
    )
  )

mapping_qc <- target_mappings %>%
  
  dplyr::group_by(
    
    gene,
    
    group,
    
    versioned_protein_id,
    
    archived_transcript_id
  ) %>%
  
  dplyr::summarise(
    
    n_exact_fasta_matches =
      
      sum(!is.na(fasta_row)),
    
    .groups = "drop"
  )

mapping_problems <- mapping_qc %>%
  
  dplyr::filter(
    
    n_exact_fasta_matches != 1L
  )

cat("\nCHECK 4: EXACT FASTA IDENTIFIER MATCHES\n")

print(
  
  mapping_qc %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_unique_exact_matches =
        
        sum(
          n_exact_fasta_matches == 1L
        ),
      
      n_missing =
        
        sum(
          n_exact_fasta_matches == 0L
        ),
      
      n_multiple_matches =
        
        sum(
          n_exact_fasta_matches > 1L
        ),
      
      .groups = "drop"
    ),
  
  width = Inf
)

readr::write_csv(
  
  mapping_qc,
  
  file.path(
    
    QC_DIR,
    
    "08d1_fasta_identifier_mapping.csv"
  )
)

readr::write_csv(
  
  mapping_problems,
  
  file.path(
    
    QC_DIR,
    
    "08d1_fasta_mapping_problems.csv"
  )
)

if (nrow(mapping_problems) > 0L) {
  
  print(
    
    mapping_problems,
    
    n = Inf,
    
    width = Inf
  )
  
  stop(
    
    "Exact GENCODE FASTA mapping requires review."
  )
}

stopifnot(
  
  nrow(target_mappings) == 360L,
  
  !anyNA(target_mappings$fasta_row),
  
  !anyDuplicated(target_mappings$gene)
)

# ------------------------------------------------------------
# 6. Compare complete amino acid sequences
#
# Allow removal of a single terminal stop symbol.
# No substitutions, alignments, trimming of residues
# or sequence rescue.
# ------------------------------------------------------------

target_mappings$gencode_sequence_raw <-
  
  as.character(
    
    fasta[
      target_mappings$fasta_row
    ]
  )

sequence_reconciliation <- target_mappings %>%
  
  dplyr::mutate(
    
    gencode_terminal_stop_present =
      
      grepl(
        
        "\\*$",
        
        gencode_sequence_raw
      ),
    
    gencode_sequence =
      
      sub(
        
        "\\*$",
        
        "",
        
        toupper(gencode_sequence_raw)
      ),
    
    ensembl_sequence =
      
      toupper(peptide_sequence),
    
    gencode_length =
      nchar(gencode_sequence),
    
    ensembl_length =
      nchar(ensembl_sequence),
    
    gencode_length_matches =
      
      gencode_length ==
      protein_length_aa,
    
    ensembl_length_matches =
      
      ensembl_length ==
      protein_length_aa,
    
    gencode_internal_stop =
      
      grepl(
        
        "\\*",
        
        gencode_sequence
      ),
    
    sequences_identical =
      
      gencode_sequence ==
      ensembl_sequence,
    
    sequence_verified =
      
      gencode_length_matches &
      
      ensembl_length_matches &
      
      !gencode_internal_stop &
      
      sequences_identical
  )

sequence_qc <- sequence_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_gencode_length_matches =
      
      sum(gencode_length_matches),
    
    n_ensembl_length_matches =
      
      sum(ensembl_length_matches),
    
    n_gencode_terminal_stops =
      
      sum(gencode_terminal_stop_present),
    
    n_gencode_internal_stops =
      
      sum(gencode_internal_stop),
    
    n_identical_sequences =
      
      sum(sequences_identical),
    
    n_verified =
      
      sum(sequence_verified),
    
    .groups = "drop"
  )

cat("\nCHECK 5: EXACT AMINO ACID SEQUENCE AGREEMENT\n")

print(
  sequence_qc,
  width = Inf
)

# ------------------------------------------------------------
# 7. Document sequence discrepancies if present
# ------------------------------------------------------------

count_differences <- function(a, b) {
  
  if (
    
    is.na(a) ||
    
    is.na(b) ||
    
    nchar(a) != nchar(b)
    
  ) {
    
    return(NA_integer_)
  }
  
  sum(
    
    strsplit(
      a,
      "",
      fixed = TRUE
    )[[1]] !=
      
      strsplit(
        b,
        "",
        fixed = TRUE
      )[[1]]
  )
}

sequence_problems <- sequence_reconciliation %>%
  
  dplyr::filter(
    
    is.na(sequence_verified) |
      
      !sequence_verified
  ) %>%
  
  dplyr::mutate(
    
    n_differing_amino_acids =
      
      mapply(
        
        count_differences,
        
        gencode_sequence,
        
        ensembl_sequence
      )
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    archived_transcript_id,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    gencode_length,
    
    ensembl_length,
    
    sequences_identical,
    
    n_differing_amino_acids,
    
    gencode_internal_stop
  )

cat("\nCHECK 6: SEQUENCE DISCREPANCIES\n")

print(
  
  sequence_problems,
  
  n = Inf,
  
  width = Inf
)

readr::write_csv(
  
  sequence_problems,
  
  file.path(
    
    QC_DIR,
    
    "08d1_sequence_discrepancies.csv"
  )
)

# ------------------------------------------------------------
# 8. Validate reference amino acids for all primary
#    stop-gained SNVs
#
# HGVS uses three-letter amino acid codes.
# Convert these explicitly to one-letter codes.
# ------------------------------------------------------------

aa_codes <- c(
  
  Ala = "A",
  
  Arg = "R",
  
  Asn = "N",
  
  Asp = "D",
  
  Cys = "C",
  
  Gln = "Q",
  
  Glu = "E",
  
  Gly = "G",
  
  His = "H",
  
  Ile = "I",
  
  Leu = "L",
  
  Lys = "K",
  
  Met = "M",
  
  Phe = "F",
  
  Pro = "P",
  
  Ser = "S",
  
  Thr = "T",
  
  Trp = "W",
  
  Tyr = "Y",
  
  Val = "V",
  
  Sec = "U",
  
  Pyl = "O"
)

convert_reference_aa <- function(x) {
  
  x <- as.character(x)
  
  result <- unname(
    aa_codes[x]
  )
  
  single_letter <- !is.na(x) &
    
    grepl(
      "^[ACDEFGHIKLMNPQRSTVWYOU]$",
      x
    )
  
  result[single_letter] <-
    
    x[single_letter]
  
  result
}

variant_reference_qc <- primary_variants %>%
  
  dplyr::transmute(
    
    gene =
      requested_gene,
    
    transcript =
      requested_transcript,
    
    group,
    
    variant_id,
    
    protein_id =
      ENSP_stable,
    
    aa_position,
    
    hgvs_reference_aa,
    
    variant_protein_length =
      protein_length_aa
  ) %>%
  
  dplyr::left_join(
    
    sequence_reconciliation %>%
      
      dplyr::select(
        
        gene,
        
        transcript,
        
        group,
        
        protein_id,
        
        versioned_protein_id,
        
        protein_length_aa,
        
        gencode_sequence,
        
        ensembl_sequence,
        
        sequence_verified
      ),
    
    by = c(
      
      "gene",
      
      "transcript",
      
      "group",
      
      "protein_id"
    )
  ) %>%
  
  dplyr::mutate(
    
    expected_reference_aa =
      
      convert_reference_aa(
        
        hgvs_reference_aa
      ),
    
    position_in_bounds =
      
      !is.na(aa_position) &
      
      aa_position >= 1 &
      
      aa_position <= protein_length_aa,
    
    protein_length_matches =
      
      variant_protein_length ==
      protein_length_aa,
    
    gencode_reference_aa =
      
      ifelse(
        
        position_in_bounds,
        
        substr(
          
          gencode_sequence,
          
          aa_position,
          
          aa_position
        ),
        
        NA_character_
      ),
    
    ensembl_reference_aa =
      
      ifelse(
        
        position_in_bounds,
        
        substr(
          
          ensembl_sequence,
          
          aa_position,
          
          aa_position
        ),
        
        NA_character_
      ),
    
    hgvs_gencode_match =
      
      !is.na(expected_reference_aa) &
      
      !is.na(gencode_reference_aa) &
      
      expected_reference_aa ==
      gencode_reference_aa,
    
    hgvs_ensembl_match =
      
      !is.na(expected_reference_aa) &
      
      !is.na(ensembl_reference_aa) &
      
      expected_reference_aa ==
      ensembl_reference_aa,
    
    reference_aa_verified =
      
      sequence_verified &
      
      position_in_bounds &
      
      protein_length_matches &
      
      hgvs_gencode_match &
      
      hgvs_ensembl_match
  ) %>%
  
  dplyr::select(
    
    -gencode_sequence,
    
    -ensembl_sequence
  )

stopifnot(
  
  nrow(variant_reference_qc) == 2912L,
  
  !anyDuplicated(
    
    variant_reference_qc[
      c("gene", "variant_id")
    ]
  )
)

variant_qc_summary <- variant_reference_qc %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      
      dplyr::n(),
    
    n_genes =
      
      dplyr::n_distinct(gene),
    
    n_in_bounds =
      
      sum(
        
        position_in_bounds,
        
        na.rm = TRUE
      ),
    
    n_HGVS_GENCODE_matches =
      
      sum(
        
        hgvs_gencode_match,
        
        na.rm = TRUE
      ),
    
    n_HGVS_Ensembl_matches =
      
      sum(
        
        hgvs_ensembl_match,
        
        na.rm = TRUE
      ),
    
    n_reference_aa_verified =
      
      sum(
        
        reference_aa_verified,
        
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 7: PRIMARY VARIANT REFERENCE AMINO ACIDS\n")

print(
  
  variant_qc_summary,
  
  width = Inf
)

variant_problems <- variant_reference_qc %>%
  
  dplyr::filter(
    
    is.na(reference_aa_verified) |
      
      !reference_aa_verified
  )

cat("\nCHECK 8: VARIANT REFERENCE DISCREPANCIES\n")

print(
  
  variant_problems,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Export QC records
# ------------------------------------------------------------

sequence_qc_export <-
  
  sequence_reconciliation %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    protein_id,
    
    versioned_protein_id,
    
    fasta_header,
    
    protein_length_aa,
    
    gencode_length,
    
    ensembl_length,
    
    gencode_terminal_stop_present,
    
    gencode_internal_stop,
    
    gencode_length_matches,
    
    ensembl_length_matches,
    
    sequences_identical,
    
    sequence_verified
  )

qc_outputs <- list(
  
  "08d1_fasta_provenance.csv" =
    fasta_provenance,
  
  "08d1_fasta_header_qc.csv" =
    header_qc,
  
  "08d1_sequence_reconciliation.csv" =
    sequence_qc_export,
  
  "08d1_sequence_summary.csv" =
    sequence_qc,
  
  "08d1_variant_reference_aa_qc.csv" =
    variant_reference_qc,
  
  "08d1_variant_reference_aa_summary.csv" =
    variant_qc_summary,
  
  "08d1_variant_reference_aa_discrepancies.csv" =
    variant_problems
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
# 10. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_proteins =
    nrow(reference),
  
  n_exact_fasta_mappings =
    nrow(target_mappings),
  
  n_identical_sequences =
    
    sum(
      
      sequence_reconciliation$
        sequences_identical,
      
      na.rm = TRUE
    ),
  
  n_verified_sequences =
    
    sum(
      
      sequence_reconciliation$
        sequence_verified,
      
      na.rm = TRUE
    ),
  
  n_sequence_discrepancies =
    nrow(sequence_problems),
  
  n_primary_variants =
    nrow(variant_reference_qc),
  
  n_verified_reference_amino_acids =
    
    sum(
      
      variant_reference_qc$
        reference_aa_verified,
      
      na.rm = TRUE
    ),
  
  n_variant_reference_discrepancies =
    nrow(variant_problems),
  
  gene_symbol_fallback_used =
    FALSE,
  
  sequence_rescue_performed =
    FALSE,
  
  domain_classification_performed =
    FALSE,
  
  analytical_population_modified =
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
  protein_sequence_verification_complete <-
  
  validation_summary$
  n_original_proteins == 360L &
  
  validation_summary$
  n_exact_fasta_mappings == 360L &
  
  validation_summary$
  n_verified_sequences == 360L &
  
  validation_summary$
  n_sequence_discrepancies == 0L &
  
  validation_summary$
  n_primary_variants == 2912L &
  
  validation_summary$
  n_verified_reference_amino_acids == 2912L &
  
  validation_summary$
  n_variant_reference_discrepancies == 0L &
  
  validation_summary$
  original_inputs_unchanged

readr::write_csv(
  
  validation_summary,
  
  file.path(
    
    QC_DIR,
    
    "08d1_validation_summary.csv"
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

if (
  
  !isTRUE(
    
    validation_summary$
    protein_sequence_verification_complete
  )
  
) {
  
  stop(
    
    "Protein sequence verification requires review.\n",
    
    "Inspect CHECKS 4-9 and exported QC records.\n",
    
    "No analytical inputs have been modified."
  )
}

# ------------------------------------------------------------
# 11. Save verified protein sequence reference
# ------------------------------------------------------------

result <- list(
  
  reference_release =
    
    "GENCODE v39 / Ensembl release 105",
  
  analytical_population =
    
    "All 360 representative proteins and 2912 primary stop-gained SNVs",
  
  input_provenance = tibble::tibble(
    
    input_file = input_paths,
    
    md5 = input_md5
  ),
  
  fasta_provenance =
    fasta_provenance,
  
  header_qc =
    header_qc,
  
  mapping_qc =
    mapping_qc,
  
  mapping_problems =
    mapping_problems,
  
  protein_sequences =
    sequence_reconciliation,
  
  sequence_qc =
    sequence_qc,
  
  sequence_problems =
    sequence_problems,
  
  variant_reference_qc =
    variant_reference_qc,
  
  variant_qc_summary =
    variant_qc_summary,
  
  variant_problems =
    variant_problems,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08d1_verified_sequences_",
  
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

cat("PROTEIN SEQUENCE VERIFICATION COMPLETE\n")

cat("============================================\n")

cat("\nRepresentative proteins: 360\n")

cat("Exact versioned FASTA mappings: 360\n")

cat("Identical full protein sequences: 360\n")

cat("Verified variant reference amino acids: 2912\n")

cat("Sequence discrepancies: 0\n")

cat("Variant reference discrepancies: 0\n")

cat("Gene-symbol fallback used: FALSE\n")

cat("Analytical population modified: FALSE\n")

cat("Original inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
