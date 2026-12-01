
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08f.2a: VERIFIED CODING NUCLEOTIDE SEQUENCES
#
# Reference:
#   Ensembl release 105 / GENCODE v39
#   GRCh38.p13
#
# Objectives:
#   1. Retrieve archived CDS sequences.
#   2. Match all 360 exact versioned transcripts.
#   3. Verify CDS lengths and translated proteins.
#   4. Reconstruct observed stop-generating codons.
#
# No mutation opportunity enumeration.
# No new hypothesis tests.
# No modification of upstream analytical caches.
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
  "ensembl105_cds"
)

SEQUENCE_PATH <- file.path(
  CACHE_DIR,
  "08_verified_protein_sequences.rds"
)

POSITION_PATH <- file.path(
  CACHE_DIR,
  "07_primary_truncation_positions.rds"
)

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_verified_coding_sequences.rds"
)

FASTA_URL <- paste0(
  "https://ftp.ensembl.org/pub/",
  "release-105/fasta/homo_sapiens/cds/",
  "Homo_sapiens.GRCh38.cds.all.fa.gz"
)

FASTA_PATH <- file.path(
  RAW_DIR,
  "Homo_sapiens.GRCh38.cds.all.fa.gz"
)

input_paths <- c(
  SEQUENCE_PATH,
  POSITION_PATH,
  ARCHITECTURE_PATH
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
# 2. Load authoritative references
# ------------------------------------------------------------

sequences <- readRDS(SEQUENCE_PATH)

positions <- readRDS(POSITION_PATH)

architecture <- readRDS(ARCHITECTURE_PATH)

stopifnot(
  
  isTRUE(
    sequences$validation_summary$
      protein_sequence_verification_complete
  ),
  
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  )
)

proteins <- architecture$protein_reference

variants <- positions$validated_variants

stopifnot(
  
  nrow(proteins) == 360L,
  
  nrow(variants) == 2912L,
  
  !anyDuplicated(proteins$gene),
  
  !anyDuplicated(
    proteins$archived_transcript_id
  ),
  
  all(proteins$sequence_verified),
  
  all(
    
    c(
      "requested_gene",
      "requested_transcript",
      "variant_id",
      "ref",
      "alt",
      "STRAND",
      "archived_cds_position",
      "aa_position",
      "hgvs_reference_aa",
      "protein_length_aa"
    ) %in% names(variants)
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Retrieve archived CDS FASTA
# ------------------------------------------------------------

if (!file.exists(FASTA_PATH)) {
  
  cat("\nDownloading Ensembl 105 CDS FASTA...\n")
  
  tmp <- tempfile(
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
  
  status <- tryCatch(
    
    utils::download.file(
      url = FASTA_URL,
      destfile = tmp,
      mode = "wb",
      method = "libcurl"
    ),
    
    finally = options(
      timeout = old_timeout
    )
  )
  
  stopifnot(
    
    status == 0L,
    
    file.exists(tmp),
    
    file.info(tmp)$size > 0
  )
  
  cds_fasta <- Biostrings::readDNAStringSet(
    
    tmp,
    
    format = "fasta",
    
    use.names = TRUE
  )
  
  stopifnot(
    
    length(cds_fasta) > 360L,
    
    file.rename(
      tmp,
      FASTA_PATH
    )
  )
  
} else {
  
  cat("\nReusing archived CDS FASTA.\n")
  
  cds_fasta <- Biostrings::readDNAStringSet(
    
    FASTA_PATH,
    
    format = "fasta",
    
    use.names = TRUE
  )
}

stopifnot(
  
  length(cds_fasta) > 360L,
  
  !is.null(names(cds_fasta)),
  
  all(nzchar(names(cds_fasta)))
)

fasta_provenance <- tibble::tibble(
  
  release =
    "Ensembl 105",
  
  reference =
    "GRCh38.p13",
  
  resource =
    "Coding nucleotide sequences",
  
  source_url =
    FASTA_URL,
  
  local_file =
    FASTA_PATH,
  
  size_bytes =
    file.info(FASTA_PATH)$size,
  
  md5 = unname(
    tools::md5sum(FASTA_PATH)
  ),
  
  n_fasta_records =
    length(cds_fasta)
)

cat("\nCHECK 2: CDS FASTA PROVENANCE\n")

print(
  fasta_provenance,
  width = Inf
)

cat("\nExample FASTA headers:\n")

print(
  head(names(cds_fasta), 5)
)

# ------------------------------------------------------------
# 4. Parse exact versioned transcript identifiers
#
# Ensembl CDS FASTA headers are indexed using their
# leading transcript identifier.
#
# No stable-only or gene-symbol fallback.
# ------------------------------------------------------------

fasta_index <- tibble::tibble(
  
  fasta_row =
    seq_along(cds_fasta),
  
  fasta_header =
    names(cds_fasta),
  
  archived_transcript_id =
    
    stringr::str_extract(
      
      names(cds_fasta),
      
      "^ENST[0-9]+\\.[0-9]+"
    ),
  
  fasta_length =
    Biostrings::width(cds_fasta)
)

header_qc <- tibble::tibble(
  
  n_fasta_records =
    nrow(fasta_index),
  
  n_versioned_transcript_ids =
    
    sum(
      !is.na(
        fasta_index$archived_transcript_id
      )
    )
)

cat("\nCHECK 3: CDS FASTA IDENTIFIER SCHEMA\n")

print(
  header_qc,
  width = Inf
)

target_index <- fasta_index %>%
  
  dplyr::filter(
    
    archived_transcript_id %in%
      
      proteins$archived_transcript_id
  )

mapping <- proteins %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    protein_id,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    gencode_sequence,
    
    sequence_verified
  ) %>%
  
  dplyr::left_join(
    
    target_index,
    
    by = "archived_transcript_id"
  )

mapping_qc <- mapping %>%
  
  dplyr::group_by(
    gene,
    group,
    archived_transcript_id
  ) %>%
  
  dplyr::summarise(
    
    n_exact_matches =
      sum(!is.na(fasta_row)),
    
    .groups = "drop"
  )

mapping_problems <- mapping_qc %>%
  
  dplyr::filter(
    n_exact_matches != 1L
  )

cat("\nCHECK 4: EXACT CDS TRANSCRIPT MAPPINGS\n")

print(
  
  mapping_qc %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes = dplyr::n(),
      
      n_unique_matches =
        sum(n_exact_matches == 1L),
      
      n_missing =
        sum(n_exact_matches == 0L),
      
      n_multiple_matches =
        sum(n_exact_matches > 1L),
      
      .groups = "drop"
    ),
  
  width = Inf
)

readr::write_csv(
  
  mapping_problems,
  
  file.path(
    QC_DIR,
    "08f2a_cds_mapping_problems.csv"
  )
)

if (nrow(mapping_problems) > 0L) {
  
  print(
    mapping_problems,
    n = Inf,
    width = Inf
  )
  
  stop(
    "Exact CDS transcript mapping requires review."
  )
}

stopifnot(
  
  nrow(mapping) == 360L,
  
  !anyNA(mapping$fasta_row),
  
  !anyDuplicated(mapping$gene)
)

# ------------------------------------------------------------
# 5. Retrieve and inspect coding nucleotide sequences
#
# The archived CDS may include the native terminal
# stop codon. Remove it only when explicitly present
# and consistent with the expected protein length.
#
# Native terminal stop codons are not eligible
# premature-stop opportunities.
# ------------------------------------------------------------

mapping$cds_raw <- toupper(
  
  as.character(
    
    cds_fasta[
      mapping$fasta_row
    ]
  )
)

STOP_CODONS <- c(
  "TAA",
  "TAG",
  "TGA"
)

coding_sequences <- mapping %>%
  
  dplyr::mutate(
    
    expected_coding_length =
      protein_length_aa * 3L,
    
    raw_cds_length =
      nchar(cds_raw),
    
    raw_terminal_triplet =
      
      substr(
        
        cds_raw,
        
        pmax(
          1L,
          raw_cds_length - 2L
        ),
        
        raw_cds_length
      ),
    
    native_stop_present =
      
      raw_cds_length ==
      expected_coding_length + 3L &
      
      raw_terminal_triplet %in%
      STOP_CODONS,
    
    coding_sequence =
      
      dplyr::if_else(
        
        native_stop_present,
        
        substr(
          
          cds_raw,
          
          1L,
          
          raw_cds_length - 3L
        ),
        
        cds_raw
      ),
    
    coding_length =
      nchar(coding_sequence),
    
    coding_length_matches =
      
      coding_length ==
      expected_coding_length,
    
    coding_length_divisible_by_three =
      
      coding_length %% 3L == 0L,
    
    unambiguous_DNA =
      
      grepl(
        "^[ACGT]+$",
        coding_sequence
      )
  )

length_qc <- coding_sequences %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_native_terminal_stops =
      sum(native_stop_present),
    
    n_coding_length_matches =
      sum(coding_length_matches),
    
    n_divisible_by_three =
      sum(coding_length_divisible_by_three),
    
    n_unambiguous_DNA =
      sum(unambiguous_DNA),
    
    .groups = "drop"
  )

cat("\nCHECK 5: CODING SEQUENCE LENGTH VALIDATION\n")

print(
  length_qc,
  width = Inf
)

length_problems <- coding_sequences %>%
  
  dplyr::filter(
    
    !coding_length_matches |
      
      !coding_length_divisible_by_three |
      
      !unambiguous_DNA
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    archived_transcript_id,
    
    raw_cds_length,
    
    expected_coding_length,
    
    coding_length,
    
    native_stop_present,
    
    unambiguous_DNA
  )

readr::write_csv(
  
  length_problems,
  
  file.path(
    QC_DIR,
    "08f2a_cds_length_problems.csv"
  )
)

if (nrow(length_problems) > 0L) {
  
  print(
    length_problems,
    n = Inf,
    width = Inf
  )
  
  stop(
    "CDS length or nucleotide content requires review."
  )
}

# ------------------------------------------------------------
# 6. Translate CDS and verify full protein identity
#
# Standard nuclear genetic code.
#
# Do not silently rescue alternative translation,
# selenocysteine or other exceptional cases.
# Any discrepancy must be inspected explicitly.
# ------------------------------------------------------------

translated <- Biostrings::translate(
  
  Biostrings::DNAStringSet(
    
    coding_sequences$coding_sequence
  ),
  
  no.init.codon = TRUE,
  
  if.fuzzy.codon = "error"
)

# ------------------------------------------------------------
# Reconcile annotated non-AUG translation initiation.
#
# Four exact versioned transcripts have an annotated
# initiating methionine encoded by a non-ATG codon.
#
# Standard translation must agree at every residue
# after the first amino acid.
#
# Preserve the unmodified standard translation.
# No nucleotide sequences are altered.
# ------------------------------------------------------------

coding_sequences$standard_translated_protein <-
  as.character(translated)

coding_sequences$translated_protein <-
  coding_sequences$standard_translated_protein

initiation_exceptions <- tibble::tibble(
  
  gene = c(
    "EIF4G2",
    "MYC",
    "VEGFA",
    "WDR26"
  ),
  
  archived_transcript_id = c(
    "ENST00000339995.11",
    "ENST00000621592.8",
    "ENST00000672860.3",
    "ENST00000414423.9"
  ),
  
  expected_start_codon = c(
    "GTG",
    "CTG",
    "CTG",
    "ACG"
  ),
  
  expected_standard_aa = c(
    "V",
    "L",
    "L",
    "T"
  ),
  
  expected_initiating_aa = rep("M", 4L)
)

coding_sequences <- coding_sequences %>%
  
  dplyr::left_join(
    initiation_exceptions,
    
    by = c(
      "gene",
      "archived_transcript_id"
    )
  ) %>%
  
  dplyr::mutate(
    
    first_codon =
      substr(coding_sequence, 1L, 3L),
    
    standard_first_aa =
      substr(standard_translated_protein, 1L, 1L),
    
    annotated_first_aa =
      substr(gencode_sequence, 1L, 1L),
    
    standard_translation_identical =
      standard_translated_protein == gencode_sequence,
    
    downstream_sequence_identical =
      substring(standard_translated_protein, 2L) ==
      substring(gencode_sequence, 2L),
    
    known_initiation_exception =
      !is.na(expected_start_codon),
    
    initiation_exception_validated =
      
      known_initiation_exception &
      
      !standard_translation_identical &
      
      first_codon == expected_start_codon &
      
      standard_first_aa == expected_standard_aa &
      
      annotated_first_aa == expected_initiating_aa &
      
      downstream_sequence_identical &
      
      nchar(standard_translated_protein) ==
      nchar(gencode_sequence),
    
    initiation_exception_validated =
      dplyr::coalesce(
        initiation_exception_validated,
        FALSE
      )
  )

# Require exactly the four previously identified
# discrepancies and no additional exceptions.

stopifnot(
  
  nrow(coding_sequences) == 360L,
  
  sum(
    coding_sequences$standard_translation_identical
  ) == 356L,
  
  sum(
    coding_sequences$known_initiation_exception
  ) == 4L,
  
  sum(
    coding_sequences$initiation_exception_validated
  ) == 4L,
  
  setequal(
    
    coding_sequences$gene[
      !coding_sequences$standard_translation_identical
    ],
    
    initiation_exceptions$gene
  ),
  
  all(
    coding_sequences$downstream_sequence_identical
  )
)

# Reconcile only the initiating residue.
# All downstream residues remain independently
# translated from the original nucleotide sequence.

coding_sequences <- coding_sequences %>%
  
  dplyr::mutate(
    
    translated_protein = dplyr::if_else(
      
      initiation_exception_validated,
      
      paste0(
        expected_initiating_aa,
        substring(standard_translated_protein, 2L)
      ),
      
      standard_translated_protein
    ),
    
    initiation_exception_applied =
      initiation_exception_validated
  )

initiation_exception_qc <- coding_sequences %>%
  
  dplyr::filter(
    known_initiation_exception
  ) %>%
  
  dplyr::transmute(
    
    gene,
    
    group,
    
    archived_transcript_id,
    
    versioned_protein_id,
    
    first_codon,
    
    standard_first_aa,
    
    annotated_first_aa,
    
    downstream_sequence_identical,
    
    initiation_exception_applied,
    
    full_identity_after_reconciliation =
      translated_protein == gencode_sequence
  )

stopifnot(
  
  nrow(initiation_exception_qc) == 4L,
  
  all(
    initiation_exception_qc$
      full_identity_after_reconciliation
  ),
  
  all(
    coding_sequences$translated_protein ==
      coding_sequences$gencode_sequence
  )
)

# Ensure that no observed stop-gained variant
# requires initiation-specific translation handling.

initiation_affected_variants <- variants %>%
  
  dplyr::filter(
    
    requested_gene %in%
      initiation_exceptions$gene,
    
    aa_position == 1L
  )

stopifnot(
  nrow(initiation_affected_variants) == 0L
)

cat("\nCHECK 6A: NON-AUG INITIATION RECONCILIATION\n")

print(
  initiation_exception_qc,
  n = Inf,
  width = Inf
)

readr::write_csv(
  
  initiation_exception_qc,
  
  file.path(
    QC_DIR,
    "08f2a_non_AUG_initiation_reconciliation.csv"
  )
)

cat("\nStandard translation matches: 356/360\n")

cat("Validated initiation exceptions: 4\n")

cat("Full protein identity after reconciliation: 360/360\n")

cat("Observed variants affected by exceptions: 0\n")

cat("Coding nucleotide sequences modified: FALSE\n")

coding_sequences <- coding_sequences %>%
  
  dplyr::mutate(
    
    translated_protein_length =
      nchar(translated_protein),
    
    translated_length_matches =
      
      translated_protein_length ==
      protein_length_aa,
    
    internal_stop_present =
      
      grepl(
        
        "\\*",
        
        translated_protein
      ),
    
    full_protein_identity =
      
      translated_protein ==
      gencode_sequence,
    
    cds_verified =
      
      coding_length_matches &
      
      coding_length_divisible_by_three &
      
      unambiguous_DNA &
      
      translated_length_matches &
      
      !internal_stop_present &
      
      full_protein_identity
  )

translation_qc <- coding_sequences %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_translated_length_matches =
      sum(translated_length_matches),
    
    n_internal_stop_sequences =
      sum(internal_stop_present),
    
    n_full_protein_identity =
      sum(full_protein_identity),
    
    n_verified_CDS =
      sum(cds_verified),
    
    .groups = "drop"
  )

cat("\nCHECK 6: FULL TRANSLATED PROTEIN IDENTITY\n")

print(
  translation_qc,
  width = Inf
)

translation_problems <- coding_sequences %>%
  
  dplyr::filter(
    !cds_verified
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    archived_transcript_id,
    
    versioned_protein_id,
    
    protein_length_aa,
    
    translated_protein_length,
    
    internal_stop_present,
    
    full_protein_identity,
    
    gencode_sequence,
    
    translated_protein
  )

readr::write_csv(
  
  translation_problems,
  
  file.path(
    QC_DIR,
    "08f2a_translation_problems.csv"
  )
)

if (nrow(translation_problems) > 0L) {
  
  print(
    
    translation_problems %>%
      
      dplyr::select(
        -gencode_sequence,
        -translated_protein
      ),
    
    n = Inf,
    
    width = Inf
  )
  
  stop(
    "CDS translation requires review."
  )
}

stopifnot(
  
  all(coding_sequences$cds_verified),
  
  sum(coding_sequences$coding_length) ==
    473238L * 3L
)

# ------------------------------------------------------------
# 7. Prepare observed stop-gained nucleotide variants
#
# VCF REF and ALT are reported on the forward
# genomic strand.
#
# For reverse-strand transcripts, complement both
# alleles before comparison with the coding sequence.
# ------------------------------------------------------------

complement_base <- function(x) {
  
  chartr(
    "ACGT",
    "TGCA",
    x
  )
}

variant_cds <- variants %>%
  
  dplyr::transmute(
    
    gene =
      requested_gene,
    
    transcript =
      requested_transcript,
    
    group,
    
    variant_id,
    
    genomic_ref =
      toupper(as.character(ref)),
    
    genomic_alt =
      toupper(as.character(alt)),
    
    strand =
      as.character(STRAND),
    
    cds_position =
      as.integer(archived_cds_position),
    
    aa_position =
      as.integer(aa_position),
    
    hgvs_reference_aa,
    
    original_protein_length =
      protein_length_aa
  ) %>%
  
  dplyr::left_join(
    
    coding_sequences %>%
      
      dplyr::select(
        
        gene,
        
        transcript,
        
        versioned_protein_id,
        
        protein_length_aa,
        
        coding_sequence,
        
        coding_length,
        
        cds_verified
      ),
    
    by = c(
      "gene",
      "transcript"
    )
  )

stopifnot(
  
  nrow(variant_cds) == 2912L,
  
  !anyDuplicated(
    
    variant_cds[
      c("gene", "variant_id")
    ]
  ),
  
  !anyNA(variant_cds$cds_verified),
  
  all(variant_cds$cds_verified),
  
  all(
    variant_cds$strand %in%
      c("1", "-1")
  ),
  
  all(
    grepl(
      "^[ACGT]$",
      variant_cds$genomic_ref
    )
  ),
  
  all(
    grepl(
      "^[ACGT]$",
      variant_cds$genomic_alt
    )
  ),
  
  all(
    
    variant_cds$genomic_ref !=
      variant_cds$genomic_alt
  ),
  
  all(
    
    variant_cds$cds_position >= 1L &
      
      variant_cds$cds_position <=
      variant_cds$coding_length
  )
)

# ------------------------------------------------------------
# 8. Reconstruct reference codons
# ------------------------------------------------------------

variant_cds <- variant_cds %>%
  
  dplyr::mutate(
    
    coding_ref =
      
      dplyr::if_else(
        
        strand == "-1",
        
        complement_base(genomic_ref),
        
        genomic_ref
      ),
    
    coding_alt =
      
      dplyr::if_else(
        
        strand == "-1",
        
        complement_base(genomic_alt),
        
        genomic_alt
      ),
    
    observed_reference_base =
      
      substr(
        
        coding_sequence,
        
        cds_position,
        
        cds_position
      ),
    
    reference_base_matches =
      
      observed_reference_base ==
      coding_ref,
    
    codon_number =
      
      (cds_position - 1L) %/% 3L + 1L,
    
    codon_offset =
      
      (cds_position - 1L) %% 3L + 1L,
    
    codon_start =
      
      (codon_number - 1L) * 3L + 1L,
    
    codon_end =
      
      codon_start + 2L,
    
    reference_codon =
      
      substr(
        
        coding_sequence,
        
        codon_start,
        
        codon_end
      ),
    
    codon_position_matches =
      
      codon_number == aa_position
  )

# ------------------------------------------------------------
# 9. Reconstruct alternative codons
#
# Substitute exactly one nucleotide at the
# archived CDS position.
# ------------------------------------------------------------

replace_codon_base <- function(
    codon,
    offset,
    alternate
) {
  
  bases <- strsplit(
    codon,
    "",
    fixed = TRUE
  )[[1]]
  
  stopifnot(
    
    length(bases) == 3L,
    
    offset %in% 1:3,
    
    alternate %in%
      c("A", "C", "G", "T")
  )
  
  bases[offset] <- alternate
  
  paste0(
    bases,
    collapse = ""
  )
}

variant_cds$alternative_codon <- mapply(
  
  replace_codon_base,
  
  variant_cds$reference_codon,
  
  variant_cds$codon_offset,
  
  variant_cds$coding_alt,
  
  USE.NAMES = FALSE
)

variant_cds <- variant_cds %>%
  
  dplyr::mutate(
    
    reference_codon_is_sense =
      
      !reference_codon %in%
      STOP_CODONS,
    
    alternative_codon_is_stop =
      
      alternative_codon %in%
      STOP_CODONS,
    
    protein_length_matches =
      
      original_protein_length ==
      protein_length_aa,
    
    stop_snv_verified =
      
      cds_verified &
      
      reference_base_matches &
      
      codon_position_matches &
      
      reference_codon_is_sense &
      
      alternative_codon_is_stop &
      
      protein_length_matches
  )

# Independently translate each reference and
# alternative codon using the genetic code.

variant_cds$translated_reference_codon <-
  
  as.character(
    
    Biostrings::translate(
      
      Biostrings::DNAStringSet(
        
        variant_cds$reference_codon
      ),
      
      no.init.codon = TRUE
    )
  )

variant_cds$translated_alternative_codon <-
  
  as.character(
    
    Biostrings::translate(
      
      Biostrings::DNAStringSet(
        
        variant_cds$alternative_codon
      ),
      
      no.init.codon = TRUE
    )
  )

# ------------------------------------------------------------
# 10. Reconcile reference amino acids
#
# Module 08d.1 already independently verified
# the reference amino acid from HGVS.
# Reuse that authoritative one-letter code.
# ------------------------------------------------------------

reference_aa <- sequences$variant_reference_qc %>%
  
  dplyr::select(
    
    gene,
    
    transcript,
    
    variant_id,
    
    expected_reference_aa,
    
    reference_aa_verified
  )

variant_cds <- variant_cds %>%
  
  dplyr::left_join(
    
    reference_aa,
    
    by = c(
      "gene",
      "transcript",
      "variant_id"
    )
  ) %>%
  
  dplyr::mutate(
    
    translated_reference_aa_matches =
      
      translated_reference_codon ==
      expected_reference_aa,
    
    translated_alternative_is_stop =
      
      translated_alternative_codon == "*",
    
    complete_variant_verification =
      
      stop_snv_verified &
      
      reference_aa_verified &
      
      translated_reference_aa_matches &
      
      translated_alternative_is_stop
  ) %>%
  
  dplyr::select(
    -coding_sequence
  )

stopifnot(
  
  nrow(variant_cds) == 2912L,
  
  !anyNA(
    variant_cds$expected_reference_aa
  )
)

# ------------------------------------------------------------
# 11. Observed variant verification summaries
# ------------------------------------------------------------

variant_qc <- variant_cds %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_genes =
      dplyr::n_distinct(gene),
    
    n_forward_strand =
      sum(strand == "1"),
    
    n_reverse_strand =
      sum(strand == "-1"),
    
    n_reference_base_matches =
      sum(reference_base_matches),
    
    n_codon_position_matches =
      sum(codon_position_matches),
    
    n_sense_reference_codons =
      sum(reference_codon_is_sense),
    
    n_stop_alternative_codons =
      sum(alternative_codon_is_stop),
    
    n_reference_aa_matches =
      sum(translated_reference_aa_matches),
    
    n_fully_verified =
      sum(complete_variant_verification),
    
    .groups = "drop"
  )

cat("\nCHECK 7: OBSERVED STOP-SNV RECONSTRUCTION\n")

print(
  variant_qc,
  width = Inf
)

variant_problems <- variant_cds %>%
  
  dplyr::filter(
    
    is.na(complete_variant_verification) |
      
      !complete_variant_verification
  )

cat("\nCHECK 8: OBSERVED VARIANT DISCREPANCIES\n")

print(
  
  variant_problems,
  
  n = Inf,
  
  width = Inf
)

readr::write_csv(
  
  variant_problems,
  
  file.path(
    QC_DIR,
    "08f2a_stop_snv_verification_problems.csv"
  )
)

# ------------------------------------------------------------
# 12. Descriptive observed stop codon inventory
#
# No statistical testing.
# ------------------------------------------------------------

stop_codon_inventory <- variant_cds %>%
  
  dplyr::count(
    
    group,
    
    alternative_codon,
    
    name = "n_variants"
  )

codon_substitution_inventory <- variant_cds %>%
  
  dplyr::count(
    
    group,
    
    reference_codon,
    
    alternative_codon,
    
    codon_offset,
    
    name = "n_variants"
  ) %>%
  
  dplyr::arrange(
    
    group,
    
    dplyr::desc(n_variants),
    
    reference_codon,
    
    alternative_codon
  )

cat("\nCHECK 9: OBSERVED STOP CODON INVENTORY\n")

print(
  
  stop_codon_inventory,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Verify domain-evaluable analytical population
#
# All 2912 variants remain in the master reference.
# The subsequent domain opportunity analysis will
# use the 2780 variants across 301 evaluable genes.
# ------------------------------------------------------------

variant_cds <- variant_cds %>%
  
  dplyr::left_join(
    
    architecture$gene_architecture %>%
      
      dplyr::select(
        
        gene,
        
        has_domain_annotation,
        
        position_and_domain_evaluable
      ),
    
    by = "gene"
  )

denominator_qc <- variant_cds %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_original_variants =
      dplyr::n(),
    
    n_verified_variants =
      sum(complete_variant_verification),
    
    n_domain_evaluable_variants =
      sum(position_and_domain_evaluable),
    
    n_verified_domain_evaluable_variants =
      
      sum(
        
        complete_variant_verification &
          
          position_and_domain_evaluable
      ),
    
    n_domain_evaluable_genes =
      
      dplyr::n_distinct(
        
        gene[
          position_and_domain_evaluable
        ]
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 10: DOMAIN OPPORTUNITY ANALYSIS DENOMINATORS\n")

print(
  denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 14. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_proteins =
    nrow(proteins),
  
  n_exact_transcript_mappings =
    nrow(mapping),
  
  n_verified_CDS =
    sum(coding_sequences$cds_verified),
  
  n_full_protein_sequence_matches =
    sum(coding_sequences$full_protein_identity),
  
  n_total_coding_nucleotides =
    sum(coding_sequences$coding_length),
  
  n_original_stop_gained =
    nrow(variants),
  
  n_reconstructed_stop_gained =
    nrow(variant_cds),
  
  n_fully_verified_stop_gained =
    
    sum(
      
      variant_cds$
        complete_variant_verification,
      
      na.rm = TRUE
    ),
  
  n_variant_discrepancies =
    nrow(variant_problems),
  
  n_verified_domain_evaluable_variants =
    
    sum(
      
      variant_cds$
        complete_variant_verification &
        
        variant_cds$
        position_and_domain_evaluable,
      
      na.rm = TRUE
    ),
  
  n_domain_evaluable_genes =
    
    dplyr::n_distinct(
      
      variant_cds$gene[
        
        variant_cds$
          position_and_domain_evaluable
      ]
    ),
  
  native_terminal_stop_removed_when_present =
    TRUE,
  
  stable_identifier_fallback_used =
    FALSE,
  
  n_standard_translation_matches =
    
    sum(
      coding_sequences$standard_translation_identical
    ),
  
  n_validated_non_AUG_initiation_exceptions =
    
    sum(
      coding_sequences$initiation_exception_applied
    ),
  
  n_observed_variants_at_exception_residues =
    nrow(initiation_affected_variants),
  
  initiation_specific_reconciliation_performed =
    TRUE,
  
  coding_nucleotide_sequences_modified =
    FALSE,
  
  arbitrary_sequence_rescue_performed =
    FALSE,
  
  mutation_opportunities_enumerated =
    FALSE,
  
  mutation_rate_adjustment_performed =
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
  coding_sequence_verification_complete <-
  
  validation_summary$n_original_proteins ==
  360L &
  
  validation_summary$n_exact_transcript_mappings ==
  360L &
  
  validation_summary$n_verified_CDS ==
  360L &
  
  validation_summary$n_standard_translation_matches ==
  356L &
  
  validation_summary$
  n_validated_non_AUG_initiation_exceptions ==
  4L &
  
  validation_summary$
  n_observed_variants_at_exception_residues ==
  0L &
  
  !validation_summary$
  coding_nucleotide_sequences_modified &
  
  validation_summary$n_full_protein_sequence_matches ==
  360L &
  
  validation_summary$n_total_coding_nucleotides ==
  1419714L &
  
  validation_summary$n_original_stop_gained ==
  2912L &
  
  validation_summary$n_reconstructed_stop_gained ==
  2912L &
  
  validation_summary$n_fully_verified_stop_gained ==
  2912L &
  
  validation_summary$n_variant_discrepancies ==
  0L &
  
  validation_summary$
  n_verified_domain_evaluable_variants ==
  2780L &
  
  validation_summary$n_domain_evaluable_genes ==
  301L &
  
  validation_summary$original_inputs_unchanged

cat("\nCHECK 11: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 15. Export QC records
#
# Full coding sequences are stored in the cache,
# not duplicated in large CSV files.
# ------------------------------------------------------------

coding_sequence_qc <- coding_sequences %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    archived_transcript_id,
    
    versioned_protein_id,
    
    fasta_header,
    
    protein_length_aa,
    
    raw_cds_length,
    
    expected_coding_length,
    
    native_stop_present,
    
    coding_length,
    
    coding_length_matches,
    
    coding_length_divisible_by_three,
    
    unambiguous_DNA,
    
    translated_length_matches,
    
    internal_stop_present,
    
    full_protein_identity,
    
    cds_verified
  )

qc_outputs <- list(
  
  "08f2a_cds_fasta_provenance.csv" =
    fasta_provenance,
  
  "08f2a_fasta_header_qc.csv" =
    header_qc,
  
  "08f2a_transcript_mapping_qc.csv" =
    mapping_qc,
  
  "08f2a_cds_length_summary.csv" =
    length_qc,
  
  "08f2a_coding_sequence_qc.csv" =
    coding_sequence_qc,
  
  "08f2a_translation_summary.csv" =
    translation_qc,
  
  "08f2a_observed_stop_snv_verification.csv" =
    variant_cds,
  
  "08f2a_observed_stop_snv_summary.csv" =
    variant_qc,
  
  "08f2a_stop_codon_inventory.csv" =
    stop_codon_inventory,
  
  "08f2a_codon_substitution_inventory.csv" =
    codon_substitution_inventory,
  
  "08f2a_domain_opportunity_denominators.csv" =
    denominator_qc,
  
  "08f2a_validation_summary.csv" =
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

if (
  
  !isTRUE(
    
    validation_summary$
    coding_sequence_verification_complete
  )
  
) {
  
  stop(
    
    "Coding sequence verification requires review.\n",
    
    "Inspect CHECKS 4-11 and exported QC records.\n",
    
    "Original analytical inputs remain unchanged."
  )
}

# ------------------------------------------------------------
# 16. Save authoritative verified CDS reference
# ------------------------------------------------------------

result <- list(
  
  reference_release =
    "Ensembl 105 / GENCODE v39",
  
  analytical_population = paste(
    
    "All 360 representative proteins and",
    
    "2912 primary stop-gained SNVs."
  ),
  
  interpretation = paste(
    
    "Verified coding nucleotide sequences excluding",
    
    "native terminal stop codons.",
    
    "All observed primary stop-gained substitutions",
    
    "are independently reconstructed in transcript",
    
    "coding orientation."
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  fasta_provenance =
    fasta_provenance,
  
  header_qc =
    header_qc,
  
  mapping_qc =
    mapping_qc,
  
  mapping_problems =
    mapping_problems,
  
  coding_sequences =
    coding_sequences,
  
  coding_sequence_qc =
    coding_sequence_qc,
  
  length_qc =
    length_qc,
  
  length_problems =
    length_problems,
  
  translation_qc =
    translation_qc,
  
  initiation_exceptions =
    initiation_exceptions,
  
  initiation_exception_qc =
    initiation_exception_qc,
  
  initiation_affected_variants =
    initiation_affected_variants,
  
  translation_problems =
    translation_problems,
  
  observed_stop_snv_verification =
    variant_cds,
  
  variant_qc =
    variant_qc,
  
  variant_problems =
    variant_problems,
  
  stop_codon_inventory =
    stop_codon_inventory,
  
  codon_substitution_inventory =
    codon_substitution_inventory,
  
  denominator_qc =
    denominator_qc,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern =
    "08f2a_verified_cds_",
  
  tmpdir =
    CACHE_DIR,
  
  fileext =
    ".rds"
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

# ------------------------------------------------------------
# 17. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("CODING SEQUENCE VERIFICATION COMPLETE\n")

cat("============================================\n")

cat("\nRepresentative proteins: 360\n")

cat("Exact versioned CDS mappings: 360\n")

cat("Verified CDS sequences: 360\n")

cat("Full protein sequence matches: 360\n")

cat("Total coding nucleotides: 1419714\n")

cat("Verified observed stop-gained SNVs: 2912\n")

cat("Observed variant discrepancies: 0\n")

cat("Verified domain-evaluable variants: 2780\n")

cat("Domain-evaluable genes: 301\n")

cat("Mutation opportunities enumerated: FALSE\n")

cat("New hypothesis tests performed: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
