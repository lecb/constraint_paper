
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09c: OBSERVED STOP-GAINED SNV NMD ANNOTATION
#
# Primary population:
#   2912 validated stop-gained SNVs
#   324 variant-bearing representative genes
#
# Primary prediction:
#   Escape from exon-junction-dependent NMD
#   using the complete transcript and a 50 nt threshold.
#
# Distance convention:
#   Final junction coordinate minus final nucleotide
#   of the premature termination codon.
#
# No hypothesis testing.
# No new variant or transcript selection.
# No modification of authoritative upstream caches.
# ============================================================

suppressPackageStartupMessages({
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

INPUT_PATHS <- c(
  architecture = file.path(
    CACHE_DIR,
    "09_transcript_junction_architecture.rds"
  ),
  positions = file.path(
    CACHE_DIR,
    "07_primary_truncation_positions.rds"
  ),
  coding_sequences = file.path(
    CACHE_DIR,
    "08_verified_coding_sequences.rds"
  ),
  opportunities = file.path(
    CACHE_DIR,
    "08_stop_snv_opportunity_null.rds"
  )
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "09_observed_nmd_escape.rds"
)

PRIMARY_THRESHOLD <- 50L
SENSITIVITY_THRESHOLD <- 55L

stopifnot(all(file.exists(INPUT_PATHS)))

input_md5 <- unname(
  tools::md5sum(INPUT_PATHS)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

inputs <- lapply(INPUT_PATHS, readRDS)

architecture <- inputs$architecture
positions <- inputs$positions
coding_sequences <- inputs$coding_sequences
opportunity <- inputs$opportunities

stopifnot(
  isTRUE(
    architecture$validation_summary$
      transcript_junction_architecture_complete
  ),
  isTRUE(
    coding_sequences$validation_summary$
      coding_sequence_verification_complete
  ),
  isTRUE(
    opportunity$validation_summary$
      stop_snv_opportunity_null_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

print(
  tibble::tibble(
    input = names(INPUT_PATHS),
    path = unname(INPUT_PATHS),
    md5 = input_md5
  ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Recover frozen primary stop-gained SNVs
# ------------------------------------------------------------

v <- positions$validated_variants

required_variant_fields <- c(
  "requested_gene",
  "requested_transcript",
  "archived_transcript_id",
  "group",
  "variant_id",
  "chrom",
  "pos",
  "ref",
  "alt",
  "archived_cds_position",
  "aa_position",
  "protein_length_aa",
  "position_validated"
)

stopifnot(
  all(required_variant_fields %in% names(v)),
  nrow(v) == 2912L,
  all(v$position_validated),
  dplyr::n_distinct(v$requested_gene) == 324L,
  sum(v$group == "Discordant") == 709L,
  sum(v$group == "Background") == 2203L,
  all(nchar(v$ref) == 1L),
  all(nchar(v$alt) == 1L),
  all(v$ref != v$alt),
  all(v$aa_position >= 1L),
  all(v$aa_position <= v$protein_length_aa),
  all(v$archived_cds_position >= 1L),
  !anyDuplicated(
    v[c(
      "requested_gene",
      "requested_transcript",
      "variant_id"
    )]
  )
)

v <- v %>%
  dplyr::mutate(
    nmd_row_id = seq_len(dplyr::n())
  )

variant_inventory <- v %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_genes = dplyr::n_distinct(
      requested_gene
    ),
    n_transcripts = dplyr::n_distinct(
      archived_transcript_id
    ),
    .groups = "drop"
  )

cat("\nCHECK 2: FROZEN OBSERVED VARIANT POPULATION\n")

print(
  variant_inventory,
  width = Inf
)

# ------------------------------------------------------------
# 3. Join exact representative transcript architecture
# ------------------------------------------------------------

tx <- architecture$transcript_architecture

stopifnot(
  nrow(tx) == 360L,
  !anyDuplicated(tx$gene),
  all(tx$architecture_validated)
)

tx_reference <- tx %>%
  dplyr::transmute(
    requested_gene = gene,
    expected_group = group,
    expected_transcript = transcript,
    expected_archived_transcript =
      archived_transcript_id,
    expected_chromosome = chromosome,
    nmd_strand = strand,
    expected_protein_length =
      protein_length_aa,
    nmd_cds_length = cds_length,
    nmd_transcript_length =
      transcript_length,
    nmd_cds_start_tx = cds_start_tx,
    nmd_cds_end_tx = cds_end_tx,
    nmd_native_stop_start_tx =
      native_stop_start_tx,
    nmd_native_stop_end_tx =
      native_stop_end_tx,
    nmd_n_exons = n_exons,
    nmd_n_coding_exons = n_coding_exons,
    nmd_n_translation_exons =
      n_translation_exons,
    nmd_final_junction_tx =
      final_junction_tx,
    nmd_final_coding_junction_tx =
      final_coding_junction_tx,
    nmd_final_translation_junction_tx =
      final_translation_junction_tx,
    nmd_single_exon_transcript =
      single_exon_transcript,
    nmd_single_coding_exon =
      single_coding_exon,
    nmd_final_coding_exon_rank =
      final_coding_exon_rank,
    nmd_final_translation_exon_rank =
      final_translation_exon_rank,
    nmd_final_transcript_exon_rank =
      final_transcript_exon_rank,
    nmd_native_stop_has_downstream_junction =
      native_stop_has_downstream_junction,
    nmd_utr3_length = utr3_length
  )

v <- v %>%
  dplyr::left_join(
    tx_reference,
    by = "requested_gene"
  ) %>%
  dplyr::mutate(
    group_matches =
      group == expected_group,
    representative_transcript_matches =
      requested_transcript ==
      expected_transcript,
    archived_transcript_matches =
      archived_transcript_id ==
      expected_archived_transcript,
    chromosome_matches =
      sub("^chr", "", chrom) ==
      sub("^chr", "", expected_chromosome),
    protein_length_matches =
      protein_length_aa ==
      expected_protein_length
  )

stopifnot(
  nrow(v) == 2912L,
  all(v$group_matches),
  all(v$representative_transcript_matches),
  all(v$archived_transcript_matches),
  all(v$chromosome_matches),
  all(v$protein_length_matches),
  all(v$nmd_strand %in% c("+", "-")),
  all(
    v$archived_cds_position <=
      v$nmd_cds_length
  )
)

identity_qc <- v %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_group_matches =
      sum(group_matches),
    n_representative_transcript_matches =
      sum(representative_transcript_matches),
    n_archived_transcript_matches =
      sum(archived_transcript_matches),
    n_chromosome_matches =
      sum(chromosome_matches),
    n_protein_length_matches =
      sum(protein_length_matches),
    .groups = "drop"
  )

cat("\nCHECK 3: VARIANT-TRANSCRIPT IDENTITY\n")

print(
  identity_qc,
  width = Inf
)

# ------------------------------------------------------------
# 4. Strand-aware coordinate mapping functions
#
# Use the verified complete exon maps from Module 09b.
# ------------------------------------------------------------

genomic_to_transcript <- function(
    genomic_position,
    exon_map,
    tx_strand
) {
  
  genomic_position <- as.integer(
    genomic_position
  )
  
  out <- rep(
    NA_integer_,
    length(genomic_position)
  )
  
  for (i in seq_len(nrow(exon_map))) {
    
    inside <-
      genomic_position >=
      exon_map$genomic_start[i] &
      genomic_position <=
      exon_map$genomic_end[i]
    
    offset <- if (tx_strand == "+") {
      
      genomic_position[inside] -
        exon_map$genomic_start[i]
      
    } else {
      
      exon_map$genomic_end[i] -
        genomic_position[inside]
    }
    
    out[inside] <-
      exon_map$tx_start[i] + offset
  }
  
  out
}

transcript_to_genomic <- function(
    transcript_position,
    exon_map,
    tx_strand
) {
  
  transcript_position <- as.integer(
    transcript_position
  )
  
  out <- rep(
    NA_integer_,
    length(transcript_position)
  )
  
  for (i in seq_len(nrow(exon_map))) {
    
    inside <-
      transcript_position >=
      exon_map$tx_start[i] &
      transcript_position <=
      exon_map$tx_end[i]
    
    offset <-
      transcript_position[inside] -
      exon_map$tx_start[i]
    
    out[inside] <- if (tx_strand == "+") {
      
      exon_map$genomic_start[i] + offset
      
    } else {
      
      exon_map$genomic_end[i] - offset
    }
  }
  
  out
}

transcript_exon_rank <- function(
    transcript_position,
    exon_map
) {
  
  out <- rep(
    NA_integer_,
    length(transcript_position)
  )
  
  for (i in seq_len(nrow(exon_map))) {
    
    inside <-
      transcript_position >=
      exon_map$tx_start[i] &
      transcript_position <=
      exon_map$tx_end[i]
    
    out[inside] <- exon_map$exon_rank[i]
  }
  
  out
}

# ------------------------------------------------------------
# 5. Coordinate mapping unit tests
# ------------------------------------------------------------

toy_plus <- tibble::tibble(
  genomic_start = c(100L, 200L),
  genomic_end = c(109L, 219L),
  tx_start = c(1L, 11L),
  tx_end = c(10L, 30L),
  exon_rank = c(1L, 2L)
)

toy_minus <- tibble::tibble(
  genomic_start = c(200L, 100L),
  genomic_end = c(219L, 109L),
  tx_start = c(1L, 21L),
  tx_end = c(20L, 30L),
  exon_rank = c(1L, 2L)
)

stopifnot(
  identical(
    genomic_to_transcript(
      c(100L, 109L, 200L, 219L),
      toy_plus,
      "+"
    ),
    c(1L, 10L, 11L, 30L)
  ),
  identical(
    genomic_to_transcript(
      c(219L, 200L, 109L, 100L),
      toy_minus,
      "-"
    ),
    c(1L, 20L, 21L, 30L)
  ),
  identical(
    transcript_to_genomic(
      c(9L, 10L, 11L),
      toy_plus,
      "+"
    ),
    c(108L, 109L, 200L)
  ),
  identical(
    transcript_to_genomic(
      c(19L, 20L, 21L),
      toy_minus,
      "-"
    ),
    c(201L, 200L, 109L)
  ),
  identical(
    transcript_exon_rank(
      c(9L, 10L, 11L),
      toy_plus
    ),
    c(1L, 1L, 2L)
  ),
  is.na(
    genomic_to_transcript(
      150L,
      toy_plus,
      "+"
    )
  )
)

cat("\nCHECK 4: SYNTHETIC COORDINATE TESTS\n")
cat("Forward-strand mapping: PASS\n")
cat("Reverse-strand mapping: PASS\n")
cat("Split-codon mapping: PASS\n")
cat("Exon-rank mapping: PASS\n")
cat("Intronic position rejection: PASS\n")

# ------------------------------------------------------------
# 6. Reconstruct premature termination codons
#
# aa_position = affected reference amino acid.
#
# Premature stop codon occupies CDS positions:
#   (aa_position - 1) * 3 + 1
#   through aa_position * 3.
#
# Primary termination coordinate is the final
# nucleotide of that reconstructed stop codon.
# ------------------------------------------------------------

v <- v %>%
  dplyr::mutate(
    ptc_cds_start =
      as.integer(
        (aa_position - 1L) * 3L + 1L
      ),
    ptc_cds_end =
      as.integer(aa_position * 3L),
    ptc_cds_middle =
      ptc_cds_start + 1L,
    ptc_tx_start =
      as.integer(
        nmd_cds_start_tx +
          ptc_cds_start - 1L
      ),
    ptc_tx_middle =
      ptc_tx_start + 1L,
    ptc_tx_end =
      ptc_tx_start + 2L,
    expected_variant_tx_position =
      as.integer(
        nmd_cds_start_tx +
          archived_cds_position - 1L
      ),
    variant_codon_offset =
      archived_cds_position -
      ptc_cds_start + 1L,
    variant_within_ptc =
      archived_cds_position >= ptc_cds_start &
      archived_cds_position <= ptc_cds_end,
    ptc_within_reference_cds =
      ptc_cds_start >= 1L &
      ptc_cds_end <= nmd_cds_length,
    ptc_before_native_stop =
      ptc_tx_end < nmd_native_stop_start_tx
  )

stopifnot(
  all(v$variant_within_ptc),
  all(v$variant_codon_offset %in% 1:3),
  all(v$ptc_within_reference_cds),
  all(v$ptc_before_native_stop),
  all(v$ptc_tx_end <= v$nmd_cds_end_tx)
)

# ------------------------------------------------------------
# 7. Independently verify stop-generating alleles
#
# Reconcile with the previously enumerated and
# sequence-verified stop-SNV opportunity universe.
#
# Preserve transcript-specific coding orientation.
# ------------------------------------------------------------

complement_base <- function(x) {
  
  chartr(
    "ACGT",
    "TGCA",
    toupper(x)
  )
}

v <- v %>%
  dplyr::mutate(
    observed_coding_ref = ifelse(
      nmd_strand == "+",
      toupper(ref),
      complement_base(ref)
    ),
    observed_coding_alt = ifelse(
      nmd_strand == "+",
      toupper(alt),
      complement_base(alt)
    )
  )

opportunities <- opportunity$opportunities

required_opportunity_fields <- c(
  "gene",
  "transcript",
  "archived_transcript_id",
  "cds_position",
  "aa_position",
  "reference_codon",
  "alternative_codon",
  "codon_offset",
  "coding_ref",
  "coding_alt"
)

stopifnot(
  all(
    required_opportunity_fields %in%
      names(opportunities)
  ),
  nrow(opportunities) == 180577L
)

opportunity_reference <- opportunities %>%
  dplyr::transmute(
    requested_gene = gene,
    requested_transcript = transcript,
    archived_transcript_id,
    archived_cds_position = cds_position,
    observed_coding_ref = coding_ref,
    observed_coding_alt = coding_alt,
    opportunity_aa_position =
      aa_position,
    opportunity_reference_codon =
      reference_codon,
    opportunity_alternative_codon =
      alternative_codon,
    opportunity_codon_offset =
      codon_offset,
    opportunity_recovered = TRUE
  )

opportunity_keys <- c(
  "requested_gene",
  "requested_transcript",
  "archived_transcript_id",
  "archived_cds_position",
  "observed_coding_ref",
  "observed_coding_alt"
)

stopifnot(
  !anyDuplicated(
    opportunity_reference[opportunity_keys]
  )
)

v <- v %>%
  dplyr::left_join(
    opportunity_reference,
    by = opportunity_keys
  ) %>%
  dplyr::mutate(
    opportunity_aa_position_matches =
      aa_position == opportunity_aa_position,
    opportunity_codon_offset_matches =
      variant_codon_offset ==
      opportunity_codon_offset,
    alternative_is_stop_codon =
      opportunity_alternative_codon %in%
      c("TAA", "TAG", "TGA"),
    reference_is_sense_codon =
      !opportunity_reference_codon %in%
      c("TAA", "TAG", "TGA")
  )

stopifnot(
  nrow(v) == 2912L,
  !anyNA(v$opportunity_recovered),
  all(v$opportunity_recovered),
  all(v$opportunity_aa_position_matches),
  all(v$opportunity_codon_offset_matches),
  all(v$alternative_is_stop_codon),
  all(v$reference_is_sense_codon)
)

opportunity_qc <- v %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_recovered_opportunities =
      sum(opportunity_recovered),
    n_aa_position_matches =
      sum(opportunity_aa_position_matches),
    n_codon_offset_matches =
      sum(opportunity_codon_offset_matches),
    n_verified_stop_codons =
      sum(alternative_is_stop_codon),
    .groups = "drop"
  )

cat("\nCHECK 5: PREMATURE STOP CODON VERIFICATION\n")

print(
  opportunity_qc,
  width = Inf
)

# ------------------------------------------------------------
# 8. Map observed SNVs and complete premature codons
#
# Verify each observed genomic SNV against the
# archived CDS-derived transcript position.
#
# Map all three codon nucleotides individually,
# including codons spanning exon junctions.
# ------------------------------------------------------------

variants_by_gene <- split(
  v,
  v$requested_gene
)

coordinate_results <- list()

for (g in names(variants_by_gene)) {
  
  x <- variants_by_gene[[g]]
  
  exon_map <- architecture$exon_maps[[g]]
  
  stopifnot(
    !is.null(exon_map),
    nrow(exon_map) > 0L,
    length(unique(x$nmd_strand)) == 1L
  )
  
  tx_strand <- unique(x$nmd_strand)
  
  observed_tx <- genomic_to_transcript(
    x$pos,
    exon_map,
    tx_strand
  )
  
  recovered_genomic <- transcript_to_genomic(
    x$expected_variant_tx_position,
    exon_map,
    tx_strand
  )
  
  ptc_genomic_1 <- transcript_to_genomic(
    x$ptc_tx_start,
    exon_map,
    tx_strand
  )
  
  ptc_genomic_2 <- transcript_to_genomic(
    x$ptc_tx_middle,
    exon_map,
    tx_strand
  )
  
  ptc_genomic_3 <- transcript_to_genomic(
    x$ptc_tx_end,
    exon_map,
    tx_strand
  )
  
  exon_1 <- transcript_exon_rank(
    x$ptc_tx_start,
    exon_map
  )
  
  exon_2 <- transcript_exon_rank(
    x$ptc_tx_middle,
    exon_map
  )
  
  exon_3 <- transcript_exon_rank(
    x$ptc_tx_end,
    exon_map
  )
  
  variant_exon <- transcript_exon_rank(
    observed_tx,
    exon_map
  )
  
  codon_genomic_matrix <- cbind(
    ptc_genomic_1,
    ptc_genomic_2,
    ptc_genomic_3
  )
  
  expected_genomic_from_codon <-
    codon_genomic_matrix[
      cbind(
        seq_len(nrow(x)),
        as.integer(x$variant_codon_offset)
      )
    ]
  
  stopifnot(
    !anyNA(observed_tx),
    !anyNA(recovered_genomic),
    !anyNA(codon_genomic_matrix),
    !anyNA(exon_1),
    !anyNA(exon_2),
    !anyNA(exon_3),
    !anyNA(variant_exon)
  )
  
  coordinate_results[[g]] <- tibble::tibble(
    nmd_row_id = x$nmd_row_id,
    observed_variant_tx_position =
      observed_tx,
    observed_variant_exon_rank =
      variant_exon,
    recovered_variant_genomic_position =
      recovered_genomic,
    ptc_genomic_position_1 =
      ptc_genomic_1,
    ptc_genomic_position_2 =
      ptc_genomic_2,
    ptc_genomic_position_3 =
      ptc_genomic_3,
    ptc_start_exon_rank = exon_1,
    ptc_middle_exon_rank = exon_2,
    ptc_end_exon_rank = exon_3,
    ptc_spans_exon_junction =
      exon_1 != exon_3,
    ptc_start_exon_length =
      exon_map$exon_length[
        match(exon_1, exon_map$exon_rank)
      ],
    ptc_end_exon_length =
      exon_map$exon_length[
        match(exon_3, exon_map$exon_rank)
      ],
    observed_transcript_position_matches =
      observed_tx ==
      x$expected_variant_tx_position,
    reverse_genomic_mapping_matches =
      recovered_genomic == x$pos,
    observed_codon_genomic_position_matches =
      expected_genomic_from_codon == x$pos,
    ptc_nucleotide_1_roundtrip_matches =
      genomic_to_transcript(
        ptc_genomic_1,
        exon_map,
        tx_strand
      ) == x$ptc_tx_start,
    ptc_nucleotide_2_roundtrip_matches =
      genomic_to_transcript(
        ptc_genomic_2,
        exon_map,
        tx_strand
      ) == x$ptc_tx_middle,
    ptc_nucleotide_3_roundtrip_matches =
      genomic_to_transcript(
        ptc_genomic_3,
        exon_map,
        tx_strand
      ) == x$ptc_tx_end
  )
}

coordinate_results <- dplyr::bind_rows(
  coordinate_results
)

stopifnot(
  nrow(coordinate_results) == 2912L,
  !anyDuplicated(
    coordinate_results$nmd_row_id
  )
)

v <- v %>%
  dplyr::left_join(
    coordinate_results,
    by = "nmd_row_id"
  ) %>%
  dplyr::mutate(
    coordinate_validated =
      observed_transcript_position_matches &
      reverse_genomic_mapping_matches &
      observed_codon_genomic_position_matches &
      ptc_nucleotide_1_roundtrip_matches &
      ptc_nucleotide_2_roundtrip_matches &
      ptc_nucleotide_3_roundtrip_matches
  )

coordinate_problems <- v %>%
  dplyr::filter(
    is.na(coordinate_validated) |
      !coordinate_validated
  )

if (nrow(coordinate_problems) > 0L) {
  
  readr::write_csv(
    coordinate_problems,
    file.path(
      QC_DIR,
      "09c_coordinate_problems.csv"
    )
  )
  
  stop(
    "Observed variant coordinate reconciliation failed."
  )
}

stopifnot(
  nrow(v) == 2912L,
  all(v$coordinate_validated)
)

coordinate_qc <- v %>%
  dplyr::group_by(group, nmd_strand) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_validated_coordinates =
      sum(coordinate_validated),
    n_split_ptc_codons =
      sum(ptc_spans_exon_junction),
    n_verified_ptc_nucleotides =
      3L * sum(coordinate_validated),
    .groups = "drop"
  )

cat("\nCHECK 6: OBSERVED VARIANT COORDINATE RECONCILIATION\n")

print(
  coordinate_qc,
  width = Inf
)

cat(
  "Verified premature stop nucleotides:",
  sum(
    coordinate_qc$n_verified_ptc_nucleotides
  ),
  "\n"
)

# ------------------------------------------------------------
# 9. NMD escape prediction function
#
# A missing junction is not automatically escape.
#
# TRUE is assigned when there is an explicitly
# verified absence of a relevant junction,
# or when the distance is at most the threshold.
#
# Unresolved annotations remain NA.
# ------------------------------------------------------------

predict_junction_escape <- function(
    stop_position,
    final_junction,
    verified_no_junction,
    threshold = 50L,
    validated = TRUE
) {
  
  n <- length(stop_position)
  
  stopifnot(
    length(final_junction) == n,
    length(verified_no_junction) == n,
    length(validated) %in% c(1L, n),
    length(threshold) == 1L,
    !is.na(threshold),
    threshold >= 0L
  )
  
  validated <- rep_len(validated, n)
  
  out <- rep(NA, n)
  
  eligible <-
    !is.na(stop_position) &
    !is.na(validated) &
    validated &
    !is.na(verified_no_junction)
  
  no_junction <-
    eligible &
    verified_no_junction &
    is.na(final_junction)
  
  known_junction <-
    eligible &
    !verified_no_junction &
    !is.na(final_junction)
  
  out[no_junction] <- TRUE
  
  out[known_junction] <-
    final_junction[known_junction] -
    stop_position[known_junction] <=
    threshold
  
  out
}

# ------------------------------------------------------------
# 10. Unit tests for prediction boundaries
# ------------------------------------------------------------

toy_stop <- c(
  100L, 99L, 101L, 95L,
  94L, 150L, 151L, 200L
)

toy_junction <- rep(
  150L,
  length(toy_stop)
)

toy_50 <- predict_junction_escape(
  stop_position = toy_stop,
  final_junction = toy_junction,
  verified_no_junction =
    rep(FALSE, length(toy_stop)),
  threshold = 50L
)

toy_55 <- predict_junction_escape(
  stop_position = toy_stop,
  final_junction = toy_junction,
  verified_no_junction =
    rep(FALSE, length(toy_stop)),
  threshold = 55L
)

stopifnot(
  identical(
    toy_50,
    c(
      TRUE, FALSE, TRUE, FALSE,
      FALSE, TRUE, TRUE, TRUE
    )
  ),
  identical(
    toy_55,
    c(
      TRUE, TRUE, TRUE, TRUE,
      FALSE, TRUE, TRUE, TRUE
    )
  ),
  isTRUE(
    predict_junction_escape(
      100L,
      NA_integer_,
      TRUE
    )
  ),
  is.na(
    predict_junction_escape(
      100L,
      NA_integer_,
      FALSE
    )
  ),
  is.na(
    predict_junction_escape(
      100L,
      150L,
      FALSE,
      validated = FALSE
    )
  ),
  is.na(
    predict_junction_escape(
      NA_integer_,
      150L,
      FALSE
    )
  )
)

cat("\nCHECK 7: NMD PREDICTION UNIT TESTS\n")
cat("50 nt threshold: PASS\n")
cat("55 nt threshold: PASS\n")
cat("Final-exon classification: PASS\n")
cat("Verified single-exon classification: PASS\n")
cat("Unresolved annotation preservation: PASS\n")

# ------------------------------------------------------------
# 11. Apply primary and sensitivity predictions
#
# Coding and translation junction predictions
# are diagnostic analogues, not reproductions
# of the historical genomic-coordinate method.
# ------------------------------------------------------------

v <- v %>%
  dplyr::mutate(
    distance_ptc_end_to_final_junction =
      nmd_final_junction_tx - ptc_tx_end,
    
    distance_ptc_start_to_final_junction =
      nmd_final_junction_tx - ptc_tx_start,
    
    distance_variant_to_final_junction =
      nmd_final_junction_tx -
      observed_variant_tx_position,
    
    distance_ptc_end_to_coding_junction =
      nmd_final_coding_junction_tx -
      ptc_tx_end,
    
    distance_ptc_end_to_translation_junction =
      nmd_final_translation_junction_tx -
      ptc_tx_end,
    
    ptc_ends_in_final_transcript_exon =
      ptc_end_exon_rank ==
      nmd_final_transcript_exon_rank,
    
    ptc_ends_in_final_coding_exon =
      ptc_end_exon_rank ==
      nmd_final_coding_exon_rank,
    
    nmd_escape_50 =
      predict_junction_escape(
        stop_position = ptc_tx_end,
        final_junction =
          nmd_final_junction_tx,
        verified_no_junction =
          nmd_single_exon_transcript,
        threshold = PRIMARY_THRESHOLD,
        validated = coordinate_validated
      ),
    
    nmd_escape_55 =
      predict_junction_escape(
        stop_position = ptc_tx_end,
        final_junction =
          nmd_final_junction_tx,
        verified_no_junction =
          nmd_single_exon_transcript,
        threshold = SENSITIVITY_THRESHOLD,
        validated = coordinate_validated
      ),
    
    nmd_escape_coding_junction_50 =
      predict_junction_escape(
        stop_position = ptc_tx_end,
        final_junction =
          nmd_final_coding_junction_tx,
        verified_no_junction =
          nmd_single_coding_exon,
        threshold = PRIMARY_THRESHOLD,
        validated = coordinate_validated
      ),
    
    nmd_escape_translation_junction_50 =
      predict_junction_escape(
        stop_position = ptc_tx_end,
        final_junction =
          nmd_final_translation_junction_tx,
        verified_no_junction =
          nmd_n_translation_exons == 1L,
        threshold = PRIMARY_THRESHOLD,
        validated = coordinate_validated
      ),
    
    nmd_escape_stop_start_50 =
      predict_junction_escape(
        stop_position = ptc_tx_start,
        final_junction =
          nmd_final_junction_tx,
        verified_no_junction =
          nmd_single_exon_transcript,
        threshold = PRIMARY_THRESHOLD,
        validated = coordinate_validated
      ),
    
    nmd_prediction_status =
      dplyr::case_when(
        is.na(nmd_escape_50) ~
          "Unresolved",
        nmd_escape_50 ~
          "Predicted escape",
        !nmd_escape_50 ~
          "Predicted susceptible"
      ),
    
    primary_prediction_reason =
      dplyr::case_when(
        is.na(nmd_escape_50) ~
          "Unresolved",
        nmd_single_exon_transcript ~
          "No transcript exon junction",
        ptc_ends_in_final_transcript_exon ~
          "PTC ends in final transcript exon",
        distance_ptc_end_to_final_junction <=
          PRIMARY_THRESHOLD ~
          "PTC within threshold upstream of final junction",
        TRUE ~
          "PTC more than threshold upstream of final junction"
      )
  )

prediction_columns <- c(
  "nmd_escape_50",
  "nmd_escape_55",
  "nmd_escape_coding_junction_50",
  "nmd_escape_translation_junction_50",
  "nmd_escape_stop_start_50"
)

stopifnot(
  all(
    vapply(
      v[prediction_columns],
      is.logical,
      logical(1)
    )
  ),
  !anyNA(v$nmd_escape_50),
  all(
    !v$nmd_escape_50 |
      v$nmd_escape_55
  ),
  all(
    !v$nmd_escape_stop_start_50 |
      v$nmd_escape_50
  ),
  all(
    !v$nmd_escape_50 |
      v$nmd_escape_coding_junction_50
  ),
  all(
    !v$nmd_escape_50 |
      v$nmd_escape_translation_junction_50
  )
)

# Independently reconcile the complete-transcript
# primary classification with the signed distance.

stopifnot(
  all(
    v$nmd_escape_50 ==
      (
        v$distance_ptc_end_to_final_junction <=
          PRIMARY_THRESHOLD
      )
  )
)

# ------------------------------------------------------------
# 12. Descriptive variant-level prediction inventory
#
# Pooled proportions are descriptive only.
# No statistical comparison is performed.
# ------------------------------------------------------------

prediction_inventory <- dplyr::bind_rows(
  lapply(
    prediction_columns,
    function(nm) {
      
      v %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(
          prediction = nm,
          n_variants = dplyr::n(),
          n_evaluable =
            sum(!is.na(.data[[nm]])),
          n_predicted_escape =
            sum(
              .data[[nm]] == TRUE,
              na.rm = TRUE
            ),
          n_predicted_susceptible =
            sum(
              .data[[nm]] == FALSE,
              na.rm = TRUE
            ),
          n_unresolved =
            sum(is.na(.data[[nm]])),
          proportion_escape =
            ifelse(
              n_evaluable > 0L,
              n_predicted_escape /
                n_evaluable,
              NA_real_
            ),
          .groups = "drop"
        )
    }
  )
)

stopifnot(
  nrow(prediction_inventory) == 10L,
  all(
    prediction_inventory$n_evaluable +
      prediction_inventory$n_unresolved ==
      prediction_inventory$n_variants
  ),
  all(
    prediction_inventory$
      n_predicted_escape +
      prediction_inventory$
      n_predicted_susceptible ==
      prediction_inventory$n_evaluable
  )
)

cat("\nCHECK 8: OBSERVED NMD PREDICTION INVENTORY\n")

print(
  prediction_inventory,
  n = Inf,
  width = Inf
)

primary_reason_qc <- v %>%
  dplyr::count(
    group,
    nmd_prediction_status,
    primary_prediction_reason,
    name = "n_variants"
  )

cat("\nPrimary prediction reasons:\n")

print(
  primary_reason_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 13. Identify sensitivity-dependent predictions
# ------------------------------------------------------------

sensitivity_columns <- setdiff(
  prediction_columns,
  "nmd_escape_50"
)

sensitivity_qc <- dplyr::bind_rows(
  lapply(
    sensitivity_columns,
    function(nm) {
      
      v %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(
          alternative_definition = nm,
          n_variants = dplyr::n(),
          n_predictions_agree =
            sum(
              nmd_escape_50 ==
                .data[[nm]],
              na.rm = TRUE
            ),
          n_predictions_differ =
            sum(
              nmd_escape_50 !=
                .data[[nm]],
              na.rm = TRUE
            ),
          n_primary_escape_alternative_susceptible =
            sum(
              nmd_escape_50 &
                !.data[[nm]],
              na.rm = TRUE
            ),
          n_primary_susceptible_alternative_escape =
            sum(
              !nmd_escape_50 &
                .data[[nm]],
              na.rm = TRUE
            ),
          n_unresolved =
            sum(
              is.na(nmd_escape_50) |
                is.na(.data[[nm]])
            ),
          .groups = "drop"
        )
    }
  )
)

sensitivity_changed_variants <- v %>%
  dplyr::filter(
    nmd_escape_50 != nmd_escape_55 |
      nmd_escape_50 !=
      nmd_escape_coding_junction_50 |
      nmd_escape_50 !=
      nmd_escape_translation_junction_50 |
      nmd_escape_50 !=
      nmd_escape_stop_start_50
  ) %>%
  dplyr::select(
    requested_gene,
    group,
    archived_transcript_id,
    variant_id,
    aa_position,
    archived_cds_position,
    ptc_tx_start,
    ptc_tx_end,
    nmd_final_junction_tx,
    nmd_final_coding_junction_tx,
    nmd_final_translation_junction_tx,
    distance_ptc_end_to_final_junction,
    dplyr::all_of(prediction_columns)
  )

cat("\nCHECK 9: PREDICTION SENSITIVITY RECONCILIATION\n")

print(
  sensitivity_qc,
  n = Inf,
  width = Inf
)

cat("\nGenes with changed coding-junction predictions:\n")

print(
  v %>%
    dplyr::filter(
      nmd_escape_50 !=
        nmd_escape_coding_junction_50
    ) %>%
    dplyr::count(
      requested_gene,
      group,
      name = "n_changed_variants"
    ) %>%
    dplyr::arrange(
      dplyr::desc(n_changed_variants)
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 14. Audit premature stop codons spanning junctions
# ------------------------------------------------------------

split_ptc_inventory <- v %>%
  dplyr::filter(
    ptc_spans_exon_junction
  ) %>%
  dplyr::select(
    requested_gene,
    group,
    archived_transcript_id,
    variant_id,
    nmd_strand,
    aa_position,
    archived_cds_position,
    ptc_tx_start,
    ptc_tx_middle,
    ptc_tx_end,
    ptc_genomic_position_1,
    ptc_genomic_position_2,
    ptc_genomic_position_3,
    ptc_start_exon_rank,
    ptc_middle_exon_rank,
    ptc_end_exon_rank,
    opportunity_reference_codon,
    opportunity_alternative_codon,
    nmd_escape_50,
    coordinate_validated
  )

cat("\nCHECK 10: SPLIT PREMATURE STOP CODON INVENTORY\n")

cat(
  "Variants producing junction-spanning PTCs:",
  nrow(split_ptc_inventory),
  "\n"
)

print(
  split_ptc_inventory %>%
    dplyr::count(
      group,
      name = "n_split_ptc_variants"
    ),
  width = Inf
)

cat("\nExample split PTC records:\n")

print(
  utils::head(
    split_ptc_inventory,
    10L
  ),
  width = Inf
)

# ------------------------------------------------------------
# 15. Preserve gene-level denominators
#
# Include all 360 representative genes.
#
# Genes without observed stop-gained SNVs have
# undefined escape proportions, not zero proportions.
#
# Gene-level hypothesis testing is deferred to 09d.
# ------------------------------------------------------------

observed_gene_counts <- v %>%
  dplyr::group_by(
    requested_gene,
    group
  ) %>%
  dplyr::summarise(
    n_observed_stop_gained =
      dplyr::n(),
    n_nmd_evaluable =
      sum(!is.na(nmd_escape_50)),
    n_predicted_escape_50 =
      sum(nmd_escape_50, na.rm = TRUE),
    n_predicted_susceptible_50 =
      sum(!nmd_escape_50, na.rm = TRUE),
    n_unresolved =
      sum(is.na(nmd_escape_50)),
    n_predicted_escape_55 =
      sum(nmd_escape_55, na.rm = TRUE),
    n_evaluable_55 =
      sum(!is.na(nmd_escape_55)),
    n_predicted_escape_coding_50 =
      sum(
        nmd_escape_coding_junction_50,
        na.rm = TRUE
      ),
    n_evaluable_coding_50 =
      sum(
        !is.na(
          nmd_escape_coding_junction_50
        )
      ),
    n_predicted_escape_translation_50 =
      sum(
        nmd_escape_translation_junction_50,
        na.rm = TRUE
      ),
    n_evaluable_translation_50 =
      sum(
        !is.na(
          nmd_escape_translation_junction_50
        )
      ),
    n_predicted_escape_stop_start_50 =
      sum(
        nmd_escape_stop_start_50,
        na.rm = TRUE
      ),
    n_evaluable_stop_start_50 =
      sum(
        !is.na(
          nmd_escape_stop_start_50
        )
      ),
    n_split_ptc_variants =
      sum(ptc_spans_exon_junction),
    .groups = "drop"
  )

safe_proportion <- function(numerator, denominator) {
  
  out <- rep(
    NA_real_,
    length(numerator)
  )
  
  valid <-
    !is.na(numerator) &
    !is.na(denominator) &
    denominator > 0L
  
  out[valid] <-
    numerator[valid] /
    denominator[valid]
  
  out
}

count_columns <- setdiff(
  names(observed_gene_counts),
  c("requested_gene", "group")
)

gene_summary <- tx %>%
  dplyr::left_join(
    observed_gene_counts,
    by = c(
      "gene" = "requested_gene",
      "group" = "group"
    )
  ) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(count_columns),
      ~ dplyr::coalesce(.x, 0L)
    ),
    proportion_escape_50 =
      safe_proportion(
        n_predicted_escape_50,
        n_nmd_evaluable
      ),
    proportion_escape_55 =
      safe_proportion(
        n_predicted_escape_55,
        n_evaluable_55
      ),
    proportion_escape_coding_50 =
      safe_proportion(
        n_predicted_escape_coding_50,
        n_evaluable_coding_50
      ),
    proportion_escape_translation_50 =
      safe_proportion(
        n_predicted_escape_translation_50,
        n_evaluable_translation_50
      ),
    proportion_escape_stop_start_50 =
      safe_proportion(
        n_predicted_escape_stop_start_50,
        n_evaluable_stop_start_50
      ),
    observed_nmd_evaluable =
      n_nmd_evaluable > 0L,
    observed_nmd_status =
      dplyr::case_when(
        n_observed_stop_gained == 0L ~
          "No observed primary stop-gained SNVs",
        n_nmd_evaluable == 0L ~
          "No evaluable predictions",
        n_unresolved > 0L ~
          "Partially evaluable",
        TRUE ~
          "Fully evaluable"
      )
  ) %>%
  dplyr::arrange(gene)

stopifnot(
  nrow(gene_summary) == 360L,
  !anyDuplicated(gene_summary$gene),
  sum(
    gene_summary$n_observed_stop_gained
  ) == 2912L,
  sum(
    gene_summary$n_nmd_evaluable
  ) == 2912L,
  sum(
    gene_summary$observed_nmd_evaluable
  ) == 324L,
  sum(
    gene_summary$n_observed_stop_gained == 0L
  ) == 36L,
  all(
    is.na(
      gene_summary$proportion_escape_50[
        !gene_summary$observed_nmd_evaluable
      ]
    )
  ),
  all(
    is.finite(
      gene_summary$proportion_escape_50[
        gene_summary$observed_nmd_evaluable
      ]
    )
  )
)

gene_denominator_qc <- gene_summary %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_representative_genes =
      dplyr::n(),
    n_observed_variant_genes =
      sum(n_observed_stop_gained > 0L),
    n_nmd_evaluable_genes =
      sum(observed_nmd_evaluable),
    n_genes_without_stop_gained =
      sum(n_observed_stop_gained == 0L),
    n_observed_variants =
      sum(n_observed_stop_gained),
    n_evaluable_variants =
      sum(n_nmd_evaluable),
    n_predicted_escape =
      sum(n_predicted_escape_50),
    n_unresolved =
      sum(n_unresolved),
    .groups = "drop"
  )

cat("\nCHECK 11: GENE-LEVEL DENOMINATORS\n")

print(
  gene_denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 16. Verify original variant population preserved
# ------------------------------------------------------------

original_keys <- positions$validated_variants %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    archived_transcript_id,
    group,
    variant_id
  ) %>%
  dplyr::arrange(
    requested_gene,
    requested_transcript,
    variant_id
  )

revised_keys <- v %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    archived_transcript_id,
    group,
    variant_id
  ) %>%
  dplyr::arrange(
    requested_gene,
    requested_transcript,
    variant_id
  )

original_population_preserved <- identical(
  original_keys,
  revised_keys
)

stopifnot(
  original_population_preserved
)

# ------------------------------------------------------------
# 17. Final validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_original_variants = 2912L,
  n_annotated_variants = nrow(v),
  n_discordant_variants =
    sum(v$group == "Discordant"),
  n_background_variants =
    sum(v$group == "Background"),
  n_representative_genes =
    nrow(gene_summary),
  n_variant_bearing_genes =
    sum(
      gene_summary$n_observed_stop_gained > 0L
    ),
  n_nmd_evaluable_genes =
    sum(
      gene_summary$observed_nmd_evaluable
    ),
  n_exact_transcript_matches =
    sum(v$archived_transcript_matches),
  n_verified_stop_snv_opportunities =
    sum(v$opportunity_recovered),
  n_verified_variant_coordinates =
    sum(v$coordinate_validated),
  n_verified_ptc_nucleotides =
    3L * sum(v$coordinate_validated),
  n_split_ptc_variants =
    sum(v$ptc_spans_exon_junction),
  n_primary_predictions =
    sum(!is.na(v$nmd_escape_50)),
  n_primary_unresolved =
    sum(is.na(v$nmd_escape_50)),
  n_50_55_threshold_changes =
    sum(v$nmd_escape_50 != v$nmd_escape_55),
  n_coding_junction_changes =
    sum(
      v$nmd_escape_50 !=
        v$nmd_escape_coding_junction_50
    ),
  n_translation_junction_changes =
    sum(
      v$nmd_escape_50 !=
        v$nmd_escape_translation_junction_50
    ),
  n_stop_coordinate_changes =
    sum(
      v$nmd_escape_50 !=
        v$nmd_escape_stop_start_50
    ),
  original_population_preserved =
    original_population_preserved,
  unresolved_predictions_recoded_as_false =
    FALSE,
  hypothesis_tests_performed = FALSE,
  new_variant_selection_performed = FALSE,
  new_transcript_selection_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUT_PATHS)),
      input_md5
    )
)

validation_summary$
  observed_nmd_annotation_complete <-
  validation_summary$n_annotated_variants ==
  2912L &
  validation_summary$n_discordant_variants ==
  709L &
  validation_summary$n_background_variants ==
  2203L &
  validation_summary$n_representative_genes ==
  360L &
  validation_summary$n_variant_bearing_genes ==
  324L &
  validation_summary$n_nmd_evaluable_genes ==
  324L &
  validation_summary$n_exact_transcript_matches ==
  2912L &
  validation_summary$n_verified_stop_snv_opportunities ==
  2912L &
  validation_summary$n_verified_variant_coordinates ==
  2912L &
  validation_summary$n_verified_ptc_nucleotides ==
  8736L &
  validation_summary$n_primary_predictions ==
  2912L &
  validation_summary$n_primary_unresolved ==
  0L &
  validation_summary$original_population_preserved &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 12: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

stopifnot(
  isTRUE(
    validation_summary$
      observed_nmd_annotation_complete
  )
)

# ------------------------------------------------------------
# 18. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "09c_variant_inventory.csv" =
    variant_inventory,
  "09c_variant_identity_qc.csv" =
    identity_qc,
  "09c_stop_opportunity_reconciliation.csv" =
    opportunity_qc,
  "09c_variant_coordinate_qc.csv" =
    coordinate_qc,
  "09c_coordinate_problems.csv" =
    coordinate_problems,
  "09c_prediction_inventory.csv" =
    prediction_inventory,
  "09c_primary_prediction_reasons.csv" =
    primary_reason_qc,
  "09c_prediction_sensitivity_qc.csv" =
    sensitivity_qc,
  "09c_sensitivity_changed_variants.csv" =
    sensitivity_changed_variants,
  "09c_split_ptc_inventory.csv" =
    split_ptc_inventory,
  "09c_observed_gene_summary.csv" =
    gene_summary,
  "09c_gene_denominator_qc.csv" =
    gene_denominator_qc,
  "09c_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 19. Save authoritative observed NMD annotation
# ------------------------------------------------------------

v <- v %>%
  dplyr::arrange(nmd_row_id)

result <- list(
  annotation_release =
    "GENCODE v39 / Ensembl 105",
  reference = "GRCh38",
  analytical_population = paste(
    "2912 frozen constraint-aligned stop-gained SNVs",
    "across 324 representative genes"
  ),
  primary_definition = paste(
    "Predicted escape from exon-junction-dependent",
    "NMD when the premature stop codon ends no more",
    "than 50 nucleotides upstream of the final",
    "complete-transcript exon junction, or when",
    "there is a verified absence of exon junctions."
  ),
  coordinate_definition = paste(
    "One-based inclusive spliced transcript",
    "coordinates. Junction position is the final",
    "nucleotide of the upstream exon."
  ),
  sensitivity_definitions = c(
    threshold_55 =
      "55 nt complete-transcript threshold",
    coding_junction =
      "50 nt final CDS-containing exon junction",
    translation_junction =
      "50 nt final CDS-or-native-stop exon junction",
    stop_start =
      "50 nt threshold measured from first PTC nucleotide"
  ),
  interpretation = paste(
    "Rule-based predicted NMD escape,",
    "not experimentally established transcript",
    "stability or preservation of protein function.",
    "Coding-junction comparisons are diagnostic",
    "analogues, not reproductions of historical",
    "REST-based genomic-coordinate predictions."
  ),
  parameters = list(
    primary_threshold = PRIMARY_THRESHOLD,
    sensitivity_threshold =
      SENSITIVITY_THRESHOLD
  ),
  input_provenance = tibble::tibble(
    input = names(INPUT_PATHS),
    path = unname(INPUT_PATHS),
    md5 = input_md5
  ),
  variants = v,
  variant_inventory = variant_inventory,
  identity_qc = identity_qc,
  opportunity_qc = opportunity_qc,
  coordinate_results = coordinate_results,
  coordinate_qc = coordinate_qc,
  coordinate_problems =
    coordinate_problems,
  prediction_columns = prediction_columns,
  prediction_inventory =
    prediction_inventory,
  primary_reason_qc =
    primary_reason_qc,
  sensitivity_qc = sensitivity_qc,
  sensitivity_changed_variants =
    sensitivity_changed_variants,
  split_ptc_inventory =
    split_ptc_inventory,
  gene_summary = gene_summary,
  gene_denominator_qc =
    gene_denominator_qc,
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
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
    unname(tools::md5sum(INPUT_PATHS)),
    input_md5
  )
)

# ------------------------------------------------------------
# 20. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("OBSERVED NMD ANNOTATION COMPLETE\n")
cat("============================================\n")

cat("\nObserved stop-gained SNVs: 2912\n")
cat("Discordant SNVs: 709\n")
cat("Background SNVs: 2203\n")
cat("Representative genes preserved: 360\n")
cat("Variant-bearing genes: 324\n")
cat("Exact transcript matches: 2912/2912\n")
cat("Verified stop-SNV opportunities: 2912/2912\n")
cat("Verified variant coordinates: 2912/2912\n")
cat("Verified premature stop nucleotides: 8736\n")
cat("Primary NMD predictions: 2912/2912\n")
cat("Unresolved primary predictions: 0\n")

cat(
  "50 versus 55 nt prediction changes:",
  validation_summary$n_50_55_threshold_changes,
  "\n"
)

cat(
  "Coding-junction prediction changes:",
  validation_summary$n_coding_junction_changes,
  "\n"
)

cat(
  "Translation-junction prediction changes:",
  validation_summary$n_translation_junction_changes,
  "\n"
)

cat(
  "Stop-coordinate prediction changes:",
  validation_summary$n_stop_coordinate_changes,
  "\n"
)

cat("Hypothesis tests performed: FALSE\n")
cat("Original variant population preserved: TRUE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
