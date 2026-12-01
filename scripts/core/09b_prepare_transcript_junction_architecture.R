
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09b: TRANSCRIPT JUNCTION ARCHITECTURE
#
# Reconstruct complete spliced transcript architecture for
# all 360 frozen representative transcripts.
#
# Annotation: GENCODE v39 / Ensembl 105
# Reference: GRCh38
#
# Include coding and non-coding exons.
# Verify CDS and native stop codon coordinates.
# Retain final transcript and coding-exon junctions separately.
#
# No NMD classification.
# No hypothesis testing.
# No modification of upstream analytical inputs.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(rtracklayer)
  library(GenomicRanges)
})

# ------------------------------------------------------------
# 1. Paths and authoritative inputs
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")
RAW_DIR <- file.path(BASE_DIR, "raw")

ANNOTATION_CACHE <- file.path(
  CACHE_DIR,
  "06_gencode_v39_transcript_annotation.rds"
)

PROTEIN_CACHE <- file.path(
  CACHE_DIR,
  "08_representative_proteins.rds"
)

GTF_PATH <- file.path(
  RAW_DIR,
  "gencode_v39",
  "gencode.v39.primary_assembly.annotation.gtf.gz"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "09_transcript_junction_architecture.rds"
)

EXPECTED_GTF_MD5 <-
  "35607b24b85b16b75ad9fab0a44a01a6"

input_paths <- c(
  annotation_cache = ANNOTATION_CACHE,
  protein_cache = PROTEIN_CACHE,
  gtf = GTF_PATH
)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(
  tools::md5sum(input_paths)
)

stopifnot(
  unname(tools::md5sum(GTF_PATH)) ==
    EXPECTED_GTF_MD5
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

annotation <- readRDS(ANNOTATION_CACHE)
protein <- readRDS(PROTEIN_CACHE)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

print(
  tibble::tibble(
    input = names(input_paths),
    path = unname(input_paths),
    md5 = input_md5
  ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Recover frozen transcript membership
# ------------------------------------------------------------

targets <- annotation$architecture

required_fields <- c(
  "gene",
  "group",
  "transcript",
  "archived_transcript_id",
  "archived_gene_id",
  "chromosome",
  "strand",
  "cds_length",
  "CDS_bases",
  "stop_codon_bases",
  "n_exons"
)

stopifnot(
  all(required_fields %in% names(targets)),
  nrow(targets) == 360L,
  !anyDuplicated(targets$gene),
  !anyDuplicated(targets$archived_transcript_id),
  all(targets$CDS_bases == targets$cds_length),
  all(targets$stop_codon_bases == 3L),
  all(targets$cds_length %% 3L == 0L),
  sum(targets$group == "Discordant") == 32L,
  sum(targets$group == "Background") == 328L
)

targets <- targets %>%
  dplyr::arrange(gene)

protein_identity <- protein$protein_reference %>%
  dplyr::transmute(
    gene,
    protein_transcript = transcript,
    protein_archived_transcript =
      archived_transcript_id,
    protein_length_aa,
    versioned_protein_id
  )

stopifnot(
  nrow(protein_identity) == 360L,
  !anyDuplicated(protein_identity$gene)
)

targets <- targets %>%
  dplyr::left_join(
    protein_identity,
    by = "gene"
  ) %>%
  dplyr::mutate(
    transcript_identity_matches =
      transcript == protein_transcript &
      archived_transcript_id ==
      protein_archived_transcript,
    protein_length_matches =
      cds_length == 3L * protein_length_aa
  )

stopifnot(
  nrow(targets) == 360L,
  all(targets$transcript_identity_matches),
  all(targets$protein_length_matches)
)

cat("\nCHECK 2: FROZEN TRANSCRIPT MEMBERSHIP\n")

print(
  targets %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_transcripts =
        dplyr::n_distinct(
          archived_transcript_id
        ),
      n_protein_identity_matches =
        sum(transcript_identity_matches),
      n_protein_length_matches =
        sum(protein_length_matches),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 3. Import exact archived transcript features
#
# Import all exons, CDS segments and native stop codons
# belonging to the exact versioned transcripts.
#
# Do not remove untranslated exons.
# ------------------------------------------------------------

cat("\n[IMPORT] Reading frozen GENCODE v39 GTF\n")

gtf <- rtracklayer::import(GTF_PATH)

stopifnot(
  all(
    c(
      "type",
      "transcript_id",
      "gene_id"
    ) %in% names(S4Vectors::mcols(gtf))
  )
)

selected <- gtf[
  as.character(gtf$transcript_id) %in%
    targets$archived_transcript_id &
    as.character(gtf$type) %in%
    c("exon", "CDS", "stop_codon")
]

features <- tibble::tibble(
  archived_transcript_id =
    as.character(selected$transcript_id),
  archived_gene_id =
    as.character(selected$gene_id),
  chromosome =
    as.character(GenomicRanges::seqnames(selected)),
  strand =
    as.character(GenomicRanges::strand(selected)),
  feature_type =
    as.character(selected$type),
  genomic_start =
    as.integer(BiocGenerics::start(selected)),
  genomic_end =
    as.integer(BiocGenerics::end(selected))
)

rm(gtf, selected)
invisible(gc())

stopifnot(
  setequal(
    features$archived_transcript_id,
    targets$archived_transcript_id
  ),
  all(features$genomic_start > 0L),
  all(
    features$genomic_end >=
      features$genomic_start
  ),
  all(features$strand %in% c("+", "-"))
)

features <- features %>%
  dplyr::left_join(
    targets %>%
      dplyr::transmute(
        gene,
        group,
        archived_transcript_id,
        expected_gene_id = archived_gene_id,
        expected_chromosome = chromosome,
        expected_strand = as.character(strand)
      ),
    by = "archived_transcript_id"
  )

# Normalise strand notation in the existing cache
# if it uses +1/-1 instead of +/-.

normalise_strand <- function(x) {
  
  x <- as.character(x)
  
  x[x %in% c("1", "+1")] <- "+"
  x[x == "-1"] <- "-"
  
  x
}

features <- features %>%
  dplyr::mutate(
    expected_strand =
      normalise_strand(expected_strand),
    
    # Preserve original identifiers for provenance.
    # The GENCODE GTF contains versioned gene IDs,
    # whereas the Module 06 cache contains stable IDs.
    
    observed_stable_gene_id = sub(
      "\\.[0-9]+$",
      "",
      archived_gene_id
    ),
    
    expected_stable_gene_id = sub(
      "\\.[0-9]+$",
      "",
      expected_gene_id
    ),
    
    exact_gene_id_matches =
      archived_gene_id == expected_gene_id,
    
    gene_identity_matches =
      observed_stable_gene_id ==
      expected_stable_gene_id,
    
    chromosome_matches =
      sub("^chr", "", chromosome) ==
      sub("^chr", "", expected_chromosome),
    
    strand_matches =
      strand == expected_strand
  )

# Confirm stable gene identity reconciliation
# without discarding the original versioned IDs.

stopifnot(
  !anyNA(features$observed_stable_gene_id),
  !anyNA(features$expected_stable_gene_id),
  all(features$gene_identity_matches)
)

cat("\nGene identifier reconciliation:\n")

cat(
  "Exact gene ID matches:",
  sum(features$exact_gene_id_matches),
  "\n"
)

cat(
  "Stable gene ID matches:",
  sum(features$gene_identity_matches),
  "/",
  nrow(features),
  "\n"
)

cat(
  "Gene identity mismatches:",
  sum(!features$gene_identity_matches),
  "\n"
)

stopifnot(
  all(features$gene_identity_matches),
  all(features$chromosome_matches),
  all(features$strand_matches),
  !anyNA(features$gene),
  !anyDuplicated(
    features[
      c(
        "archived_transcript_id",
        "feature_type",
        "genomic_start",
        "genomic_end"
      )
    ]
  )
)

cat("\nCHECK 3: ARCHIVED FEATURE INVENTORY\n")

print(
  features %>%
    dplyr::group_by(feature_type) %>%
    dplyr::summarise(
      n_features = dplyr::n(),
      n_transcripts =
        dplyr::n_distinct(
          archived_transcript_id
        ),
      n_gene_identity_matches =
        sum(gene_identity_matches),
      n_chromosome_matches =
        sum(chromosome_matches),
      n_strand_matches =
        sum(strand_matches),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 4. Coordinate mapping functions
#
# Genomic coordinates:
#   One-based, inclusive.
#
# Spliced transcript coordinates:
#   One-based, inclusive, increasing in the direction
#   of transcription.
#
# Exon junction:
#   Last nucleotide of the upstream exon.
# ------------------------------------------------------------

build_exon_map <- function(exons, tx_strand) {
  
  stopifnot(
    nrow(exons) > 0L,
    tx_strand %in% c("+", "-")
  )
  
  if (tx_strand == "+") {
    
    exons <- exons %>%
      dplyr::arrange(
        genomic_start,
        genomic_end
      )
    
  } else {
    
    exons <- exons %>%
      dplyr::arrange(
        dplyr::desc(genomic_start),
        dplyr::desc(genomic_end)
      )
  }
  
  # Verify that genomic exon intervals do not overlap.
  
  genomic_order <- order(
    exons$genomic_start,
    exons$genomic_end
  )
  
  sorted_start <-
    exons$genomic_start[genomic_order]
  
  sorted_end <-
    exons$genomic_end[genomic_order]
  
  if (nrow(exons) > 1L) {
    
    stopifnot(
      all(
        sorted_start[-1L] >
          sorted_end[-length(sorted_end)]
      )
    )
  }
  
  exon_length <-
    exons$genomic_end -
    exons$genomic_start + 1L
  
  tx_end <- cumsum(exon_length)
  
  tx_start <- tx_end -
    exon_length + 1L
  
  exons %>%
    dplyr::mutate(
      exon_rank = seq_len(dplyr::n()),
      exon_length = exon_length,
      tx_start = tx_start,
      tx_end = tx_end
    )
}

genomic_to_transcript <- function(
    genomic_position,
    exon_map,
    tx_strand
) {
  
  genomic_position <-
    as.integer(genomic_position)
  
  output <- rep(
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
    
    output[inside] <-
      exon_map$tx_start[i] + offset
  }
  
  output
}

transcript_to_genomic <- function(
    transcript_position,
    exon_map,
    tx_strand
) {
  
  transcript_position <-
    as.integer(transcript_position)
  
  output <- rep(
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
    
    output[inside] <- if (tx_strand == "+") {
      
      exon_map$genomic_start[i] + offset
      
    } else {
      
      exon_map$genomic_end[i] - offset
    }
  }
  
  output
}

map_feature_intervals <- function(
    feature_table,
    exon_map,
    tx_strand
) {
  
  stopifnot(nrow(feature_table) > 0L)
  
  output <- lapply(
    seq_len(nrow(feature_table)),
    function(i) {
      
      row <- feature_table[i, , drop = FALSE]
      
      matching_exons <- which(
        row$genomic_start >=
          exon_map$genomic_start &
          row$genomic_end <=
          exon_map$genomic_end
      )
      
      stopifnot(
        length(matching_exons) == 1L
      )
      
      mapped <- genomic_to_transcript(
        c(
          row$genomic_start,
          row$genomic_end
        ),
        exon_map,
        tx_strand
      )
      
      stopifnot(!anyNA(mapped))
      
      row$exon_rank <- matching_exons
      
      row$tx_start <- min(mapped)
      row$tx_end <- max(mapped)
      
      row$feature_length <-
        row$genomic_end -
        row$genomic_start + 1L
      
      stopifnot(
        row$tx_end -
          row$tx_start + 1L ==
          row$feature_length
      )
      
      row
    }
  )
  
  dplyr::bind_rows(output) %>%
    dplyr::arrange(
      tx_start,
      tx_end
    )
}

# ------------------------------------------------------------
# 5. Synthetic coordinate tests
#
# Verify both strands, intronic positions, short exons
# and single-exon transcripts.
# ------------------------------------------------------------

toy <- tibble::tibble(
  genomic_start = c(100L, 200L, 300L),
  genomic_end = c(109L, 204L, 319L)
)

toy_plus <- build_exon_map(
  toy,
  "+"
)

toy_minus <- build_exon_map(
  toy,
  "-"
)

stopifnot(
  identical(
    as.integer(toy_plus$tx_start),
    c(1L, 11L, 16L)
  ),
  identical(
    as.integer(toy_plus$tx_end),
    c(10L, 15L, 35L)
  ),
  identical(
    as.integer(toy_minus$tx_start),
    c(1L, 21L, 26L)
  ),
  identical(
    as.integer(toy_minus$tx_end),
    c(20L, 25L, 35L)
  )
)

stopifnot(
  identical(
    genomic_to_transcript(
      c(100L, 109L, 200L, 204L, 300L, 319L),
      toy_plus,
      "+"
    ),
    c(1L, 10L, 11L, 15L, 16L, 35L)
  ),
  identical(
    genomic_to_transcript(
      c(319L, 300L, 204L, 200L, 109L, 100L),
      toy_minus,
      "-"
    ),
    c(1L, 20L, 21L, 25L, 26L, 35L)
  )
)

stopifnot(
  is.na(
    genomic_to_transcript(
      150L,
      toy_plus,
      "+"
    )
  ),
  is.na(
    genomic_to_transcript(
      150L,
      toy_minus,
      "-"
    )
  )
)

for (s in c("+", "-")) {
  
  m <- build_exon_map(toy, s)
  
  positions <- seq_len(max(m$tx_end))
  
  genomic <- transcript_to_genomic(
    positions,
    m,
    s
  )
  
  recovered <- genomic_to_transcript(
    genomic,
    m,
    s
  )
  
  stopifnot(
    identical(
      positions,
      recovered
    )
  )
}

single <- build_exon_map(
  tibble::tibble(
    genomic_start = 500L,
    genomic_end = 599L
  ),
  "-"
)

stopifnot(
  single$tx_start == 1L,
  single$tx_end == 100L,
  genomic_to_transcript(
    599L,
    single,
    "-"
  ) == 1L,
  genomic_to_transcript(
    500L,
    single,
    "-"
  ) == 100L
)

cat("\nCHECK 4: SYNTHETIC COORDINATE TESTS\n")
cat("Forward-strand mapping: PASS\n")
cat("Reverse-strand mapping: PASS\n")
cat("Intronic positions rejected: PASS\n")
cat("Short-exon coordinate mapping: PASS\n")
cat("Single-exon mapping: PASS\n")
cat("Bidirectional coordinate mapping: PASS\n")

# ------------------------------------------------------------
# 6. Reconstruct each representative transcript
# ------------------------------------------------------------

features_by_transcript <- split(
  features,
  features$archived_transcript_id
)

exon_maps <- list()
cds_maps <- list()
native_stop_maps <- list()
junction_maps <- list()
transcript_summaries <- list()
coordinate_qc <- list()

for (i in seq_len(nrow(targets))) {
  
  target <- targets[i, , drop = FALSE]
  
  g <- target$gene
  tx <- target$archived_transcript_id
  
  f <- features_by_transcript[[tx]]
  
  stopifnot(
    !is.null(f),
    nrow(f) > 0L,
    length(unique(f$strand)) == 1L,
    length(unique(f$chromosome)) == 1L
  )
  
  tx_strand <- unique(f$strand)
  
  exons <- f %>%
    dplyr::filter(feature_type == "exon")
  
  cds <- f %>%
    dplyr::filter(feature_type == "CDS")
  
  native_stop <- f %>%
    dplyr::filter(
      feature_type == "stop_codon"
    )
  
  stopifnot(
    nrow(exons) == target$n_exons,
    nrow(cds) > 0L,
    nrow(native_stop) > 0L
  )
  
  # Build complete transcript coordinate map.
  
  exon_map <- build_exon_map(
    exons,
    tx_strand
  )
  
  cds_map <- map_feature_intervals(
    cds,
    exon_map,
    tx_strand
  )
  
  stop_map <- map_feature_intervals(
    native_stop,
    exon_map,
    tx_strand
  )
  
  n_exons <- nrow(exon_map)
  
  tx_length <- sum(
    exon_map$exon_length
  )
  
  # ----------------------------------------------------------
  # Reconstruct coding bases in transcriptional order.
  # CDS excludes the native termination codon.
  # ----------------------------------------------------------
  
  cds_tx_positions <- unlist(
    lapply(
      seq_len(nrow(cds_map)),
      function(j) {
        
        seq.int(
          cds_map$tx_start[j],
          cds_map$tx_end[j]
        )
      }
    ),
    use.names = FALSE
  )
  
  native_stop_positions <- unlist(
    lapply(
      seq_len(nrow(stop_map)),
      function(j) {
        
        seq.int(
          stop_map$tx_start[j],
          stop_map$tx_end[j]
        )
      }
    ),
    use.names = FALSE
  )
  
  cds_start_tx <- min(cds_tx_positions)
  cds_end_tx <- max(cds_tx_positions)
  
  native_stop_start_tx <-
    min(native_stop_positions)
  
  native_stop_end_tx <-
    max(native_stop_positions)
  
  cds_contiguous <- identical(
    as.integer(cds_tx_positions),
    seq.int(cds_start_tx, cds_end_tx)
  )
  
  native_stop_contiguous <- identical(
    as.integer(native_stop_positions),
    seq.int(
      cds_end_tx + 1L,
      cds_end_tx + 3L
    )
  )
  
  stopifnot(
    cds_contiguous,
    native_stop_contiguous,
    length(cds_tx_positions) ==
      target$cds_length,
    length(native_stop_positions) == 3L,
    native_stop_end_tx <= tx_length,
    length(cds_tx_positions) ==
      3L * target$protein_length_aa
  )
  
  # Explicit CDS coordinates within each CDS segment.
  
  cds_map <- cds_map %>%
    dplyr::mutate(
      cds_start =
        tx_start - cds_start_tx + 1L,
      cds_end =
        tx_end - cds_start_tx + 1L
    )
  
  # ----------------------------------------------------------
  # Verify mapping for every coding nucleotide and
  # every native termination-codon nucleotide.
  # ----------------------------------------------------------
  
  coding_and_stop_positions <- c(
    cds_tx_positions,
    native_stop_positions
  )
  
  mapped_genomic <- transcript_to_genomic(
    coding_and_stop_positions,
    exon_map,
    tx_strand
  )
  
  recovered_transcript <- genomic_to_transcript(
    mapped_genomic,
    exon_map,
    tx_strand
  )
  
  stopifnot(
    !anyNA(mapped_genomic),
    !anyDuplicated(mapped_genomic),
    identical(
      as.integer(coding_and_stop_positions),
      recovered_transcript
    )
  )
  
  # Independent genomic construction directly
  # from the archived CDS feature intervals.
  
  independent_cds_genomic <- unlist(
    lapply(
      seq_len(nrow(cds_map)),
      function(j) {
        
        if (tx_strand == "+") {
          
          seq.int(
            cds_map$genomic_start[j],
            cds_map$genomic_end[j]
          )
          
        } else {
          
          seq.int(
            cds_map$genomic_end[j],
            cds_map$genomic_start[j]
          )
        }
      }
    ),
    use.names = FALSE
  )
  
  independently_verified <- identical(
    as.integer(independent_cds_genomic),
    transcript_to_genomic(
      cds_tx_positions,
      exon_map,
      tx_strand
    )
  )
  
  stopifnot(independently_verified)
  
  # ----------------------------------------------------------
  # Mark coding and untranslated portions of each exon.
  # Native stop codon remains separate from CDS.
  # ----------------------------------------------------------
  
  exon_map <- exon_map %>%
    dplyr::mutate(
      cds_overlap_bases = pmax(
        0L,
        pmin(tx_end, cds_end_tx) -
          pmax(tx_start, cds_start_tx) + 1L
      ),
      native_stop_overlap_bases = pmax(
        0L,
        pmin(tx_end, native_stop_end_tx) -
          pmax(
            tx_start,
            native_stop_start_tx
          ) + 1L
      ),
      utr5_bases = pmax(
        0L,
        pmin(tx_end, cds_start_tx - 1L) -
          tx_start + 1L
      ),
      utr3_bases = pmax(
        0L,
        tx_end -
          pmax(
            tx_start,
            native_stop_end_tx + 1L
          ) + 1L
      ),
      contains_cds =
        cds_overlap_bases > 0L,
      contains_native_stop =
        native_stop_overlap_bases > 0L,
      wholly_5utr =
        utr5_bases == exon_length,
      wholly_3utr =
        utr3_bases == exon_length
    )
  
  stopifnot(
    all(
      exon_map$cds_overlap_bases +
        exon_map$native_stop_overlap_bases +
        exon_map$utr5_bases +
        exon_map$utr3_bases ==
        exon_map$exon_length
    ),
    sum(exon_map$cds_overlap_bases) ==
      target$cds_length,
    sum(exon_map$native_stop_overlap_bases) ==
      3L
  )
  
  # ----------------------------------------------------------
  # Reconstruct all exon-exon junctions.
  # ----------------------------------------------------------
  
  upstream_rank <- if (n_exons > 1L) {
    
    seq_len(n_exons - 1L)
    
  } else {
    
    integer()
  }
  
  junctions <- tibble::tibble(
    gene = rep(g, length(upstream_rank)),
    group = rep(
      target$group,
      length(upstream_rank)
    ),
    archived_transcript_id = rep(
      tx,
      length(upstream_rank)
    ),
    junction_rank = upstream_rank,
    upstream_exon_rank = upstream_rank,
    downstream_exon_rank =
      upstream_rank + 1L,
    junction_tx =
      exon_map$tx_end[upstream_rank]
  )
  
  junctions <- junctions %>%
    dplyr::mutate(
      junction_before_cds =
        junction_tx < cds_start_tx,
      junction_within_cds =
        junction_tx >= cds_start_tx &
        junction_tx < cds_end_tx,
      junction_after_cds =
        junction_tx >= cds_end_tx,
      junction_within_native_stop =
        junction_tx >= native_stop_start_tx &
        junction_tx < native_stop_end_tx,
      junction_at_or_after_native_stop_end =
        junction_tx >= native_stop_end_tx
    )
  
  final_junction_tx <- if (n_exons > 1L) {
    
    max(junctions$junction_tx)
    
  } else {
    
    NA_integer_
  }
  
  coding_exon_ranks <- exon_map$exon_rank[
    exon_map$contains_cds
  ]
  
  # CDS-only exon definition.
  # Excludes native stop codon from CDS.
  
  final_coding_exon_rank <-
    max(coding_exon_ranks)
  
  final_coding_junction_tx <-
    if (length(coding_exon_ranks) > 1L) {
      
      exon_map$tx_end[
        final_coding_exon_rank - 1L
      ]
      
    } else {
      
      NA_integer_
    }
  
  # Historical translation-span analogue.
  #
  # The original scripts used exon overlap with a
  # genomic translation span. Include native stop
  # codon overlap here as a separate definition.
  #
  # This is not a reproduction of historical REST
  # annotations or historical NMD predictions.
  
  translation_exon_ranks <-
    exon_map$exon_rank[
      exon_map$contains_cds |
        exon_map$contains_native_stop
    ]
  
  final_translation_exon_rank <-
    max(translation_exon_ranks)
  
  final_translation_junction_tx <-
    if (length(translation_exon_ranks) > 1L) {
      
      exon_map$tx_end[
        final_translation_exon_rank - 1L
      ]
      
    } else {
      
      NA_integer_
    }
  
  n_downstream_stop_junctions <- sum(
    junctions$
      junction_at_or_after_native_stop_end
  )
  
  stopifnot(
    nrow(junctions) == n_exons - 1L,
    is.na(final_junction_tx) ==
      (n_exons == 1L)
  )
  
  # ----------------------------------------------------------
  # Preserve transcript-level architectural summary.
  # ----------------------------------------------------------
  
  transcript_summaries[[g]] <-
    tibble::tibble(
      gene = g,
      group = target$group,
      transcript = target$transcript,
      archived_transcript_id = tx,
      archived_gene_id =
        target$archived_gene_id,
      versioned_protein_id =
        target$versioned_protein_id,
      chromosome = unique(f$chromosome),
      strand = tx_strand,
      protein_length_aa =
        target$protein_length_aa,
      cds_length = target$cds_length,
      transcript_length = tx_length,
      n_exons = n_exons,
      n_coding_exons =
        length(coding_exon_ranks),
      n_translation_exons =
        length(translation_exon_ranks),
      n_exon_junctions = nrow(junctions),
      n_wholly_5utr_exons =
        sum(exon_map$wholly_5utr),
      n_wholly_3utr_exons =
        sum(exon_map$wholly_3utr),
      utr5_length = cds_start_tx - 1L,
      utr3_length =
        tx_length - native_stop_end_tx,
      cds_start_tx = cds_start_tx,
      cds_end_tx = cds_end_tx,
      native_stop_start_tx =
        native_stop_start_tx,
      native_stop_end_tx =
        native_stop_end_tx,
      native_stop_spans_exons =
        dplyr::n_distinct(
          stop_map$exon_rank
        ) > 1L,
      final_transcript_exon_rank = n_exons,
      final_coding_exon_rank =
        final_coding_exon_rank,
      final_translation_exon_rank =
        final_translation_exon_rank,
      final_junction_tx =
        final_junction_tx,
      final_coding_junction_tx =
        final_coding_junction_tx,
      final_translation_junction_tx =
        final_translation_junction_tx,
      single_exon_transcript =
        n_exons == 1L,
      single_coding_exon =
        length(coding_exon_ranks) == 1L,
      final_coding_exon_is_final_transcript_exon =
        final_coding_exon_rank == n_exons,
      final_translation_exon_is_final_transcript_exon =
        final_translation_exon_rank == n_exons,
      n_junctions_at_or_after_native_stop_end =
        n_downstream_stop_junctions,
      native_stop_has_downstream_junction =
        n_downstream_stop_junctions > 0L,
      native_stop_to_final_junction =
        final_junction_tx -
        native_stop_end_tx,
      max_exon_length =
        max(exon_map$exon_length),
      max_coding_exon_length =
        max(
          exon_map$exon_length[
            exon_map$contains_cds
          ]
        ),
      n_exons_400nt_or_longer =
        sum(exon_map$exon_length >= 400L),
      architecture_validated = TRUE
    )
  
  coordinate_qc[[g]] <- tibble::tibble(
    gene = g,
    group = target$group,
    archived_transcript_id = tx,
    strand = tx_strand,
    frozen_cds_length = target$cds_length,
    reconstructed_cds_length =
      length(cds_tx_positions),
    reconstructed_native_stop_bases =
      length(native_stop_positions),
    n_coding_and_stop_bases_verified =
      length(coding_and_stop_positions),
    frozen_exon_count = target$n_exons,
    reconstructed_exon_count = n_exons,
    n_junctions = nrow(junctions),
    cds_contiguous = cds_contiguous,
    native_stop_contiguous =
      native_stop_contiguous,
    independent_cds_mapping_verified =
      independently_verified,
    bidirectional_mapping_verified = TRUE,
    exon_partition_verified = TRUE
  )
  
  exon_maps[[g]] <- exon_map
  cds_maps[[g]] <- cds_map
  native_stop_maps[[g]] <- stop_map
  junction_maps[[g]] <- junctions
  
  if (i %% 50L == 0L || i == nrow(targets)) {
    
    cat(
      "[ARCHITECTURE]",
      i,
      "/",
      nrow(targets),
      "\n"
    )
  }
}

transcript_architecture <- dplyr::bind_rows(
  transcript_summaries
)

coordinate_qc <- dplyr::bind_rows(
  coordinate_qc
)

exon_table <- dplyr::bind_rows(exon_maps)
cds_table <- dplyr::bind_rows(cds_maps)

native_stop_table <- dplyr::bind_rows(
  native_stop_maps
)

junction_table <- dplyr::bind_rows(
  junction_maps
)

# ------------------------------------------------------------
# 7. Reconcile all transcript architectures
# ------------------------------------------------------------

stopifnot(
  nrow(transcript_architecture) == 360L,
  nrow(coordinate_qc) == 360L,
  !anyDuplicated(transcript_architecture$gene),
  all(
    transcript_architecture$
      architecture_validated
  ),
  all(
    coordinate_qc$frozen_cds_length ==
      coordinate_qc$reconstructed_cds_length
  ),
  all(
    coordinate_qc$frozen_exon_count ==
      coordinate_qc$reconstructed_exon_count
  ),
  all(
    coordinate_qc$
      reconstructed_native_stop_bases == 3L
  ),
  all(
    coordinate_qc$
      independent_cds_mapping_verified
  ),
  all(
    coordinate_qc$
      bidirectional_mapping_verified
  ),
  all(
    coordinate_qc$exon_partition_verified
  ),
  sum(transcript_architecture$cds_length) ==
    1419714L,
  sum(
    coordinate_qc$
      n_coding_and_stop_bases_verified
  ) == 1420794L,
  nrow(exon_table) ==
    sum(transcript_architecture$n_exons),
  nrow(junction_table) ==
    sum(
      transcript_architecture$
        n_exon_junctions
    ),
  nrow(junction_table) ==
    nrow(exon_table) - 360L
)

cat("\nCHECK 5: TRANSCRIPT ARCHITECTURE RECONCILIATION\n")

print(
  coordinate_qc %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_transcripts = dplyr::n(),
      n_exact_cds_lengths = sum(
        frozen_cds_length ==
          reconstructed_cds_length
      ),
      n_exact_exon_counts = sum(
        frozen_exon_count ==
          reconstructed_exon_count
      ),
      n_native_stop_checks = sum(
        native_stop_contiguous &
          reconstructed_native_stop_bases == 3L
      ),
      n_coding_bases =
        sum(reconstructed_cds_length),
      n_coding_and_stop_bases =
        sum(n_coding_and_stop_bases_verified),
      n_independent_mapping_checks =
        sum(independent_cds_mapping_verified),
      n_bidirectional_mapping_checks =
        sum(bidirectional_mapping_verified),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 8. Descriptive architecture inventory
#
# No group hypothesis tests.
# These summaries establish reference availability.
# ------------------------------------------------------------

architecture_group_qc <-
  transcript_architecture %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_transcripts = dplyr::n(),
    n_forward_strand =
      sum(strand == "+"),
    n_reverse_strand =
      sum(strand == "-"),
    n_single_exon_transcripts =
      sum(single_exon_transcript),
    n_single_coding_exon =
      sum(single_coding_exon),
    median_exon_count =
      stats::median(n_exons),
    median_cds_length =
      stats::median(cds_length),
    median_transcript_length =
      stats::median(transcript_length),
    median_utr5_length =
      stats::median(utr5_length),
    median_utr3_length =
      stats::median(utr3_length),
    n_native_stops_spanning_exons =
      sum(native_stop_spans_exons),
    .groups = "drop"
  )

cat("\nCHECK 6: TRANSCRIPT ARCHITECTURE INVENTORY\n")

print(
  architecture_group_qc,
  width = Inf
)

# ------------------------------------------------------------
# 9. Final coding versus transcript exon
# ------------------------------------------------------------

junction_definition_qc <-
  transcript_architecture %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_transcripts = dplyr::n(),
    n_final_coding_exon_not_final_exon =
      sum(
        !final_coding_exon_is_final_transcript_exon
      ),
    n_final_translation_exon_not_final_exon =
      sum(
        !final_translation_exon_is_final_transcript_exon
      ),
    n_with_wholly_3utr_exons =
      sum(n_wholly_3utr_exons > 0L),
    n_with_junctions_at_or_after_native_stop =
      sum(native_stop_has_downstream_junction),
    n_native_stops_more_than_50nt_before_final_junction =
      sum(
        native_stop_to_final_junction > 50L,
        na.rm = TRUE
      ),
    n_native_stops_more_than_55nt_before_final_junction =
      sum(
        native_stop_to_final_junction > 55L,
        na.rm = TRUE
      ),
    .groups = "drop"
  )

cat("\nCHECK 7: FINAL JUNCTION DEFINITIONS\n")

print(
  junction_definition_qc,
  width = Inf
)

junction_exceptions <- transcript_architecture %>%
  dplyr::filter(
    !final_coding_exon_is_final_transcript_exon |
      !final_translation_exon_is_final_transcript_exon |
      native_stop_has_downstream_junction
  ) %>%
  dplyr::select(
    gene,
    group,
    archived_transcript_id,
    strand,
    n_exons,
    n_coding_exons,
    n_wholly_3utr_exons,
    final_coding_exon_rank,
    final_translation_exon_rank,
    final_transcript_exon_rank,
    final_coding_junction_tx,
    final_translation_junction_tx,
    final_junction_tx,
    native_stop_end_tx,
    native_stop_to_final_junction
  )

cat("\nTranscripts with alternative final-junction context:\n")

print(
  junction_exceptions,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Validate terminal and single-exon architecture
# ------------------------------------------------------------

single_exon_inventory <-
  transcript_architecture %>%
  dplyr::filter(
    single_exon_transcript
  )

single_coding_exon_inventory <-
  transcript_architecture %>%
  dplyr::filter(
    single_coding_exon
  )

stopifnot(
  all(
    is.na(
      single_exon_inventory$
        final_junction_tx
    )
  ),
  all(
    single_exon_inventory$
      n_exon_junctions == 0L
  )
)

single_exon_qc <-
  transcript_architecture %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_single_exon_transcripts =
      sum(single_exon_transcript),
    n_single_coding_exon_transcripts =
      sum(single_coding_exon),
    n_single_coding_exon_but_multiple_transcript_exons =
      sum(
        single_coding_exon &
          !single_exon_transcript
      ),
    .groups = "drop"
  )

cat("\nCHECK 8: SINGLE-EXON TRANSCRIPT INVENTORY\n")

print(
  single_exon_qc,
  width = Inf
)

cat("\nSingle-exon transcripts:\n")

print(
  single_exon_inventory %>%
    dplyr::select(
      gene,
      group,
      archived_transcript_id,
      cds_length,
      transcript_length,
      final_junction_tx
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Final validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes =
    nrow(transcript_architecture),
  n_validated_transcript_architectures =
    sum(
      transcript_architecture$
        architecture_validated
    ),
  n_exact_transcript_identity_matches =
    sum(targets$transcript_identity_matches),
  n_exact_protein_length_matches =
    sum(targets$protein_length_matches),
  n_exact_cds_length_matches =
    sum(
      coordinate_qc$frozen_cds_length ==
        coordinate_qc$reconstructed_cds_length
    ),
  n_exact_exon_count_matches =
    sum(
      coordinate_qc$frozen_exon_count ==
        coordinate_qc$reconstructed_exon_count
    ),
  n_verified_native_stop_codons =
    sum(
      coordinate_qc$native_stop_contiguous
    ),
  n_verified_coding_bases =
    sum(
      coordinate_qc$
        reconstructed_cds_length
    ),
  n_verified_native_stop_bases =
    sum(
      coordinate_qc$
        reconstructed_native_stop_bases
    ),
  n_verified_coding_and_stop_bases =
    sum(
      coordinate_qc$
        n_coding_and_stop_bases_verified
    ),
  n_exons = nrow(exon_table),
  n_cds_segments = nrow(cds_table),
  n_exon_junctions = nrow(junction_table),
  n_single_exon_transcripts =
    sum(
      transcript_architecture$
        single_exon_transcript
    ),
  n_native_stops_with_downstream_junctions =
    sum(
      transcript_architecture$
        native_stop_has_downstream_junction
    ),
  all_exon_partitions_verified =
    all(
      coordinate_qc$exon_partition_verified
    ),
  all_bidirectional_mappings_verified =
    all(
      coordinate_qc$
        bidirectional_mapping_verified
    ),
  all_independent_cds_mappings_verified =
    all(
      coordinate_qc$
        independent_cds_mapping_verified
    ),
  new_transcript_selection_performed = FALSE,
  new_annotation_download_performed = FALSE,
  nmd_classification_performed = FALSE,
  hypothesis_tests_performed = FALSE,
  original_inputs_unchanged = identical(
    unname(tools::md5sum(input_paths)),
    input_md5
  )
)

validation_summary$
  transcript_junction_architecture_complete <-
  validation_summary$
  n_validated_transcript_architectures == 360L &
  validation_summary$
  n_exact_transcript_identity_matches == 360L &
  validation_summary$
  n_exact_protein_length_matches == 360L &
  validation_summary$
  n_exact_cds_length_matches == 360L &
  validation_summary$
  n_exact_exon_count_matches == 360L &
  validation_summary$
  n_verified_native_stop_codons == 360L &
  validation_summary$
  n_verified_coding_bases == 1419714L &
  validation_summary$
  n_verified_native_stop_bases == 1080L &
  validation_summary$
  all_exon_partitions_verified &
  validation_summary$
  all_bidirectional_mappings_verified &
  validation_summary$
  all_independent_cds_mappings_verified &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      transcript_junction_architecture_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 12. Export QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "09b_transcript_architecture.csv" =
    transcript_architecture,
  "09b_transcript_exon_map.csv" =
    exon_table,
  "09b_transcript_cds_map.csv" =
    cds_table,
  "09b_native_stop_map.csv" =
    native_stop_table,
  "09b_transcript_junction_map.csv" =
    junction_table,
  "09b_coordinate_reconciliation.csv" =
    coordinate_qc,
  "09b_architecture_group_qc.csv" =
    architecture_group_qc,
  "09b_junction_definition_qc.csv" =
    junction_definition_qc,
  "09b_junction_exceptions.csv" =
    junction_exceptions,
  "09b_single_exon_inventory.csv" =
    single_exon_inventory,
  "09b_single_coding_exon_inventory.csv" =
    single_coding_exon_inventory,
  "09b_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 13. Save authoritative transcript architecture
# ------------------------------------------------------------

result <- list(
  annotation_release = "GENCODE v39 / Ensembl 105",
  reference = "GRCh38",
  analytical_population =
    "360 frozen representative Ensembl transcripts",
  coordinate_definition = paste(
    "One-based inclusive spliced transcript coordinates",
    "in the direction of transcription."
  ),
  junction_definition = paste(
    "Last transcript nucleotide of the upstream exon;",
    "the downstream exon begins at junction_tx + 1."
  ),
  cds_definition = paste(
    "Verified CDS excludes the native termination",
    "codon, which is represented separately."
  ),
  coding_junction_definition = paste(
    "Junction immediately upstream of the final",
    "exon overlapping the CDS."
  ),
  translation_junction_definition = paste(
    "Junction immediately upstream of the final exon",
    "overlapping CDS or native termination codon;",
    "retained as a historical-definition analogue."
  ),
  interpretation = paste(
    "Transcript architecture reconstruction only.",
    "No observed variant or NMD prediction was",
    "classified in this module."
  ),
  input_provenance = tibble::tibble(
    input = names(input_paths),
    path = unname(input_paths),
    md5 = input_md5
  ),
  targets = targets,
  transcript_architecture =
    transcript_architecture,
  exon_maps = exon_maps,
  cds_maps = cds_maps,
  native_stop_maps = native_stop_maps,
  junction_maps = junction_maps,
  exon_table = exon_table,
  cds_table = cds_table,
  native_stop_table = native_stop_table,
  junction_table = junction_table,
  coordinate_qc = coordinate_qc,
  architecture_group_qc =
    architecture_group_qc,
  junction_definition_qc =
    junction_definition_qc,
  junction_exceptions =
    junction_exceptions,
  single_exon_inventory =
    single_exon_inventory,
  single_coding_exon_inventory =
    single_coding_exon_inventory,
  single_exon_qc =
    single_exon_qc,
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
    unname(tools::md5sum(input_paths)),
    input_md5
  )
)

# ------------------------------------------------------------
# 14. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("TRANSCRIPT JUNCTION ARCHITECTURE COMPLETE\n")
cat("============================================\n")

cat("\nRepresentative transcripts: 360\n")
cat("Validated transcript architectures: 360/360\n")
cat("Exact CDS lengths: 360/360\n")
cat("Exact exon counts: 360/360\n")
cat("Verified native stop codons: 360/360\n")
cat("Verified coding bases: 1419714\n")
cat("Verified native stop bases: 1080\n")
cat("Total verified coding and stop bases: 1420794\n")

cat(
  "Total transcript exons:",
  nrow(exon_table),
  "\n"
)

cat(
  "Total exon junctions:",
  nrow(junction_table),
  "\n"
)

cat("New transcript selection performed: FALSE\n")
cat("New annotation downloads performed: FALSE\n")
cat("NMD classification performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
