
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06k: OPTIMISED ARCHIVED EXTRACTION INTERVALS
#
# Construct exon-centred genomic retrieval intervals
# using validated GENCODE v39 annotations.
#
# Validate interval eligibility against all previously
# extracted three-gene pilot candidate variants.
#
# No network requests.
# No new biological variant filtering.
# No modification of existing validated caches.
# ============================================================

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and settings
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

ANNOTATION_CACHE <- file.path(
  CACHE_DIR,
  "06_gencode_v39_transcript_annotation.rds"
)

PILOT_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_three_gene_pilot.rds"
)

FINAL_PILOT_CACHE <- file.path(
  CACHE_DIR,
  "06_archived_pilot_final.rds"
)

COVERAGE_PATH <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_coverage",
  "gnomad.v4.exomes.median_coverage.bw"
)

# Computational retrieval margin.
# This is not a biological splice-site definition.

EXON_PADDING <- 10L

stopifnot(
  file.exists(ANNOTATION_CACHE),
  file.exists(PILOT_CACHE),
  file.exists(FINAL_PILOT_CACHE),
  file.exists(COVERAGE_PATH)
)

# ------------------------------------------------------------
# 2. Load validated annotations
# ------------------------------------------------------------

ref <- readRDS(ANNOTATION_CACHE)

architecture <- ref$architecture

annotation <- ref$annotation

pilot <- readRDS(PILOT_CACHE)

final_pilot <- readRDS(FINAL_PILOT_CACHE)

stopifnot(
  
  nrow(architecture) == 360L,
  
  nrow(annotation) == 15343L,
  
  all(architecture$transcript_found),
  
  all(architecture$gene_id_matches),
  
  all(architecture$CDS_difference == 0),
  
  !anyDuplicated(architecture$stable_transcript),
  
  nrow(pilot$variants) == 5106L,
  
  nrow(final_pilot$primary_plof) == 112L,
  
  nrow(final_pilot$primary_synonymous) == 3406L
)

# ------------------------------------------------------------
# 3. Retrieve chromosome lengths from local reference
# ------------------------------------------------------------

bw <- rtracklayer::BigWigFile(
  COVERAGE_PATH
)

chromosome_lengths <- GenomeInfoDb::seqlengths(
  GenomeInfoDb::seqinfo(bw)
)

stopifnot(
  
  all(
    
    architecture$chromosome %in%
      
      names(chromosome_lengths)
  ),
  
  all(
    
    !is.na(
      
      chromosome_lengths[
        architecture$chromosome
      ]
    )
  )
)

# ------------------------------------------------------------
# 4. Construct intervals for one transcript
# ------------------------------------------------------------

prepare_transcript_intervals <- function(target) {
  
  tx_id <- target$stable_transcript[[1]]
  
  gene <- target$gene[[1]]
  
  chromosome <- target$chromosome[[1]]
  
  strand <- target$strand[[1]]
  
  chrom_length <- unname(
    chromosome_lengths[chromosome]
  )
  
  a <- annotation %>%
    
    dplyr::filter(
      stable_transcript == tx_id
    )
  
  exons <- a %>%
    
    dplyr::filter(
      feature == "exon"
    ) %>%
    
    dplyr::arrange(start, end)
  
  coding <- a %>%
    
    dplyr::filter(
      
      feature %in% c(
        "CDS",
        "stop_codon"
      )
    )
  
  stopifnot(
    
    nrow(exons) ==
      target$n_exons[[1]],
    
    nrow(exons) > 0L,
    
    nrow(coding) > 0L,
    
    all(a$chromosome == chromosome),
    
    all(a$strand == strand),
    
    all(exons$start <= exons$end),
    
    all(
      
      exons$start >=
        target$transcript_start[[1]]
    ),
    
    all(
      
      exons$end <=
        target$transcript_end[[1]]
    )
  )
  
  exon_ranges <- IRanges::IRanges(
    
    start = exons$start,
    
    end = exons$end
  )
  
  coding_ranges <- IRanges::IRanges(
    
    start = coding$start,
    
    end = coding$end
  )
  
  # Every CDS and stop-codon segment must be
  # contained within an annotated exon.
  
  coding_hits <- IRanges::findOverlaps(
    
    coding_ranges,
    
    exon_ranges,
    
    type = "within"
  )
  
  stopifnot(
    
    length(
      
      unique(
        S4Vectors::queryHits(coding_hits)
      )
      
    ) == length(coding_ranges)
  )
  
  # Pad each exon, respecting chromosome boundaries.
  
  padded_ranges <- IRanges::IRanges(
    
    start = pmax(
      
      1L,
      
      exons$start - EXON_PADDING
    ),
    
    end = pmin(
      
      chrom_length,
      
      exons$end + EXON_PADDING
    )
  )
  
  # Merge overlapping or adjacent retrieval intervals.
  
  reduced_ranges <- IRanges::reduce(
    padded_ranges
  )
  
  stopifnot(
    
    length(reduced_ranges) > 0L,
    
    IRanges::isDisjoint(reduced_ranges),
    
    all(start(reduced_ranges) >= 1L),
    
    all(end(reduced_ranges) <= chrom_length)
  )
  
  # Validate that every original padded exon is
  # fully represented in the reduced intervals.
  
  padding_hits <- IRanges::findOverlaps(
    
    padded_ranges,
    
    reduced_ranges,
    
    type = "within"
  )
  
  stopifnot(
    
    length(
      
      unique(
        S4Vectors::queryHits(padding_hits)
      )
      
    ) == length(padded_ranges)
  )
  
  intervals <- tibble::tibble(
    
    gene = gene,
    
    group = target$group[[1]],
    
    transcript = tx_id,
    
    archived_transcript_id =
      target$archived_transcript_id[[1]],
    
    chromosome = chromosome,
    
    strand = strand,
    
    interval_number =
      seq_along(reduced_ranges),
    
    interval_start =
      start(reduced_ranges),
    
    interval_end =
      end(reduced_ranges),
    
    interval_width =
      width(reduced_ranges),
    
    interval_id = paste(
      
      gene,
      
      chromosome,
      
      start(reduced_ranges),
      
      end(reduced_ranges),
      
      sep = ":"
    )
  )
  
  summary <- tibble::tibble(
    
    gene = gene,
    
    group = target$group[[1]],
    
    transcript = tx_id,
    
    n_exons = nrow(exons),
    
    n_retrieval_intervals =
      nrow(intervals),
    
    transcript_span =
      target$transcript_span[[1]],
    
    CDS_bases =
      target$CDS_bases[[1]],
    
    exon_bases =
      sum(
        width(
          IRanges::reduce(exon_ranges)
        )
      ),
    
    retrieval_bases =
      sum(intervals$interval_width),
    
    retrieval_to_span_ratio =
      
      sum(intervals$interval_width) /
      
      target$transcript_span[[1]]
  )
  
  list(
    
    intervals = intervals,
    
    summary = summary
  )
}

# ------------------------------------------------------------
# 5. Prepare intervals for all 360 genes
# ------------------------------------------------------------

results <- lapply(
  
  seq_len(nrow(architecture)),
  
  function(i) {
    
    prepare_transcript_intervals(
      
      architecture[
        i,
        ,
        drop = FALSE
      ]
    )
  }
)

intervals <- dplyr::bind_rows(
  
  lapply(
    results,
    function(x) x$intervals
  )
)

interval_summary <- dplyr::bind_rows(
  
  lapply(
    results,
    function(x) x$summary
  )
)

stopifnot(
  
  nrow(interval_summary) == 360L,
  
  !anyDuplicated(interval_summary$gene),
  
  !anyDuplicated(intervals$interval_id),
  
  setequal(
    intervals$gene,
    architecture$gene
  ),
  
  all(intervals$interval_width > 0L),
  
  nrow(intervals) ==
    
    sum(interval_summary$n_retrieval_intervals)
)

cat("\nCHECK 1: INTERVAL CONSTRUCTION\n")

print(
  
  interval_summary %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      n_exons =
        sum(n_exons),
      
      n_retrieval_intervals =
        sum(n_retrieval_intervals),
      
      n_missing_intervals =
        sum(n_retrieval_intervals == 0),
      
      n_transcript_bases =
        sum(transcript_span),
      
      n_retrieval_bases =
        sum(retrieval_bases),
      
      overall_retrieval_fraction =
        
        sum(retrieval_bases) /
        
        sum(transcript_span),
      
      overall_base_reduction =
        
        1 -
        
        sum(retrieval_bases) /
        
        sum(transcript_span)
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 6. Summarise computational reduction
# ------------------------------------------------------------

group_summary <- interval_summary %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    total_exons =
      sum(n_exons),
    
    total_intervals =
      sum(n_retrieval_intervals),
    
    total_transcript_bases =
      sum(transcript_span),
    
    total_retrieval_bases =
      sum(retrieval_bases),
    
    median_intervals =
      median(n_retrieval_intervals),
    
    median_retrieval_bases =
      median(retrieval_bases),
    
    median_retrieval_fraction =
      median(retrieval_to_span_ratio),
    
    aggregate_base_reduction =
      
      1 -
      
      sum(retrieval_bases) /
      
      sum(transcript_span),
    
    .groups = "drop"
  )

cat("\nCHECK 2: RETRIEVAL REDUCTION BY GROUP\n")

print(
  group_summary,
  width = Inf
)

cat("\nCHECK 3: PILOT GENE INTERVALS\n")

print(
  
  interval_summary %>%
    
    dplyr::filter(
      
      gene %in% c(
        "CHD4",
        "KMT2C",
        "HDAC4"
      )
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 7. Prepare pilot candidate variants
#
# Use full reference allele spans, not POS alone.
#
# For an SNV:
#   start = POS
#   end   = POS
#
# For a deletion:
#   end = POS + length(REF) - 1
#
# Preserve VCF anchoring for insertions.
# ------------------------------------------------------------

v <- pilot$variants

stopifnot(
  
  nrow(v) == 5106L,
  
  !anyDuplicated(
    
    v[c(
      "requested_gene",
      "variant_id"
    )]
  ),
  
  all(grepl("^[ACGT]+$", v$ref)),
  
  all(grepl("^[ACGT]+$", v$alt)),
  
  all(!is.na(v$pos)),
  
  all(v$pos > 0)
)

v <- v %>%
  
  dplyr::mutate(
    
    variant_start =
      as.integer(pos),
    
    variant_end =
      
      as.integer(pos) +
      
      nchar(ref) - 1L,
    
    variant_type = dplyr::case_when(
      
      nchar(ref) == 1L &
        
        nchar(alt) == 1L ~
        
        "SNV",
      
      nchar(ref) > nchar(alt) ~
        
        "Deletion",
      
      nchar(ref) < nchar(alt) ~
        
        "Insertion",
      
      TRUE ~
        
        "Other substitution"
    ),
    
    candidate_class = dplyr::case_when(
      
      is_plof_consequence &
        
        is_HC ~
        
        "HC pLoF",
      
      is_plof_consequence &
        
        is_LC ~
        
        "LC pLoF",
      
      is_synonymous ~
        
        "Synonymous candidate",
      
      TRUE ~
        
        "Other candidate"
    )
  )

# ------------------------------------------------------------
# 8. Compare pilot variants with proposed intervals
# ------------------------------------------------------------

check_pilot_gene <- function(gene_symbol) {
  
  q <- v %>%
    
    dplyr::filter(
      
      requested_gene == gene_symbol
    )
  
  r <- intervals %>%
    
    dplyr::filter(
      
      gene == gene_symbol
    )
  
  stopifnot(
    
    nrow(q) > 0L,
    
    nrow(r) > 0L,
    
    length(unique(q$chrom)) == 1L,
    
    length(unique(r$chromosome)) == 1L,
    
    unique(q$chrom) ==
      unique(r$chromosome)
  )
  
  extraction_ranges <- IRanges::IRanges(
    
    start = r$interval_start,
    
    end = r$interval_end
  )
  
  full_variant_ranges <- IRanges::IRanges(
    
    start = q$variant_start,
    
    end = q$variant_end
  )
  
  anchor_ranges <- IRanges::IRanges(
    
    start = q$variant_start,
    
    width = 1L
  )
  
  overlap_hits <- IRanges::findOverlaps(
    
    full_variant_ranges,
    
    extraction_ranges
  )
  
  anchor_hits <- IRanges::findOverlaps(
    
    anchor_ranges,
    
    extraction_ranges
  )
  
  overlap_n <- tabulate(
    
    S4Vectors::queryHits(overlap_hits),
    
    nbins = nrow(q)
  )
  
  anchor_n <- tabulate(
    
    S4Vectors::queryHits(anchor_hits),
    
    nbins = nrow(q)
  )
  
  q %>%
    
    dplyr::mutate(
      
      n_interval_overlaps =
        overlap_n,
      
      interval_overlap =
        overlap_n > 0L,
      
      anchor_in_interval =
        anchor_n > 0L,
      
      overlap_without_anchor =
        
        interval_overlap &
        
        !anchor_in_interval,
      
      multiple_interval_overlaps =
        overlap_n > 1L
    )
}

pilot_interval_qc <- dplyr::bind_rows(
  
  lapply(
    
    c(
      "CHD4",
      "KMT2C",
      "HDAC4"
    ),
    
    check_pilot_gene
  )
)

stopifnot(
  
  nrow(pilot_interval_qc) == 5106L,
  
  !anyDuplicated(
    
    pilot_interval_qc[
      c(
        "requested_gene",
        "variant_id"
      )
    ]
  )
)

# ------------------------------------------------------------
# 9. Pilot candidate recovery summary
# ------------------------------------------------------------

pilot_recovery <- pilot_interval_qc %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    candidate_class,
    
    variant_type
  ) %>%
  
  dplyr::summarise(
    
    n_original =
      dplyr::n(),
    
    n_recoverable =
      sum(interval_overlap),
    
    n_outside_intervals =
      sum(!interval_overlap),
    
    n_overlap_without_anchor =
      sum(overlap_without_anchor),
    
    n_multiple_intervals =
      sum(multiple_interval_overlaps),
    
    .groups = "drop"
  )

cat("\nCHECK 4: ALL PILOT CANDIDATE RECOVERY\n")

print(
  
  pilot_recovery,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Compare final primary variant identities
# ------------------------------------------------------------

primary_ids <- dplyr::bind_rows(
  
  final_pilot$primary_plof %>%
    
    dplyr::transmute(
      
      requested_gene,
      
      variant_id,
      
      primary_class =
        "Primary HC pLoF"
    ),
  
  final_pilot$primary_synonymous %>%
    
    dplyr::transmute(
      
      requested_gene,
      
      variant_id,
      
      primary_class =
        "Primary synonymous"
    )
)

stopifnot(
  
  nrow(primary_ids) == 3518L,
  
  !anyDuplicated(
    
    primary_ids[
      c(
        "requested_gene",
        "variant_id"
      )
    ]
  )
)

primary_recovery <- primary_ids %>%
  
  dplyr::left_join(
    
    pilot_interval_qc %>%
      
      dplyr::select(
        
        requested_gene,
        
        variant_id,
        
        interval_overlap,
        
        anchor_in_interval,
        
        overlap_without_anchor
      ),
    
    by = c(
      
      "requested_gene",
      
      "variant_id"
    )
  )

stopifnot(
  
  nrow(primary_recovery) == 3518L,
  
  all(
    
    !is.na(
      primary_recovery$interval_overlap
    )
  )
)

primary_recovery_summary <- primary_recovery %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    primary_class
  ) %>%
  
  dplyr::summarise(
    
    n_original =
      dplyr::n(),
    
    n_recoverable =
      sum(interval_overlap),
    
    n_outside_intervals =
      sum(!interval_overlap),
    
    .groups = "drop"
  )

cat("\nCHECK 5: PRIMARY VARIANT RECOVERY\n")

print(
  
  primary_recovery_summary,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Explicitly preserve any missed candidates
# ------------------------------------------------------------

missed <- pilot_interval_qc %>%
  
  dplyr::filter(
    
    !interval_overlap
  ) %>%
  
  dplyr::select(
    
    requested_gene,
    
    variant_id,
    
    variant_type,
    
    candidate_class,
    
    chrom,
    
    variant_start,
    
    variant_end,
    
    ref,
    
    alt,
    
    filter,
    
    Consequence,
    
    LoF,
    
    HGVSc,
    
    HGVSp,
    
    EXON,
    
    INTRON,
    
    AC,
    
    AN,
    
    AF
  )

cat("\nCHECK 6: CANDIDATES OUTSIDE PROPOSED INTERVALS\n")

print(
  
  missed,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 12. Boundary-spanning candidate variants
#
# Identify records that would be lost if retrieval
# ownership were based on VCF POS alone.
# ------------------------------------------------------------

boundary_candidates <- pilot_interval_qc %>%
  
  dplyr::filter(
    
    overlap_without_anchor |
      
      multiple_interval_overlaps
  ) %>%
  
  dplyr::select(
    
    requested_gene,
    
    variant_id,
    
    variant_type,
    
    candidate_class,
    
    variant_start,
    
    variant_end,
    
    Consequence,
    
    n_interval_overlaps,
    
    anchor_in_interval,
    
    overlap_without_anchor,
    
    multiple_interval_overlaps
  )

cat("\nCHECK 7: BOUNDARY-SPANNING CANDIDATES\n")

print(
  
  boundary_candidates,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Overall validation status
# ------------------------------------------------------------

validation <- tibble::tibble(
  
  n_genes =
    nrow(interval_summary),
  
  n_intervals =
    nrow(intervals),
  
  exon_padding =
    EXON_PADDING,
  
  n_original_candidates =
    nrow(pilot_interval_qc),
  
  n_recoverable_candidates =
    sum(
      pilot_interval_qc$interval_overlap
    ),
  
  n_missed_candidates =
    nrow(missed),
  
  n_primary_variants =
    nrow(primary_recovery),
  
  n_primary_recoverable =
    sum(
      primary_recovery$interval_overlap
    ),
  
  n_primary_missed =
    sum(
      !primary_recovery$interval_overlap
    ),
  
  n_overlap_without_anchor =
    sum(
      pilot_interval_qc$overlap_without_anchor
    ),
  
  n_multiple_interval_overlaps =
    sum(
      pilot_interval_qc$multiple_interval_overlaps
    ),
  
  all_candidate_spans_covered =
    
    all(
      pilot_interval_qc$interval_overlap
    ),
  
  all_primary_spans_covered =
    
    all(
      primary_recovery$interval_overlap
    ),
  
  independent_remote_retrieval_verified =
    FALSE
)

cat("\nCHECK 8: OVERALL INTERVAL VALIDATION\n")

print(
  validation,
  width = Inf
)

# ------------------------------------------------------------
# 14. Save permanent QC outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_extraction_intervals.csv" =
    intervals,
  
  "06_extraction_interval_summary.csv" =
    interval_summary,
  
  "06_extraction_interval_group_summary.csv" =
    group_summary,
  
  "06_extraction_pilot_candidate_recovery.csv" =
    pilot_recovery,
  
  "06_extraction_pilot_primary_recovery.csv" =
    primary_recovery_summary,
  
  "06_extraction_pilot_missed_candidates.csv" =
    missed,
  
  "06_extraction_pilot_boundary_candidates.csv" =
    boundary_candidates,
  
  "06_extraction_interval_validation.csv" =
    validation
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_extraction_intervals.rds"
)

saveRDS(
  
  list(
    
    annotation_provenance =
      ref$provenance,
    
    annotation_cache =
      ANNOTATION_CACHE,
    
    exon_padding =
      EXON_PADDING,
    
    interval_definition =
      "All GENCODE v39 exons padded by 10 bp and reduced",
    
    architecture =
      architecture,
    
    intervals =
      intervals,
    
    interval_summary =
      interval_summary,
    
    group_summary =
      group_summary,
    
    pilot_interval_qc =
      pilot_interval_qc,
    
    pilot_recovery =
      pilot_recovery,
    
    primary_recovery =
      primary_recovery,
    
    primary_recovery_summary =
      primary_recovery_summary,
    
    missed_candidates =
      missed,
    
    boundary_candidates =
      boundary_candidates,
    
    validation =
      validation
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

# ------------------------------------------------------------
# 15. Final validation message
#
# Preserve all diagnostics even if the proposed
# extraction intervals need modification.
# ------------------------------------------------------------

cat("\n============================================\n")

cat("EXTRACTION INTERVAL PREPARATION COMPLETE\n")

cat("============================================\n")

cat(
  "\nGenes:",
  nrow(interval_summary),
  "\n"
)

cat(
  "Retrieval intervals:",
  nrow(intervals),
  "\n"
)

cat(
  "Pilot candidate spans covered:",
  sum(pilot_interval_qc$interval_overlap),
  "/",
  nrow(pilot_interval_qc),
  "\n"
)

cat(
  "Primary variant spans covered:",
  sum(primary_recovery$interval_overlap),
  "/",
  nrow(primary_recovery),
  "\n"
)

cat(
  "Output cache:",
  output_cache,
  "\n"
)

if (
  
  !validation$all_candidate_spans_covered ||
  
  !validation$all_primary_spans_covered
  
) {
  
  stop(
    
    "Proposed intervals require review. ",
    "Inspect saved missed-candidate diagnostics ",
    "before attempting remote extraction.",
    
    call. = FALSE
  )
}

cat(
  "\nAll pilot candidate spans are covered.\n"
)

cat(
  "Independent remote retrieval remains to be tested.\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
