
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06n: FULL-POPULATION COVERAGE AND ELIGIBILITY
#
# Input:
#   305,960 archived gnomAD v4.1 candidate variants
#   360 frozen representative Ensembl transcripts
#
# Coverage:
#   Local gnomAD v4 exome median coverage bigWig
#   Previously validated in the three-gene pilot
#
# Objectives:
#   Annotate provisional rare PASS SNV populations
#   Apply the prespecified median depth >= 30 threshold
#   Preserve exact synonymous consequence definitions
#   Reproduce all three original pilot populations
#   Prepare full-population constraint reconciliation
#
# No remote retrieval.
# No alteration of original candidate cache.
# No threshold optimisation.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(GenomicRanges)
  library(IRanges)
  library(rtracklayer)
})

# ------------------------------------------------------------
# 1. Paths and fixed analytical settings
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

CANDIDATE_PATH <- file.path(
  CACHE_DIR,
  "06_archived_full_population_candidates.rds"
)

PILOT_PATH <- file.path(
  CACHE_DIR,
  "06_archived_pilot_final.rds"
)

COVERAGE_PATH <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_coverage",
  "gnomad.v4.exomes.median_coverage.bw"
)

EXPECTED_COVERAGE_MD5 <-
  "6320d9d2fedc5c3e0a8e4aae34e60561"

AF_THRESHOLD <- 0.001

DEPTH_THRESHOLD <- 30

PILOT_GENES <- c(
  "CHD4",
  "KMT2C",
  "HDAC4"
)

stopifnot(
  all(file.exists(c(
    CANDIDATE_PATH,
    PILOT_PATH,
    COVERAGE_PATH
  )))
)

candidate_md5 <- unname(
  tools::md5sum(CANDIDATE_PATH)
)

coverage_md5 <- unname(
  tools::md5sum(COVERAGE_PATH)
)

stopifnot(
  identical(
    coverage_md5,
    EXPECTED_COVERAGE_MD5
  )
)

# ------------------------------------------------------------
# 2. Load and validate input data
# ------------------------------------------------------------

x <- readRDS(CANDIDATE_PATH)

pilot <- readRDS(PILOT_PATH)

v <- x$variants

targets <- x$targets

stopifnot(
  
  isTRUE(
    x$validation_summary$
      complete_extraction_verified
  ),
  
  identical(
    x$validation_summary$
      final_analytical_eligibility_applied,
    FALSE
  ),
  
  nrow(v) == 305960L,
  
  ncol(v) == 70L,
  
  nrow(targets) == 360L,
  
  !anyDuplicated(targets$gene),
  
  sum(targets$group == "Discordant") == 32L,
  
  sum(targets$group == "Background") == 328L,
  
  !anyDuplicated(
    v[c("requested_gene", "variant_id")]
  ),
  
  all(
    v$requested_gene %in% targets$gene
  ),
  
  all(!is.na(v$pos)),
  
  all(v$pos > 0L)
)

# Verify that all candidate annotations correspond
# to the intended frozen representative transcript.

target_index <- match(
  v$requested_gene,
  targets$gene
)

stopifnot(
  
  !anyNA(target_index),
  
  all(
    v$requested_transcript ==
      targets$transcript[target_index]
  ),
  
  all(
    v$group ==
      targets$group[target_index]
  ),
  
  all(
    v$chrom ==
      targets$chromosome[target_index]
  ),
  
  all(
    sub("\\.[0-9]+$", "", v$Feature) ==
      v$requested_transcript
  )
)

cat("\nCHECK 1: VALIDATED INPUTS\n")

cat("Genes:", nrow(targets), "\n")
cat("Candidate records:", nrow(v), "\n")
cat("Coverage file MD5:", coverage_md5, "\n")
cat("AF threshold:", AF_THRESHOLD, "\n")
cat("Median depth threshold:", DEPTH_THRESHOLD, "\n")

# ------------------------------------------------------------
# 3. Independently verify existing eligibility flags
# ------------------------------------------------------------

stopifnot(
  
  identical(
    v$is_HC,
    !is.na(v$LoF) & v$LoF == "HC"
  ),
  
  identical(
    v$is_LC,
    !is.na(v$LoF) & v$LoF == "LC"
  ),
  
  identical(
    v$sequencing_pass,
    !is.na(v$filter) & v$filter == "PASS"
  ),
  
  identical(
    v$positive_AC,
    !is.na(v$AC) & v$AC > 0
  ),
  
  identical(
    v$is_SNV,
    nchar(v$ref) == 1L &
      nchar(v$alt) == 1L
  ),
  
  identical(
    v$rare_001,
    !is.na(v$AF) & v$AF <= AF_THRESHOLD
  )
)

required_flags <- c(
  "is_HC",
  "is_LC",
  "sequencing_pass",
  "positive_AC",
  "is_SNV",
  "rare_001",
  "is_plof_consequence",
  "is_synonymous",
  "loftee_flagged"
)

stopifnot(
  !anyNA(v[required_flags])
)

# ------------------------------------------------------------
# 4. Select provisional constraint-aligned SNVs
#
# Do not exclude LOFTEE flags, segmental
# duplications or low-complexity regions.
#
# Retain mixed synonymous consequences for
# separate consequence-prioritisation QC.
# ------------------------------------------------------------

eligible <- v %>%
  
  dplyr::filter(
    
    sequencing_pass,
    
    positive_AC,
    
    is_SNV,
    
    rare_001
  ) %>%
  
  dplyr::mutate(
    
    variant_class = dplyr::case_when(
      
      is_HC &
        is_plof_consequence ~ "HC pLoF",
      
      is_synonymous ~ "Synonymous",
      
      TRUE ~ "Other"
    )
  ) %>%
  
  dplyr::filter(
    variant_class != "Other"
  )

stopifnot(
  
  !anyDuplicated(
    eligible[c(
      "requested_gene",
      "variant_id"
    )]
  ),
  
  sum(
    eligible$variant_class == "HC pLoF"
  ) == 5398L,
  
  all(
    eligible$ref %in% c("A", "C", "G", "T")
  ),
  
  all(
    eligible$alt %in% c("A", "C", "G", "T")
  ),
  
  all(
    eligible$ref != eligible$alt
  )
)

# Identify potentially conflicting consequence classes.

class_overlap <- eligible %>%
  
  dplyr::filter(
    
    is_HC,
    
    is_plof_consequence,
    
    is_synonymous
  )

# Record the diagnostic before stopping if necessary.

readr::write_csv(
  
  class_overlap,
  
  file.path(
    QC_DIR,
    "06_full_population_consequence_overlap.csv"
  )
)

stopifnot(
  nrow(class_overlap) == 0L
)

input_qc <- eligible %>%
  
  dplyr::count(
    
    group,
    
    variant_class,
    
    name = "n_provisional"
  )

cat("\nCHECK 2: PROVISIONAL SNV POPULATION\n")

print(
  input_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Validate coordinates against the coverage file
# ------------------------------------------------------------

bw <- rtracklayer::BigWigFile(
  COVERAGE_PATH
)

coverage_seqinfo <-
  GenomeInfoDb::seqinfo(bw)

coverage_lengths <-
  GenomeInfoDb::seqlengths(
    coverage_seqinfo
  )

stopifnot(
  
  all(
    eligible$chrom %in%
      names(coverage_lengths)
  ),
  
  all(
    eligible$pos <=
      coverage_lengths[eligible$chrom]
  )
)

# Unique gene-specific genomic loci.
#
# Multiple alternate alleles at one locus receive
# the same median coverage value.

loci <- eligible %>%
  
  dplyr::distinct(
    
    requested_gene,
    
    chrom,
    
    pos
  ) %>%
  
  dplyr::arrange(
    
    requested_gene,
    
    chrom,
    
    pos
  )

stopifnot(
  !anyDuplicated(loci)
)

cat("\nCHECK 3: COVERAGE QUERY LOCI\n")

cat(
  "Eligible SNV records:",
  nrow(eligible),
  "\n"
)

cat(
  "Unique gene-specific loci:",
  nrow(loci),
  "\n"
)

cat(
  "Unique genomic loci:",
  nrow(
    dplyr::distinct(loci, chrom, pos)
  ),
  "\n"
)

# ------------------------------------------------------------
# 6. Known-locus regression test
#
# Previously validated during pilot coverage
# annotation.
# ------------------------------------------------------------

known_range <- GenomicRanges::GRanges(
  
  seqnames = "chr12",
  
  ranges = IRanges::IRanges(
    
    start = 6570684L,
    
    width = 1L
  )
)

known_coverage <- rtracklayer::import(
  
  bw,
  
  which = known_range
)

known_hits <- GenomicRanges::findOverlaps(
  
  known_range,
  
  known_coverage,
  
  ignore.strand = TRUE
)

stopifnot(
  length(known_hits) == 1L
)

known_score <- S4Vectors::mcols(
  known_coverage
)$score[
  S4Vectors::subjectHits(known_hits)
]

stopifnot(
  
  length(known_score) == 1L,
  
  known_score == 31
)

cat(
  "\nKnown coverage locus regression: PASS\n"
)

# ------------------------------------------------------------
# 7. Annotate coverage one gene at a time
#
# Import only the contiguous genomic span covering
# the candidate SNV positions for each gene.
#
# This follows the successful local pilot strategy
# without importing entire chromosome coverage tracks.
#
# Missing coverage remains NA, never zero.
# ------------------------------------------------------------

annotate_gene_coverage <- function(gene_symbol) {
  
  q <- loci %>%
    
    dplyr::filter(
      requested_gene == gene_symbol
    )
  
  stopifnot(
    
    nrow(q) > 0L,
    
    length(unique(q$chrom)) == 1L,
    
    !anyDuplicated(q$pos)
  )
  
  chromosome <- unique(q$chrom)
  
  span <- GenomicRanges::GRanges(
    
    seqnames = chromosome,
    
    ranges = IRanges::IRanges(
      
      start = min(q$pos),
      
      end = max(q$pos)
    )
  )
  
  track <- rtracklayer::import(
    
    bw,
    
    which = span
  )
  
  query <- GenomicRanges::GRanges(
    
    seqnames = q$chrom,
    
    ranges = IRanges::IRanges(
      
      start = q$pos,
      
      width = 1L
    )
  )
  
  hits <- GenomicRanges::findOverlaps(
    
    query,
    
    track,
    
    ignore.strand = TRUE
  )
  
  query_index <- S4Vectors::queryHits(hits)
  
  subject_index <- S4Vectors::subjectHits(hits)
  
  # A single nucleotide must not map to more
  # than one coverage segment.
  
  stopifnot(
    !anyDuplicated(query_index)
  )
  
  depth <- rep(
    NA_real_,
    nrow(q)
  )
  
  if (length(hits) > 0L) {
    
    scores <- as.numeric(
      S4Vectors::mcols(track)$score
    )
    
    stopifnot(
      
      length(scores) == length(track),
      
      all(is.finite(scores)),
      
      all(scores >= 0)
    )
    
    depth[query_index] <-
      scores[subject_index]
  }
  
  q$median_depth <- depth
  
  q$coverage_available <- !is.na(depth)
  
  q
}

query_genes <- unique(
  loci$requested_gene
)

coverage_parts <- vector(
  "list",
  length(query_genes)
)

for (i in seq_along(query_genes)) {
  
  g <- query_genes[i]
  
  coverage_parts[[i]] <-
    annotate_gene_coverage(g)
  
  if (
    i == 1L ||
    i %% 10L == 0L ||
    i == length(query_genes)
  ) {
    
    cat(
      
      "[COVERAGE]",
      
      i, "/", length(query_genes),
      
      "|", g,
      
      "| loci:", nrow(coverage_parts[[i]]),
      
      "| missing:",
      
      sum(
        !coverage_parts[[i]]$
          coverage_available
      ),
      
      "\n"
    )
  }
}

locus_coverage <- dplyr::bind_rows(
  coverage_parts
)

rm(coverage_parts)

invisible(gc())

stopifnot(
  
  nrow(locus_coverage) == nrow(loci),
  
  !anyDuplicated(
    
    locus_coverage[c(
      "requested_gene",
      "chrom",
      "pos"
    )]
  )
)

# ------------------------------------------------------------
# 8. Join coverage to variant-level records
# ------------------------------------------------------------

annotated <- eligible %>%
  
  dplyr::left_join(
    
    locus_coverage,
    
    by = c(
      
      "requested_gene",
      
      "chrom",
      
      "pos"
    )
  ) %>%
  
  dplyr::mutate(
    
    depth_pass =
      
      coverage_available &
      
      median_depth >= DEPTH_THRESHOLD,
    
    coverage_status = dplyr::case_when(
      
      !coverage_available ~
        "Missing coverage",
      
      median_depth < DEPTH_THRESHOLD ~
        "Below 30x",
      
      TRUE ~
        "At least 30x"
    )
  )

stopifnot(
  
  nrow(annotated) == nrow(eligible),
  
  !anyNA(annotated$coverage_available),
  
  !anyNA(annotated$depth_pass),
  
  !anyDuplicated(
    
    annotated[c(
      "requested_gene",
      "variant_id"
    )]
  )
)

# Verify that repeated genomic loci across genes
# have identical coverage values.

repeated_locus_qc <- locus_coverage %>%
  
  dplyr::group_by(
    chrom,
    pos
  ) %>%
  
  dplyr::summarise(
    
    n_gene_records = dplyr::n(),
    
    n_depth_values =
      
      dplyr::n_distinct(
        median_depth,
        na.rm = FALSE
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    
    n_gene_records > 1L
  )

stopifnot(
  all(repeated_locus_qc$n_depth_values == 1L)
)

# ------------------------------------------------------------
# 9. Coverage QC
# ------------------------------------------------------------

safe_median <- function(z) {
  
  if (all(is.na(z))) {
    
    NA_real_
    
  } else {
    
    stats::median(
      z,
      na.rm = TRUE
    )
  }
}

safe_min <- function(z) {
  
  if (all(is.na(z))) {
    
    NA_real_
    
  } else {
    
    min(z, na.rm = TRUE)
  }
}

depth_summary <- annotated %>%
  
  dplyr::group_by(
    
    group,
    
    variant_class
  ) %>%
  
  dplyr::summarise(
    
    n_provisional =
      dplyr::n(),
    
    n_coverage_available =
      sum(coverage_available),
    
    n_missing_coverage =
      sum(!coverage_available),
    
    n_below_30 =
      
      sum(
        coverage_available &
          !depth_pass
      ),
    
    n_depth_pass =
      sum(depth_pass),
    
    minimum_depth =
      safe_min(median_depth),
    
    median_depth =
      safe_median(median_depth),
    
    .groups = "drop"
  )

stopifnot(
  
  all(
    
    depth_summary$n_provisional ==
      
      depth_summary$n_missing_coverage +
      
      depth_summary$n_below_30 +
      
      depth_summary$n_depth_pass
  )
)

missing_coverage <- annotated %>%
  
  dplyr::filter(
    !coverage_available
  )

cat("\nCHECK 4: COVERAGE ANNOTATION SUMMARY\n")

print(
  depth_summary,
  n = Inf,
  width = Inf
)

# Preserve coverage outputs even if missing
# coverage requires additional investigation.

readr::write_csv(
  
  depth_summary,
  
  file.path(
    QC_DIR,
    "06_full_population_depth_summary.csv"
  )
)

readr::write_csv(
  
  missing_coverage,
  
  file.path(
    QC_DIR,
    "06_full_population_missing_coverage.csv"
  )
)

# ------------------------------------------------------------
# 10. Apply frozen consequence definitions
#
# Primary pLoF:
#   HC stop-gained or essential splice SNV
#
# Primary synonymous:
#   Exact synonymous_variant consequence
#
# Sensitivity:
#   Synonymous_variant as first listed consequence
#
# Do not alter consequence ordering.
# ------------------------------------------------------------

annotated <- annotated %>%
  
  dplyr::mutate(
    
    first_consequence =
      
      sub(
        "&.*$",
        "",
        Consequence
      ),
    
    synonymous_only =
      
      Consequence ==
      "synonymous_variant",
    
    synonymous_first =
      
      first_consequence ==
      "synonymous_variant",
    
    primary_plof_eligible =
      
      variant_class == "HC pLoF" &
      
      depth_pass,
    
    synonymous_eligible =
      
      variant_class == "Synonymous" &
      
      depth_pass &
      
      synonymous_only,
    
    synonymous_first_eligible =
      
      variant_class == "Synonymous" &
      
      depth_pass &
      
      synonymous_first,
    
    primary_status = dplyr::case_when(
      
      !coverage_available ~
        
        "Excluded: missing coverage",
      
      !depth_pass ~
        
        "Excluded: depth below 30x",
      
      primary_plof_eligible ~
        
        "Primary HC pLoF",
      
      synonymous_eligible ~
        
        "Primary synonymous",
      
      variant_class == "Synonymous" ~
        
        "Excluded: mixed synonymous consequence",
      
      TRUE ~
        
        "Unclassified"
    )
  )

stopifnot(
  
  !anyNA(
    
    annotated[c(
      
      "primary_plof_eligible",
      
      "synonymous_eligible",
      
      "synonymous_first_eligible"
    )]
  ),
  
  !any(
    
    annotated$primary_plof_eligible &
      
      annotated$synonymous_eligible
  ),
  
  !any(
    
    annotated$primary_status ==
      "Unclassified"
  )
)

primary_plof <- annotated %>%
  
  dplyr::filter(
    primary_plof_eligible
  )

primary_synonymous <- annotated %>%
  
  dplyr::filter(
    synonymous_eligible
  )

synonymous_first_population <- annotated %>%
  
  dplyr::filter(
    synonymous_first_eligible
  )

mixed_synonymous <- annotated %>%
  
  dplyr::filter(
    
    variant_class == "Synonymous",
    
    depth_pass,
    
    !synonymous_only
  )

constraint_aligned <- dplyr::bind_rows(
  
  primary_plof,
  
  primary_synonymous
)

stopifnot(
  
  all(primary_plof$is_HC),
  
  all(primary_plof$is_SNV),
  
  all(primary_plof$sequencing_pass),
  
  all(primary_plof$positive_AC),
  
  all(primary_plof$AF <= AF_THRESHOLD),
  
  all(primary_plof$median_depth >= DEPTH_THRESHOLD),
  
  all(
    primary_synonymous$Consequence ==
      "synonymous_variant"
  ),
  
  !anyDuplicated(
    
    constraint_aligned[c(
      "requested_gene",
      "variant_id"
    )]
  )
)

# ------------------------------------------------------------
# 11. Verify primary pLoF consequence classes
#
# Frameshift-only SNVs would require investigation.
# ------------------------------------------------------------

has_csq <- function(value, token) {
  
  grepl(
    
    paste0(
      "(^|&)",
      token,
      "(&|$)"
    ),
    
    value
  )
}

primary_plof <- primary_plof %>%
  
  dplyr::mutate(
    
    has_stop_gained =
      
      has_csq(
        Consequence,
        "stop_gained"
      ),
    
    has_splice_acceptor =
      
      has_csq(
        Consequence,
        "splice_acceptor_variant"
      ),
    
    has_splice_donor =
      
      has_csq(
        Consequence,
        "splice_donor_variant"
      ),
    
    has_frameshift =
      
      has_csq(
        Consequence,
        "frameshift_variant"
      )
  )

unexpected_plof <- primary_plof %>%
  
  dplyr::filter(
    
    !has_stop_gained &
      
      !has_splice_acceptor &
      
      !has_splice_donor
  )

readr::write_csv(
  
  unexpected_plof,
  
  file.path(
    QC_DIR,
    "06_full_population_unexpected_primary_plof.csv"
  )
)

stopifnot(
  nrow(unexpected_plof) == 0L
)

# ------------------------------------------------------------
# 12. Exact three-gene pilot regression
#
# Require identity, not merely matching counts.
# Also require identical coverage scores.
# ------------------------------------------------------------

compare_pilot <- function(
    observed,
    expected,
    class_label
) {
  
  a <- observed %>%
    
    dplyr::filter(
      
      requested_gene %in%
        PILOT_GENES
    ) %>%
    
    dplyr::arrange(
      
      requested_gene,
      
      variant_id
    )
  
  b <- expected %>%
    
    dplyr::arrange(
      
      requested_gene,
      
      variant_id
    )
  
  keys <- c(
    
    "requested_gene",
    
    "variant_id"
  )
  
  stopifnot(
    
    identical(
      a[keys],
      b[keys]
    ),
    
    identical(
      
      as.numeric(a$median_depth),
      
      as.numeric(b$median_depth)
    ),
    
    identical(
      a$Consequence,
      b$Consequence
    ),
    
    identical(
      a$LoF,
      b$LoF
    )
  )
  
  a %>%
    
    dplyr::count(
      
      requested_gene,
      
      name = "n_recovered"
    ) %>%
    
    dplyr::mutate(
      
      variant_class = class_label,
      
      exact_variant_identity = TRUE,
      
      exact_coverage_equivalence = TRUE
    )
}

pilot_qc <- dplyr::bind_rows(
  
  compare_pilot(
    
    primary_plof,
    
    pilot$primary_plof,
    
    "HC pLoF"
  ),
  
  compare_pilot(
    
    primary_synonymous,
    
    pilot$primary_synonymous,
    
    "Synonymous"
  )
)

stopifnot(
  
  nrow(pilot_qc) == 6L,
  
  sum(pilot_qc$n_recovered) == 3518L,
  
  all(pilot_qc$exact_variant_identity),
  
  all(pilot_qc$exact_coverage_equivalence)
)

cat("\nCHECK 5: EXACT PILOT REGRESSION\n")

print(
  pilot_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 13. Gene-level eligibility and count reconciliation
#
# Retain all 360 genes, including zero-count genes.
# Do not exclude genes based on count discrepancies.
# ------------------------------------------------------------

gene_counts <- annotated %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    provisional_plof =
      
      sum(
        variant_class == "HC pLoF"
      ),
    
    plof_missing_coverage =
      
      sum(
        
        variant_class == "HC pLoF" &
          
          !coverage_available
      ),
    
    plof_below_30 =
      
      sum(
        
        variant_class == "HC pLoF" &
          
          coverage_available &
          
          !depth_pass
      ),
    
    reconstructed_plof =
      
      sum(primary_plof_eligible),
    
    provisional_synonymous =
      
      sum(
        variant_class == "Synonymous"
      ),
    
    synonymous_missing_coverage =
      
      sum(
        
        variant_class == "Synonymous" &
          
          !coverage_available
      ),
    
    synonymous_below_30 =
      
      sum(
        
        variant_class == "Synonymous" &
          
          coverage_available &
          
          !depth_pass
      ),
    
    synonymous_depth_pass =
      
      sum(
        
        variant_class == "Synonymous" &
          
          depth_pass
      ),
    
    synonymous_mixed_excluded =
      
      sum(
        
        variant_class == "Synonymous" &
          
          depth_pass &
          
          !synonymous_only
      ),
    
    reconstructed_synonymous =
      
      sum(synonymous_eligible),
    
    reconstructed_synonymous_first =
      
      sum(synonymous_first_eligible),
    
    .groups = "drop"
  )

count_columns <- setdiff(
  
  names(gene_counts),
  
  c("requested_gene", "group")
)

gene_reconciliation <- targets %>%
  
  dplyr::transmute(
    
    gene,
    
    group,
    
    transcript,
    
    chromosome,
    
    cds_length,
    
    frozen_plof = plof_obs,
    
    frozen_synonymous = syn_obs
  ) %>%
  
  dplyr::left_join(
    
    gene_counts,
    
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
    
    plof_difference =
      
      reconstructed_plof -
      frozen_plof,
    
    synonymous_difference =
      
      reconstructed_synonymous -
      frozen_synonymous,
    
    synonymous_first_difference =
      
      reconstructed_synonymous_first -
      frozen_synonymous,
    
    plof_exact_match =
      
      plof_difference == 0,
    
    synonymous_exact_match =
      
      synonymous_difference == 0,
    
    synonymous_first_exact_match =
      
      synonymous_first_difference == 0
  )

stopifnot(
  
  nrow(gene_reconciliation) == 360L,
  
  !anyDuplicated(gene_reconciliation$gene),
  
  all(
    
    gene_reconciliation$provisional_plof ==
      
      gene_reconciliation$plof_missing_coverage +
      
      gene_reconciliation$plof_below_30 +
      
      gene_reconciliation$reconstructed_plof
  ),
  
  all(
    
    gene_reconciliation$provisional_synonymous ==
      
      gene_reconciliation$synonymous_missing_coverage +
      
      gene_reconciliation$synonymous_below_30 +
      
      gene_reconciliation$synonymous_depth_pass
  ),
  
  all(
    
    gene_reconciliation$synonymous_depth_pass ==
      
      gene_reconciliation$synonymous_mixed_excluded +
      
      gene_reconciliation$reconstructed_synonymous
  ),
  
  sum(
    gene_reconciliation$frozen_plof
  ) == 4394,
  
  sum(
    gene_reconciliation$provisional_plof
  ) == 5398L,
  
  sum(
    gene_reconciliation$reconstructed_plof
  ) == nrow(primary_plof),
  
  sum(
    gene_reconciliation$reconstructed_synonymous
  ) == nrow(primary_synonymous)
)

# ------------------------------------------------------------
# 14. Group-level reconciliation
# ------------------------------------------------------------

group_reconciliation <- gene_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    frozen_plof =
      sum(frozen_plof),
    
    provisional_plof =
      sum(provisional_plof),
    
    plof_missing_coverage =
      sum(plof_missing_coverage),
    
    plof_below_30 =
      sum(plof_below_30),
    
    reconstructed_plof =
      sum(reconstructed_plof),
    
    plof_net_difference =
      sum(plof_difference),
    
    plof_exact_genes =
      sum(plof_difference == 0),
    
    plof_above_frozen =
      sum(plof_difference > 0),
    
    plof_below_frozen =
      sum(plof_difference < 0),
    
    frozen_synonymous =
      sum(frozen_synonymous),
    
    reconstructed_synonymous =
      sum(reconstructed_synonymous),
    
    synonymous_net_difference =
      sum(synonymous_difference),
    
    synonymous_exact_genes =
      sum(synonymous_difference == 0),
    
    synonymous_above_frozen =
      sum(synonymous_difference > 0),
    
    synonymous_below_frozen =
      sum(synonymous_difference < 0),
    
    reconstructed_synonymous_first =
      sum(reconstructed_synonymous_first),
    
    synonymous_first_exact_genes =
      sum(synonymous_first_difference == 0),
    
    both_primary_counts_exact =
      
      sum(
        
        plof_exact_match &
          
          synonymous_exact_match
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 6: GROUP-LEVEL RECONCILIATION\n")

print(
  group_reconciliation,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 15. Explicit discrepancy inventory
#
# Save all differences for investigation in 06o.
# No automatic exclusion or threshold modification.
# ------------------------------------------------------------

discrepant_genes <- gene_reconciliation %>%
  
  dplyr::filter(
    
    !plof_exact_match |
      
      !synonymous_exact_match
  ) %>%
  
  dplyr::arrange(
    
    dplyr::desc(
      abs(plof_difference)
    ),
    
    dplyr::desc(
      abs(synonymous_difference)
    ),
    
    gene
  )

cat("\nCHECK 7: GENES WITH PLOF COUNT DISCREPANCIES\n")

print(
  
  discrepant_genes %>%
    
    dplyr::filter(
      plof_difference != 0
    ) %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      transcript,
      
      frozen_plof,
      
      provisional_plof,
      
      plof_below_30,
      
      plof_missing_coverage,
      
      reconstructed_plof,
      
      plof_difference
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 16. Synonymous consequence sensitivity
# ------------------------------------------------------------

synonymous_consequence_qc <- mixed_synonymous %>%
  
  dplyr::count(
    
    group,
    
    Consequence,
    
    synonymous_first,
    
    name = "n_variants",
    
    sort = TRUE
  )

synonymous_definition_qc <- gene_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    frozen_count =
      sum(frozen_synonymous),
    
    synonymous_only_count =
      sum(reconstructed_synonymous),
    
    synonymous_first_count =
      sum(reconstructed_synonymous_first),
    
    synonymous_only_exact_genes =
      sum(synonymous_exact_match),
    
    synonymous_first_exact_genes =
      sum(synonymous_first_exact_match),
    
    n_genes_definitions_differ =
      
      sum(
        
        reconstructed_synonymous !=
          
          reconstructed_synonymous_first
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 8: SYNONYMOUS CONSEQUENCE DEFINITIONS\n")

print(
  synonymous_definition_qc,
  width = Inf
)

cat("\nMixed synonymous consequences:\n")

print(
  synonymous_consequence_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 17. LOFTEE flag and technical annotation inventory
#
# These annotations remain in the primary population.
# This is descriptive QC, not a new exclusion rule.
# ------------------------------------------------------------

primary_plof_qc <- primary_plof %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_primary_plof =
      dplyr::n(),
    
    n_stop_gained =
      sum(has_stop_gained),
    
    n_splice_acceptor =
      sum(has_splice_acceptor),
    
    n_splice_donor =
      sum(has_splice_donor),
    
    n_flagged =
      sum(loftee_flagged),
    
    n_segdup =
      sum(segdup, na.rm = TRUE),
    
    n_lcr =
      sum(lcr, na.rm = TRUE),
    
    n_missing_segdup =
      sum(is.na(segdup)),
    
    n_missing_lcr =
      sum(is.na(lcr)),
    
    n_singletons =
      sum(AC == 1),
    
    cumulative_AC =
      sum(AC),
    
    n_missing_AN =
      sum(is.na(AN)),
    
    n_missing_nhomalt =
      sum(is.na(nhomalt)),
    
    .groups = "drop"
  )

cat("\nCHECK 9: PRIMARY PLOF INVENTORY\n")

print(
  primary_plof_qc,
  width = Inf
)

# ------------------------------------------------------------
# 18. Preserve broader variant population inventory
#
# This population remains available from the original
# candidate cache for later SNV/indel analyses.
#
# Do not describe it as constraint-aligned.
# No coverage eligibility imposed on indels here.
# ------------------------------------------------------------

extended_plof_qc <- v %>%
  
  dplyr::filter(
    
    is_HC,
    
    is_plof_consequence,
    
    sequencing_pass,
    
    positive_AC
  ) %>%
  
  dplyr::mutate(
    
    variant_type = dplyr::case_when(
      
      is_SNV ~ "SNV",
      
      nchar(ref) < nchar(alt) ~ "Insertion",
      
      nchar(ref) > nchar(alt) ~ "Deletion",
      
      TRUE ~ "Other"
    )
  ) %>%
  
  dplyr::group_by(
    
    group,
    
    variant_type
  ) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_rare =
      sum(rare_001),
    
    n_flagged =
      sum(loftee_flagged),
    
    .groups = "drop"
  )

cat("\nCHECK 10: EXTENDED PLOF INVENTORY\n")

print(
  extended_plof_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 19. Coverage provenance
# ------------------------------------------------------------

coverage_provenance <- tibble::tibble(
  
  source = "UCSC gnomAD v4 exome median coverage",
  
  source_url = paste0(
    
    "https://hgdownload.soe.ucsc.edu/",
    
    "gbdb/hg38/gnomAD/coverage/v4-exome/",
    
    "gnomad.coverage.median.bw"
  ),
  
  local_path = COVERAGE_PATH,
  
  md5 = coverage_md5,
  
  file_size_bytes =
    
    as.numeric(
      file.info(COVERAGE_PATH)$size
    ),
  
  reference_genome = "GRCh38",
  
  coverage_metric = "Median exome depth",
  
  minimum_depth = DEPTH_THRESHOLD,
  
  maximum_AF = AF_THRESHOLD,
  
  coordinate_system = "1-based genomic coordinates",
  
  import_method = "Local bigWig; per-gene candidate span",
  
  missing_coverage_policy = "Exclude from primary population",
  
  original_constraint_internal_coverage_verified = FALSE
)

# ------------------------------------------------------------
# 20. Final validation summary
#
# Coverage annotation may complete even if count
# discrepancies remain. Exact full-population
# reconciliation is not imposed as a requirement.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    nrow(gene_reconciliation),
  
  n_original_candidates =
    nrow(v),
  
  n_provisional_SNVs =
    nrow(annotated),
  
  n_gene_specific_loci =
    nrow(locus_coverage),
  
  n_missing_coverage =
    nrow(missing_coverage),
  
  n_provisional_HC_plof =
    sum(annotated$variant_class == "HC pLoF"),
  
  n_primary_HC_plof =
    nrow(primary_plof),
  
  n_primary_synonymous =
    nrow(primary_synonymous),
  
  n_synonymous_first =
    nrow(synonymous_first_population),
  
  n_mixed_synonymous_excluded =
    nrow(mixed_synonymous),
  
  n_plof_exact_genes =
    
    sum(
      gene_reconciliation$plof_exact_match
    ),
  
  n_synonymous_exact_genes =
    
    sum(
      gene_reconciliation$synonymous_exact_match
    ),
  
  n_both_counts_exact =
    
    sum(
      
      gene_reconciliation$plof_exact_match &
        
        gene_reconciliation$synonymous_exact_match
    ),
  
  n_pilot_variants_exactly_recovered =
    sum(pilot_qc$n_recovered),
  
  n_duplicate_primary_keys =
    
    sum(
      
      duplicated(
        
        constraint_aligned[c(
          "requested_gene",
          "variant_id"
        )]
      )
    ),
  
  coverage_threshold =
    DEPTH_THRESHOLD,
  
  AF_threshold =
    AF_THRESHOLD,
  
  coverage_annotation_complete =
    TRUE,
  
  all_coverage_available =
    nrow(missing_coverage) == 0L,
  
  primary_eligibility_applied =
    TRUE,
  
  full_constraint_reconciliation_signed_off =
    FALSE
)

cat("\nCHECK 11: FINAL COVERAGE VALIDATION\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 21. Save permanent QC outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_full_population_coverage_provenance.csv" =
    coverage_provenance,
  
  "06_full_population_coverage_input_qc.csv" =
    input_qc,
  
  "06_full_population_locus_coverage.csv" =
    locus_coverage,
  
  "06_full_population_depth_summary.csv" =
    depth_summary,
  
  "06_full_population_missing_coverage.csv" =
    missing_coverage,
  
  "06_full_population_repeated_locus_qc.csv" =
    repeated_locus_qc,
  
  "06_full_population_pilot_regression.csv" =
    pilot_qc,
  
  "06_full_population_gene_reconciliation.csv" =
    gene_reconciliation,
  
  "06_full_population_group_reconciliation.csv" =
    group_reconciliation,
  
  "06_full_population_discrepant_genes.csv" =
    discrepant_genes,
  
  "06_full_population_synonymous_definition_qc.csv" =
    synonymous_definition_qc,
  
  "06_full_population_mixed_synonymous_qc.csv" =
    synonymous_consequence_qc,
  
  "06_full_population_primary_plof_qc.csv" =
    primary_plof_qc,
  
  "06_full_population_extended_plof_qc.csv" =
    extended_plof_qc,
  
  "06_full_population_coverage_validation.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(
      QC_DIR,
      nm
    )
  )
}

# ------------------------------------------------------------
# 22. Save provisional constraint-aligned cache
#
# Preserve original 305,960-candidate cache.
# Final reconciliation and sign-off occur in 06o.
# ------------------------------------------------------------

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_full_population_coverage.rds"
)

result <- list(
  
  release = "4.1",
  
  dataset = "exomes",
  
  reference = "GRCh38",
  
  annotation_release =
    "GENCODE v39 / Ensembl 105",
  
  original_candidate_cache =
    CANDIDATE_PATH,
  
  original_candidate_cache_md5 =
    candidate_md5,
  
  coverage_provenance =
    coverage_provenance,
  
  AF_threshold =
    AF_THRESHOLD,
  
  depth_threshold =
    DEPTH_THRESHOLD,
  
  targets = targets,
  
  eligibility_definition = list(
    
    sequencing_filter = "PASS",
    
    positive_AC = TRUE,
    
    SNV_only = TRUE,
    
    maximum_AF = AF_THRESHOLD,
    
    minimum_median_depth = DEPTH_THRESHOLD,
    
    plof_class = "LOFTEE HC",
    
    synonymous_definition = "synonymous_variant only",
    
    retain_loftee_flags = TRUE,
    
    retain_segdup = TRUE,
    
    retain_lcr = TRUE
  ),
  
  input_qc =
    input_qc,
  
  locus_coverage =
    locus_coverage,
  
  annotated_candidates =
    annotated,
  
  primary_plof =
    primary_plof,
  
  primary_synonymous =
    primary_synonymous,
  
  synonymous_first_population =
    synonymous_first_population,
  
  constraint_aligned =
    constraint_aligned,
  
  mixed_synonymous =
    mixed_synonymous,
  
  depth_summary =
    depth_summary,
  
  missing_coverage =
    missing_coverage,
  
  pilot_qc =
    pilot_qc,
  
  gene_reconciliation =
    gene_reconciliation,
  
  group_reconciliation =
    group_reconciliation,
  
  discrepant_genes =
    discrepant_genes,
  
  synonymous_definition_qc =
    synonymous_definition_qc,
  
  synonymous_consequence_qc =
    synonymous_consequence_qc,
  
  primary_plof_qc =
    primary_plof_qc,
  
  extended_plof_qc =
    extended_plof_qc,
  
  validation_summary =
    validation_summary
)

# Write to a temporary file in the same directory,
# then rename to avoid leaving an incomplete cache.

temporary_cache <- tempfile(
  
  pattern = "06n_coverage_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  result,
  temporary_cache
)

stopifnot(
  file.exists(temporary_cache)
)

stopifnot(
  
  file.rename(
    temporary_cache,
    output_cache
  )
)

# ------------------------------------------------------------
# 23. Final assertions
# ------------------------------------------------------------

stopifnot(
  
  file.exists(output_cache),
  
  all(
    
    file.exists(
      
      file.path(
        QC_DIR,
        names(outputs)
      )
    )
  ),
  
  identical(
    
    unname(tools::md5sum(CANDIDATE_PATH)),
    
    candidate_md5
  ),
  
  validation_summary$n_genes == 360L,
  
  validation_summary$n_original_candidates ==
    305960L,
  
  validation_summary$n_provisional_HC_plof ==
    5398L,
  
  validation_summary$n_pilot_variants_exactly_recovered ==
    3518L,
  
  validation_summary$n_duplicate_primary_keys ==
    0L,
  
  validation_summary$primary_eligibility_applied
)

cat("\n============================================\n")

cat("FULL-POPULATION COVERAGE ANNOTATION COMPLETE\n")

cat("============================================\n")

cat(
  "\nGenes:", nrow(gene_reconciliation), "\n"
)

cat(
  "Provisional rare HC pLoF SNVs:",
  sum(annotated$variant_class == "HC pLoF"),
  "\n"
)

cat(
  "Coverage-eligible HC pLoF SNVs:",
  nrow(primary_plof),
  "\n"
)

cat(
  "Coverage-eligible synonymous SNVs:",
  nrow(primary_synonymous),
  "\n"
)

cat(
  "Missing coverage records:",
  nrow(missing_coverage),
  "\n"
)

cat(
  "Exact pLoF count matches:",
  sum(gene_reconciliation$plof_exact_match),
  "/ 360\n"
)

cat(
  "Exact synonymous count matches:",
  sum(gene_reconciliation$synonymous_exact_match),
  "/ 360\n"
)

cat(
  "Exact pilot variants recovered:",
  sum(pilot_qc$n_recovered),
  "/ 3518\n"
)

cat(
  "Original candidate cache unchanged: TRUE\n"
)

cat(
  "Output cache:",
  output_cache,
  "\n"
)

cat(
  "\nFinal constraint reconciliation remains for 06o.\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
