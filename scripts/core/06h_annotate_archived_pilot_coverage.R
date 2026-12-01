
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06h: ARCHIVED PILOT MEDIAN COVERAGE ANNOTATION
#
# Annotate archived gnomAD v4.1 candidate SNVs using
# the UCSC-hosted gnomAD v4.0 exome median coverage track.
#
# Evaluate the historical median depth >= 30 threshold.
#
# This is a constraint reconciliation analysis.
# Exact equivalence to the original constraint coverage
# resource has not yet been established.
#
# No network requests.
# No modification of original pilot cache.
# ============================================================

suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(IRanges)
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and settings
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(
  BASE_DIR,
  "cache"
)

QC_DIR <- file.path(
  BASE_DIR,
  "qc"
)

COVERAGE_PATH <- file.path(
  
  BASE_DIR,
  
  "raw",
  
  "gnomad_coverage",
  
  "gnomad.v4.exomes.median_coverage.bw"
)

COVERAGE_URL <- paste0(
  
  "https://hgdownload.soe.ucsc.edu/",
  
  "gbdb/hg38/gnomAD/coverage/v4-exome/",
  
  "gnomad.coverage.median.bw"
)

EXPECTED_FILE_SIZE <- 535339366

DEPTH_THRESHOLD <- 30

PILOT_PATH <- file.path(
  
  CACHE_DIR,
  
  "06_archived_three_gene_pilot.rds"
)

stopifnot(
  
  file.exists(COVERAGE_PATH),
  
  file.exists(PILOT_PATH),
  
  file.info(COVERAGE_PATH)$size ==
    EXPECTED_FILE_SIZE
)

# ------------------------------------------------------------
# 2. Record resource provenance
# ------------------------------------------------------------

coverage_provenance <- tibble::tibble(
  
  resource =
    "gnomAD v4.0 exome median coverage",
  
  reference_genome =
    "GRCh38",
  
  source_url =
    COVERAGE_URL,
  
  local_path =
    COVERAGE_PATH,
  
  file_size_bytes =
    file.info(COVERAGE_PATH)$size,
  
  local_md5 =
    unname(
      tools::md5sum(COVERAGE_PATH)
    ),
  
  observed_remote_etag =
    '"1fe8a166-6498a749f8ca9"',
  
  observed_remote_last_modified =
    "Thu, 29 Jan 2026 17:47:51 GMT",
  
  depth_threshold =
    DEPTH_THRESHOLD,
  
  exact_constraint_resource_verified =
    FALSE,
  
  annotation_date =
    as.character(Sys.Date())
)

cat("\nCHECK 1: COVERAGE RESOURCE PROVENANCE\n")

print(
  coverage_provenance,
  width = Inf
)

# ------------------------------------------------------------
# 3. Load archived pilot
# ------------------------------------------------------------

pilot <- readRDS(
  PILOT_PATH
)

v <- pilot$variants

targets <- pilot$targets

stopifnot(
  
  identical(
    pilot$release,
    "4.1"
  ),
  
  nrow(v) == 5106L,
  
  nrow(targets) == 3L,
  
  !anyDuplicated(
    
    v[
      c(
        "requested_gene",
        "variant_id"
      )
    ]
  ),
  
  setequal(
    
    v$requested_gene,
    
    c(
      "CHD4",
      "KMT2C",
      "HDAC4"
    )
  )
)

# ------------------------------------------------------------
# 4. Define provisional constraint-like SNVs
#
# Preserve the same eligibility definition used in 06g
# and the AN diagnostic analysis.
#
# No arbitrary AN threshold.
# No segmental duplication exclusion.
# No additional LOFTEE flag exclusion.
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
      
      is_plof_consequence & is_HC ~
        "HC pLoF",
      
      is_synonymous ~
        "Synonymous",
      
      TRUE ~
        "Other"
    )
  ) %>%
  
  dplyr::filter(
    
    variant_class != "Other"
  )

expected_counts <- tibble::tribble(
  
  ~requested_gene, ~variant_class, ~expected_n,
  
  "CHD4",  "HC pLoF",       35L,
  
  "CHD4",  "Synonymous",   930L,
  
  "KMT2C", "HC pLoF",       89L,
  
  "KMT2C", "Synonymous",  2087L,
  
  "HDAC4", "HC pLoF",       16L,
  
  "HDAC4", "Synonymous",   711L
)

input_qc <- eligible %>%
  
  dplyr::count(
    
    requested_gene,
    
    variant_class,
    
    name = "observed_n"
  ) %>%
  
  dplyr::full_join(
    
    expected_counts,
    
    by = c(
      
      "requested_gene",
      
      "variant_class"
    )
  ) %>%
  
  dplyr::mutate(
    
    matches_expected =
      
      !is.na(observed_n) &
      
      !is.na(expected_n) &
      
      observed_n == expected_n
  )

cat("\nCHECK 2: INPUT POPULATION\n")

print(
  input_qc,
  n = Inf,
  width = Inf
)

stopifnot(
  
  nrow(eligible) == 3868L,
  
  nrow(input_qc) == 6L,
  
  all(input_qc$matches_expected),
  
  all(!is.na(eligible$pos)),
  
  all(eligible$pos > 0),
  
  all(eligible$pos == floor(eligible$pos)),
  
  all(nchar(eligible$ref) == 1L),
  
  all(nchar(eligible$alt) == 1L)
)

# ------------------------------------------------------------
# 5. Construct unique genomic loci
#
# Multiple alternate alleles at the same genomic
# position share the same per-base depth.
#
# Ranges use 1-based closed genomic coordinates.
# rtracklayer handles the bigWig coordinate conversion.
# ------------------------------------------------------------

loci <- eligible %>%
  
  dplyr::distinct(
    
    chrom,
    
    pos
  ) %>%
  
  dplyr::arrange(
    
    chrom,
    
    pos
  ) %>%
  
  dplyr::mutate(
    
    locus_id = paste(
      
      chrom,
      
      pos,
      
      sep = ":"
    )
  )

stopifnot(
  
  !anyDuplicated(loci$locus_id)
)

cat("\nCHECK 3: UNIQUE GENOMIC LOCI\n")

cat(
  
  "Eligible SNVs:",
  
  nrow(eligible),
  
  "\n"
)

cat(
  
  "Unique positions:",
  
  nrow(loci),
  
  "\n"
)

# ------------------------------------------------------------
# 6. Open local bigWig resource
# ------------------------------------------------------------

bw <- rtracklayer::BigWigFile(
  COVERAGE_PATH
)

bw_seqinfo <- GenomeInfoDb::seqinfo(
  bw
)

available_chromosomes <-
  GenomeInfoDb::seqnames(
    bw_seqinfo
  )

stopifnot(
  
  all(
    
    unique(loci$chrom) %in%
      
      available_chromosomes
  )
)

# Validate chromosome boundaries.

chromosome_lengths <-
  GenomeInfoDb::seqlengths(
    bw_seqinfo
  )

locus_chromosome_lengths <-
  unname(
    
    chromosome_lengths[
      loci$chrom
    ]
  )

stopifnot(
  
  all(
    
    !is.na(locus_chromosome_lengths)
  ),
  
  all(
    
    loci$pos <= locus_chromosome_lengths
  )
)

# ------------------------------------------------------------
# 7. Retrieve coverage by chromosome
#
# Import one bounded interval for each pilot chromosome.
# Assign depth only to the exact queried genomic locus.
#
# Missing positions remain NA.
# Multiple overlapping bigWig intervals are rejected.
# ------------------------------------------------------------

coverage_parts <- vector(
  
  "list",
  
  length(unique(loci$chrom))
)

chromosomes <- unique(
  loci$chrom
)

for (i in seq_along(chromosomes)) {
  
  chr <- chromosomes[i]
  
  q <- loci %>%
    
    dplyr::filter(
      
      chrom == chr
    )
  
  query_ranges <- GenomicRanges::GRanges(
    
    seqnames = q$chrom,
    
    ranges = IRanges::IRanges(
      
      start = q$pos,
      
      width = 1L
    )
  )
  
  import_region <- GenomicRanges::GRanges(
    
    seqnames = chr,
    
    ranges = IRanges::IRanges(
      
      start = min(q$pos),
      
      end = max(q$pos)
    )
  )
  
  cat(
    
    "\n[COVERAGE] ",
    
    chr,
    
    " | ",
    
    min(q$pos),
    
    "-",
    
    max(q$pos),
    
    " | ",
    
    nrow(q),
    
    " unique loci\n",
    
    sep = ""
  )
  
  coverage_gr <- rtracklayer::import(
    
    bw,
    
    which = import_region
  )
  
  hits <- GenomicRanges::findOverlaps(
    
    query_ranges,
    
    coverage_gr,
    
    ignore.strand = TRUE
  )
  
  q_hits <- S4Vectors::queryHits(
    hits
  )
  
  s_hits <- S4Vectors::subjectHits(
    hits
  )
  
  # Every queried base must have at most one
  # matching bigWig interval.
  
  stopifnot(
    
    !anyDuplicated(q_hits)
  )
  
  depths <- rep(
    
    NA_real_,
    
    nrow(q)
  )
  
  depths[q_hits] <-
    
    coverage_gr$score[
      s_hits
    ]
  
  stopifnot(
    
    all(
      
      is.na(depths) |
        
        (
          is.finite(depths) &
            
            depths >= 0
        )
    )
  )
  
  coverage_parts[[i]] <- q %>%
    
    dplyr::mutate(
      
      median_depth = depths,
      
      coverage_available =
        !is.na(median_depth)
    )
  
  cat(
    
    "  Coverage available:",
    
    sum(!is.na(depths)),
    
    "\n"
  )
  
  cat(
    
    "  Coverage missing:",
    
    sum(is.na(depths)),
    
    "\n"
  )
  
  rm(
    
    coverage_gr,
    
    hits,
    
    query_ranges
  )
}

locus_coverage <- dplyr::bind_rows(
  
  coverage_parts
)

stopifnot(
  
  nrow(locus_coverage) ==
    nrow(loci),
  
  !anyDuplicated(
    locus_coverage$locus_id
  )
)

# ------------------------------------------------------------
# 8. Join median depth to eligible SNVs
# ------------------------------------------------------------

annotated <- eligible %>%
  
  dplyr::left_join(
    
    locus_coverage %>%
      
      dplyr::select(
        
        chrom,
        
        pos,
        
        median_depth,
        
        coverage_available
      ),
    
    by = c(
      
      "chrom",
      
      "pos"
    )
  ) %>%
  
  dplyr::mutate(
    
    depth_pass = dplyr::case_when(
      
      is.na(median_depth) ~
        NA,
      
      median_depth >= DEPTH_THRESHOLD ~
        TRUE,
      
      TRUE ~
        FALSE
    ),
    
    coverage_status = dplyr::case_when(
      
      is.na(median_depth) ~
        "Missing coverage",
      
      depth_pass ~
        "Median depth >= 30",
      
      TRUE ~
        "Median depth < 30"
    )
  )

stopifnot(
  
  nrow(annotated) ==
    nrow(eligible),
  
  identical(
    
    eligible$variant_id,
    
    annotated$variant_id
  ),
  
  all(!is.na(annotated$coverage_available))
)

# ------------------------------------------------------------
# 9. Regression test against the known CHD4 locus
# ------------------------------------------------------------

known_locus <- annotated %>%
  
  dplyr::filter(
    
    requested_gene == "CHD4",
    
    variant_id == "12:6570684:G:A"
  )

stopifnot(
  
  nrow(known_locus) == 1L,
  
  known_locus$median_depth == 31,
  
  known_locus$depth_pass
)

cat("\nCHECK 4: KNOWN LOCUS REGRESSION TEST\n")

print(
  
  known_locus %>%
    
    dplyr::select(
      
      requested_gene,
      
      variant_id,
      
      HGVSc,
      
      HGVSp,
      
      LoF,
      
      median_depth,
      
      depth_pass
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Coverage completeness and distributions
# ------------------------------------------------------------

cat("\nCHECK 5: MEDIAN DEPTH DISTRIBUTIONS\n")

depth_summary <- annotated %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    variant_class
  ) %>%
  
  dplyr::summarise(
    
    n_variants =
      dplyr::n(),
    
    n_missing_depth =
      sum(is.na(median_depth)),
    
    n_depth_available =
      sum(!is.na(median_depth)),
    
    min_depth = if (
      
      all(is.na(median_depth))
      
    ) NA_real_ else
      
      min(median_depth, na.rm = TRUE),
    
    Q1_depth = quantile(
      
      median_depth,
      
      0.25,
      
      na.rm = TRUE,
      
      names = FALSE
    ),
    
    median_depth_value = median(
      
      median_depth,
      
      na.rm = TRUE
    ),
    
    Q3_depth = quantile(
      
      median_depth,
      
      0.75,
      
      na.rm = TRUE,
      
      names = FALSE
    ),
    
    max_depth = if (
      
      all(is.na(median_depth))
      
    ) NA_real_ else
      
      max(median_depth, na.rm = TRUE),
    
    n_depth_below_30 =
      
      sum(
        
        median_depth < DEPTH_THRESHOLD,
        
        na.rm = TRUE
      ),
    
    n_depth_at_least_30 =
      
      sum(
        
        median_depth >= DEPTH_THRESHOLD,
        
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

stopifnot(
  
  all(
    
    depth_summary$n_variants ==
      
      depth_summary$n_missing_depth +
      
      depth_summary$n_depth_below_30 +
      
      depth_summary$n_depth_at_least_30
  )
)

print(
  
  depth_summary,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Frozen constraint count reconciliation
# ------------------------------------------------------------

frozen_counts <- dplyr::bind_rows(
  
  targets %>%
    
    dplyr::transmute(
      
      requested_gene = gene,
      
      variant_class = "HC pLoF",
      
      frozen_count = plof_obs
    ),
  
  targets %>%
    
    dplyr::transmute(
      
      requested_gene = gene,
      
      variant_class = "Synonymous",
      
      frozen_count = syn_obs
    )
)

reconciliation <- depth_summary %>%
  
  dplyr::select(
    
    requested_gene,
    
    variant_class,
    
    n_before_depth = n_variants,
    
    n_missing_depth,
    
    n_below_30 = n_depth_below_30,
    
    n_after_depth = n_depth_at_least_30
  ) %>%
  
  dplyr::left_join(
    
    frozen_counts,
    
    by = c(
      
      "requested_gene",
      
      "variant_class"
    )
  ) %>%
  
  dplyr::mutate(
    
    difference_before =
      
      n_before_depth -
      
      frozen_count,
    
    difference_after =
      
      n_after_depth -
      
      frozen_count,
    
    maximum_possible_after =
      
      n_after_depth +
      
      n_missing_depth,
    
    exact_count_match =
      
      n_missing_depth == 0 &
      
      difference_after == 0
  )

stopifnot(
  
  nrow(reconciliation) == 6L,
  
  all(!is.na(reconciliation$frozen_count))
)

cat("\nCHECK 6: FROZEN CONSTRAINT RECONCILIATION\n")

print(
  
  reconciliation,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 12. Separate LOFTEE flag sensitivity
#
# This is NOT the primary eligibility definition.
#
# Keep flagged HC variants in the main depth analysis.
# Quantify their potential effect separately.
# ------------------------------------------------------------

flag_sensitivity <- annotated %>%
  
  dplyr::filter(
    
    variant_class == "HC pLoF"
  ) %>%
  
  dplyr::group_by(
    
    requested_gene
  ) %>%
  
  dplyr::summarise(
    
    n_before_depth =
      dplyr::n(),
    
    n_flagged_before_depth =
      sum(loftee_flagged),
    
    n_depth_pass =
      
      sum(
        
        depth_pass,
        
        na.rm = TRUE
      ),
    
    n_flagged_depth_pass =
      
      sum(
        
        depth_pass &
          
          loftee_flagged,
        
        na.rm = TRUE
      ),
    
    n_flagfree_depth_pass =
      
      sum(
        
        depth_pass &
          
          !loftee_flagged,
        
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::left_join(
    
    targets %>%
      
      dplyr::select(
        
        requested_gene = gene,
        
        frozen_count = plof_obs
      ),
    
    by = "requested_gene"
  ) %>%
  
  dplyr::mutate(
    
    difference_depth_only =
      
      n_depth_pass -
      
      frozen_count,
    
    difference_depth_flagfree =
      
      n_flagfree_depth_pass -
      
      frozen_count
  )

cat("\nCHECK 7: LOFTEE FLAG SENSITIVITY\n")

print(
  
  flag_sensitivity,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Inspect KMT2C variants below the depth threshold
# ------------------------------------------------------------

kmt2c_excluded <- annotated %>%
  
  dplyr::filter(
    
    requested_gene == "KMT2C",
    
    variant_class == "HC pLoF",
    
    !is.na(depth_pass),
    
    !depth_pass
  ) %>%
  
  dplyr::select(
    
    variant_id,
    
    Consequence,
    
    EXON,
    
    INTRON,
    
    HGVSc,
    
    HGVSp,
    
    Protein_position,
    
    AC,
    
    AN,
    
    AF,
    
    median_depth,
    
    LoF_flags,
    
    segdup,
    
    lcr
  ) %>%
  
  dplyr::arrange(
    
    median_depth,
    
    variant_id
  )

cat("\nCHECK 8: KMT2C HC PLOF SNVS BELOW 30X\n")

print(
  
  kmt2c_excluded,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 14. Missing coverage records
#
# Missing depth is not silently treated as zero.
# ------------------------------------------------------------

missing_coverage <- annotated %>%
  
  dplyr::filter(
    
    is.na(median_depth)
  ) %>%
  
  dplyr::select(
    
    requested_gene,
    
    variant_class,
    
    variant_id,
    
    chrom,
    
    pos,
    
    Consequence,
    
    HGVSc,
    
    AC,
    
    AN,
    
    AF
  )

cat("\nCHECK 9: MISSING COVERAGE RECORDS\n")

print(
  
  missing_coverage,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 15. Preserve permanent outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_archived_pilot_coverage_provenance.csv" =
    coverage_provenance,
  
  "06_archived_pilot_coverage_input_qc.csv" =
    input_qc,
  
  "06_archived_pilot_locus_coverage.csv" =
    locus_coverage,
  
  "06_archived_pilot_variant_coverage.csv" =
    annotated,
  
  "06_archived_pilot_depth_summary.csv" =
    depth_summary,
  
  "06_archived_pilot_depth_reconciliation.csv" =
    reconciliation,
  
  "06_archived_pilot_depth_flag_sensitivity.csv" =
    flag_sensitivity,
  
  "06_archived_pilot_KMT2C_low_depth.csv" =
    kmt2c_excluded,
  
  "06_archived_pilot_missing_coverage.csv" =
    missing_coverage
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

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_pilot_coverage.rds"
)

saveRDS(
  
  list(
    
    coverage_provenance =
      coverage_provenance,
    
    input_qc =
      input_qc,
    
    depth_threshold =
      DEPTH_THRESHOLD,
    
    locus_coverage =
      locus_coverage,
    
    variants =
      annotated,
    
    depth_summary =
      depth_summary,
    
    reconciliation =
      reconciliation,
    
    flag_sensitivity =
      flag_sensitivity,
    
    kmt2c_excluded =
      kmt2c_excluded,
    
    missing_coverage =
      missing_coverage
  ),
  
  output_cache
)

stopifnot(
  
  all(
    
    file.exists(
      
      file.path(
        
        QC_DIR,
        
        names(outputs)
      )
    )
  ),
  
  file.exists(output_cache)
)

cat("\n============================================\n")

cat("ARCHIVED PILOT COVERAGE ANNOTATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nAnnotated SNVs:",
  
  nrow(annotated),
  
  "\n"
)

cat(
  
  "Unique genomic loci:",
  
  nrow(locus_coverage),
  
  "\n"
)

cat(
  
  "SNVs with missing coverage:",
  
  nrow(missing_coverage),
  
  "\n"
)

cat(
  
  "Output cache:",
  
  output_cache,
  
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
