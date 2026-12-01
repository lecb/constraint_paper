
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08d.3: NON-REDUNDANT PROTEIN DOMAIN ARCHITECTURE
#
# Coordinates:
#   Archived Ensembl release 105
#
# Classification:
#   InterPro release 86.0
#
# Protein sequences:
#   Verified GENCODE v39 / Ensembl 105 translations
#
# Representations:
#   1. Original domain-type annotation intervals
#   2. Exact duplicate intervals removed
#   3. Overlapping same-accession intervals consolidated
#   4. Union of all domain-covered residues
#
# Preserve all 360 representative proteins.
# No variant-domain association testing.
# No modification of upstream analytical caches.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

CLASSIFICATION_PATH <- file.path(
  CACHE_DIR,
  "08_classified_interpro_entries.rds"
)

SEQUENCE_PATH <- file.path(
  CACHE_DIR,
  "08_verified_protein_sequences.rds"
)

POSITION_PATH <- file.path(
  CACHE_DIR,
  "07_primary_truncation_positions.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

input_paths <- c(
  CLASSIFICATION_PATH,
  SEQUENCE_PATH,
  POSITION_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative inputs
# ------------------------------------------------------------

classification <- readRDS(
  CLASSIFICATION_PATH
)

sequences <- readRDS(
  SEQUENCE_PATH
)

positions <- readRDS(
  POSITION_PATH
)

stopifnot(
  isTRUE(
    classification$validation_summary$
      interpro_classification_complete
  ),
  
  identical(
    classification$classification_release,
    "86.0"
  ),
  
  isTRUE(
    sequences$validation_summary$
      protein_sequence_verification_complete
  )
)

proteins <- classification$protein_reference

original_domains <- classification$primary_domain_intervals

primary_variants <- positions$validated_variants

stopifnot(
  nrow(proteins) == 360L,
  nrow(original_domains) == 3498L,
  nrow(primary_variants) == 2912L,
  
  !anyDuplicated(proteins$gene),
  
  !anyDuplicated(
    proteins$versioned_protein_id
  ),
  
  dplyr::n_distinct(
    original_domains$feature_id
  ) == 578L,
  
  dplyr::n_distinct(
    original_domains$gene
  ) == 330L,
  
  all(
    original_domains$entry_type == "domain"
  ),
  
  all(
    original_domains$coordinates_in_bounds
  ),
  
  all(
    original_domains$transcript_matches
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Reconcile verified protein sequences
# ------------------------------------------------------------

protein_reference <- proteins %>%
  
  dplyr::select(
    gene,
    group,
    transcript,
    archived_transcript_id,
    protein_id,
    versioned_protein_id,
    protein_length_aa,
    primary_position_evaluable
  ) %>%
  
  dplyr::left_join(
    
    sequences$protein_sequences %>%
      
      dplyr::select(
        gene,
        transcript,
        versioned_protein_id,
        gencode_sequence,
        sequence_verified
      ),
    
    by = c(
      "gene",
      "transcript",
      "versioned_protein_id"
    )
  ) %>%
  
  dplyr::arrange(gene)

stopifnot(
  nrow(protein_reference) == 360L,
  
  !anyNA(
    protein_reference$gencode_sequence
  ),
  
  all(
    protein_reference$sequence_verified
  ),
  
  all(
    nchar(protein_reference$gencode_sequence) ==
      protein_reference$protein_length_aa
  ),
  
  all(
    protein_reference$protein_length_aa > 0
  ),
  
  all(
    protein_reference$protein_length_aa ==
      floor(protein_reference$protein_length_aa)
  )
)

# ------------------------------------------------------------
# 4. Standardise primary domain intervals
#
# All coordinates are 1-based inclusive amino acid
# coordinates.
#
# Preserve original annotation row identifiers.
# ------------------------------------------------------------

domain_intervals <- original_domains %>%
  
  dplyr::transmute(
    original_interval_row,
    gene,
    group,
    transcript,
    versioned_protein_id,
    feature_id,
    entry_name,
    domain_start = as.integer(feature_start),
    domain_end = as.integer(feature_end),
    protein_length_aa
  ) %>%
  
  dplyr::arrange(
    gene,
    feature_id,
    domain_start,
    domain_end
  )

stopifnot(
  nrow(domain_intervals) == 3498L,
  
  !anyDuplicated(
    domain_intervals$original_interval_row
  ),
  
  !anyNA(domain_intervals$domain_start),
  !anyNA(domain_intervals$domain_end),
  
  all(domain_intervals$domain_start >= 1L),
  
  all(
    domain_intervals$domain_end >=
      domain_intervals$domain_start
  ),
  
  all(
    domain_intervals$domain_end <=
      domain_intervals$protein_length_aa
  )
)

interval_identity_qc <- domain_intervals %>%
  
  dplyr::left_join(
    
    protein_reference %>%
      
      dplyr::transmute(
        gene,
        expected_group = group,
        expected_transcript = transcript,
        expected_protein = versioned_protein_id,
        expected_length = protein_length_aa
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    identity_matches =
      
      group == expected_group &
      
      transcript == expected_transcript &
      
      versioned_protein_id == expected_protein &
      
      protein_length_aa == expected_length
  )

stopifnot(
  nrow(interval_identity_qc) == 3498L,
  
  all(interval_identity_qc$identity_matches)
)

# ------------------------------------------------------------
# 5. Remove exact coordinate duplicates
#
# Identical accession, protein, start and end define
# an exact duplicate for this purpose.
#
# Record original interval counts.
# ------------------------------------------------------------

unique_intervals <- domain_intervals %>%
  
  dplyr::group_by(
    gene,
    group,
    transcript,
    versioned_protein_id,
    feature_id,
    entry_name,
    domain_start,
    domain_end,
    protein_length_aa
  ) %>%
  
  dplyr::summarise(
    
    n_original_intervals = dplyr::n(),
    
    original_interval_rows = paste(
      sort(original_interval_row),
      collapse = ";"
    ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::arrange(
    gene,
    feature_id,
    domain_start,
    domain_end
  )

stopifnot(
  
  sum(
    unique_intervals$n_original_intervals
  ) == 3498L,
  
  !anyDuplicated(
    
    unique_intervals[
      c(
        "versioned_protein_id",
        "feature_id",
        "domain_start",
        "domain_end"
      )
    ]
  )
)

duplicate_qc <- tibble::tibble(
  
  n_original_intervals =
    nrow(domain_intervals),
  
  n_unique_intervals =
    nrow(unique_intervals),
  
  n_exact_duplicate_rows_removed =
    nrow(domain_intervals) -
    nrow(unique_intervals)
)

cat("\nCHECK 2: EXACT INTERVAL DUPLICATES\n")

print(
  duplicate_qc,
  width = Inf
)

# ------------------------------------------------------------
# 6. Interval consolidation helper
#
# merge_adjacent = FALSE:
#   Merge intervals that share at least one residue.
#   Adjacent non-overlapping intervals remain distinct.
#
# merge_adjacent = TRUE:
#   Merge overlapping and immediately adjacent
#   intervals to create continuous covered regions.
#
# Handles nested and transitively overlapping intervals.
# ------------------------------------------------------------

reduce_intervals <- function(
    starts,
    ends,
    merge_adjacent = FALSE
) {
  
  if (length(starts) == 0L) {
    
    return(
      tibble::tibble(
        interval_start = integer(),
        interval_end = integer(),
        n_input_intervals = integer()
      )
    )
  }
  
  stopifnot(
    length(starts) == length(ends),
    !anyNA(starts),
    !anyNA(ends),
    all(starts >= 1L),
    all(ends >= starts)
  )
  
  ordering <- order(
    starts,
    ends
  )
  
  starts <- as.integer(
    starts[ordering]
  )
  
  ends <- as.integer(
    ends[ordering]
  )
  
  allowance <- if (merge_adjacent) 1L else 0L
  
  out_start <- integer()
  out_end <- integer()
  out_count <- integer()
  
  current_start <- starts[1L]
  current_end <- ends[1L]
  current_count <- 1L
  
  if (length(starts) > 1L) {
    
    for (i in seq.int(2L, length(starts))) {
      
      if (
        starts[i] <= current_end + allowance
      ) {
        
        current_end <- max(
          current_end,
          ends[i]
        )
        
        current_count <- current_count + 1L
        
      } else {
        
        out_start <- c(
          out_start,
          current_start
        )
        
        out_end <- c(
          out_end,
          current_end
        )
        
        out_count <- c(
          out_count,
          current_count
        )
        
        current_start <- starts[i]
        current_end <- ends[i]
        current_count <- 1L
      }
    }
  }
  
  tibble::tibble(
    
    interval_start = c(
      out_start,
      current_start
    ),
    
    interval_end = c(
      out_end,
      current_end
    ),
    
    n_input_intervals = c(
      out_count,
      current_count
    )
  )
}

# ------------------------------------------------------------
# 7. Test interval consolidation independently
# ------------------------------------------------------------

# Nested intervals must not shorten the enclosing interval.

test_nested <- reduce_intervals(
  c(10L, 20L, 30L),
  c(100L, 25L, 40L)
)

stopifnot(
  nrow(test_nested) == 1L,
  test_nested$interval_start == 10L,
  test_nested$interval_end == 100L,
  test_nested$n_input_intervals == 3L
)

# Transitively overlapping intervals must consolidate.

test_transitive <- reduce_intervals(
  c(10L, 20L, 30L),
  c(20L, 30L, 40L)
)

stopifnot(
  nrow(test_transitive) == 1L,
  test_transitive$interval_start == 10L,
  test_transitive$interval_end == 40L
)

# Adjacent intervals remain separate for the
# same-accession consolidation.

test_adjacent_separate <- reduce_intervals(
  c(10L, 21L),
  c(20L, 30L),
  merge_adjacent = FALSE
)

stopifnot(
  nrow(test_adjacent_separate) == 2L
)

# Adjacent intervals merge for continuous union coverage.

test_adjacent_union <- reduce_intervals(
  c(10L, 21L),
  c(20L, 30L),
  merge_adjacent = TRUE
)

stopifnot(
  nrow(test_adjacent_union) == 1L,
  test_adjacent_union$interval_start == 10L,
  test_adjacent_union$interval_end == 30L
)

# Separated repeated occurrences remain separate.

test_repeats <- reduce_intervals(
  c(10L, 100L),
  c(30L, 120L)
)

stopifnot(
  nrow(test_repeats) == 2L
)

# Empty interval collection.

test_empty <- reduce_intervals(
  integer(),
  integer()
)

stopifnot(
  nrow(test_empty) == 0L
)

# Single-residue interval.

test_single <- reduce_intervals(
  10L,
  10L
)

stopifnot(
  nrow(test_single) == 1L,
  test_single$interval_start == 10L,
  test_single$interval_end == 10L
)

cat("\nCHECK 3: INTERVAL REDUCTION UNIT TESTS\n")

cat("Nested intervals: PASS\n")
cat("Transitive overlap: PASS\n")
cat("Adjacent intervals kept separate: PASS\n")
cat("Adjacent union coverage: PASS\n")
cat("Separated repeated occurrences: PASS\n")
cat("Empty intervals: PASS\n")
cat("Single-residue intervals: PASS\n")

# ------------------------------------------------------------
# 8. Consolidate overlapping same-accession intervals
#
# Group by exact representative protein and accession.
#
# Different accessions are never consolidated at
# this stage, even if they overlap.
# ------------------------------------------------------------

consolidated_domains <- unique_intervals %>%
  
  dplyr::group_by(
    gene,
    group,
    transcript,
    versioned_protein_id,
    feature_id,
    entry_name,
    protein_length_aa
  ) %>%
  
  dplyr::group_modify(
    
    ~ reduce_intervals(
      
      starts = .x$domain_start,
      
      ends = .x$domain_end,
      
      merge_adjacent = FALSE
    )
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::rename(
    domain_start = interval_start,
    domain_end = interval_end,
    n_unique_input_intervals = n_input_intervals
  ) %>%
  
  dplyr::arrange(
    gene,
    feature_id,
    domain_start,
    domain_end
  ) %>%
  
  dplyr::mutate(
    
    consolidated_interval_id =
      sprintf(
        "DOMAIN_%05d",
        dplyr::row_number()
      ),
    
    interval_length =
      domain_end - domain_start + 1L
  )

stopifnot(
  
  sum(
    consolidated_domains$n_unique_input_intervals
  ) == nrow(unique_intervals),
  
  nrow(consolidated_domains) <=
    nrow(unique_intervals),
  
  all(
    consolidated_domains$domain_start >= 1L
  ),
  
  all(
    consolidated_domains$domain_end <=
      consolidated_domains$protein_length_aa
  ),
  
  all(
    consolidated_domains$interval_length >= 1L
  )
)

# Verify that no overlapping same-accession intervals
# remain after consolidation.

residual_overlap <- consolidated_domains %>%
  
  dplyr::group_by(
    gene,
    versioned_protein_id,
    feature_id
  ) %>%
  
  dplyr::arrange(
    domain_start,
    domain_end,
    .by_group = TRUE
  ) %>%
  
  dplyr::mutate(
    
    previous_end =
      dplyr::lag(domain_end),
    
    residual_overlap =
      
      !is.na(previous_end) &
      
      domain_start <= previous_end
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::filter(
    residual_overlap
  )

stopifnot(
  nrow(residual_overlap) == 0L
)

# ------------------------------------------------------------
# 9. Map every original interval to a consolidated
#    same-accession interval
#
# Each original annotation must be contained within
# exactly one consolidated interval of the same accession.
# ------------------------------------------------------------

interval_mapping <- domain_intervals %>%
  
  dplyr::select(
    original_interval_row,
    gene,
    versioned_protein_id,
    feature_id,
    domain_start,
    domain_end
  ) %>%
  
  dplyr::inner_join(
    
    consolidated_domains %>%
      
      dplyr::transmute(
        
        gene,
        
        versioned_protein_id,
        
        feature_id,
        
        consolidated_interval_id,
        
        consolidated_start =
          domain_start,
        
        consolidated_end =
          domain_end
      ),
    
    by = c(
      "gene",
      "versioned_protein_id",
      "feature_id"
    ),
    
    relationship = "many-to-many"
  ) %>%
  
  dplyr::filter(
    
    domain_start >= consolidated_start,
    
    domain_end <= consolidated_end
  )

stopifnot(
  
  nrow(interval_mapping) == 3498L,
  
  !anyDuplicated(
    interval_mapping$original_interval_row
  ),
  
  setequal(
    interval_mapping$original_interval_row,
    domain_intervals$original_interval_row
  )
)

consolidated_original_counts <- interval_mapping %>%
  
  dplyr::count(
    
    consolidated_interval_id,
    
    name = "n_original_intervals"
  )

consolidated_domains <- consolidated_domains %>%
  
  dplyr::left_join(
    
    consolidated_original_counts,
    
    by = "consolidated_interval_id"
  )

stopifnot(
  
  !anyNA(
    consolidated_domains$n_original_intervals
  ),
  
  sum(
    consolidated_domains$n_original_intervals
  ) == 3498L
)

consolidation_qc <- tibble::tibble(
  
  n_original_intervals =
    nrow(domain_intervals),
  
  n_exact_unique_intervals =
    nrow(unique_intervals),
  
  n_consolidated_intervals =
    nrow(consolidated_domains),
  
  n_intervals_reduced_by_consolidation =
    
    nrow(unique_intervals) -
    nrow(consolidated_domains),
  
  n_consolidated_intervals_with_multiple_inputs =
    
    sum(
      
      consolidated_domains$
        n_unique_input_intervals > 1L
    ),
  
  n_original_intervals_mapped =
    nrow(interval_mapping),
  
  n_residual_same_accession_overlaps =
    nrow(residual_overlap)
)

cat("\nCHECK 4: SAME-ACCESSION CONSOLIDATION\n")

print(
  consolidation_qc,
  width = Inf
)

# ------------------------------------------------------------
# 10. Construct union-covered regions
#
# Merge across all eligible domain accessions.
#
# These intervals represent continuously covered
# residues, not individual biological domains.
# ------------------------------------------------------------

union_domains <- consolidated_domains %>%
  
  dplyr::group_by(
    gene,
    group,
    transcript,
    versioned_protein_id,
    protein_length_aa
  ) %>%
  
  dplyr::group_modify(
    
    ~ reduce_intervals(
      
      starts = .x$domain_start,
      
      ends = .x$domain_end,
      
      merge_adjacent = TRUE
    )
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::rename(
    region_start = interval_start,
    region_end = interval_end,
    n_consolidated_input_intervals =
      n_input_intervals
  ) %>%
  
  dplyr::mutate(
    
    region_length =
      region_end - region_start + 1L
  ) %>%
  
  dplyr::arrange(
    gene,
    region_start
  )

stopifnot(
  
  sum(
    union_domains$n_consolidated_input_intervals
  ) == nrow(consolidated_domains),
  
  all(union_domains$region_start >= 1L),
  
  all(
    union_domains$region_end <=
      union_domains$protein_length_aa
  ),
  
  all(
    union_domains$region_length >= 1L
  )
)

residual_union_overlap <- union_domains %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::arrange(
    region_start,
    .by_group = TRUE
  ) %>%
  
  dplyr::mutate(
    
    previous_end =
      dplyr::lag(region_end),
    
    overlap_or_adjacency =
      
      !is.na(previous_end) &
      
      region_start <= previous_end + 1L
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::filter(
    overlap_or_adjacency
  )

stopifnot(
  nrow(residual_union_overlap) == 0L
)

# ------------------------------------------------------------
# 11. Independent residue-level coverage calculation
#
# Coverage is calculated independently from:
#   Original intervals
#   Consolidated intervals
#   Union intervals
#
# All three representations must cover exactly the
# same residues, not merely the same total length.
# ------------------------------------------------------------

make_coverage_mask <- function(
    protein_length,
    starts,
    ends
) {
  
  mask <- rep(
    FALSE,
    as.integer(protein_length)
  )
  
  stopifnot(
    length(starts) == length(ends)
  )
  
  if (length(starts) > 0L) {
    
    stopifnot(
      all(starts >= 1L),
      
      all(ends >= starts),
      
      all(ends <= protein_length)
    )
    
    for (i in seq_along(starts)) {
      
      mask[
        seq.int(
          starts[i],
          ends[i]
        )
      ] <- TRUE
    }
  }
  
  mask
}

make_depth_vector <- function(
    protein_length,
    starts,
    ends
) {
  
  depth <- integer(
    as.integer(protein_length)
  )
  
  if (length(starts) > 0L) {
    
    for (i in seq_along(starts)) {
      
      idx <- seq.int(
        starts[i],
        ends[i]
      )
      
      depth[idx] <- depth[idx] + 1L
    }
  }
  
  depth
}

original_by_gene <- split(
  domain_intervals,
  domain_intervals$gene
)

unique_by_gene <- split(
  unique_intervals,
  unique_intervals$gene
)

consolidated_by_gene <- split(
  consolidated_domains,
  consolidated_domains$gene
)

union_by_gene <- split(
  union_domains,
  union_domains$gene
)

# ------------------------------------------------------------
# 12. Construct residue-level architecture for one protein
#
# Distance convention:
#   Residue at a domain start or end has distance zero.
#
# For proteins without eligible domain annotations:
#   Coverage = 0 under the annotation definition.
#   Boundary distances = NA.
#   After-last-domain status = NA.
#
# Zero annotation coverage is not evidence of
# biological absence of protein domains.
# ------------------------------------------------------------

distance_to_boundaries <- function(
    protein_length,
    boundaries
) {
  
  if (length(boundaries) == 0L) {
    
    return(
      rep(
        NA_integer_,
        as.integer(protein_length)
      )
    )
  }
  
  boundaries <- sort(
    unique(as.integer(boundaries))
  )
  
  stopifnot(
    all(boundaries >= 1L),
    all(boundaries <= protein_length)
  )
  
  residue_positions <- seq_len(
    as.integer(protein_length)
  )
  
  distances <- rep(
    Inf,
    length(residue_positions)
  )
  
  for (b in boundaries) {
    
    distances <- pmin(
      
      distances,
      
      abs(
        residue_positions - b
      )
    )
  }
  
  as.integer(distances)
}

get_boundaries <- function(
    starts,
    ends
) {
  
  sort(
    
    unique(
      
      as.integer(
        c(starts, ends)
      )
    )
  )
}

construct_one_protein <- function(i) {
  
  p <- protein_reference[i, ]
  
  gene_name <- p$gene[[1]]
  
  L <- as.integer(
    p$protein_length_aa[[1]]
  )
  
  original <- original_by_gene[[gene_name]]
  
  unique_d <- unique_by_gene[[gene_name]]
  
  consolidated <- consolidated_by_gene[[gene_name]]
  
  union_d <- union_by_gene[[gene_name]]
  
  original_mask <- make_coverage_mask(
    
    L,
    
    original$domain_start,
    
    original$domain_end
  )
  
  unique_mask <- make_coverage_mask(
    
    L,
    
    unique_d$domain_start,
    
    unique_d$domain_end
  )
  
  consolidated_mask <- make_coverage_mask(
    
    L,
    
    consolidated$domain_start,
    
    consolidated$domain_end
  )
  
  union_mask <- make_coverage_mask(
    
    L,
    
    union_d$region_start,
    
    union_d$region_end
  )
  
  coverage_identical <- identical(
    original_mask,
    unique_mask
  ) && identical(
    original_mask,
    consolidated_mask
  ) && identical(
    original_mask,
    union_mask
  )
  
  stopifnot(coverage_identical)
  
  original_depth <- make_depth_vector(
    
    L,
    
    original$domain_start,
    
    original$domain_end
  )
  
  consolidated_depth <- make_depth_vector(
    
    L,
    
    consolidated$domain_start,
    
    consolidated$domain_end
  )
  
  stopifnot(
    
    identical(
      original_depth > 0L,
      union_mask
    ),
    
    identical(
      consolidated_depth > 0L,
      union_mask
    )
  )
  
  original_boundaries <- get_boundaries(
    
    original$domain_start,
    
    original$domain_end
  )
  
  consolidated_boundaries <- get_boundaries(
    
    consolidated$domain_start,
    
    consolidated$domain_end
  )
  
  union_boundaries <- get_boundaries(
    
    union_d$region_start,
    
    union_d$region_end
  )
  
  has_domains <- any(union_mask)
  
  covered_residues <- sum(union_mask)
  
  n_original <- NROW(original)
  n_unique <- NROW(unique_d)
  n_consolidated <- NROW(consolidated)
  n_union <- NROW(union_d)
  
  union_length_sum <- sum(
    union_d$region_length
  )
  
  stopifnot(
    
    covered_residues == union_length_sum,
    
    covered_residues >= 0L,
    
    covered_residues <= L,
    
    n_consolidated <= n_unique,
    
    n_unique <= n_original
  )
  
  if (has_domains) {
    
    first_domain_start <- min(
      union_d$region_start
    )
    
    last_domain_end <- max(
      union_d$region_end
    )
    
    terminal_uncovered_residues <-
      
      L - last_domain_end
    
    after_last_domain <-
      
      seq_len(L) > last_domain_end
    
  } else {
    
    first_domain_start <- NA_integer_
    
    last_domain_end <- NA_integer_
    
    terminal_uncovered_residues <- NA_integer_
    
    after_last_domain <- rep(NA, L)
  }
  
  distance_original <- distance_to_boundaries(
    
    L,
    
    original_boundaries
  )
  
  distance_consolidated <- distance_to_boundaries(
    
    L,
    
    consolidated_boundaries
  )
  
  distance_union <- distance_to_boundaries(
    
    L,
    
    union_boundaries
  )
  
  if (has_domains) {
    
    stopifnot(
      
      all(
        distance_original[
          original_boundaries
        ] == 0L
      ),
      
      all(
        distance_consolidated[
          consolidated_boundaries
        ] == 0L
      ),
      
      all(
        distance_union[
          union_boundaries
        ] == 0L
      ),
      
      all(distance_consolidated >= 0L),
      
      all(
        distance_original <=
          distance_consolidated
      ),
      
      all(
        distance_consolidated <=
          distance_union
      )
    )
    
  } else {
    
    stopifnot(
      
      all(is.na(distance_original)),
      
      all(is.na(distance_consolidated)),
      
      all(is.na(distance_union)),
      
      all(is.na(after_last_domain))
    )
  }
  
  # Count covered residues at or downstream of
  # each amino acid position.
  #
  # A stop-gained variant at position p would
  # prevent translation of the native residue at p
  # and downstream residues, conditional on a
  # truncated protein being produced.
  
  downstream_covered_residues <- rev(
    
    cumsum(
      rev(as.integer(union_mask))
    )
  )
  
  downstream_fraction <- if (has_domains) {
    
    downstream_covered_residues /
      covered_residues
    
  } else {
    
    rep(NA_real_, L)
  }
  
  stopifnot(
    
    downstream_covered_residues[1L] ==
      covered_residues,
    
    all(
      downstream_covered_residues >= 0L
    ),
    
    all(
      downstream_covered_residues <=
        covered_residues
    ),
    
    all(
      diff(downstream_covered_residues) <= 0L
    )
  )
  
  residue_reference <- tibble::tibble(
    
    aa_position =
      seq_len(L),
    
    relative_position =
      seq_len(L) / L,
    
    within_annotated_domain =
      union_mask,
    
    original_annotation_depth =
      original_depth,
    
    consolidated_annotation_depth =
      consolidated_depth,
    
    distance_original_boundary_aa =
      distance_original,
    
    distance_consolidated_boundary_aa =
      distance_consolidated,
    
    distance_union_boundary_aa =
      distance_union,
    
    after_last_domain =
      after_last_domain,
    
    downstream_covered_residues =
      downstream_covered_residues,
    
    fraction_domain_coverage_downstream =
      downstream_fraction
  )
  
  summary <- tibble::tibble(
    
    gene = gene_name,
    
    group = p$group[[1]],
    
    transcript = p$transcript[[1]],
    
    versioned_protein_id =
      p$versioned_protein_id[[1]],
    
    protein_length_aa = L,
    
    primary_position_evaluable =
      p$primary_position_evaluable[[1]],
    
    has_domain_annotation =
      has_domains,
    
    n_original_domain_intervals =
      n_original,
    
    n_unique_domain_intervals =
      n_unique,
    
    n_consolidated_domain_intervals =
      n_consolidated,
    
    n_distinct_domain_accessions =
      
      length(
        unique(consolidated$feature_id)
      ),
    
    n_union_regions =
      n_union,
    
    n_domain_covered_residues =
      covered_residues,
    
    n_uncovered_residues =
      L - covered_residues,
    
    domain_coverage_fraction =
      covered_residues / L,
    
    n_original_boundaries =
      length(original_boundaries),
    
    n_consolidated_boundaries =
      length(consolidated_boundaries),
    
    n_union_boundaries =
      length(union_boundaries),
    
    consolidated_intervals_per_1000aa =
      n_consolidated / L * 1000,
    
    consolidated_boundaries_per_1000aa =
      length(consolidated_boundaries) /
      L * 1000,
    
    n_residues_multiple_original_annotations =
      sum(original_depth > 1L),
    
    n_residues_multiple_consolidated_annotations =
      sum(consolidated_depth > 1L),
    
    fraction_residues_multiple_annotations =
      sum(consolidated_depth > 1L) / L,
    
    maximum_original_annotation_depth =
      max(original_depth),
    
    maximum_consolidated_annotation_depth =
      max(consolidated_depth),
    
    first_domain_start =
      first_domain_start,
    
    last_domain_end =
      last_domain_end,
    
    terminal_uncovered_residues =
      terminal_uncovered_residues,
    
    terminal_uncovered_fraction =
      terminal_uncovered_residues / L,
    
    # Descriptive reference under uniform residue
    # sampling only. Not a mutability-adjusted
    # stop-gained SNV expectation.
    
    uniform_residue_median_boundary_distance =
      
      if (has_domains) {
        
        stats::median(
          distance_consolidated
        )
        
      } else {
        
        NA_real_
      },
    
    coverage_identical_across_representations =
      coverage_identical
  )
  
  list(
    
    summary = summary,
    
    residues = residue_reference,
    
    original_boundaries =
      original_boundaries,
    
    consolidated_boundaries =
      consolidated_boundaries,
    
    union_boundaries =
      union_boundaries
  )
}

# ------------------------------------------------------------
# 13. Construct all 360 protein architectures
# ------------------------------------------------------------

architecture_results <- lapply(
  
  seq_len(
    nrow(protein_reference)
  ),
  
  construct_one_protein
)

names(architecture_results) <-
  
  protein_reference$gene

gene_architecture <- dplyr::bind_rows(
  
  lapply(
    
    architecture_results,
    
    function(x) x$summary
  )
)

residue_architecture <- lapply(
  
  architecture_results,
  
  function(x) x$residues
)

boundary_reference <- lapply(
  
  architecture_results,
  
  function(x) {
    
    list(
      
      original =
        x$original_boundaries,
      
      consolidated =
        x$consolidated_boundaries,
      
      union =
        x$union_boundaries
    )
  }
)

stopifnot(
  
  nrow(gene_architecture) == 360L,
  
  length(residue_architecture) == 360L,
  
  length(boundary_reference) == 360L,
  
  !anyDuplicated(gene_architecture$gene),
  
  all(
    gene_architecture$
      coverage_identical_across_representations
  ),
  
  sum(
    gene_architecture$
      n_original_domain_intervals
  ) == 3498L,
  
  sum(
    gene_architecture$
      n_consolidated_domain_intervals
  ) == nrow(consolidated_domains),
  
  sum(
    gene_architecture$n_union_regions
  ) == nrow(union_domains),
  
  all(
    gene_architecture$domain_coverage_fraction >= 0
  ),
  
  all(
    gene_architecture$domain_coverage_fraction <= 1
  )
)

# ------------------------------------------------------------
# 14. Reconcile annotation completeness
# ------------------------------------------------------------

architecture_reconciliation <- gene_architecture %>%
  
  dplyr::left_join(
    
    classification$gene_completeness %>%
      
      dplyr::transmute(
        
        gene,
        
        group,
        
        expected_domain_intervals =
          n_domain_intervals,
        
        expected_distinct_accessions =
          n_distinct_domain_ids,
        
        expected_has_domain_annotation =
          has_domain_annotation
      ),
    
    by = c("gene", "group")
  ) %>%
  
  dplyr::mutate(
    
    annotation_count_matches =
      
      n_original_domain_intervals ==
      expected_domain_intervals,
    
    accession_count_matches =
      
      n_distinct_domain_accessions ==
      expected_distinct_accessions,
    
    annotation_status_matches =
      
      has_domain_annotation ==
      expected_has_domain_annotation,
    
    all_match =
      
      annotation_count_matches &
      
      accession_count_matches &
      
      annotation_status_matches
  )

stopifnot(
  
  nrow(architecture_reconciliation) == 360L,
  
  all(architecture_reconciliation$all_match),
  
  sum(
    gene_architecture$has_domain_annotation
  ) == 330L
)

# ------------------------------------------------------------
# 15. Descriptive architecture QC by group
#
# No P-values or group-level hypothesis testing.
# ------------------------------------------------------------

architecture_group_qc <- gene_architecture %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    n_with_domains =
      sum(has_domain_annotation),
    
    n_without_domains =
      sum(!has_domain_annotation),
    
    n_original_intervals =
      sum(n_original_domain_intervals),
    
    n_unique_intervals =
      sum(n_unique_domain_intervals),
    
    n_consolidated_intervals =
      sum(n_consolidated_domain_intervals),
    
    n_union_regions =
      sum(n_union_regions),
    
    median_protein_length =
      stats::median(protein_length_aa),
    
    median_domain_coverage_all =
      stats::median(domain_coverage_fraction),
    
    median_domain_coverage_annotated =
      
      stats::median(
        
        domain_coverage_fraction[
          has_domain_annotation
        ]
      ),
    
    median_consolidated_intervals_per_1000aa =
      
      stats::median(
        consolidated_intervals_per_1000aa
      ),
    
    median_consolidated_boundaries_per_1000aa =
      
      stats::median(
        consolidated_boundaries_per_1000aa
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 5: PROTEIN ARCHITECTURE INVENTORY\n")

print(
  architecture_group_qc,
  width = Inf
)

# ------------------------------------------------------------
# 16. Architecture-specific boundary inventory
# ------------------------------------------------------------

boundary_qc <- gene_architecture %>%
  
  dplyr::filter(
    has_domain_annotation
  ) %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    median_original_boundaries =
      stats::median(n_original_boundaries),
    
    median_consolidated_boundaries =
      stats::median(n_consolidated_boundaries),
    
    median_union_boundaries =
      stats::median(n_union_boundaries),
    
    median_uniform_residue_boundary_distance =
      stats::median(
        uniform_residue_median_boundary_distance
      ),
    
    median_terminal_uncovered_fraction =
      stats::median(
        terminal_uncovered_fraction
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 6: BOUNDARY ARCHITECTURE INVENTORY\n")

print(
  boundary_qc,
  width = Inf
)

# ------------------------------------------------------------
# 17. Quantify interval redundancy
# ------------------------------------------------------------

redundancy_qc <- gene_architecture %>%
  
  dplyr::filter(
    has_domain_annotation
  ) %>%
  
  dplyr::mutate(
    
    interval_reduction_fraction =
      
      1 -
      
      n_consolidated_domain_intervals /
      n_original_domain_intervals,
    
    boundary_reduction_fraction =
      
      1 -
      
      n_consolidated_boundaries /
      n_original_boundaries
  ) %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_genes_with_interval_reduction =
      
      sum(
        interval_reduction_fraction > 0
      ),
    
    median_interval_reduction_fraction =
      
      stats::median(
        interval_reduction_fraction
      ),
    
    median_boundary_reduction_fraction =
      
      stats::median(
        boundary_reduction_fraction
      ),
    
    median_fraction_residues_multiple_annotations =
      
      stats::median(
        fraction_residues_multiple_annotations
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 7: ANNOTATION REDUNDANCY\n")

print(
  redundancy_qc,
  width = Inf
)

# ------------------------------------------------------------
# 18. Establish variant-domain analytical denominators
#
# Only count variants and genes at this stage.
# Do not calculate observed variant-domain distances.
# ------------------------------------------------------------

variant_counts <- primary_variants %>%
  
  dplyr::transmute(
    gene = requested_gene,
    group
  ) %>%
  
  dplyr::count(
    gene,
    group,
    name = "n_primary_stop_gained"
  )

stopifnot(
  
  nrow(variant_counts) == 324L,
  
  sum(
    variant_counts$n_primary_stop_gained
  ) == 2912L
)

gene_architecture <- gene_architecture %>%
  
  dplyr::left_join(
    
    variant_counts,
    
    by = c("gene", "group")
  ) %>%
  
  dplyr::mutate(
    
    n_primary_stop_gained =
      
      dplyr::coalesce(
        n_primary_stop_gained,
        0L
      ),
    
    position_and_domain_evaluable =
      
      primary_position_evaluable &
      
      has_domain_annotation
  )

stopifnot(
  
  all(
    
    gene_architecture$primary_position_evaluable ==
      
      (gene_architecture$n_primary_stop_gained > 0L)
  ),
  
  sum(
    gene_architecture$n_primary_stop_gained
  ) == 2912L,
  
  sum(
    gene_architecture$
      position_and_domain_evaluable
  ) == 301L
)

denominator_qc <- gene_architecture %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_original_genes =
      dplyr::n(),
    
    n_position_evaluable =
      sum(primary_position_evaluable),
    
    n_domain_annotated =
      sum(has_domain_annotation),
    
    n_position_and_domain_evaluable =
      sum(position_and_domain_evaluable),
    
    n_original_stop_gained =
      sum(n_primary_stop_gained),
    
    n_stop_gained_with_domain_architecture =
      
      sum(
        
        n_primary_stop_gained[
          position_and_domain_evaluable
        ]
      ),
    
    n_stop_gained_without_domain_annotations =
      
      sum(
        
        n_primary_stop_gained[
          !has_domain_annotation
        ]
      ),
    
    .groups = "drop"
  )

stopifnot(
  
  denominator_qc$
    n_position_and_domain_evaluable[
      
      denominator_qc$group == "Discordant"
      
    ] == 31L,
  
  denominator_qc$
    n_position_and_domain_evaluable[
      
      denominator_qc$group == "Background"
      
    ] == 270L
)

cat("\nCHECK 8: VARIANT-DOMAIN DENOMINATORS\n")

print(
  denominator_qc,
  width = Inf
)

# ------------------------------------------------------------
# 19. Document proteins without domain-type annotations
# ------------------------------------------------------------

genes_without_domains <- gene_architecture %>%
  
  dplyr::filter(
    !has_domain_annotation
  )

stopifnot(
  
  nrow(genes_without_domains) == 30L,
  
  all(
    
    genes_without_domains$
      domain_coverage_fraction == 0
  ),
  
  all(
    
    genes_without_domains$
      n_consolidated_boundaries == 0L
  ),
  
  all(
    
    is.na(
      genes_without_domains$last_domain_end
    )
  ),
  
  all(
    
    is.na(
      
      genes_without_domains$
        uniform_residue_median_boundary_distance
    )
  )
)

cat("\nCHECK 9: PROTEINS WITHOUT DOMAIN ANNOTATIONS\n")

print(
  
  genes_without_domains %>%
    
    dplyr::select(
      
      gene,
      
      group,
      
      protein_length_aa,
      
      primary_position_evaluable,
      
      n_primary_stop_gained,
      
      domain_coverage_fraction
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 20. Inspect representative pilot architectures
# ------------------------------------------------------------

pilot_architecture <- gene_architecture %>%
  
  dplyr::filter(
    
    gene %in% c(
      "CHD4",
      "KMT2C",
      "HDAC4",
      "UNC79",
      "EIF4G3"
    )
  ) %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    protein_length_aa,
    
    n_original_domain_intervals,
    
    n_consolidated_domain_intervals,
    
    n_distinct_domain_accessions,
    
    n_union_regions,
    
    n_domain_covered_residues,
    
    domain_coverage_fraction,
    
    n_original_boundaries,
    
    n_consolidated_boundaries,
    
    n_union_boundaries,
    
    n_primary_stop_gained
  )

cat("\nCHECK 10: REPRESENTATIVE PROTEIN ARCHITECTURES\n")

print(
  pilot_architecture,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 21. Validate residue-level reference dimensions
# ------------------------------------------------------------

residue_reference_qc <- tibble::tibble(
  
  gene = names(residue_architecture),
  
  n_residue_records = vapply(
    
    residue_architecture,
    
    nrow,
    
    integer(1)
  )
) %>%
  
  dplyr::left_join(
    
    gene_architecture %>%
      
      dplyr::select(
        gene,
        protein_length_aa
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    length_matches =
      
      n_residue_records ==
      protein_length_aa
  )

stopifnot(
  
  nrow(residue_reference_qc) == 360L,
  
  all(residue_reference_qc$length_matches),
  
  sum(
    residue_reference_qc$n_residue_records
  ) == sum(
    gene_architecture$protein_length_aa
  )
)

# ------------------------------------------------------------
# 22. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_proteins =
    nrow(gene_architecture),
  
  n_original_domain_intervals =
    nrow(domain_intervals),
  
  n_unique_domain_intervals =
    nrow(unique_intervals),
  
  n_consolidated_domain_intervals =
    nrow(consolidated_domains),
  
  n_union_regions =
    nrow(union_domains),
  
  n_original_intervals_reconciled =
    nrow(interval_mapping),
  
  n_residual_same_accession_overlaps =
    nrow(residual_overlap),
  
  n_residual_union_overlaps =
    nrow(residual_union_overlap),
  
  n_proteins_with_domains =
    sum(
      gene_architecture$has_domain_annotation
    ),
  
  n_proteins_without_domains =
    sum(
      !gene_architecture$has_domain_annotation
    ),
  
  n_proteins_with_identical_coverage =
    
    sum(
      
      gene_architecture$
        coverage_identical_across_representations
    ),
  
  n_proteins_reconciled =
    sum(
      architecture_reconciliation$all_match
    ),
  
  n_residue_reference_length_matches =
    sum(
      residue_reference_qc$length_matches
    ),
  
  n_total_residue_records =
    sum(
      residue_reference_qc$n_residue_records
    ),
  
  n_primary_stop_gained =
    sum(
      gene_architecture$n_primary_stop_gained
    ),
  
  n_position_and_domain_evaluable =
    sum(
      gene_architecture$
        position_and_domain_evaluable
    ),
  
  n_stop_gained_domain_evaluable =
    
    sum(
      
      gene_architecture$n_primary_stop_gained[
        
        gene_architecture$
          position_and_domain_evaluable
      ]
    ),
  
  n_stop_gained_without_domains =
    
    sum(
      
      gene_architecture$n_primary_stop_gained[
        
        !gene_architecture$
          has_domain_annotation
      ]
    ),
  
  original_annotations_preserved =
    TRUE,
  
  variant_domain_associations_calculated =
    FALSE,
  
  mutability_adjusted_null_constructed =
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
  domain_architecture_complete <-
  
  validation_summary$n_original_proteins == 360L &
  
  validation_summary$
  n_original_domain_intervals == 3498L &
  
  validation_summary$
  n_original_intervals_reconciled == 3498L &
  
  validation_summary$
  n_residual_same_accession_overlaps == 0L &
  
  validation_summary$
  n_residual_union_overlaps == 0L &
  
  validation_summary$
  n_proteins_with_domains == 330L &
  
  validation_summary$
  n_proteins_without_domains == 30L &
  
  validation_summary$
  n_proteins_with_identical_coverage == 360L &
  
  validation_summary$
  n_proteins_reconciled == 360L &
  
  validation_summary$
  n_residue_reference_length_matches == 360L &
  
  validation_summary$
  n_primary_stop_gained == 2912L &
  
  validation_summary$
  n_position_and_domain_evaluable == 301L &
  
  (
    
    validation_summary$
      n_stop_gained_domain_evaluable +
      
      validation_summary$
      n_stop_gained_without_domains
    
  ) == 2912L &
  
  validation_summary$
  original_inputs_unchanged

# ------------------------------------------------------------
# 23. Export permanent QC records
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08d3_duplicate_interval_qc.csv" =
    duplicate_qc,
  
  "08d3_consolidation_qc.csv" =
    consolidation_qc,
  
  "08d3_original_domain_intervals.csv" =
    domain_intervals,
  
  "08d3_unique_domain_intervals.csv" =
    unique_intervals,
  
  "08d3_consolidated_domain_intervals.csv" =
    consolidated_domains,
  
  "08d3_original_to_consolidated_mapping.csv" =
    interval_mapping,
  
  "08d3_union_domain_regions.csv" =
    union_domains,
  
  "08d3_gene_domain_architecture.csv" =
    gene_architecture,
  
  "08d3_architecture_reconciliation.csv" =
    architecture_reconciliation,
  
  "08d3_architecture_group_summary.csv" =
    architecture_group_qc,
  
  "08d3_boundary_summary.csv" =
    boundary_qc,
  
  "08d3_annotation_redundancy_summary.csv" =
    redundancy_qc,
  
  "08d3_variant_domain_denominators.csv" =
    denominator_qc,
  
  "08d3_genes_without_domains.csv" =
    genes_without_domains,
  
  "08d3_pilot_architectures.csv" =
    pilot_architecture,
  
  "08d3_residue_reference_qc.csv" =
    residue_reference_qc,
  
  "08d3_validation_summary.csv" =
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

if (
  
  !isTRUE(
    
    validation_summary$
    domain_architecture_complete
  )
  
) {
  
  stop(
    
    "Domain architecture requires review.\n",
    
    "Inspect CHECKS 2-11 and exported QC records.\n",
    
    "Original analytical inputs remain unchanged."
  )
}

# ------------------------------------------------------------
# 24. Save authoritative architecture cache
# ------------------------------------------------------------

result <- list(
  
  coordinate_release =
    "Ensembl release 105",
  
  classification_release =
    "InterPro 86.0",
  
  protein_sequence_release =
    "GENCODE v39 / Ensembl 105",
  
  analytical_population =
    "All 360 primary representative proteins",
  
  primary_domain_definition =
    
    "InterPro entries explicitly classified as Domain",
  
  interval_consolidation_definition = paste(
    
    "Exact duplicate intervals removed;",
    
    "overlapping intervals of the same accession",
    
    "and representative protein consolidated;",
    
    "adjacent non-overlapping intervals retained."
  ),
  
  union_coverage_definition = paste(
    
    "Unique amino acid residues covered by at least",
    
    "one eligible domain annotation, irrespective",
    
    "of accession or annotation redundancy."
  ),
  
  primary_boundary_definition = paste(
    
    "Unique start and end coordinates of",
    
    "same-accession consolidated intervals."
  ),
  
  boundary_distance_definition =
    
    "Minimum absolute amino acid distance to a boundary",
  
  downstream_coverage_definition = paste(
    
    "Fraction of annotated domain-covered residues",
    
    "at or downstream of the evaluated amino acid.",
    
    "For stop-gained variants, interpretation is",
    
    "conditional on production of a truncated protein."
  ),
  
  missing_domain_definition = paste(
    
    "No eligible domain-type annotation returned;",
    
    "not evidence of biological absence of domains."
  ),
  
  uniform_reference_interpretation = paste(
    
    "Descriptive uniform residue reference only;",
    
    "not a sequence-specific or mutability-adjusted",
    
    "stop-gained SNV null model."
  ),
  
  input_provenance = tibble::tibble(
    
    input_file = input_paths,
    
    md5 = input_md5
  ),
  
  protein_reference =
    protein_reference,
  
  original_domain_intervals =
    domain_intervals,
  
  unique_domain_intervals =
    unique_intervals,
  
  consolidated_domains =
    consolidated_domains,
  
  union_domains =
    union_domains,
  
  interval_mapping =
    interval_mapping,
  
  gene_architecture =
    gene_architecture,
  
  residue_architecture =
    residue_architecture,
  
  boundary_reference =
    boundary_reference,
  
  duplicate_qc =
    duplicate_qc,
  
  consolidation_qc =
    consolidation_qc,
  
  architecture_reconciliation =
    architecture_reconciliation,
  
  architecture_group_qc =
    architecture_group_qc,
  
  boundary_qc =
    boundary_qc,
  
  redundancy_qc =
    redundancy_qc,
  
  denominator_qc =
    denominator_qc,
  
  genes_without_domains =
    genes_without_domains,
  
  pilot_architecture =
    pilot_architecture,
  
  residue_reference_qc =
    residue_reference_qc,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08d3_domain_architecture_",
  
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

# ------------------------------------------------------------
# 25. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("PROTEIN DOMAIN ARCHITECTURE COMPLETE\n")

cat("============================================\n")

cat("\nRepresentative proteins: 360\n")

cat("Original domain intervals: 3498\n")

cat(
  
  "Unique domain intervals:",
  
  nrow(unique_intervals),
  
  "\n"
)

cat(
  
  "Consolidated same-accession intervals:",
  
  nrow(consolidated_domains),
  
  "\n"
)

cat(
  
  "Union-covered regions:",
  
  nrow(union_domains),
  
  "\n"
)

cat("Original domain intervals reconciled: 3498\n")

cat("Proteins with identical coverage: 360\n")

cat("Proteins with domain annotations: 330\n")

cat("Proteins without domain annotations: 30\n")

cat("Original primary stop-gained variants: 2912\n")

cat("Position-and-domain-evaluable genes: 301\n")

cat(
  
  "Stop-gained variants with domain architecture:",
  
  validation_summary$n_stop_gained_domain_evaluable,
  
  "\n"
)

cat(
  
  "Stop-gained variants without domain annotations:",
  
  validation_summary$n_stop_gained_without_domains,
  
  "\n"
)

cat(
  
  "Total residue reference records:",
  
  validation_summary$n_total_residue_records,
  
  "\n"
)

cat("Variant-domain associations calculated: FALSE\n")

cat("Mutability-adjusted null constructed: FALSE\n")

cat("New hypothesis tests performed: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
