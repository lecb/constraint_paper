
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06l: INDEPENDENT OPTIMISED PILOT RETRIEVAL
#
# Validate exon-centred remote Tabix retrieval against
# the original full-transcript three-gene pilot.
#
# Reuse previously validated extraction functions.
# Preserve boundary-spanning deletions.
# Compare complete variant identities and annotations.
#
# UPDATED:
# - Explicit interval counts in every batch QC record.
# - Recover missing interval counts in existing checkpoints.
# - Validate reconstructed counts against saved manifests.
# - Reuse existing gene checkpoints without remote
#   variant retrieval.
#
# No full-population extraction yet.
# ============================================================

suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(IRanges)
  library(httr)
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

ORIGINAL_RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_three_gene_pilot"
)

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_optimised_pilot"
)

dir.create(
  RAW_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

PARSER_FILE <- "scripts/core/06e_parse_archived_vep.R"

EXTRACTION_FILE <-
  "scripts/core/06g_extract_archived_three_gene_pilot.R"

BATCH_SIZE <- 10L

TARGET_GENES <- c(
  "CHD4",
  "KMT2C",
  "HDAC4"
)

stopifnot(
  file.exists(PARSER_FILE),
  file.exists(EXTRACTION_FILE)
)

# ------------------------------------------------------------
# 2. Load validated inputs
# ------------------------------------------------------------

pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_three_gene_pilot.rds"
  )
)

final_pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_pilot_final.rds"
  )
)

interval_cache <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_extraction_intervals.rds"
  )
)

validated <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_validated_pilot.rds"
  )
)

original <- pilot$variants

intervals <- interval_cache$intervals

targets <- pilot$targets

stopifnot(
  
  nrow(original) == 5106L,
  
  nrow(intervals) == 7442L,
  
  nrow(targets) == 3L,
  
  interval_cache$validation$
    all_candidate_spans_covered,
  
  interval_cache$validation$
    all_primary_spans_covered,
  
  identical(
    
    unname(tools::md5sum(PARSER_FILE)),
    
    pilot$parser_md5
  )
)

# ------------------------------------------------------------
# 3. Load only validated helper functions from 06g
#
# Do not source 06g in its entirety, because that
# would execute the original full-transcript pilot.
# ------------------------------------------------------------

helper_env <- new.env(
  parent = globalenv()
)

sys.source(
  PARSER_FILE,
  envir = helper_env
)

required_helpers <- c(
  
  "strip_version",
  
  "save_checkpoint",
  
  "make_vcf_url",
  
  "get_source_metadata",
  
  "get_index",
  
  "get_vep_fields",
  
  "has_consequence",
  
  "parse_chunk"
)

expressions <- parse(
  file = EXTRACTION_FILE
)

loaded_helpers <- character()

for (expr in expressions) {
  
  if (
    
    is.call(expr) &&
    
    length(expr) == 3L &&
    
    identical(
      expr[[1]],
      as.name("<-")
    ) &&
    
    is.symbol(expr[[2]]) &&
    
    as.character(expr[[2]]) %in%
    required_helpers &&
    
    is.call(expr[[3]]) &&
    
    identical(
      expr[[3]][[1]],
      as.name("function")
    )
    
  ) {
    
    eval(
      expr,
      envir = helper_env
    )
    
    loaded_helpers <- c(
      
      loaded_helpers,
      
      as.character(expr[[2]])
    )
  }
}

stopifnot(
  
  setequal(
    loaded_helpers,
    required_helpers
  ),
  
  !anyDuplicated(loaded_helpers)
)

# Provide the constants required by those helpers.

helper_env$INDEX_DIR <- file.path(
  ORIGINAL_RAW_DIR,
  "indices"
)

helper_env$EXPECTED_VEP_FIELDS <-
  validated$vep_fields

helper_env$PLOF_CSQS <- c(
  
  "stop_gained",
  
  "frameshift_variant",
  
  "splice_acceptor_variant",
  
  "splice_donor_variant"
)

stopifnot(
  dir.exists(helper_env$INDEX_DIR)
)

cat("\nCHECK 1: VALIDATED HELPERS LOADED\n")

print(loaded_helpers)

# ------------------------------------------------------------
# 4. Record extraction provenance
# ------------------------------------------------------------

parser_md5 <- unname(
  tools::md5sum(PARSER_FILE)
)

extraction_md5 <- unname(
  tools::md5sum(EXTRACTION_FILE)
)

interval_cache_md5 <- unname(
  
  tools::md5sum(
    
    file.path(
      CACHE_DIR,
      "06_archived_extraction_intervals.rds"
    )
  )
)

# ------------------------------------------------------------
# 5. Validate or repair checkpoint interval bookkeeping
#
# Existing checkpoint manifests contain the complete
# interval list and original batch size.
#
# Recover missing n_intervals deterministically.
#
# Do not alter variant records or biological annotations.
# Existing interval counts must agree with the manifest.
# ------------------------------------------------------------

validate_checkpoint_batch_qc <- function(
    checkpoint,
    gene_symbol
) {
  
  manifest_n <- nrow(
    checkpoint$manifest$intervals
  )
  
  manifest_batch_size <-
    checkpoint$manifest$batch_size
  
  stopifnot(
    
    length(manifest_n) == 1L,
    
    length(manifest_batch_size) == 1L,
    
    is.finite(manifest_n),
    
    is.finite(manifest_batch_size),
    
    manifest_n > 0L,
    
    manifest_batch_size > 0L
  )
  
  expected_batch_sizes <- as.integer(
    
    lengths(
      
      split(
        
        seq_len(manifest_n),
        
        ceiling(
          
          seq_len(manifest_n) /
            manifest_batch_size
        )
      )
    )
  )
  
  q <- checkpoint$batch_qc
  
  required_qc_columns <- c(
    
    "gene",
    
    "batch",
    
    "n_returned_records",
    
    "n_unique_records",
    
    "n_duplicate_records",
    
    "n_anchor_outside",
    
    "n_candidates"
  )
  
  stopifnot(
    
    all(
      required_qc_columns %in%
        names(q)
    ),
    
    nrow(q) ==
      length(expected_batch_sizes),
    
    !anyNA(q$batch),
    
    !anyDuplicated(q$batch),
    
    setequal(
      
      q$batch,
      
      seq_along(expected_batch_sizes)
    ),
    
    all(q$gene == gene_symbol),
    
    all(q$n_returned_records >= 0),
    
    all(q$n_unique_records >= 0),
    
    all(q$n_duplicate_records >= 0),
    
    all(q$n_candidates >= 0),
    
    all(
      
      q$n_returned_records ==
        
        q$n_unique_records +
        
        q$n_duplicate_records
    ),
    
    all(
      
      q$n_candidates <=
        
        q$n_unique_records
    )
  )
  
  recovered_interval_counts <-
    expected_batch_sizes[q$batch]
  
  repaired <- FALSE
  
  # Recover only the missing bookkeeping field.
  
  if (!"n_intervals" %in% names(q)) {
    
    q$n_intervals <-
      recovered_interval_counts
    
    q <- dplyr::relocate(
      
      q,
      
      n_intervals,
      
      .after = batch
    )
    
    repaired <- TRUE
    
  } else {
    
    # If the field already exists, validate it.
    # Do not silently replace conflicting values.
    
    stopifnot(
      
      !anyNA(q$n_intervals),
      
      all(
        
        q$n_intervals ==
          recovered_interval_counts
      )
    )
  }
  
  stopifnot(
    
    "n_intervals" %in% names(q),
    
    all(q$n_intervals > 0L),
    
    sum(q$n_intervals) ==
      manifest_n
  )
  
  checkpoint$batch_qc <- q
  
  list(
    
    checkpoint = checkpoint,
    
    repaired = repaired,
    
    n_intervals = manifest_n
  )
}

# ------------------------------------------------------------
# 6. Retrieve one optimised pilot gene
# ------------------------------------------------------------

extract_optimised_gene <- function(gene_symbol) {
  
  target <- targets %>%
    
    dplyr::filter(
      gene == gene_symbol
    )
  
  r <- intervals %>%
    
    dplyr::filter(
      gene == gene_symbol
    ) %>%
    
    dplyr::arrange(
      interval_start
    )
  
  stopifnot(
    
    nrow(target) == 1L,
    
    nrow(r) > 0L,
    
    length(unique(r$chromosome)) == 1L,
    
    unique(r$chromosome) ==
      target$chromosome[[1]]
  )
  
  chromosome <- target$chromosome[[1]]
  
  vcf_url <- helper_env$make_vcf_url(
    chromosome
  )
  
  source_metadata <-
    helper_env$get_source_metadata(
      vcf_url
    )
  
  index <- helper_env$get_index(
    
    chromosome,
    
    vcf_url
  )
  
  # Compare the source against the original
  # full-transcript pilot checkpoint.
  
  original_paths <- pilot$checkpoint_paths
  
  matching_paths <- original_paths[
    
    startsWith(
      
      basename(original_paths),
      
      paste0(gene_symbol, "_")
    )
  ]
  
  stopifnot(
    length(matching_paths) > 0L
  )
  
  original_checkpoint <- readRDS(
    matching_paths[1]
  )
  
  stopifnot(
    
    identical(
      
      source_metadata,
      
      original_checkpoint$manifest$source
    ),
    
    identical(
      
      index$md5,
      
      original_checkpoint$manifest$index_md5
    )
  )
  
  rm(original_checkpoint)
  
  manifest <- list(
    
    gene = gene_symbol,
    
    source = source_metadata,
    
    index_md5 = index$md5,
    
    parser_md5 = parser_md5,
    
    extraction_md5 = extraction_md5,
    
    interval_cache_md5 =
      interval_cache_md5,
    
    batch_size = BATCH_SIZE,
    
    intervals = r
  )
  
  checkpoint_path <- file.path(
    
    RAW_DIR,
    
    paste0(
      gene_symbol,
      "_optimised_pilot.rds"
    )
  )
  
  # ----------------------------------------------------------
  # 6a. Resume an existing checkpoint
  #
  # UPDATED:
  # Repair missing interval-count bookkeeping using
  # the validated checkpoint manifest.
  # ----------------------------------------------------------
  
  if (file.exists(checkpoint_path)) {
    
    previous <- readRDS(
      checkpoint_path
    )
    
    stopifnot(
      
      identical(
        
        previous$manifest,
        
        manifest
      )
    )
    
    cat(
      "\n[RESUME]",
      gene_symbol,
      "\n"
    )
    
    # Preserve original biological data for comparison.
    
    original_variants <-
      previous$variants
    
    original_raw_records <-
      previous$raw_candidate_records
    
    repaired_checkpoint <-
      validate_checkpoint_batch_qc(
        
        checkpoint = previous,
        
        gene_symbol = gene_symbol
      )
    
    previous <-
      repaired_checkpoint$checkpoint
    
    stopifnot(
      
      identical(
        
        previous$variants,
        
        original_variants
      ),
      
      identical(
        
        previous$raw_candidate_records,
        
        original_raw_records
      )
    )
    
    if (repaired_checkpoint$repaired) {
      
      helper_env$save_checkpoint(
        
        previous,
        
        checkpoint_path
      )
      
      cat(
        
        "  Reconstructed missing interval counts:",
        
        repaired_checkpoint$n_intervals,
        
        "\n"
      )
      
    } else {
      
      cat(
        
        "  Existing interval counts validated:",
        
        repaired_checkpoint$n_intervals,
        
        "\n"
      )
    }
    
    stopifnot(
      
      sum(previous$batch_qc$n_intervals) ==
        nrow(r)
    )
    
    return(previous)
  }
  
  # ----------------------------------------------------------
  # 6b. Fresh extraction only if checkpoint is absent
  # ----------------------------------------------------------
  
  tbx <- Rsamtools::TabixFile(
    
    file = vcf_url,
    
    index = index$path
  )
  
  open(tbx)
  
  on.exit(
    close(tbx),
    add = TRUE
  )
  
  header <- Rsamtools::headerTabix(
    tbx
  )$header
  
  vep_fields <- helper_env$get_vep_fields(
    header
  )
  
  # Construct batches of up to 10 intervals.
  
  batch_ids <- ceiling(
    
    seq_len(nrow(r)) /
      
      BATCH_SIZE
  )
  
  batches <- split(
    
    seq_len(nrow(r)),
    
    batch_ids
  )
  
  variant_parts <- vector(
    
    "list",
    
    length(batches)
  )
  
  raw_parts <- vector(
    
    "list",
    
    length(batches)
  )
  
  batch_qc <- vector(
    
    "list",
    
    length(batches)
  )
  
  cat("\n====================================\n")
  
  cat("GENE:", gene_symbol, "\n")
  
  cat("INTERVALS:", nrow(r), "\n")
  
  cat("BATCHES:", length(batches), "\n")
  
  # ----------------------------------------------------------
  # 7. Retrieve and parse each interval batch
  # ----------------------------------------------------------
  
  for (j in seq_along(batches)) {
    
    batch <- r[
      batches[[j]],
      ,
      drop = FALSE
    ]
    
    ranges <- GenomicRanges::GRanges(
      
      seqnames = batch$chromosome,
      
      ranges = IRanges::IRanges(
        
        start = batch$interval_start,
        
        end = batch$interval_end
      )
    )
    
    cat(
      
      "[FETCH]",
      
      gene_symbol,
      
      "| batch",
      
      j,
      
      "/",
      
      length(batches),
      
      "| intervals:",
      
      nrow(batch),
      
      "\n"
    )
    
    retrieved <- Rsamtools::scanTabix(
      
      tbx,
      
      param = ranges
    )
    
    stopifnot(
      
      length(retrieved) ==
        nrow(batch)
    )
    
    records <- unlist(
      
      retrieved,
      
      use.names = FALSE
    )
    
    n_returned <- length(records)
    
    # Remove repeated identical VCF records
    # returned for multiple overlapping intervals.
    
    records <- unique(records)
    
    n_unique_records <- length(records)
    
    # Explicitly preserve interval counts even
    # when no records are returned.
    
    if (n_unique_records == 0L) {
      
      batch_qc[[j]] <- tibble::tibble(
        
        gene = gene_symbol,
        
        batch = j,
        
        n_intervals = nrow(batch),
        
        n_returned_records = 0L,
        
        n_unique_records = 0L,
        
        n_duplicate_records = 0L,
        
        n_anchor_outside = 0L,
        
        n_candidates = 0L
      )
      
      next
    }
    
    # Extract VCF coordinate and reference allele.
    #
    # Retain records whose full reference span
    # overlaps a requested interval.
    
    parts <- strsplit(
      
      records,
      
      "\t",
      
      fixed = TRUE
    )
    
    stopifnot(
      
      all(lengths(parts) >= 8L)
    )
    
    pos <- vapply(
      
      parts,
      
      function(x) as.integer(x[2]),
      
      integer(1),
      
      USE.NAMES = FALSE
    )
    
    ref <- vapply(
      
      parts,
      
      function(x) x[4],
      
      character(1),
      
      USE.NAMES = FALSE
    )
    
    record_chrom <- vapply(
      
      parts,
      
      function(x) x[1],
      
      character(1),
      
      USE.NAMES = FALSE
    )
    
    stopifnot(
      
      all(!is.na(pos)),
      
      all(pos > 0L),
      
      all(record_chrom == chromosome)
    )
    
    record_ranges <- IRanges::IRanges(
      
      start = pos,
      
      width = nchar(ref)
    )
    
    batch_ranges <- IRanges::IRanges(
      
      start = batch$interval_start,
      
      end = batch$interval_end
    )
    
    hits <- IRanges::findOverlaps(
      
      record_ranges,
      
      batch_ranges
    )
    
    overlapping <- seq_along(records) %in%
      
      S4Vectors::queryHits(hits)
    
    if (!all(overlapping)) {
      
      stop(
        
        "Unexpected non-overlapping Tabix record: ",
        
        gene_symbol,
        
        "; batch ", j
      )
    }
    
    anchor_hits <- IRanges::findOverlaps(
      
      IRanges::IRanges(
        
        start = pos,
        
        width = 1L
      ),
      
      batch_ranges
    )
    
    anchor_inside <- seq_along(records) %in%
      
      S4Vectors::queryHits(anchor_hits)
    
    # --------------------------------------------------------
    # Reuse validated parser from 06g.
    #
    # Supply the minimum and maximum observed POS
    # rather than exon interval boundaries.
    #
    # This deliberately prevents the old contiguous
    # chunk ownership rule from removing deletions
    # whose anchors lie outside requested intervals.
    #
    # Exact overlap has already been validated above.
    # --------------------------------------------------------
    
    result <- tryCatch(
      
      helper_env$parse_chunk(
        
        records = records,
        
        target = target,
        
        vep_fields = vep_fields,
        
        chunk_start = min(pos),
        
        chunk_end = max(pos)
      ),
      
      error = function(e) {
        
        failed_path <- file.path(
          
          RAW_DIR,
          
          paste0(
            
            gene_symbol,
            
            "_failed_batch_",
            
            j,
            
            ".rds"
          )
        )
        
        saveRDS(
          
          list(
            
            gene = gene_symbol,
            
            batch = batch,
            
            error = conditionMessage(e),
            
            raw_records = records
          ),
          
          failed_path
        )
        
        stop(
          
          conditionMessage(e),
          
          "\nFailed batch saved to: ",
          
          failed_path,
          
          call. = FALSE
        )
      }
    )
    
    stopifnot(
      
      result$qc$n_boundary_overlap_records ==
        0L,
      
      result$qc$n_owned_records ==
        n_unique_records
    )
    
    variant_parts[[j]] <- result$variants
    
    raw_parts[[j]] <-
      result$raw_candidate_records
    
    # UPDATED:
    # Explicitly preserve n_intervals in every
    # non-empty batch QC record.
    
    batch_qc[[j]] <- tibble::tibble(
      
      gene = gene_symbol,
      
      batch = j,
      
      n_intervals = nrow(batch),
      
      n_returned_records =
        n_returned,
      
      n_unique_records =
        n_unique_records,
      
      n_duplicate_records =
        n_returned -
        n_unique_records,
      
      n_anchor_outside =
        sum(!anchor_inside),
      
      n_candidates =
        nrow(result$variants)
    )
    
    cat(
      
      "  Unique records:",
      
      n_unique_records,
      
      "| Candidates:",
      
      nrow(result$variants),
      
      "| Anchors outside:",
      
      sum(!anchor_inside),
      
      "\n"
    )
    
    rm(
      
      retrieved,
      
      records,
      
      parts,
      
      result
    )
  }
  
  # ----------------------------------------------------------
  # 8. Deduplicate candidate variants across batches
  #
  # Identical repeated rows may be collapsed.
  # Conflicting annotations for the same variant
  # must cause an explicit failure.
  # ----------------------------------------------------------
  
  combined <- dplyr::bind_rows(
    variant_parts
  )
  
  n_before_deduplication <- nrow(
    combined
  )
  
  combined <- dplyr::distinct(
    combined
  )
  
  stopifnot(
    
    !anyDuplicated(
      
      combined[
        c(
          "requested_gene",
          "variant_id"
        )
      ]
    )
  )
  
  raw_candidates <- unique(
    
    unlist(
      
      raw_parts,
      
      use.names = FALSE
    )
  )
  
  stopifnot(
    
    length(raw_candidates) ==
      nrow(combined)
  )
  
  result <- list(
    
    manifest = manifest,
    
    variants = combined,
    
    raw_candidate_records =
      raw_candidates,
    
    batch_qc =
      dplyr::bind_rows(batch_qc),
    
    n_before_deduplication =
      n_before_deduplication,
    
    n_after_deduplication =
      nrow(combined)
  )
  
  # Validate fresh checkpoint interval bookkeeping
  # using exactly the same rules as resumed checkpoints.
  
  checked <- validate_checkpoint_batch_qc(
    
    checkpoint = result,
    
    gene_symbol = gene_symbol
  )
  
  stopifnot(
    
    !checked$repaired,
    
    checked$n_intervals == nrow(r)
  )
  
  result <- checked$checkpoint
  
  helper_env$save_checkpoint(
    
    result,
    
    checkpoint_path
  )
  
  cat(
    
    "\nCompleted:",
    
    gene_symbol,
    
    "| Unique candidates:",
    
    nrow(combined),
    
    "\n"
  )
  
  result
}

# ------------------------------------------------------------
# 9. Independently retrieve or resume all three pilot genes
# ------------------------------------------------------------

results <- lapply(
  
  TARGET_GENES,
  
  extract_optimised_gene
)

names(results) <- TARGET_GENES

optimised <- dplyr::bind_rows(
  
  lapply(
    
    results,
    
    function(x) x$variants
  )
)

batch_qc <- dplyr::bind_rows(
  
  lapply(
    
    results,
    
    function(x) x$batch_qc
  )
)

stopifnot(
  
  !anyDuplicated(
    
    optimised[
      c(
        "requested_gene",
        "variant_id"
      )
    ]
  )
)

# ------------------------------------------------------------
# 10. Explicit interval bookkeeping validation
#
# Prevent sum(NULL) from silently returning zero.
# ------------------------------------------------------------

stopifnot(
  
  "n_intervals" %in% names(batch_qc),
  
  !anyNA(batch_qc$n_intervals),
  
  all(batch_qc$n_intervals > 0L),
  
  nrow(batch_qc) == 13L,
  
  !anyDuplicated(
    
    batch_qc[
      c(
        "gene",
        "batch"
      )
    ]
  )
)

expected_interval_qc <- intervals %>%
  
  dplyr::filter(
    
    gene %in% TARGET_GENES
  ) %>%
  
  dplyr::count(
    
    gene,
    
    name = "expected_intervals"
  )

observed_interval_qc <- batch_qc %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    n_batches =
      dplyr::n(),
    
    observed_intervals =
      sum(n_intervals),
    
    .groups = "drop"
  )

interval_count_qc <- expected_interval_qc %>%
  
  dplyr::full_join(
    
    observed_interval_qc,
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    interval_counts_match =
      
      !is.na(expected_intervals) &
      
      !is.na(observed_intervals) &
      
      expected_intervals ==
      observed_intervals
  )

stopifnot(
  
  nrow(interval_count_qc) == 3L,
  
  all(interval_count_qc$interval_counts_match),
  
  sum(batch_qc$n_intervals) == 126L
)

cat("\nINTERVAL BOOKKEEPING VALIDATION\n")

print(
  
  interval_count_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Compare exact candidate variant identities
# ------------------------------------------------------------

KEYS <- c(
  
  "requested_gene",
  
  "variant_id"
)

original_ids <- original %>%
  
  dplyr::select(
    dplyr::all_of(KEYS)
  )

optimised_ids <- optimised %>%
  
  dplyr::select(
    dplyr::all_of(KEYS)
  )

missing <- dplyr::anti_join(
  
  original,
  
  optimised_ids,
  
  by = KEYS
)

unexpected <- dplyr::anti_join(
  
  optimised,
  
  original_ids,
  
  by = KEYS
)

identity_summary <- original_ids %>%
  
  dplyr::count(
    
    requested_gene,
    
    name = "n_original"
  ) %>%
  
  dplyr::full_join(
    
    optimised_ids %>%
      
      dplyr::count(
        
        requested_gene,
        
        name = "n_optimised"
      ),
    
    by = "requested_gene"
  ) %>%
  
  dplyr::left_join(
    
    missing %>%
      
      dplyr::count(
        
        requested_gene,
        
        name = "n_missing"
      ),
    
    by = "requested_gene"
  ) %>%
  
  dplyr::left_join(
    
    unexpected %>%
      
      dplyr::count(
        
        requested_gene,
        
        name = "n_unexpected"
      ),
    
    by = "requested_gene"
  ) %>%
  
  dplyr::mutate(
    
    n_missing =
      dplyr::coalesce(
        n_missing,
        0L
      ),
    
    n_unexpected =
      dplyr::coalesce(
        n_unexpected,
        0L
      ),
    
    exact_identity_match =
      
      n_missing == 0L &
      
      n_unexpected == 0L &
      
      n_original == n_optimised
  )

cat("\nCHECK 2: EXACT CANDIDATE IDENTITY\n")

print(
  
  identity_summary,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 12. Compare all shared original annotation fields
#
# The original 06g cache also contains derived
# analytical flags. The extraction-level fields
# are the relevant comparison here.
# ------------------------------------------------------------

comparison_columns <- names(
  optimised
)

stopifnot(
  
  all(
    
    comparison_columns %in%
      names(original)
  )
)

original_compare <- original %>%
  
  dplyr::semi_join(
    
    optimised_ids,
    
    by = KEYS
  ) %>%
  
  dplyr::select(
    
    dplyr::all_of(
      comparison_columns
    )
  ) %>%
  
  dplyr::arrange(
    
    requested_gene,
    
    variant_id
  )

optimised_compare <- optimised %>%
  
  dplyr::semi_join(
    
    original_ids,
    
    by = KEYS
  ) %>%
  
  dplyr::select(
    
    dplyr::all_of(
      comparison_columns
    )
  ) %>%
  
  dplyr::arrange(
    
    requested_gene,
    
    variant_id
  )

stopifnot(
  
  identical(
    
    original_compare[KEYS],
    
    optimised_compare[KEYS]
  )
)

annotation_qc <- tibble::tibble(
  
  field = comparison_columns,
  
  identical_values = vapply(
    
    comparison_columns,
    
    function(field) {
      
      identical(
        
        original_compare[[field]],
        
        optimised_compare[[field]]
      )
    },
    
    logical(1),
    
    USE.NAMES = FALSE
  )
)

cat("\nCHECK 3: ANNOTATION FIELD EQUIVALENCE\n")

print(
  
  annotation_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 13. Explicit boundary deletion regression tests
# ------------------------------------------------------------

boundary_ids <- interval_cache$
  boundary_candidates %>%
  
  dplyr::select(
    
    requested_gene,
    
    variant_id,
    
    overlap_without_anchor
  )

boundary_qc <- boundary_ids %>%
  
  dplyr::mutate(
    
    recovered = paste(
      
      requested_gene,
      
      variant_id
      
    ) %in% paste(
      
      optimised$requested_gene,
      
      optimised$variant_id
    )
  )

cat("\nCHECK 4: BOUNDARY DELETION RECOVERY\n")

print(
  
  boundary_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 14. Compare final primary variant identities
# ------------------------------------------------------------

primary_ids <- dplyr::bind_rows(
  
  final_pilot$primary_plof %>%
    
    dplyr::transmute(
      
      requested_gene,
      
      variant_id,
      
      primary_class = "HC pLoF"
    ),
  
  final_pilot$primary_synonymous %>%
    
    dplyr::transmute(
      
      requested_gene,
      
      variant_id,
      
      primary_class = "Synonymous"
    )
)

primary_qc <- primary_ids %>%
  
  dplyr::mutate(
    
    recovered = paste(
      
      requested_gene,
      
      variant_id
      
    ) %in% paste(
      
      optimised$requested_gene,
      
      optimised$variant_id
    )
  ) %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    primary_class
  ) %>%
  
  dplyr::summarise(
    
    n_original = dplyr::n(),
    
    n_recovered =
      sum(recovered),
    
    n_missing =
      sum(!recovered),
    
    .groups = "drop"
  )

cat("\nCHECK 5: PRIMARY VARIANT RECOVERY\n")

print(
  
  primary_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 15. Overall validation
#
# Interval bookkeeping is now explicitly included
# in the final validation flag.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    length(TARGET_GENES),
  
  n_intervals =
    sum(batch_qc$n_intervals),
  
  n_batches =
    nrow(batch_qc),
  
  n_original_candidates =
    nrow(original),
  
  n_optimised_candidates =
    nrow(optimised),
  
  n_missing_candidates =
    nrow(missing),
  
  n_unexpected_candidates =
    nrow(unexpected),
  
  n_annotation_fields =
    nrow(annotation_qc),
  
  n_annotation_field_mismatches =
    sum(!annotation_qc$identical_values),
  
  n_boundary_variants =
    nrow(boundary_qc),
  
  n_boundary_variants_recovered =
    sum(boundary_qc$recovered),
  
  n_primary_variants =
    nrow(primary_ids),
  
  n_primary_variants_recovered =
    sum(primary_qc$n_recovered),
  
  independent_remote_retrieval_verified =
    
    nrow(original) == nrow(optimised) &
    
    nrow(missing) == 0L &
    
    nrow(unexpected) == 0L &
    
    all(annotation_qc$identical_values) &
    
    all(boundary_qc$recovered) &
    
    all(primary_qc$n_missing == 0L) &
    
    all(interval_count_qc$interval_counts_match) &
    
    sum(batch_qc$n_intervals) == 126L &
    
    nrow(batch_qc) == 13L
)

cat("\nCHECK 6: OVERALL REMOTE RETRIEVAL VALIDATION\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 16. Preserve all outputs before final assertion
# ------------------------------------------------------------

outputs <- list(
  
  "06_optimised_pilot_batch_qc.csv" =
    batch_qc,
  
  "06_optimised_pilot_interval_count_qc.csv" =
    interval_count_qc,
  
  "06_optimised_pilot_identity_qc.csv" =
    identity_summary,
  
  "06_optimised_pilot_annotation_qc.csv" =
    annotation_qc,
  
  "06_optimised_pilot_boundary_qc.csv" =
    boundary_qc,
  
  "06_optimised_pilot_primary_qc.csv" =
    primary_qc,
  
  "06_optimised_pilot_missing_variants.csv" =
    missing,
  
  "06_optimised_pilot_unexpected_variants.csv" =
    unexpected,
  
  "06_optimised_pilot_validation_summary.csv" =
    validation_summary
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_optimised_pilot.rds"
)

helper_env$save_checkpoint(
  
  list(
    
    parser_md5 = parser_md5,
    
    extraction_md5 = extraction_md5,
    
    interval_cache_md5 =
      interval_cache_md5,
    
    variants = optimised,
    
    batch_qc = batch_qc,
    
    interval_count_qc =
      interval_count_qc,
    
    identity_summary =
      identity_summary,
    
    annotation_qc =
      annotation_qc,
    
    boundary_qc =
      boundary_qc,
    
    primary_qc =
      primary_qc,
    
    missing_variants =
      missing,
    
    unexpected_variants =
      unexpected,
    
    validation_summary =
      validation_summary
  ),
  
  output_cache
)

# ------------------------------------------------------------
# 17. Final sign-off
# ------------------------------------------------------------

stopifnot(
  
  validation_summary$
    independent_remote_retrieval_verified,
  
  nrow(optimised) == 5106L,
  
  sum(batch_qc$n_intervals) == 126L,
  
  nrow(batch_qc) == 13L,
  
  nrow(annotation_qc) == 63L,
  
  sum(primary_qc$n_recovered) == 3518L,
  
  sum(boundary_qc$recovered) == 2L,
  
  all(interval_count_qc$interval_counts_match),
  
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

cat("\n============================================\n")

cat("OPTIMISED REMOTE PILOT VALIDATION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nGenes:",
  
  length(TARGET_GENES),
  
  "\n"
)

cat(
  
  "Validated retrieval intervals:",
  
  sum(batch_qc$n_intervals),
  
  "\n"
)

cat(
  
  "Validated retrieval batches:",
  
  nrow(batch_qc),
  
  "\n"
)

cat(
  
  "Original candidates:",
  
  nrow(original),
  
  "\n"
)

cat(
  
  "Optimised candidates:",
  
  nrow(optimised),
  
  "\n"
)

cat(
  
  "All candidate identities and annotations match.\n"
)

cat(
  
  "Both boundary-spanning deletions recovered.\n"
)

cat(
  
  "Output cache:",
  
  output_cache,
  
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
