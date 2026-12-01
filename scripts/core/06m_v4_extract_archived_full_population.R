
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06m: FULL ARCHIVED GNOMAD V4.1 EXTRACTION
#
# Population:
#   32 discordant genes
#   328 background genes
#   360 frozen representative Ensembl transcripts
#
# Reference:
#   GRCh38
#   GENCODE v39 / Ensembl 105
#   Archived gnomAD v4.1 exomes
#
# Retrieval:
#   Validated exon-centred intervals
#   Reference-span overlap
#   Batches of 10 intervals
#   Gene-level checkpoints
#
# Preserve all candidate pLoF and synonymous records.
# Final analytical eligibility is applied separately.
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

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_full_population"
)

CHECKPOINT_DIR <- file.path(
  RAW_DIR,
  "checkpoints"
)

INDEX_DIR <- file.path(
  RAW_DIR,
  "indices"
)

HEADER_DIR <- file.path(
  RAW_DIR,
  "headers"
)

FAILED_DIR <- file.path(
  RAW_DIR,
  "failed_batches"
)

PILOT_RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_optimised_pilot"
)

ORIGINAL_INDEX_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_three_gene_pilot",
  "indices"
)

for (p in c(
  RAW_DIR,
  CHECKPOINT_DIR,
  INDEX_DIR,
  HEADER_DIR,
  FAILED_DIR
)) {
  
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

PARSER_FILE <-
  "scripts/core/06e_parse_archived_vep.R"

EXTRACTION_FILE <-
  "scripts/core/06g_extract_archived_three_gene_pilot.R"

VALIDATION_FILE <-
  "scripts/core/06l_validate_optimised_pilot_retrieval.R"

BATCH_SIZE <- 10L

MAX_ATTEMPTS <- 3L

PILOT_GENES <- c(
  "CHD4",
  "KMT2C",
  "HDAC4"
)

options(timeout = 600)

stopifnot(
  
  file.exists(PARSER_FILE),
  
  file.exists(EXTRACTION_FILE),
  
  file.exists(VALIDATION_FILE)
)

# ------------------------------------------------------------
# 2. Load validated reference resources
# ------------------------------------------------------------

pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_three_gene_pilot.rds"
  )
)

validated_parser <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_validated_pilot.rds"
  )
)

optimised_pilot <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_optimised_pilot.rds"
  )
)

interval_cache_path <- file.path(
  CACHE_DIR,
  "06_archived_extraction_intervals.rds"
)

interval_cache <- readRDS(
  interval_cache_path
)

reference <- readRDS(
  file.path(
    CACHE_DIR,
    "06_gencode_v39_transcript_annotation.rds"
  )
)

stopifnot(
  
  optimised_pilot$validation_summary$
    independent_remote_retrieval_verified,
  
  optimised_pilot$validation_summary$
    n_intervals == 126L,
  
  optimised_pilot$validation_summary$
    n_annotation_field_mismatches == 0L,
  
  nrow(optimised_pilot$variants) == 5106L,
  
  nrow(reference$architecture) == 360L,
  
  all(reference$architecture$CDS_difference == 0),
  
  nrow(interval_cache$intervals) == 7442L,
  
  interval_cache$validation$
    all_candidate_spans_covered
)

architecture <- reference$architecture

intervals <- interval_cache$intervals

EXPECTED_COLUMNS <- names(
  optimised_pilot$variants
)

EXPECTED_VEP_FIELDS <- validated_parser$vep_fields

stopifnot(
  
  length(EXPECTED_COLUMNS) == 63L,
  
  length(EXPECTED_VEP_FIELDS) == 46L
)

# ------------------------------------------------------------
# 3. Construct full-population transcript targets
#
# Match the target structure used by the validated
# archived pilot parser.
# ------------------------------------------------------------

targets <- architecture %>%
  
  dplyr::transmute(
    
    gene,
    
    gene_id = stable_gene_id,
    
    group,
    
    transcript = stable_transcript,
    
    cds_length,
    
    plof_obs,
    
    syn_obs,
    
    returned_transcript =
      stable_transcript,
    
    returned_gene_id =
      stable_gene_id,
    
    transcript_version =
      archived_transcript_id,
    
    chrom = chromosome,
    
    chromosome,
    
    start = transcript_start,
    
    stop = transcript_end,
    
    strand,
    
    reference_genome = "GRCh38",
    
    region_start = transcript_start,
    
    region_end = transcript_end
  )

stopifnot(
  
  nrow(targets) == 360L,
  
  !anyDuplicated(targets$gene),
  
  !anyDuplicated(targets$transcript),
  
  sum(targets$group == "Discordant") == 32L,
  
  sum(targets$group == "Background") == 328L,
  
  all(targets$start <= targets$stop),
  
  setequal(
    targets$gene,
    intervals$gene
  )
)

# ------------------------------------------------------------
# 4. Load previously validated helper functions
#
# Do not execute earlier extraction scripts.
# ------------------------------------------------------------

helper_env <- new.env(
  parent = globalenv()
)

PARSER_V4_FILE <-
  "scripts/core/06e_v4_parse_archived_vep.R"

stopifnot(file.exists(PARSER_V4_FILE))

sys.source(
  PARSER_V4_FILE,
  envir = helper_env
)

load_helpers <- function(
    path,
    required,
    envir
) {
  
  loaded <- character()
  
  for (expr in parse(file = path)) {
    
    if (
      
      is.call(expr) &&
      
      length(expr) == 3L &&
      
      identical(
        expr[[1]],
        as.name("<-")
      ) &&
      
      is.symbol(expr[[2]]) &&
      
      as.character(expr[[2]]) %in% required &&
      
      is.call(expr[[3]]) &&
      
      identical(
        expr[[3]][[1]],
        as.name("function")
      )
      
    ) {
      
      eval(
        expr,
        envir = envir
      )
      
      loaded <- c(
        loaded,
        as.character(expr[[2]])
      )
    }
  }
  
  stopifnot(
    
    setequal(loaded, required),
    
    !anyDuplicated(loaded)
  )
  
  loaded
}

loaded_helpers <- load_helpers(
  
  path = EXTRACTION_FILE,
  
  required = c(
    
    "strip_version",
    
    "save_checkpoint",
    
    "make_vcf_url",
    
    "get_source_metadata",
    
    "get_index",
    
    "get_vep_fields",
    
    "has_consequence",
    
    "parse_chunk"
  ),
  
  envir = helper_env
)

loaded_validation_helpers <- load_helpers(
  
  path = VALIDATION_FILE,
  
  required =
    "validate_checkpoint_batch_qc",
  
  envir = helper_env
)

helper_env$INDEX_DIR <- INDEX_DIR

helper_env$EXPECTED_VEP_FIELDS <-
  EXPECTED_VEP_FIELDS

helper_env$PLOF_CSQS <- c(
  
  "stop_gained",
  
  "frameshift_variant",
  
  "splice_acceptor_variant",
  
  "splice_donor_variant"
)

parser_md5 <- unname(
  tools::md5sum(PARSER_FILE)
)



active_parser_md5 <- unname(
  tools::md5sum(PARSER_V4_FILE)
)

parser_v4_validation <- readRDS(

  file.path(

    CACHE_DIR,

    "06_archived_vep_parser_v4_validation.rds"
  )
)

checkpoint_revalidation <- readRDS(

  file.path(

    CACHE_DIR,

    "06_archived_vep_parser_v4_integration.rds"
  )
)

parser_lineage <-
  checkpoint_revalidation$parser_lineage

historical_parser_md5 <- unname(

  parser_lineage[c("v1", "v2", "v3")]
)

parser_paths <- c(

  v1 = "scripts/core/06e_parse_archived_vep.R",

  v2 = "scripts/core/06e_v2_parse_archived_vep.R",

  v3 = "scripts/core/06e_v3_parse_archived_vep.R",

  v4 = PARSER_V4_FILE
)

observed_lineage <- setNames(

  unname(tools::md5sum(parser_paths)),

  names(parser_paths)
)

stopifnot(

  identical(
    helper_env$PARSER_VERSION,
    "4.0"
  ),

  identical(
    observed_lineage,
    parser_lineage
  ),

  identical(
    parser_lineage,
    parser_v4_validation$parser_lineage
  ),

  identical(
    active_parser_md5,
    parser_lineage[["v4"]]
  ),

  identical(
    parser_md5,
    parser_lineage[["v1"]]
  ),

  isTRUE(
    parser_v4_validation$validation_summary$
      parser_v4_validated
  ),

  isTRUE(
    parser_v4_validation$validation_summary$
      original_algorithm_unchanged
  ),

  isTRUE(
    checkpoint_revalidation$validation_summary$
      all_completed_checkpoints_validated
  ),

  isTRUE(
    checkpoint_revalidation$validation_summary$
      original_checkpoints_preserved
  ),

  identical(

    unname(tools::md5sum(EXTRACTION_FILE)),

    checkpoint_revalidation$extraction_md5
  ),

  identical(

    unname(tools::md5sum(VALIDATION_FILE)),

    checkpoint_revalidation$validation_md5
  ),

  parser_v4_validation$validation_summary$
    n_roundtrip_failures == 0L,

  checkpoint_revalidation$validation_summary$
    n_annotation_field_mismatches == 0L,

  checkpoint_revalidation$validation_summary$
    n_checkpoints_modified == 0L,

  nrow(checkpoint_revalidation$checkpoint_qc) == 79L,

  !anyDuplicated(
    checkpoint_revalidation$checkpoint_qc$gene
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      exact_candidate_equivalence
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      raw_candidates_identical
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      original_parser_md5 %in%
      historical_parser_md5
  ),

  all(
    checkpoint_revalidation$checkpoint_qc$
      revalidation_parser_md5 ==
      active_parser_md5
  )
)

cat("\nPARSER V4 LINEAGE VALIDATED\n")

print(parser_lineage)

cat(

  "Historical checkpoints validated:",

  nrow(checkpoint_revalidation$checkpoint_qc),

  "\n"
)

extraction_md5 <- unname(
  tools::md5sum(EXTRACTION_FILE)
)

validation_md5 <- unname(
  tools::md5sum(VALIDATION_FILE)
)

interval_cache_md5 <- unname(
  tools::md5sum(interval_cache_path)
)

stopifnot(
  
  identical(
    parser_md5,
    pilot$parser_md5
  ),
  
  identical(
    parser_md5,
    optimised_pilot$parser_md5
  ),
  
  identical(
    extraction_md5,
    optimised_pilot$extraction_md5
  ),
  
  identical(
    interval_cache_md5,
    optimised_pilot$interval_cache_md5
  )
)

cat("\nCHECK 1: FULL-POPULATION INPUTS\n")

print(
  targets %>%
    dplyr::count(group)
)

cat(
  "Retrieval intervals:",
  nrow(intervals),
  "\n"
)

cat(
  "Validated helpers loaded:",
  length(loaded_helpers) +
    length(loaded_validation_helpers),
  "\n"
)

# ------------------------------------------------------------
# 5. Copy existing pilot chromosome indices
#
# Retain original downloaded files unchanged.
# ------------------------------------------------------------

existing_indices <- list.files(
  
  ORIGINAL_INDEX_DIR,
  
  pattern = "\\.tbi$",
  
  full.names = TRUE
)

for (p in existing_indices) {
  
  destination <- file.path(
    
    INDEX_DIR,
    
    basename(p)
  )
  
  if (!file.exists(destination)) {
    
    copied <- file.copy(
      
      p,
      
      destination,
      
      overwrite = FALSE
    )
    
    stopifnot(copied)
  }
  
  stopifnot(
    
    identical(
      
      unname(tools::md5sum(p)),
      
      unname(tools::md5sum(destination))
    )
  )
}

# ------------------------------------------------------------
# 6. Define extraction manifest
# ------------------------------------------------------------

make_manifest <- function(
    target,
    gene_intervals,
    source_metadata,
    index_md5
) {
  
  list(
    
    release = "4.1",
    
    dataset = "exomes",
    
    reference = "GRCh38",
    
    gene = target$gene[[1]],
    
    transcript = target$transcript[[1]],
    
    target = target,
    
    source = source_metadata,
    
    index_md5 = index_md5,
    
    parser_md5 = active_parser_md5,
    
    extraction_md5 = extraction_md5,
    
    validation_md5 = validation_md5,
    
    interval_cache_md5 =
      interval_cache_md5,
    
    batch_size = BATCH_SIZE,
    
    intervals = gene_intervals
  )
}

# ------------------------------------------------------------
# 7. Validate candidate identities and annotations
# ------------------------------------------------------------

validate_candidates <- function(
    variants,
    target
) {
  
  stopifnot(
    
    identical(
      names(variants),
      EXPECTED_COLUMNS
    ),
    
    !anyDuplicated(
      variants$variant_id
    )
  )
  
  if (nrow(variants) == 0L) {
    
    return(invisible(TRUE))
  }
  
  stopifnot(
    
    all(
      variants$requested_gene ==
        target$gene[[1]]
    ),
    
    all(
      variants$requested_transcript ==
        target$transcript[[1]]
    ),
    
    all(
      variants$group ==
        target$group[[1]]
    ),
    
    all(
      variants$chrom ==
        target$chromosome[[1]]
    ),
    
    all(
      
      helper_env$strip_version(
        variants$Feature
      ) ==
        target$transcript[[1]]
    ),
    
    all(
      
      helper_env$strip_version(
        variants$Gene
      ) ==
        target$gene_id[[1]]
    ),
    
    all(
      as.character(
        variants$ALLELE_NUM
      ) == "1"
    ),
    
    all(!is.na(variants$pos)),
    
    all(variants$pos > 0L)
  )
  
  invisible(TRUE)
}

# ------------------------------------------------------------
# 8. Checkpoint paths
# ------------------------------------------------------------

gene_checkpoint_path <- function(target) {
  
  file.path(
    
    CHECKPOINT_DIR,
    
    paste0(
      
      target$gene[[1]],
      
      "_",
      
      target$transcript[[1]],
      
      ".rds"
    )
  )
}

# ------------------------------------------------------------
# 9. Retrieve a remote Tabix batch with bounded retries
#
# Retry remote retrieval only.
# Do not retry parser failures or invalid annotations.
# ------------------------------------------------------------

fetch_batch <- function(
    tbx,
    ranges,
    gene_symbol,
    batch_number
) {
  
  errors <- character()
  
  for (attempt in seq_len(MAX_ATTEMPTS)) {
    
    response <- tryCatch(
      
      Rsamtools::scanTabix(
        
        tbx,
        
        param = ranges
      ),
      
      error = function(e) e
    )
    
    if (!inherits(response, "error")) {
      
      stopifnot(
        
        length(response) ==
          length(ranges)
      )
      
      return(response)
    }
    
    errors <- c(
      
      errors,
      
      conditionMessage(response)
    )
    
    cat(
      
      "\n[RETRIEVAL ERROR]",
      
      gene_symbol,
      
      "| batch", batch_number,
      
      "| attempt", attempt,
      
      "\n",
      
      conditionMessage(response),
      
      "\n"
    )
    
    if (attempt < MAX_ATTEMPTS) {
      
      Sys.sleep(
        2^attempt
      )
    }
  }
  
  stop(
    
    "Remote retrieval failed for ",
    
    gene_symbol,
    
    ", batch ",
    
    batch_number,
    
    "\n",
    
    paste(errors, collapse = "\n"),
    
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 10. Extract one gene
#
# Reuse validated pilot checkpoints when possible.
# Otherwise retrieve all exon-centred intervals.
# ------------------------------------------------------------



validate_resume_manifest <- function(
    previous,
    manifest,
    checkpoint_path,
    target
) {

  stopifnot(
    isTRUE(previous$complete)
  )

  gene_symbol <- target$gene[[1]]

  recorded_parser <-
    previous$manifest$parser_md5

  # ----------------------------------------------------------
  # Case A: Checkpoint created directly using parser v3
  # ----------------------------------------------------------

  if (
    identical(
      recorded_parser,
      active_parser_md5
    )
  ) {

    stopifnot(
      identical(
        previous$manifest,
        manifest
      )
    )

    return(invisible(TRUE))
  }

  # ----------------------------------------------------------
  # Case B: Historical parser checkpoint
  # ----------------------------------------------------------

  stopifnot(

    length(recorded_parser) == 1L,

    recorded_parser %in%
      historical_parser_md5
  )

  expected_legacy_manifest <- manifest

  expected_legacy_manifest$parser_md5 <-
    recorded_parser

  stopifnot(

    identical(
      previous$manifest,
      expected_legacy_manifest
    )
  )

  # ----------------------------------------------------------
  # Case B1: Independently validated original pilot
  # ----------------------------------------------------------

  if (gene_symbol %in% PILOT_GENES) {

    pilot_checkpoint <- readRDS(
      file.path(
        PILOT_RAW_DIR,
        paste0(
          gene_symbol,
          "_optimised_pilot.rds"
        )
      )
    )

    expected <- optimised_pilot$variants %>%
      dplyr::filter(
        requested_gene == gene_symbol
      ) %>%
      dplyr::arrange(variant_id)

    observed <- previous$variants %>%
      dplyr::arrange(variant_id)

    stopifnot(

      identical(
        recorded_parser,
        parser_lineage[["v1"]]
      ),

      identical(
        previous$variants,
        pilot_checkpoint$variants
      ),

      identical(
        previous$raw_candidate_records,
        pilot_checkpoint$raw_candidate_records
      ),

      identical(
        previous$batch_qc,
        pilot_checkpoint$batch_qc
      ),

      identical(
        observed,
        expected
      ),

      identical(
        pilot_checkpoint$manifest$parser_md5,
        parser_lineage[["v1"]]
      ),

      identical(
        previous$retrieval_origin,
        "Independently validated pilot"
      )
    )

    cat(
      "[LEGACY PILOT VERIFIED]",
      gene_symbol,
      "\n"
    )

    return(invisible(TRUE))
  }

  # ----------------------------------------------------------
  # Case B2: Revalidated historical full-population checkpoint
  #
  # Works for both v1 and v2 historical checkpoints.
  # ----------------------------------------------------------

  q <- checkpoint_revalidation$checkpoint_qc

  q <- q[
    q$gene == gene_symbol &
      q$transcript == target$transcript[[1]],
    ,
    drop = FALSE
  ]

  stopifnot(

    nrow(q) == 1L,

    isTRUE(
      q$exact_candidate_equivalence
    ),

    isTRUE(
      q$raw_candidates_identical
    ),

    q$n_missing == 0L,

    q$n_unexpected == 0L,

    q$n_annotation_mismatches == 0L,

    q$n_annotation_fields == 63L,

    q$n_original_candidates ==
      nrow(previous$variants),

    q$n_reparsed_candidates ==
      nrow(previous$variants),

    identical(
      q$original_parser_md5[[1]],
      recorded_parser
    ),

    identical(
      q$revalidation_parser_md5[[1]],
      active_parser_md5
    ),

    identical(
      normalizePath(
        q$checkpoint_path[[1]],
        mustWork = TRUE
      ),
      normalizePath(
        checkpoint_path,
        mustWork = TRUE
      )
    ),

    identical(
      unname(
        tools::md5sum(checkpoint_path)
      ),
      q$checkpoint_md5[[1]]
    )
  )

  recorded_version <- names(parser_lineage)[
    match(
      recorded_parser,
      parser_lineage
    )
  ]

  cat(
    "[LEGACY CHECKPOINT VERIFIED]",
    gene_symbol,
    "| original parser:", recorded_version,
    "| validated against: v4",
    "\n"
  )

  invisible(TRUE)
}

extract_gene <- function(
    target,
    tbx,
    source_metadata,
    index,
    vep_fields
) {
  
  gene_symbol <- target$gene[[1]]
  
  chromosome <- target$chromosome[[1]]
  
  r <- intervals %>%
    
    dplyr::filter(
      
      gene == gene_symbol
    ) %>%
    
    dplyr::arrange(
      
      interval_start
    )
  
  stopifnot(
    
    nrow(r) > 0L,
    
    all(
      r$chromosome == chromosome
    ),
    
    all(
      r$transcript ==
        target$transcript[[1]]
    )
  )
  
  manifest <- make_manifest(
    
    target = target,
    
    gene_intervals = r,
    
    source_metadata = source_metadata,
    
    index_md5 = index$md5
  )
  
  checkpoint_path <-
    gene_checkpoint_path(target)
  
  # ----------------------------------------------------------
  # 10a. Resume a completed full-population checkpoint
  # ----------------------------------------------------------
  
  if (file.exists(checkpoint_path)) {
    
    previous <- readRDS(
      checkpoint_path
    )
    
    validate_resume_manifest(
  previous = previous,
  manifest = manifest,
  checkpoint_path = checkpoint_path,
  target = target
)
    
    validate_candidates(
      
      previous$variants,
      
      target
    )
    
    checked <-
      helper_env$validate_checkpoint_batch_qc(
        
        checkpoint = previous,
        
        gene_symbol = gene_symbol
      )
    
    stopifnot(
      
      !checked$repaired,
      
      checked$n_intervals ==
        nrow(r),
      
      length(previous$raw_candidate_records) ==
        nrow(previous$variants)
    )
    
    cat(
      
      "[RESUME]",
      
      gene_symbol,
      
      "| candidates:",
      
      nrow(previous$variants),
      
      "\n"
    )
    
    return(previous)
  }
  
  # ----------------------------------------------------------
  # 10b. Reuse independently validated pilot genes
  # ----------------------------------------------------------
  
  if (gene_symbol %in% PILOT_GENES) {
    
    previous <- readRDS(
      
      file.path(
        
        PILOT_RAW_DIR,
        
        paste0(
          
          gene_symbol,
          
          "_optimised_pilot.rds"
        )
      )
    )
    
    stopifnot(
      
      identical(
        
        previous$manifest$source,
        
        source_metadata
      ),
      
      identical(
        
        previous$manifest$index_md5,
        
        index$md5
      ),
      
      identical(
        
        previous$manifest$parser_md5,
        
        parser_md5
      ),
      
      identical(
        
        previous$manifest$extraction_md5,
        
        extraction_md5
      ),
      
      identical(
        
        previous$manifest$interval_cache_md5,
        
        interval_cache_md5
      ),
      
      identical(
        
        previous$manifest$intervals,
        
        r
      ),
      
      previous$manifest$batch_size ==
        BATCH_SIZE
    )
    
    validate_candidates(
      
      previous$variants,
      
      target
    )
    
    checked <-
      helper_env$validate_checkpoint_batch_qc(
        
        checkpoint = previous,
        
        gene_symbol = gene_symbol
      )
    
    stopifnot(
      
      !checked$repaired,
      
      checked$n_intervals ==
        nrow(r)
    )
    
    # Verify exact equivalence to the combined
    # independently validated pilot dataset.
    
    expected <- optimised_pilot$variants %>%
      
      dplyr::filter(
        
        requested_gene == gene_symbol
      ) %>%
      
      dplyr::arrange(variant_id)
    
    observed <- previous$variants %>%
      
      dplyr::arrange(variant_id)
    
    stopifnot(
      
      identical(expected, observed)
    )
    
    previous$manifest <- manifest

previous$manifest$parser_md5 <-
  parser_md5
    
    previous$complete <- TRUE
    
    previous$retrieval_origin <-
      "Independently validated pilot"
    
    helper_env$save_checkpoint(
      
      previous,
      
      checkpoint_path
    )
    
    cat(
      
      "[REUSE PILOT]",
      
      gene_symbol,
      
      "| candidates:",
      
      nrow(previous$variants),
      
      "\n"
    )
    
    return(previous)
  }
  
  # ----------------------------------------------------------
  # 10c. Fresh remote extraction
  # ----------------------------------------------------------
  
  batches <- split(
    
    seq_len(nrow(r)),
    
    ceiling(
      
      seq_len(nrow(r)) /
        BATCH_SIZE
    )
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
  
  # Preserve a correctly typed zero-row template.
  # Some highly constrained genes may have no
  # candidate pLoF variants, or no candidates at all.
  
  empty_variants <-
    optimised_pilot$variants[0, , drop = FALSE]
  
  cat(
    
    "\n[GENE]",
    
    gene_symbol,
    
    "| intervals:", nrow(r),
    
    "| batches:", length(batches),
    
    "\n"
  )
  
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
    
    retrieved <- fetch_batch(
      
      tbx = tbx,
      
      ranges = ranges,
      
      gene_symbol = gene_symbol,
      
      batch_number = j
    )
    
    records <- unlist(
      
      retrieved,
      
      use.names = FALSE
    )
    
    n_returned <- length(records)
    
    records <- unique(records)
    
    n_unique_records <- length(records)
    
    if (n_unique_records == 0L) {
      
      variant_parts[[j]] <-
        empty_variants
      
      raw_parts[[j]] <-
        character()
      
      batch_qc[[j]] <- tibble::tibble(
        
        gene = gene_symbol,
        
        batch = j,
        
        n_intervals = length(batches[[j]]),
        
        n_returned_records = 0L,
        
        n_unique_records = 0L,
        
        n_duplicate_records = 0L,
        
        n_anchor_outside = 0L,
        
        n_candidates = 0L
      )
      
      next
    }
    
    # --------------------------------------------------------
    # Validate genomic overlap using full REF spans
    # --------------------------------------------------------
    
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
      
      all(record_chrom == chromosome),
      
      all(nchar(ref) > 0L)
    )
    
    record_ranges <- IRanges::IRanges(
      
      start = pos,
      
      width = nchar(ref)
    )
    
    batch_ranges <- IRanges::IRanges(
      
      start = batch$interval_start,
      
      end = batch$interval_end
    )
    
    overlap_hits <- IRanges::findOverlaps(
      
      record_ranges,
      
      batch_ranges
    )
    
    overlapping <- seq_along(records) %in%
      
      S4Vectors::queryHits(
        overlap_hits
      )
    
    stopifnot(
      all(overlapping)
    )
    
    anchor_hits <- IRanges::findOverlaps(
      
      IRanges::IRanges(
        
        start = pos,
        
        width = 1L
      ),
      
      batch_ranges
    )
    
    anchor_inside <- seq_along(records) %in%
      
      S4Vectors::queryHits(
        anchor_hits
      )
    
    # --------------------------------------------------------
    # Parse using the validated archived VEP parser.
    #
    # Do not apply POS ownership to discontinuous
    # exon-centred retrieval intervals.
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
        
        failure_path <- file.path(
          
          FAILED_DIR,
          
          paste0(
            
            gene_symbol,
            
            "_",
            
            target$transcript[[1]],
            
            "_batch_",
            
            j,
            
            ".rds"
          )
        )
        
        saveRDS(
          
          list(
            
            target = target,
            
            manifest = manifest,
            
            batch = batch,
            
            error = conditionMessage(e),
            
            raw_records = records
          ),
          
          failure_path
        )
        
        stop(
          
          conditionMessage(e),
          
          "\nFailed batch preserved at: ",
          
          failure_path,
          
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
    
    candidates <- result$variants
    
    if (nrow(candidates) == 0L) {
      
      candidates <- empty_variants
    }
    
    validate_candidates(
      
      candidates,
      
      target
    )
    
    variant_parts[[j]] <- candidates
    
    raw_parts[[j]] <-
      result$raw_candidate_records
    
    batch_qc[[j]] <- tibble::tibble(
      
      gene = gene_symbol,
      
      batch = j,
      
      n_intervals = length(batches[[j]]),
      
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
        nrow(candidates)
    )
    
    cat(
      
      "  Batch", j, "/", length(batches),
      
      "| records:", n_unique_records,
      
      "| candidates:", nrow(candidates),
      
      "| anchors outside:", sum(!anchor_inside),
      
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
  # 10d. Deduplicate across batches
  # ----------------------------------------------------------
  
  combined <- dplyr::bind_rows(
    
    empty_variants,
    
    dplyr::bind_rows(variant_parts)
  )
  
  n_before_deduplication <-
    nrow(combined)
  
  combined <- dplyr::distinct(
    combined
  )
  
  validate_candidates(
    
    combined,
    
    target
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
    
    complete = TRUE,
    
    retrieval_origin =
      "Full-population remote retrieval",
    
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
  
  checked <-
    helper_env$validate_checkpoint_batch_qc(
      
      checkpoint = result,
      
      gene_symbol = gene_symbol
    )
  
  stopifnot(
    
    !checked$repaired,
    
    checked$n_intervals ==
      nrow(r)
  )
  
  result <- checked$checkpoint
  
  helper_env$save_checkpoint(
    
    result,
    
    checkpoint_path
  )
  
  cat(
    
    "[SAVED]",
    
    gene_symbol,
    
    "| candidates:", nrow(combined),
    
    "\n"
  )
  
  result
}

# ------------------------------------------------------------
# 11. Chromosome order
#
# Use one open Tabix connection per chromosome.
# Preserve gene-level checkpoints.
# ------------------------------------------------------------

chromosome_order <- c(
  
  paste0("chr", 1:22),
  
  "chrX",
  
  "chrY",
  
  "chrM"
)

stopifnot(
  
  all(
    
    targets$chromosome %in%
      chromosome_order
  )
)

targets <- targets %>%
  
  dplyr::mutate(
    
    chromosome_rank = match(
      
      chromosome,
      
      chromosome_order
    )
  ) %>%
  
  dplyr::arrange(
    
    chromosome_rank,
    
    start,
    
    gene
  )

chromosomes <- unique(
  targets$chromosome
)

cat("\nCHECK 2: EXTRACTION PLAN\n")

print(
  
  targets %>%
    
    dplyr::count(
      
      chromosome,
      
      name = "n_genes"
    ),
  
  n = Inf
)

# ------------------------------------------------------------
# 12. Record extraction progress
# ------------------------------------------------------------

progress_path <- file.path(
  
  QC_DIR,
  
  "06_full_population_extraction_progress.csv"
)

failure_path <- file.path(
  
  QC_DIR,
  
  "06_full_population_extraction_failures.csv"
)

progress <- tibble::tibble(
  
  gene = character(),
  
  transcript = character(),
  
  chromosome = character(),
  
  group = character(),
  
  status = character(),
  
  retrieval_origin = character(),

parser_md5_used = character(),

parser_version_used = character(),

checkpoint_validation_mode = character(),
  
  n_intervals = integer(),
  
  n_batches = integer(),
  
  n_candidates = integer(),
  
  checkpoint_path = character()
)

failures <- tibble::tibble(
  
  gene = character(),
  
  transcript = character(),
  
  chromosome = character(),
  
  error = character()
)

write_progress <- function() {
  
  readr::write_csv(
    
    progress,
    
    progress_path
  )
  
  readr::write_csv(
    
    failures,
    
    failure_path
  )
}

# ------------------------------------------------------------
# 13. Process a single chromosome
# ------------------------------------------------------------

process_chromosome <- function(chromosome) {
  
  chr_targets <- targets %>%
    
    dplyr::filter(
      
      .data$chromosome ==
        .env$chromosome
    )
  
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
  
  stopifnot(
    
    identical(
      
      vep_fields,
      
      EXPECTED_VEP_FIELDS
    )
  )
  
  writeLines(
    
    header,
    
    file.path(
      
      HEADER_DIR,
      
      paste0(
        
        chromosome,
        
        "_vcf_header.txt"
      )
    )
  )
  
  cat("\n====================================\n")
  
  cat("CHROMOSOME:", chromosome, "\n")
  
  cat("GENES:", nrow(chr_targets), "\n")
  
  cat("====================================\n")
  
  for (i in seq_len(nrow(chr_targets))) {
    
    target <- chr_targets[
      
      i,
      
      ,
      
      drop = FALSE
    ]
    
    gene_symbol <- target$gene[[1]]
    
    cat(
      
      "\n[PROGRESS]",
      
      nrow(progress) + 1L,
      
      "/",
      
      nrow(targets),
      
      "|",
      
      gene_symbol,
      
      "\n"
    )
    
    result <- tryCatch(
      
      extract_gene(
        
        target = target,
        
        tbx = tbx,
        
        source_metadata =
          source_metadata,
        
        index = index,
        
        vep_fields = vep_fields
      ),
      
      error = function(e) e
    )
    
    if (inherits(result, "error")) {
      
      failures <<- dplyr::bind_rows(
        
        failures,
        
        tibble::tibble(
          
          gene = gene_symbol,
          
          transcript =
            target$transcript[[1]],
          
          chromosome = chromosome,
          
          error =
            conditionMessage(result)
        )
      )
      
      write_progress()
      
      # Fail explicitly.
      # Never silently omit a gene or replace
      # a failed extraction with a zero count.
      
      stop(
        
        "Extraction stopped at ",
        
        gene_symbol,
        
        "\n",
        
        conditionMessage(result),
        
        "\nCompleted checkpoints retained.",
        
        call. = FALSE
      )
    }
    
    progress <<- dplyr::bind_rows(
      
      progress,
      
      tibble::tibble(
        
        gene = gene_symbol,
        
        transcript =
          target$transcript[[1]],
        
        chromosome = chromosome,
        
        group = target$group[[1]],
        
        status = "Complete",
        
        retrieval_origin =
  result$retrieval_origin,

parser_md5_used =
  result$manifest$parser_md5,

parser_version_used =
  names(parser_lineage)[
    match(
      result$manifest$parser_md5,
      parser_lineage
    )
  ],
        
        
checkpoint_validation_mode = {

  if (

    identical(

      result$manifest$parser_md5,

      active_parser_md5
    )

  ) {

    "Direct extraction with v4"

  } else if (

    result$retrieval_origin ==
      "Independently validated pilot"

  ) {

    "Independent pilot regression"

  } else {

    q <- checkpoint_revalidation$checkpoint_qc

    mode <- q$validation_mode[

      q$gene == gene_symbol &

        q$transcript ==
          target$transcript[[1]]
    ]

    stopifnot(length(mode) == 1L)

    mode
  }
},

n_intervals = as.integer(
  sum(result$batch_qc$n_intervals)
),
        
        n_batches =
          as.integer(
            nrow(result$batch_qc)
          ),
        
        n_candidates =
          as.integer(
            nrow(result$variants)
          ),
        
        checkpoint_path =
          gene_checkpoint_path(target)
      )
    )
    
    write_progress()
    
    rm(result)
    
    if (i %% 10L == 0L) {
      
      invisible(gc())
    }
  }
  
  invisible(TRUE)
}

# ------------------------------------------------------------
# 14. Run full-population extraction
# ------------------------------------------------------------

for (chromosome in chromosomes) {
  
  process_chromosome(
    chromosome
  )
  
  invisible(gc())
}

stopifnot(
  
  nrow(progress) == 360L,
  
  !anyDuplicated(progress$gene),
  
  setequal(
    progress$gene,
    targets$gene
  ),
  
  all(progress$status == "Complete"),
  
  nrow(failures) == 0L,
  
  sum(progress$n_intervals) == 7442L,
  
  all(file.exists(progress$checkpoint_path))
)



stopifnot(

  !anyNA(progress$parser_md5_used),

  !anyNA(progress$parser_version_used),

  all(
    progress$parser_md5_used %in%
      unname(parser_lineage)
  )
)

parser_provenance_qc <- progress %>%

  dplyr::group_by(
    parser_version_used,
    parser_md5_used
  ) %>%

  dplyr::summarise(

    n_genes = dplyr::n(),

    n_candidates = sum(n_candidates),

    n_intervals = sum(n_intervals),

    .groups = "drop"
  )

stopifnot(

  sum(parser_provenance_qc$n_genes) == 360L,

  sum(parser_provenance_qc$n_intervals) == 7442L,

  sum(parser_provenance_qc$n_candidates) ==
    sum(progress$n_candidates)
)

cat("\nPARSER PROVENANCE QC\n")

print(
  parser_provenance_qc,
  width = Inf
)


cat("\nCHECK 3: EXTRACTION COMPLETENESS\n")

print(
  
  progress %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      n_intervals =
        sum(n_intervals),
      
      n_batches =
        sum(n_batches),
      
      n_candidates =
        sum(n_candidates),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 15. Consolidate completed gene checkpoints
# ------------------------------------------------------------

variant_parts <- vector(
  
  "list",
  
  nrow(progress)
)

batch_parts <- vector(
  
  "list",
  
  nrow(progress)
)

manifest_parts <- vector(
  
  "list",
  
  nrow(progress)
)

for (i in seq_len(nrow(progress))) {
  
  x <- readRDS(
    
    progress$checkpoint_path[i]
  )
  
  target <- targets %>%
    
    dplyr::filter(
      
      gene == progress$gene[i]
    )
  
  stopifnot(
    
    isTRUE(x$complete),
    
    nrow(x$variants) ==
      progress$n_candidates[i],
    
    length(x$raw_candidate_records) ==
      nrow(x$variants),
    
    sum(x$batch_qc$n_intervals) ==
      progress$n_intervals[i]
  )
  
  validate_candidates(
    
    x$variants,
    
    target
  )
  
  variant_parts[[i]] <- x$variants
  
  batch_parts[[i]] <- x$batch_qc
  
  manifest_parts[[i]] <- x$manifest
  
  rm(x)
}

variants <- dplyr::bind_rows(
  
  variant_parts
)

batch_qc <- dplyr::bind_rows(
  
  batch_parts
)

names(manifest_parts) <- progress$gene

rm(
  
  variant_parts,
  
  batch_parts
)

invisible(gc())

# A variant may legitimately annotate more than
# one gene. Uniqueness is defined within gene.

stopifnot(
  
  identical(
    
    names(variants),
    
    EXPECTED_COLUMNS
  ),
  
  !anyDuplicated(
    
    variants[
      
      c(
        
        "requested_gene",
        
        "variant_id"
      )
    ]
  ),
  
  nrow(variants) ==
    sum(progress$n_candidates),
  
  sum(batch_qc$n_intervals) ==
    7442L,
  
  nrow(batch_qc) ==
    sum(progress$n_batches)
)

# ------------------------------------------------------------
# 16. Verify pilot identities again
# ------------------------------------------------------------

pilot_recovered <- variants %>%
  
  dplyr::filter(
    
    requested_gene %in%
      PILOT_GENES
  ) %>%
  
  dplyr::arrange(
    
    requested_gene,
    
    variant_id
  )

pilot_expected <-
  optimised_pilot$variants %>%
  
  dplyr::arrange(
    
    requested_gene,
    
    variant_id
  )

stopifnot(
  
  identical(
    
    pilot_recovered,
    
    pilot_expected
  )
)

cat("\nCHECK 4: PILOT REGRESSION TEST\n")

cat(
  
  "Exact pilot records recovered:",
  
  nrow(pilot_recovered),
  
  "\n"
)

cat(
  
  "All 63 annotation fields identical.\n"
)

# ------------------------------------------------------------
# 17. Candidate inventory
#
# Descriptive extraction QC only.
# No final analytical filtering at this stage.
# ------------------------------------------------------------

variants <- variants %>%
  
  dplyr::mutate(
    
    is_HC =
      !is.na(LoF) &
      LoF == "HC",
    
    is_LC =
      !is.na(LoF) &
      LoF == "LC",
    
    sequencing_pass =
      !is.na(filter) &
      filter == "PASS",
    
    positive_AC =
      !is.na(AC) &
      AC > 0,
    
    is_SNV =
      
      nchar(ref) == 1L &
      
      nchar(alt) == 1L,
    
    rare_001 =
      
      !is.na(AF) &
      
      AF <= 0.001,
    
    loftee_flagged =
      
      !is.na(LoF_flags) &
      
      !LoF_flags %in% c(
        "",
        "."
      )
  )

candidate_counts <- variants %>%
  
  dplyr::group_by(
    
    requested_gene,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_candidates =
      dplyr::n(),
    
    n_HC_plof =
      
      sum(
        
        is_HC &
          is_plof_consequence
      ),
    
    n_LC_plof =
      
      sum(
        
        is_LC &
          is_plof_consequence
      ),
    
    n_synonymous_candidates =
      
      sum(is_synonymous),
    
    n_HC_PASS_positive =
      
      sum(
        
        is_HC &
          
          is_plof_consequence &
          
          sequencing_pass &
          
          positive_AC
      ),
    
    n_HC_PASS_positive_SNV =
      
      sum(
        
        is_HC &
          
          is_plof_consequence &
          
          sequencing_pass &
          
          positive_AC &
          
          is_SNV
      ),
    
    n_HC_PASS_positive_rare_SNV =
      
      sum(
        
        is_HC &
          
          is_plof_consequence &
          
          sequencing_pass &
          
          positive_AC &
          
          is_SNV &
          
          rare_001
      ),
    
    n_HC_PASS_positive_indel =
      
      sum(
        
        is_HC &
          
          is_plof_consequence &
          
          sequencing_pass &
          
          positive_AC &
          
          nchar(ref) != nchar(alt)
      ),
    
    .groups = "drop"
  )

# Retain genes with zero candidates explicitly.
# Only completed genes may receive zero counts.

gene_qc <- targets %>%
  
  dplyr::select(
    
    gene,
    
    group,
    
    transcript,
    
    chromosome,
    
    cds_length,
    
    plof_obs,
    
    syn_obs
  ) %>%
  
  dplyr::left_join(
    
    candidate_counts,
    
    by = c(
      
      "gene" = "requested_gene",
      
      "group" = "group"
    )
  )

count_columns <- setdiff(
  
  names(candidate_counts),
  
  c(
    
    "requested_gene",
    
    "group"
  )
)

gene_qc <- gene_qc %>%
  
  dplyr::mutate(
    
    dplyr::across(
      
      dplyr::all_of(count_columns),
      
      ~ dplyr::coalesce(.x, 0L)
    )
  )

stopifnot(
  
  nrow(gene_qc) == 360L,
  
  sum(gene_qc$n_candidates) ==
    nrow(variants)
)

group_qc <- gene_qc %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_genes_without_candidates =
      
      sum(n_candidates == 0L),
    
    dplyr::across(
      
      dplyr::all_of(count_columns),
      
      sum
    ),
    
    .groups = "drop"
  )

cat("\nCHECK 5: CANDIDATE INVENTORY\n")

print(
  
  group_qc,
  
  width = Inf
)

# ------------------------------------------------------------
# 18. Preliminary count reconciliation
#
# BEFORE coverage and consequence prioritisation.
# Differences are expected at this stage.
# ------------------------------------------------------------

preliminary_reconciliation <- gene_qc %>%
  
  dplyr::mutate(
    
    frozen_plof_count =
      plof_obs,
    
    provisional_plof_count =
      n_HC_PASS_positive_rare_SNV,
    
    provisional_difference =
      
      provisional_plof_count -
      
      frozen_plof_count
  )

cat("\nCHECK 6: PRELIMINARY PLOF RECONCILIATION\n")

print(
  
  preliminary_reconciliation %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      frozen_total =
        sum(frozen_plof_count),
      
      provisional_total =
        sum(provisional_plof_count),
      
      n_exact =
        
        sum(
          provisional_difference == 0
        ),
      
      n_above_frozen =
        
        sum(
          provisional_difference > 0
        ),
      
      n_below_frozen =
        
        sum(
          provisional_difference < 0
        ),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 19. Final extraction validation summary
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_genes =
    nrow(gene_qc),
  
  n_discordant =
    sum(gene_qc$group == "Discordant"),
  
  n_background =
    sum(gene_qc$group == "Background"),
  
  n_completed =
    nrow(progress),
  
  n_failed =
    nrow(failures),
  
  n_intervals =
    sum(batch_qc$n_intervals),
  
  n_batches =
    nrow(batch_qc),
  
  n_candidate_records =
    nrow(variants),
  
  n_distinct_genomic_variants =
    dplyr::n_distinct(
      variants$variant_id
    ),
  
  n_pilot_records_recovered =
    nrow(pilot_recovered),
  
  n_original_annotation_fields =
    length(EXPECTED_COLUMNS),
  
  n_duplicate_gene_variant_keys =
    
    sum(
      
      duplicated(
        
        variants[
          
          c(
            
            "requested_gene",
            
            "variant_id"
          )
        ]
      )
    ),
  
  complete_extraction_verified =
    TRUE,
  
  final_analytical_eligibility_applied =
    FALSE
)

cat("\nCHECK 7: FINAL EXTRACTION VALIDATION\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 20. Save permanent QC outputs
# ------------------------------------------------------------

outputs <- list(

  "06_full_population_parser_provenance.csv" =
    parser_provenance_qc,

  
  "06_full_population_gene_qc.csv" =
    gene_qc,
  
  "06_full_population_group_qc.csv" =
    group_qc,
  
  "06_full_population_batch_qc.csv" =
    batch_qc,
  
  "06_full_population_preliminary_reconciliation.csv" =
    preliminary_reconciliation,
  
  "06_full_population_validation_summary.csv" =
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
# 21. Save consolidated candidate cache
#
# Raw candidate records remain available in
# individual gene checkpoints.
# ------------------------------------------------------------

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_archived_full_population_candidates.rds"
)

helper_env$save_checkpoint(
  
  list(
    
    release = "4.1",
    
    dataset = "exomes",
    
    reference = "GRCh38",
    
    annotation_release =
      "GENCODE v39 / Ensembl 105",
    
    parser_md5 = active_parser_md5,

original_parser_md5 = parser_md5,

parser_version = "4.0",

parser_lineage = parser_lineage,

parser_v4_validation =
  parser_v4_validation$validation_summary,

checkpoint_revalidation =
  checkpoint_revalidation$validation_summary,

extraction_md5 = extraction_md5,

validation_md5 = validation_md5,

interval_cache_md5 = interval_cache_md5,

targets = targets,
    
    original_annotation_fields =
      EXPECTED_COLUMNS,
    
    vep_fields =
      EXPECTED_VEP_FIELDS,
    
    variants = variants,
    
    gene_qc = gene_qc,
    
    group_qc = group_qc,
    
    batch_qc = batch_qc,
    
    progress = progress,

parser_provenance_qc = parser_provenance_qc,
    
    failures = failures,
    
    manifests = manifest_parts,
    
    checkpoint_paths =
      progress$checkpoint_path,
    
    preliminary_reconciliation =
      preliminary_reconciliation,
    
    validation_summary =
      validation_summary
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
  ),
  
  validation_summary$n_genes == 360L,
  
  validation_summary$n_completed == 360L,
  
  validation_summary$n_failed == 0L,
  
  validation_summary$n_intervals == 7442L,
  
  validation_summary$n_pilot_records_recovered ==
    5106L,
  
  validation_summary$n_duplicate_gene_variant_keys ==
    0L
)

cat("\n============================================\n")

cat("FULL ARCHIVED POPULATION EXTRACTION COMPLETE\n")

cat("============================================\n")

cat(
  
  "\nGenes:",
  
  nrow(gene_qc),
  
  "\n"
)

cat(
  
  "Completed genes:",
  
  nrow(progress),
  
  "\n"
)

cat(
  
  "Retrieval intervals:",
  
  sum(batch_qc$n_intervals),
  
  "\n"
)

cat(
  
  "Candidate records:",
  
  nrow(variants),
  
  "\n"
)

cat(
  
  "Failed genes:",
  
  nrow(failures),
  
  "\n"
)

cat(
  
  "Output cache:",
  
  output_cache,
  
  "\n"
)

cat(
  
  "\nFinal analytical eligibility remains to be applied.\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
