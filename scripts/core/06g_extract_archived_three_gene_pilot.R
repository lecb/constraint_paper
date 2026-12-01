
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: ARCHIVED GNOMAD V4.1 THREE-GENE PILOT
#
# Release-specific exome VCF extraction.
#
# Pilot genes:
#   CHD4
#   KMT2C
#   HDAC4
#
# Features:
# - Remote indexed VCF extraction
# - Small genomic chunks
# - Permanent resumable checkpoints
# - Previously validated VEP parser
# - Exact Ensembl gene and transcript matching
# - Preservation of HC and LC annotations
# - Preservation of original candidate VCF records
# - Explicit sequencing quality and allele frequency QC
#
# No final biological eligibility criteria.
# No full-population extraction.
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
  "gnomad_v4.1_three_gene_pilot"
)

INDEX_DIR <- file.path(
  RAW_DIR,
  "indices"
)

CHECKPOINT_DIR <- file.path(
  RAW_DIR,
  "checkpoints"
)

ERROR_DIR <- file.path(
  RAW_DIR,
  "failed_chunks"
)

for (p in c(
  RAW_DIR,
  INDEX_DIR,
  CHECKPOINT_DIR,
  ERROR_DIR,
  QC_DIR
)) {
  
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

RELEASE <- "4.1"

CHUNK_SIZE <- 5000L
BOUNDARY_PADDING <- 1000L

TARGET_GENES <- c(
  "CHD4",
  "KMT2C",
  "HDAC4"
)

PLOF_CSQS <- c(
  "stop_gained",
  "frameshift_variant",
  "splice_acceptor_variant",
  "splice_donor_variant"
)

PARSER_FILE <- "scripts/core/06e_parse_archived_vep.R"

stopifnot(
  file.exists(PARSER_FILE)
)

source(PARSER_FILE)

PARSER_MD5 <- unname(
  tools::md5sum(PARSER_FILE)
)

# ------------------------------------------------------------
# 2. Load previously validated inputs
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_gene_features.rds"
  )
)

live <- readRDS(
  file.path(
    CACHE_DIR,
    "06_pilot_transcript_variants.rds"
  )
)

validated <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vep_validated_pilot.rds"
  )
)

EXPECTED_VEP_FIELDS <- validated$vep_fields

stopifnot(
  length(EXPECTED_VEP_FIELDS) == 46L,
  
  all(
    validated$parse_qc$roundtrip_ok
  )
)

targets <- d %>%
  
  dplyr::filter(
    gene %in% TARGET_GENES
  ) %>%
  
  dplyr::select(
    gene,
    gene_id,
    group,
    transcript,
    cds_length,
    plof_obs,
    syn_obs,
    loeuf
  ) %>%
  
  dplyr::left_join(
    
    live$transcript_metadata %>%
      
      dplyr::select(
        gene,
        returned_transcript,
        returned_gene_id,
        transcript_version,
        chrom,
        start,
        stop,
        strand,
        reference_genome
      ),
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    chromosome = paste0(
      "chr",
      sub("^chr", "", chrom)
    ),
    
    region_start = pmax(
      1L,
      as.integer(start) -
        BOUNDARY_PADDING
    ),
    
    region_end =
      as.integer(stop) +
      BOUNDARY_PADDING,
    
    n_chunks = ceiling(
      (region_end -
         region_start + 1L) /
        CHUNK_SIZE
    )
  )

strip_version <- function(x) {
  
  sub(
    "\\.[0-9]+$",
    "",
    x
  )
}

stopifnot(
  
  nrow(targets) == 3L,
  
  !anyDuplicated(targets$gene),
  
  all(
    strip_version(targets$transcript) ==
      strip_version(targets$returned_transcript)
  ),
  
  all(
    strip_version(targets$gene_id) ==
      strip_version(targets$returned_gene_id)
  ),
  
  all(
    targets$reference_genome == "GRCh38"
  ),
  
  all(
    is.finite(targets$region_start)
  ),
  
  all(
    is.finite(targets$region_end)
  )
)

cat("\nCHECK 1: ARCHIVED EXTRACTION TARGETS\n")

print(
  targets %>%
    dplyr::select(
      gene,
      group,
      transcript,
      chromosome,
      region_start,
      region_end,
      n_chunks,
      plof_obs
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 3. Atomic checkpoint writer
#
# Avoid leaving partially written checkpoints if
# the extraction is interrupted.
# ------------------------------------------------------------

save_checkpoint <- function(object, path) {
  
  tmp <- tempfile(
    pattern = "checkpoint_",
    tmpdir = dirname(path)
  )
  
  on.exit(
    unlink(tmp),
    add = TRUE
  )
  
  saveRDS(
    object,
    tmp,
    compress = TRUE
  )
  
  if (!file.rename(tmp, path)) {
    
    stop(
      "Unable to save checkpoint: ",
      path
    )
  }
  
  invisible(path)
}

# ------------------------------------------------------------
# 4. Source URL and provenance
# ------------------------------------------------------------

make_vcf_url <- function(chromosome) {
  
  paste0(
    "https://storage.googleapis.com/",
    "gcp-public-data--gnomad/",
    "release/4.1/vcf/exomes/",
    "gnomad.exomes.v4.1.sites.",
    chromosome,
    ".vcf.bgz"
  )
}

get_source_metadata <- function(url) {
  
  res <- httr::HEAD(
    url,
    httr::timeout(60)
  )
  
  httr::stop_for_status(res)
  
  h <- httr::headers(res)
  
  stopifnot(
    !is.null(h[["etag"]]),
    !is.null(h[["content-length"]])
  )
  
  list(
    
    url = url,
    
    etag = as.character(
      h[["etag"]]
    ),
    
    content_length = as.character(
      h[["content-length"]]
    ),
    
    last_modified = as.character(
      h[["last-modified"]]
    )
  )
}

# ------------------------------------------------------------
# 5. Download and validate Tabix index
# ------------------------------------------------------------

get_index <- function(
    chromosome,
    vcf_url
) {
  
  index_url <- paste0(
    vcf_url,
    ".tbi"
  )
  
  index_path <- file.path(
    INDEX_DIR,
    
    paste0(
      "gnomad.exomes.v4.1.sites.",
      chromosome,
      ".vcf.bgz.tbi"
    )
  )
  
  index_meta <- get_source_metadata(
    index_url
  )
  
  expected_size <- as.numeric(
    index_meta$content_length
  )
  
  expected_md5 <- gsub(
    '"',
    "",
    index_meta$etag,
    fixed = TRUE
  )
  
  md5_available <- grepl(
    "^[a-fA-F0-9]{32}$",
    expected_md5
  )
  
  valid_index <- function(path) {
    
    if (!file.exists(path)) {
      return(FALSE)
    }
    
    size_ok <-
      file.info(path)$size ==
      expected_size
    
    hash_ok <- if (md5_available) {
      
      identical(
        tolower(
          unname(tools::md5sum(path))
        ),
        tolower(expected_md5)
      )
      
    } else {
      
      TRUE
    }
    
    size_ok && hash_ok
  }
  
  if (!valid_index(index_path)) {
    
    tmp <- tempfile(
      tmpdir = INDEX_DIR
    )
    
    on.exit(
      unlink(tmp),
      add = TRUE
    )
    
    res <- httr::GET(
      
      index_url,
      
      httr::write_disk(
        tmp,
        overwrite = TRUE
      ),
      
      httr::timeout(120)
    )
    
    httr::stop_for_status(res)
    
    stopifnot(
      valid_index(tmp)
    )
    
    if (!file.rename(tmp, index_path)) {
      
      stop(
        "Unable to save index."
      )
    }
  }
  
  list(
    
    path = index_path,
    
    url = index_url,
    
    md5 = unname(
      tools::md5sum(index_path)
    ),
    
    metadata = index_meta
  )
}

# ------------------------------------------------------------
# 6. Validate VEP schema from archived header
# ------------------------------------------------------------

get_vep_fields <- function(header_lines) {
  
  line <- grep(
    "^##INFO=<ID=vep,",
    header_lines,
    value = TRUE
  )
  
  stopifnot(
    length(line) == 1L,
    
    grepl(
      "Format:",
      line,
      fixed = TRUE
    )
  )
  
  format_string <- sub(
    "^.*Format:\\s*",
    "",
    line,
    perl = TRUE
  )
  
  format_string <- sub(
    '">\\s*$',
    "",
    format_string
  )
  
  fields <- trimws(
    
    strsplit(
      format_string,
      "|",
      fixed = TRUE
    )[[1]]
  )
  
  stopifnot(
    
    identical(
      fields,
      EXPECTED_VEP_FIELDS
    ),
    
    "##vep_version=v105" %in%
      header_lines
  )
  
  fields
}

# ------------------------------------------------------------
# 7. Consequence helper
# ------------------------------------------------------------

has_consequence <- function(
    consequence,
    terms
) {
  
  if (
    is.na(consequence) ||
    !nzchar(consequence)
  ) {
    
    return(FALSE)
  }
  
  observed <- strsplit(
    consequence,
    "&",
    fixed = TRUE
  )[[1]]
  
  any(
    observed %in% terms
  )
}

# ------------------------------------------------------------
# 8. Parse one genomic chunk
#
# All matching target-transcript annotations are
# validated.
#
# Retain candidate pLoF, LOFTEE-annotated and
# synonymous variants.
#
# Preserve complete original VCF records for
# retained candidate variants.
# ------------------------------------------------------------

parse_chunk <- function(
    records,
    target,
    vep_fields,
    chunk_start,
    chunk_end
) {
  
  target_tx <- strip_version(
    target$transcript[[1]]
  )
  
  target_gene <- strip_version(
    target$gene_id[[1]]
  )
  
  target_symbol <- target$gene[[1]]
  
  kept <- vector(
    "list",
    length(records)
  )
  
  raw_kept <- vector(
    "list",
    length(records)
  )
  
  seen_target_ids <- character(
    length(records)
  )
  
  n_target <- 0L
  n_retained <- 0L
  
  n_owned_records <- 0L
  n_overlap_records <- 0L
  
  n_missing_vep <- 0L
  n_no_target <- 0L
  
  n_parsed_annotations <- 0L
  n_continuations <- 0L
  
  continuation_keys <- character()
  
  for (i in seq_along(records)) {
    
    parts <- strsplit(
      records[i],
      "\t",
      fixed = TRUE
    )[[1]]
    
    stopifnot(
      length(parts) >= 8L
    )
    
    chrom <- parts[1]
    
    pos <- as.integer(
      parts[2]
    )
    
    ref <- parts[4]
    alt <- parts[5]
    
    filter_status <- parts[7]
    
    info <- parts[8]
    
    stopifnot(
      
      !is.na(pos),
      
      pos > 0L,
      
      chrom == target$chromosome[[1]]
    )
    
    # Assign each record to the chunk containing
    # its POS coordinate.
    #
    # This prevents double counting when Tabix
    # returns overlapping indels at boundaries.
    
    if (
      pos < chunk_start ||
      pos > chunk_end
    ) {
      
      n_overlap_records <-
        n_overlap_records + 1L
      
      next
    }
    
    n_owned_records <-
      n_owned_records + 1L
    
    variant_id <- paste(
      
      sub("^chr", "", chrom),
      
      pos,
      
      ref,
      
      alt,
      
      sep = ":"
    )
    
    if (grepl(",", alt, fixed = TRUE)) {
      
      stop(
        "Unexpected multiallelic record: ",
        variant_id
      )
    }
    
    vep <- get_info_value(
      info,
      "vep"
    )
    
    if (
      is.na(vep) ||
      vep == "." ||
      !nzchar(vep)
    ) {
      
      n_missing_vep <-
        n_missing_vep + 1L
      
      next
    }
    
    # A target annotation must contain its
    # transcript identifier.
    #
    # Avoid unnecessarily parsing annotations for
    # variants outside the target transcript.
    
    if (!grepl(
      target_tx,
      vep,
      fixed = TRUE
    )) {
      
      n_no_target <-
        n_no_target + 1L
      
      next
    }
    
    parsed <- parse_vep_value(
      
      value = vep,
      
      fields = vep_fields,
      
      record_id = variant_id
    )
    
    stopifnot(
      parsed$roundtrip_ok
    )
    
    n_parsed_annotations <-
      n_parsed_annotations +
      parsed$n_annotations
    
    n_continuations <-
      n_continuations +
      parsed$n_continuations
    
    continuation_keys <- c(
      continuation_keys,
      parsed$continuation_keys
    )
    
    ann <- parsed$annotations
    
    if (nrow(ann) == 0L) {
      
      n_no_target <-
        n_no_target + 1L
      
      next
    }
    
    tx_match <-
      
      strip_version(
        ann[, "Feature"]
      ) == target_tx &
      
      ann[, "Feature_type"] ==
      "Transcript"
    
    # A target transcript must map to its
    # expected stable gene ID.
    
    if (
      any(tx_match) &&
      any(
        strip_version(
          ann[tx_match, "Gene"]
        ) != target_gene
      )
    ) {
      
      stop(
        "Transcript/gene identity conflict: ",
        variant_id
      )
    }
    
    if (!any(tx_match)) {
      
      n_no_target <-
        n_no_target + 1L
      
      next
    }
    
    if (sum(tx_match) != 1L) {
      
      stop(
        "Multiple target transcript annotations: ",
        variant_id
      )
    }
    
    a <- ann[
      tx_match,
      ,
      drop = FALSE
    ]
    
    stopifnot(
      
      a[1, "ALLELE_NUM"] == "1",
      
      a[1, "SYMBOL"] == target_symbol
    )
    
    n_target <- n_target + 1L
    
    seen_target_ids[n_target] <-
      variant_id
    
    is_plof <- has_consequence(
      
      a[1, "Consequence"],
      
      PLOF_CSQS
    )
    
    is_syn <- has_consequence(
      
      a[1, "Consequence"],
      
      "synonymous_variant"
    )
    
    has_loftee <- a[1, "LoF"] %in%
      c("HC", "LC")
    
    if (
      !is_plof &&
      !is_syn &&
      !has_loftee
    ) {
      
      next
    }
    
    # Extract frequencies without converting
    # missing values to zero.
    
    ac <- numeric_info(info, "AC")
    an <- numeric_info(info, "AN")
    af <- numeric_info(info, "AF")
    
    nhomalt <- numeric_info(
      info,
      "nhomalt"
    )
    
    if (
      
      (!is.na(ac) && ac < 0) ||
      
      (!is.na(an) && an < 0) ||
      
      (!is.na(af) &&
       (af < 0 || af > 1)) ||
      
      (!is.na(ac) &&
       !is.na(an) &&
       ac > an)
      
    ) {
      
      stop(
        "Invalid frequency annotation: ",
        variant_id
      )
    }
    
    n_retained <- n_retained + 1L
    
    kept[[n_retained]] <-
      
      dplyr::bind_cols(
        
        tibble::tibble(
          
          requested_gene =
            target_symbol,
          
          requested_transcript =
            target_tx,
          
          group =
            target$group[[1]],
          
          variant_id = variant_id,
          
          chrom = chrom,
          
          pos = pos,
          
          ref = ref,
          
          alt = alt,
          
          filter = filter_status,
          
          AC = ac,
          
          AN = an,
          
          AF = af,
          
          nhomalt = nhomalt,
          
          segdup = has_info_flag(
            info,
            "segdup"
          ),
          
          lcr = has_info_flag(
            info,
            "lcr"
          ),
          
          is_plof_consequence =
            is_plof,
          
          is_synonymous =
            is_syn
        ),
        
        tibble::as_tibble(a)
      )
    
    raw_kept[[n_retained]] <-
      unname(records[i])
  }
  
  target_ids <- seen_target_ids[
    seq_len(n_target)
  ]
  
  stopifnot(
    
    !anyDuplicated(target_ids),
    
    n_owned_records ==
      n_target +
      n_no_target +
      n_missing_vep,
    
    length(records) ==
      n_owned_records +
      n_overlap_records
  )
  
  list(
    
    variants = dplyr::bind_rows(
      
      kept[
        seq_len(n_retained)
      ]
    ),
    
    raw_candidate_records = unlist(
      
      raw_kept[
        seq_len(n_retained)
      ],
      
      use.names = FALSE
    ),
    
    continuation_keys =
      continuation_keys,
    
    qc = tibble::tibble(
      
      gene = target_symbol,
      
      chunk_start = chunk_start,
      
      chunk_end = chunk_end,
      
      n_returned_records =
        length(records),
      
      n_owned_records =
        n_owned_records,
      
      n_boundary_overlap_records =
        n_overlap_records,
      
      n_missing_vep =
        n_missing_vep,
      
      n_no_target =
        n_no_target,
      
      n_target_annotations =
        n_target,
      
      n_retained_candidates =
        n_retained,
      
      n_parsed_annotations =
        n_parsed_annotations,
      
      n_continuations =
        n_continuations
    )
  )
}

# ------------------------------------------------------------
# 9. Retrieve and checkpoint one complete gene
# ------------------------------------------------------------

extract_gene <- function(target) {
  
  gene <- target$gene[[1]]
  
  chromosome <-
    target$chromosome[[1]]
  
  tx <- target$transcript[[1]]
  
  vcf_url <- make_vcf_url(
    chromosome
  )
  
  source_metadata <- get_source_metadata(
    vcf_url
  )
  
  index <- get_index(
    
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
  
  vep_fields <- get_vep_fields(
    header
  )
  
  writeLines(
    
    header,
    
    file.path(
      
      RAW_DIR,
      
      paste0(
        chromosome,
        "_vcf_header.txt"
      )
    )
  )
  
  starts <- seq.int(
    
    from = target$region_start[[1]],
    
    to = target$region_end[[1]],
    
    by = CHUNK_SIZE
  )
  
  ends <- pmin(
    
    starts + CHUNK_SIZE - 1L,
    
    target$region_end[[1]]
  )
  
  stopifnot(
    
    length(starts) ==
      target$n_chunks[[1]],
    
    starts[1] ==
      target$region_start[[1]],
    
    tail(ends, 1) ==
      target$region_end[[1]]
  )
  
  if (length(starts) > 1L) {
    
    stopifnot(
      
      all(
        starts[-1] ==
          head(ends, -1) + 1L
      )
    )
  }
  
  paths <- character(
    length(starts)
  )
  
  cat(
    "\n====================================\n"
  )
  
  cat(
    "GENE:", gene,
    "| TRANSCRIPT:", tx,
    "\n"
  )
  
  cat(
    "CHUNKS:", length(starts),
    "\n"
  )
  
  for (j in seq_along(starts)) {
    
    chunk_start <- starts[j]
    chunk_end <- ends[j]
    
    path <- file.path(
      
      CHECKPOINT_DIR,
      
      paste0(
        
        gene,
        
        "_",
        
        chromosome,
        
        "_",
        
        chunk_start,
        
        "_",
        
        chunk_end,
        
        ".rds"
      )
    )
    
    paths[j] <- path
    
    manifest <- list(
      
      release = RELEASE,
      
      source = source_metadata,
      
      index_md5 = index$md5,
      
      parser_md5 = PARSER_MD5,
      
      target = target,
      
      vep_fields = vep_fields,
      
      chunk_start = chunk_start,
      
      chunk_end = chunk_end
    )
    
    if (file.exists(path)) {
      
      previous <- readRDS(path)
      
      if (!identical(
        previous$manifest,
        manifest
      )) {
        
        stop(
          
          "Checkpoint provenance mismatch: ",
          
          path,
          
          "\nDo not reuse without review."
        )
      }
      
      cat(
        
        "[RESUME] ",
        
        gene,
        
        " ",
        
        j,
        
        "/",
        
        length(starts),
        
        "\n",
        
        sep = ""
      )
      
      rm(previous)
      
      next
    }
    
    cat(
      
      "[FETCH] ",
      
      gene,
      
      " ",
      
      j,
      
      "/",
      
      length(starts),
      
      " | ",
      
      chromosome,
      
      ":",
      
      chunk_start,
      
      "-",
      
      chunk_end,
      
      "\n",
      
      sep = ""
    )
    
    region <- GenomicRanges::GRanges(
      
      seqnames = chromosome,
      
      ranges = IRanges::IRanges(
        
        start = chunk_start,
        
        end = chunk_end
      )
    )
    
    records <- Rsamtools::scanTabix(
      
      tbx,
      
      param = region
      
    )[[1]]
    
    result <- tryCatch(
      
      parse_chunk(
        
        records = records,
        
        target = target,
        
        vep_fields = vep_fields,
        
        chunk_start = chunk_start,
        
        chunk_end = chunk_end
      ),
      
      error = function(e) {
        
        error_path <- file.path(
          
          ERROR_DIR,
          
          basename(path)
        )
        
        save_checkpoint(
          
          list(
            
            manifest = manifest,
            
            error =
              conditionMessage(e),
            
            raw_records = records
          ),
          
          error_path
        )
        
        stop(
          
          "Chunk parsing failed: ",
          
          conditionMessage(e),
          
          "\nRaw failed chunk saved to: ",
          
          error_path,
          
          call. = FALSE
        )
      }
    )
    
    save_checkpoint(
      
      list(
        
        manifest = manifest,
        
        result = result
      ),
      
      path
    )
    
    cat(
      
      "  Records:",
      
      result$qc$n_owned_records,
      
      "| Target:",
      
      result$qc$n_target_annotations,
      
      "| Retained:",
      
      result$qc$n_retained_candidates,
      
      "\n"
    )
    
    rm(records, result)
    
    if (j %% 5L == 0L) {
      
      invisible(gc())
    }
  }
  
  paths
}

# ------------------------------------------------------------
# 10. Extract all three pilot genes
# ------------------------------------------------------------

all_checkpoints <- vector(
  "list",
  nrow(targets)
)

names(all_checkpoints) <- targets$gene

for (i in seq_len(nrow(targets))) {
  
  all_checkpoints[[i]] <-
    
    extract_gene(
      
      targets[
        i,
        ,
        drop = FALSE
      ]
    )
}

checkpoint_paths <- unlist(
  
  all_checkpoints,
  
  use.names = FALSE
)

stopifnot(
  
  length(checkpoint_paths) ==
    sum(targets$n_chunks),
  
  !anyDuplicated(checkpoint_paths),
  
  all(file.exists(checkpoint_paths))
)

# ------------------------------------------------------------
# 11. Combine validated checkpoint outputs
# ------------------------------------------------------------

variant_parts <- vector(
  "list",
  length(checkpoint_paths)
)

qc_parts <- vector(
  "list",
  length(checkpoint_paths)
)

key_parts <- vector(
  "list",
  length(checkpoint_paths)
)

for (i in seq_along(checkpoint_paths)) {
  
  x <- readRDS(
    checkpoint_paths[i]
  )
  
  variant_parts[[i]] <-
    x$result$variants
  
  qc_parts[[i]] <-
    x$result$qc
  
  key_parts[[i]] <-
    x$result$continuation_keys
}

v <- dplyr::bind_rows(
  variant_parts
)

chunk_qc <- dplyr::bind_rows(
  qc_parts
)

continuation_keys <- unlist(
  
  key_parts,
  
  use.names = FALSE
)

rm(
  variant_parts,
  qc_parts,
  key_parts
)

stopifnot(
  
  nrow(v) > 0L,
  
  nrow(v) ==
    sum(chunk_qc$n_retained_candidates),
  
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
    TARGET_GENES
  )
)

# ------------------------------------------------------------
# 12. Provisional variant classifications
#
# These are diagnostic definitions only.
# Coverage-based eligibility is not yet applied.
# ------------------------------------------------------------

v <- v %>%
  
  dplyr::mutate(
    
    is_HC =
      LoF == "HC",
    
    is_LC =
      LoF == "LC",
    
    sequencing_pass =
      filter == "PASS",
    
    positive_AC =
      !is.na(AC) &
      AC > 0,
    
    is_SNV =
      
      nchar(ref) == 1L &
      
      nchar(alt) == 1L &
      
      ref %in% c(
        "A", "C", "G", "T"
      ) &
      
      alt %in% c(
        "A", "C", "G", "T"
      ) &
      
      ref != alt,
    
    rare_001 =
      
      !is.na(AF) &
      
      AF <= 0.001,
    
    loftee_flagged =
      
      !is.na(LoF_flags) &
      
      nzchar(LoF_flags) &
      
      LoF_flags != ".",
    
    provisional_HC_pass =
      
      is_plof_consequence &
      
      is_HC &
      
      sequencing_pass &
      
      positive_AC,
    
    provisional_HC_SNV =
      
      provisional_HC_pass &
      
      is_SNV,
    
    provisional_HC_rare_SNV =
      
      provisional_HC_SNV &
      
      rare_001,
    
    provisional_HC_rare_SNV_flagfree =
      
      provisional_HC_rare_SNV &
      
      !loftee_flagged
  )

# ------------------------------------------------------------
# 13. Chunk completeness
# ------------------------------------------------------------

cat("\nCHECK 2: CHUNK COMPLETENESS\n")

extraction_summary <- chunk_qc %>%
  
  dplyr::group_by(gene) %>%
  
  dplyr::summarise(
    
    n_chunks = dplyr::n(),
    
    n_records =
      sum(n_owned_records),
    
    n_boundary_overlaps =
      sum(n_boundary_overlap_records),
    
    n_missing_vep =
      sum(n_missing_vep),
    
    n_no_target =
      sum(n_no_target),
    
    n_target_annotations =
      sum(n_target_annotations),
    
    n_retained_candidates =
      sum(n_retained_candidates),
    
    n_continuations =
      sum(n_continuations),
    
    .groups = "drop"
  )

print(
  extraction_summary,
  width = Inf
)

# ------------------------------------------------------------
# 14. Constraint count reconciliation
#
# Do not force agreement with frozen counts.
# ------------------------------------------------------------

cat("\nCHECK 3: FROZEN CONSTRAINT RECONCILIATION\n")

reconciliation <- v %>%
  
  dplyr::group_by(requested_gene) %>%
  
  dplyr::summarise(
    
    n_HC_plof =
      sum(
        is_plof_consequence &
          is_HC
      ),
    
    n_LC_plof =
      sum(
        is_plof_consequence &
          is_LC
      ),
    
    n_HC_pass =
      sum(provisional_HC_pass),
    
    n_HC_pass_SNV =
      sum(provisional_HC_SNV),
    
    n_HC_pass_rare_SNV =
      sum(provisional_HC_rare_SNV),
    
    n_HC_pass_rare_SNV_flagfree =
      sum(
        provisional_HC_rare_SNV_flagfree
      ),
    
    n_syn_PASS_SNV = sum(
      
      is_synonymous &
        
        sequencing_pass &
        
        positive_AC &
        
        is_SNV
    ),
    
    n_syn_PASS_rare_SNV = sum(
      
      is_synonymous &
        
        sequencing_pass &
        
        positive_AC &
        
        is_SNV &
        
        rare_001
    ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::left_join(
    
    targets %>%
      
      dplyr::select(
        
        gene,
        
        frozen_obs_lof = plof_obs,
        
        frozen_obs_syn = syn_obs
      ),
    
    by = c(
      "requested_gene" = "gene"
    )
  ) %>%
  
  dplyr::mutate(
    
    HC_SNV_difference =
      
      n_HC_pass_rare_SNV -
      frozen_obs_lof,
    
    synonymous_difference =
      
      n_syn_PASS_rare_SNV -
      frozen_obs_syn
  )

print(
  reconciliation,
  width = Inf
)

# ------------------------------------------------------------
# 15. Consequence and LOFTEE categories
# ------------------------------------------------------------

cat("\nCHECK 4: ARCHIVED LOFTEE CATEGORIES\n")

loftee_qc <- v %>%
  
  dplyr::filter(
    
    is_plof_consequence |
      
      is_HC |
      
      is_LC
  ) %>%
  
  dplyr::count(
    
    requested_gene,
    
    LoF,
    
    sequencing_pass,
    
    positive_AC,
    
    sort = TRUE
  )

print(
  loftee_qc,
  n = Inf,
  width = Inf
)

cat("\nCHECK 5: QUALITY-PASSING HC CONSEQUENCES\n")

consequence_qc <- v %>%
  
  dplyr::filter(
    provisional_HC_pass
  ) %>%
  
  dplyr::count(
    
    requested_gene,
    
    Consequence,
    
    is_SNV,
    
    sort = TRUE
  )

print(
  consequence_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 16. Transcript and protein identity
# ------------------------------------------------------------

cat("\nCHECK 6: PROTEIN IDENTIFIERS\n")

protein_qc <- v %>%
  
  dplyr::filter(
    provisional_HC_pass
  ) %>%
  
  dplyr::count(
    
    requested_gene,
    
    Feature,
    
    ENSP,
    
    sort = TRUE
  )

print(
  protein_qc,
  n = Inf,
  width = Inf
)

# Inspect explicitly versioned HGVSc annotations.

version_qc <- v %>%
  
  dplyr::mutate(
    
    hgvsc_transcript = ifelse(
      
      grepl(
        "^ENST[0-9]+\\.[0-9]+:",
        HGVSc
      ),
      
      sub(
        ":.*$",
        "",
        HGVSc
      ),
      
      NA_character_
    )
  ) %>%
  
  dplyr::count(
    
    requested_gene,
    
    hgvsc_transcript,
    
    sort = TRUE
  )

cat("\nCHECK 7: ARCHIVED TRANSCRIPT VERSIONS\n")

print(
  version_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 17. Continuation annotation inventory
# ------------------------------------------------------------

cat("\nCHECK 8: LOFTEE CONTINUATION KEYS\n")

print(
  
  sort(
    
    table(continuation_keys),
    
    decreasing = TRUE
  )
)

# ------------------------------------------------------------
# 18. Save permanent pilot outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_archived_three_gene_chunk_qc.csv" =
    chunk_qc,
  
  "06_archived_three_gene_extraction_summary.csv" =
    extraction_summary,
  
  "06_archived_three_gene_reconciliation.csv" =
    reconciliation,
  
  "06_archived_three_gene_loftee_qc.csv" =
    loftee_qc,
  
  "06_archived_three_gene_consequence_qc.csv" =
    consequence_qc,
  
  "06_archived_three_gene_protein_qc.csv" =
    protein_qc,
  
  "06_archived_three_gene_version_qc.csv" =
    version_qc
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

readr::write_csv(
  
  v,
  
  file.path(
    
    RAW_DIR,
    
    "archived_three_gene_candidate_variants.csv"
  )
)

save_checkpoint(
  
  list(
    
    release = RELEASE,
    
    reference = "GRCh38",
    
    parser_md5 = PARSER_MD5,
    
    chunk_size = CHUNK_SIZE,
    
    boundary_padding =
      BOUNDARY_PADDING,
    
    targets = targets,
    
    checkpoint_paths =
      checkpoint_paths,
    
    variants = v,
    
    chunk_qc = chunk_qc,
    
    extraction_summary =
      extraction_summary,
    
    reconciliation =
      reconciliation,
    
    loftee_qc = loftee_qc,
    
    consequence_qc =
      consequence_qc,
    
    protein_qc =
      protein_qc,
    
    version_qc =
      version_qc,
    
    continuation_keys =
      continuation_keys
  ),
  
  file.path(
    
    CACHE_DIR,
    
    "06_archived_three_gene_pilot.rds"
  )
)

cat("\n============================================\n")

cat("ARCHIVED THREE-GENE PILOT COMPLETE\n")

cat("============================================\n")

cat(
  "\nCompleted checkpoints:",
  length(checkpoint_paths),
  "\n"
)

cat(
  "Retained candidate records:",
  nrow(v),
  "\n"
)

cat(
  "QC directory:",
  QC_DIR,
  "\n"
)

cat(
  "Raw candidate directory:",
  RAW_DIR,
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
