#!/usr/bin/env Rscript

# ============================================================
# MODULE 12b1a: CLINGEN COMPLETENESS AND HGNC REFERENCE
#
# Investigate original ClinGen download.
# Retrieve independent GRCh37 and GRCh38 exports.
# Freeze HGNC identifier crosswalk.
#
# No enrichment tests or primary gene matching.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(curl)
})

BASE <- "gnomad_lof_discordance_out/revised"
RAW <- file.path(BASE, "raw", "disease_annotations")
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUT <- file.path(
  CACHE, "12_disease_resource_inspection.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$disease_resource_inspection_complete
  )
)

original_path <- file.path(
  RAW,
  "ClinGen_gene_curation_list_GRCh38.tsv"
)

stopifnot(file.exists(original_path))

original_md5 <- unname(
  tools::md5sum(original_path)
)

original <- x$clingen

# ------------------------------------------------------------
# 1. Inspect original file boundaries
# ------------------------------------------------------------

original_lines <- readLines(
  original_path,
  warn = FALSE
)

cat("\nCHECK 1: ORIGINAL CLINGEN FILE BOUNDARIES\n")

cat("File bytes:", file.info(original_path)$size, "\n")
cat("File lines:", length(original_lines), "\n")
cat("Parsed records:", nrow(original), "\n")

cat("\nFirst five gene symbols:\n")
print(head(original$`Gene Symbol`, 5))

cat("\nLast ten gene symbols:\n")
print(tail(original$`Gene Symbol`, 10))

cat("\nLast three raw lines:\n")
print(tail(original_lines, 3))

con <- file(original_path, "rb")

seek(
  con,
  where = file.info(original_path)$size - 1,
  origin = "start"
)

last_byte <- readBin(
  con, "raw", n = 1L
)

close(con)

cat(
  "File ends with newline:",
  identical(as.integer(last_byte), 10L),
  "\n"
)

# ------------------------------------------------------------
# 2. Retrieve comparison resources
# ------------------------------------------------------------

resources <- tibble::tribble(
  ~resource, ~url, ~filename,
  
  "ClinGen_GRCh38_verification",
  paste0(
    "https://ftp.clinicalgenome.org/",
    "ClinGen_gene_curation_list_GRCh38.tsv"
  ),
  "ClinGen_GRCh38_verification.tsv",
  
  "ClinGen_GRCh37_verification",
  paste0(
    "https://ftp.clinicalgenome.org/",
    "ClinGen_gene_curation_list_GRCh37.tsv"
  ),
  "ClinGen_GRCh37_verification.tsv",
  
  "HGNC_complete_set",
  paste0(
    "https://storage.googleapis.com/",
    "public-download-files/hgnc/tsv/tsv/",
    "hgnc_complete_set.txt"
  ),
  "hgnc_complete_set.txt"
) %>%
  dplyr::mutate(
    path = file.path(RAW, filename)
  )

download_one <- function(i) {
  
  z <- resources[i, ]
  
  sidecar <- paste0(
    z$path, ".provenance.csv"
  )
  
  if (file.exists(z$path)) {
    
    stopifnot(file.exists(sidecar))
    
    p <- readr::read_csv(
      sidecar,
      col_types = readr::cols(
        .default = readr::col_character()
      ),
      show_col_types = FALSE
    )
    
    stopifnot(
      nrow(p) == 1L,
      p$source_url == z$url,
      p$md5 ==
        unname(tools::md5sum(z$path))
    )
    
    return(p)
  }
  
  tmp <- tempfile(tmpdir = RAW)
  
  h <- curl::new_handle(
    followlocation = TRUE,
    failonerror = TRUE,
    timeout = 300,
    connecttimeout = 30
  )
  
  response <- curl::curl_fetch_disk(
    z$url,
    path = tmp,
    handle = h
  )
  
  headers <- curl::parse_headers_list(
    response$headers
  )
  
  header_value <- function(key) {
    
    j <- match(
      tolower(key),
      tolower(names(headers))
    )
    
    if (is.na(j)) return(NA_character_)
    
    paste(headers[[j]], collapse = "; ")
  }
  
  stopifnot(
    response$status_code == 200L,
    file.exists(tmp),
    file.info(tmp)$size > 1000
  )
  
  preview <- readLines(
    tmp, n = 10L, warn = FALSE
  )
  
  stopifnot(
    !any(grepl(
      "<!DOCTYPE html|<html",
      preview,
      ignore.case = TRUE
    ))
  )
  
  stopifnot(file.rename(tmp, z$path))
  
  p <- tibble::tibble(
    resource = z$resource,
    source_url = z$url,
    effective_url = response$url,
    path = z$path,
    
    retrieved_utc = format(
      Sys.time(),
      tz = "UTC",
      usetz = TRUE
    ),
    
    http_status =
      as.character(response$status_code),
    
    content_type =
      header_value("content-type"),
    
    content_length =
      header_value("content-length"),
    
    content_range =
      header_value("content-range"),
    
    last_modified =
      header_value("last-modified"),
    
    etag = header_value("etag"),
    
    size_bytes = as.character(
      file.info(z$path)$size
    ),
    
    md5 = unname(
      tools::md5sum(z$path)
    )
  )
  
  readr::write_csv(p, sidecar)
  
  p
}

provenance <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(resources)),
    download_one
  )
)

cat("\nCHECK 2: VERIFICATION RESOURCE PROVENANCE\n")

print(provenance, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Parse both ClinGen exports
# ------------------------------------------------------------

read_clingen <- function(path) {
  
  preview <- readLines(
    path, n = 40L, warn = FALSE
  )
  
  header <- grep(
    "^#?Gene Symbol\\t",
    preview
  )
  
  stopifnot(length(header) == 1L)
  
  z <- readr::read_tsv(
    path,
    skip = header - 1L,
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  names(z) <- sub("^#", "", names(z))
  
  stopifnot(
    nrow(readr::problems(z)) == 0L,
    !anyNA(z$`Gene ID`),
    !anyNA(z$`Gene Symbol`)
  )
  
  n_original <- nrow(z)
  
  # Identify duplicated stable gene identifiers.
  
  duplicate_ids <- unique(
    z$`Gene ID`[duplicated(z$`Gene ID`)]
  )
  
  if (length(duplicate_ids) > 0L) {
    
    dup <- z %>%
      dplyr::filter(
        `Gene ID` %in% duplicate_ids
      )
    
    # All non-coordinate annotations must agree.
    # Do not collapse conflicting clinical records.
    
    annotation_fields <- setdiff(
      names(z),
      c("Genomic Location", "cytoBand")
    )
    
    duplicate_qc <- dup %>%
      dplyr::group_by(`Gene ID`) %>%
      dplyr::summarise(
        dplyr::across(
          dplyr::all_of(
            setdiff(annotation_fields, "Gene ID")
          ),
          ~ dplyr::n_distinct(.x)
        ),
        .groups = "drop"
      )
    
    stopifnot(
      all(
        as.matrix(
          duplicate_qc[
            setdiff(
              names(duplicate_qc),
              "Gene ID"
            )
          ]
        ) == 1L
      )
    )
    
    # Confirm that these are the expected
    # pseudoautosomal X/Y representations.
    
    stopifnot(
      setequal(
        duplicate_ids,
        c("1438", "6845")
      ),
      setequal(
        unique(dup$`Gene Symbol`),
        c("CSF2RA", "VAMP7")
      )
    )
    
    location_qc <- dup %>%
      dplyr::group_by(`Gene ID`) %>%
      dplyr::summarise(
        n_records = dplyr::n(),
        has_chrX = any(
          grepl("^chrX:", `Genomic Location`)
        ),
        has_chrY = any(
          grepl("^chrY:", `Genomic Location`)
        ),
        .groups = "drop"
      )
    
    stopifnot(
      all(location_qc$n_records == 2L),
      all(location_qc$has_chrX),
      all(location_qc$has_chrY)
    )
    
    # Preserve all genomic locations in the
    # collapsed gene-level annotation.
    
    z <- z %>%
      dplyr::group_by(`Gene ID`) %>%
      dplyr::mutate(
        `Genomic Location` = paste(
          unique(`Genomic Location`),
          collapse = "; "
        ),
        cytoBand = paste(
          unique(cytoBand),
          collapse = "; "
        )
      ) %>%
      dplyr::slice_head(n = 1L) %>%
      dplyr::ungroup() %>%
      dplyr::select(
        dplyr::all_of(names(z))
      ) %>%
      dplyr::arrange(`Gene Symbol`)
    
    cat("\nPseudoautosomal records reconciled:\n")
    
    print(location_qc, width = Inf)
  }
  
  stopifnot(
    !anyDuplicated(z$`Gene ID`),
    !anyDuplicated(z$`Gene Symbol`),
    !anyNA(z$`Gene ID`)
  )
  
  cat("\nClinGen file:", basename(path), "\n")
  cat("Original records:", n_original, "\n")
  cat("Unique gene records:", nrow(z), "\n")
  cat("Collapsed records:", n_original - nrow(z), "\n")
  
  z
}

cg38 <- read_clingen(
  resources$path[1]
)

cg37 <- read_clingen(
  resources$path[2]
)

clingen_inventory <- dplyr::bind_rows(
  lapply(
    list(
      Original_GRCh38 = original,
      Verification_GRCh38 = cg38,
      Verification_GRCh37 = cg37
    ) %>% names(),
    function(nm) {
      
      z <- switch(
        nm,
        Original_GRCh38 = original,
        Verification_GRCh38 = cg38,
        Verification_GRCh37 = cg37
      )
      
      tibble::tibble(
        resource = nm,
        n_records = nrow(z),
        n_unique_gene_ids =
          dplyr::n_distinct(z$`Gene ID`),
        first_gene = z$`Gene Symbol`[1],
        last_gene = tail(z$`Gene Symbol`, 1),
        n_HI3 = sum(
          z$`Haploinsufficiency Score` == "3"
        )
      )
    }
  )
)

cat("\nCHECK 3: CLINGEN EXPORT INVENTORY\n")

print(
  clingen_inventory,
  n = Inf,
  width = Inf
)

cat("\nOriginal and repeated GRCh38 checksums identical:\n")

print(
  original_md5 ==
    unname(tools::md5sum(resources$path[1]))
)

# ------------------------------------------------------------
# 4. Compare gene identities and classifications
# ------------------------------------------------------------

compare_exports <- function(a, b, label) {
  
  aa <- a %>%
    dplyr::transmute(
      gene_id = `Gene ID`,
      symbol_a = `Gene Symbol`,
      HI_a = `Haploinsufficiency Score`,
      TS_a = `Triplosensitivity Score`
    )
  
  bb <- b %>%
    dplyr::transmute(
      gene_id = `Gene ID`,
      symbol_b = `Gene Symbol`,
      HI_b = `Haploinsufficiency Score`,
      TS_b = `Triplosensitivity Score`
    )
  
  joined <- dplyr::inner_join(
    aa, bb,
    by = "gene_id"
  )
  
  tibble::tibble(
    comparison = label,
    n_a = nrow(aa),
    n_b = nrow(bb),
    n_shared = nrow(joined),
    
    n_a_only = sum(
      !aa$gene_id %in% bb$gene_id
    ),
    
    n_b_only = sum(
      !bb$gene_id %in% aa$gene_id
    ),
    
    n_symbol_disagreements = sum(
      joined$symbol_a != joined$symbol_b,
      na.rm = TRUE
    ),
    
    n_HI_disagreements = sum(
      joined$HI_a != joined$HI_b,
      na.rm = TRUE
    ),
    
    n_TS_disagreements = sum(
      joined$TS_a != joined$TS_b,
      na.rm = TRUE
    )
  )
}

clingen_comparisons <- dplyr::bind_rows(
  compare_exports(
    original, cg38,
    "Original versus repeated GRCh38"
  ),
  compare_exports(
    cg38, cg37,
    "Repeated GRCh38 versus GRCh37"
  )
)

cat("\nCHECK 4: CLINGEN CROSS-EXPORT RECONCILIATION\n")

print(
  clingen_comparisons,
  n = Inf,
  width = Inf
)

cg37_only <- cg37 %>%
  dplyr::filter(
    !`Gene ID` %in% cg38$`Gene ID`
  ) %>%
  dplyr::select(
    `Gene Symbol`, `Gene ID`,
    `Haploinsufficiency Score`,
    `Triplosensitivity Score`
  )

cg38_only <- cg38 %>%
  dplyr::filter(
    !`Gene ID` %in% cg37$`Gene ID`
  ) %>%
  dplyr::select(
    `Gene Symbol`, `Gene ID`,
    `Haploinsufficiency Score`,
    `Triplosensitivity Score`
  )

cat("\nGenes present only in GRCh37:\n")
print(head(cg37_only, 20), width = Inf)

cat("\nGenes present only in GRCh38:\n")
print(head(cg38_only, 20), width = Inf)

# ------------------------------------------------------------
# 5. Inspect HGNC reference
# ------------------------------------------------------------

hgnc <- readr::read_tsv(
  resources$path[3],
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE
)

required_fields <- c(
  "hgnc_id",
  "symbol",
  "status",
  "locus_group",
  "locus_type",
  "ensembl_gene_id",
  "entrez_id",
  "prev_symbol",
  "alias_symbol"
)

stopifnot(
  all(required_fields %in% names(hgnc)),
  nrow(hgnc) > 40000L,
  nrow(readr::problems(hgnc)) == 0L,
  !anyNA(hgnc$hgnc_id),
  !anyDuplicated(hgnc$hgnc_id)
)

cat("\nCHECK 5: HGNC RESOURCE STRUCTURE\n")

cat("HGNC records:", nrow(hgnc), "\n")

print(names(hgnc))

cat("\nHGNC status categories:\n")

print(
  table(hgnc$status, useNA = "ifany")
)

cat("\nHGNC locus groups:\n")

print(
  table(
    hgnc$locus_group,
    useNA = "ifany"
  )
)

# ------------------------------------------------------------
# 6. Stable identifier coverage and uniqueness
# ------------------------------------------------------------

identifier_fields <- c(
  "hgnc_id",
  "symbol",
  "ensembl_gene_id",
  "entrez_id",
  "prev_symbol",
  "alias_symbol"
)

identifier_inventory <- dplyr::bind_rows(
  lapply(identifier_fields, function(field) {
    
    v <- hgnc[[field]]
    
    present <- !is.na(v) &
      trimws(v) != ""
    
    tibble::tibble(
      field = field,
      n_records = length(v),
      n_present = sum(present),
      n_missing = sum(!present),
      
      n_distinct_present =
        length(unique(v[present])),
      
      n_duplicate_present =
        sum(duplicated(v[present]))
    )
  })
)

cat("\nCHECK 6: HGNC IDENTIFIER INVENTORY\n")

print(
  identifier_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Save inspection results
#
# ClinGen completeness remains a separate decision.
# Do not automatically replace the original export.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_verification_resources =
    nrow(provenance),
  
  n_original_clingen =
    nrow(original),
  
  n_repeated_clingen_GRCh38 =
    nrow(cg38),
  
  n_clingen_GRCh37 =
    nrow(cg37),
  
  n_hgnc_records =
    nrow(hgnc),
  
  original_clingen_unchanged =
    identical(
      original_md5,
      unname(tools::md5sum(original_path))
    ),
  
  original_cache_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUT))
    ),
  
  resource_checksums_verified =
    all(
      provenance$md5 ==
        unname(tools::md5sum(provenance$path))
    ),
  
  gene_matching_performed = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$resource_verification_complete <-
  validation_summary$n_verification_resources == 3L &
  validation_summary$original_clingen_unchanged &
  validation_summary$original_cache_unchanged &
  validation_summary$resource_checksums_verified

stopifnot(
  isTRUE(
    validation_summary$resource_verification_complete
  )
)

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

qc_outputs <- list(
  "12b1a_resource_provenance.csv" =
    provenance,
  
  "12b1a_clingen_inventory.csv" =
    clingen_inventory,
  
  "12b1a_clingen_comparisons.csv" =
    clingen_comparisons,
  
  "12b1a_clingen_GRCh37_only.csv" =
    cg37_only,
  
  "12b1a_clingen_GRCh38_only.csv" =
    cg38_only,
  
  "12b1a_hgnc_identifier_inventory.csv" =
    identifier_inventory,
  
  "12b1a_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

OUT <- file.path(
  CACHE,
  "12_clingen_hgnc_verification.rds"
)

result <- list(
  provenance = provenance,
  original_clingen = original,
  clingen_GRCh38 = cg38,
  clingen_GRCh37 = cg37,
  clingen_inventory = clingen_inventory,
  clingen_comparisons = clingen_comparisons,
  clingen_GRCh37_only = cg37_only,
  clingen_GRCh38_only = cg38_only,
  hgnc = hgnc,
  identifier_inventory = identifier_inventory,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("CLINGEN AND HGNC VERIFICATION COMPLETE\n")
cat("============================================\n")

cat("Original resources unchanged: TRUE\n")
cat("Gene matching performed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")