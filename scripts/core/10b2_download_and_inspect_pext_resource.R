
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10b2: DOWNLOAD AND INSPECT PEXT RESOURCE
#
# Resource: gnomAD v4.1 GTEx v10 annotation-level pext
#
# Download the official public TSV mirror.
# Verify remote identity and local compressed file integrity.
# Preserve raw resource and provenance.
# Inspect schema and representative annotation records.
#
# No full resource extraction.
# No variant annotation.
# No hypothesis testing.
# No new software installation.
# ============================================================

suppressPackageStartupMessages({
  library(curl)
  library(readr)
  library(dplyr)
  library(tibble)
})

# ------------------------------------------------------------
# 1. Paths and expected resource identity
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "pext_gtex_v10"
)

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

for (p in c(RAW_DIR, CACHE_DIR, QC_DIR)) {
  
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

RESOURCE_NAME <-
  "gnomad.pext.gtex_v10.annotation_level.tsv.gz"

RESOURCE_URL <- paste0(
  "https://storage.googleapis.com/",
  "gcp-public-data--gnomad/",
  "release/4.1/pext/",
  RESOURCE_NAME
)

RESOURCE_PATH <- file.path(
  RAW_DIR,
  RESOURCE_NAME
)

PROVENANCE_PATH <- file.path(
  RAW_DIR,
  "resource_provenance.csv"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "10_pext_resource_inspection.rds"
)

EXPECTED_BYTES <- 729242796

EXPECTED_ETAG <-
  "ab9e06558baed06bc0fe6b6eb6f64aec"

N_INSPECT <- 10000L

# ------------------------------------------------------------
# 2. Recheck remote resource identity
# ------------------------------------------------------------

head_handle <- curl::new_handle()

curl::handle_setopt(
  head_handle,
  nobody = TRUE,
  followlocation = TRUE,
  connecttimeout = 30L,
  timeout = 60L,
  failonerror = TRUE
)

remote <- curl::curl_fetch_memory(
  RESOURCE_URL,
  handle = head_handle
)

headers <- curl::parse_headers_list(
  remote$headers
)

get_header <- function(headers, nm) {
  
  value <- headers[[nm]]
  
  if (is.null(value)) {
    return(NA_character_)
  }
  
  as.character(
    utils::tail(value, 1L)
  )
}

remote_bytes <- as.numeric(
  get_header(
    headers,
    "content-length"
  )
)

remote_etag <- gsub(
  '"',
  "",
  get_header(headers, "etag"),
  fixed = TRUE
)

remote_last_modified <- get_header(
  headers,
  "last-modified"
)

remote_generation <- get_header(
  headers,
  "x-goog-generation"
)

remote_hash <- get_header(
  headers,
  "x-goog-hash"
)

remote_qc <- tibble::tibble(
  url = RESOURCE_URL,
  status_code = remote$status_code,
  expected_bytes = EXPECTED_BYTES,
  reported_bytes = remote_bytes,
  expected_etag = EXPECTED_ETAG,
  reported_etag = remote_etag,
  last_modified = remote_last_modified,
  object_generation = remote_generation,
  reported_hash = remote_hash,
  size_matches =
    remote_bytes == EXPECTED_BYTES,
  etag_matches =
    remote_etag == EXPECTED_ETAG
)

cat("\nCHECK 1: REMOTE RESOURCE IDENTITY\n")

print(
  remote_qc,
  width = Inf
)

stopifnot(
  remote$status_code == 200L,
  isTRUE(remote_qc$size_matches),
  isTRUE(remote_qc$etag_matches)
)

# ------------------------------------------------------------
# 3. Download resource
#
# Download to a temporary file.
# Promote to the authoritative raw resource only
# after verification.
#
# Existing raw files are never overwritten.
# ------------------------------------------------------------

download_performed <- FALSE

if (!file.exists(RESOURCE_PATH)) {
  
  temporary_path <- tempfile(
    pattern = "pext_download_",
    tmpdir = RAW_DIR,
    fileext = ".tsv.gz"
  )
  
  download_handle <- curl::new_handle()
  
  curl::handle_setopt(
    download_handle,
    followlocation = TRUE,
    connecttimeout = 30L,
    timeout = 3600L,
    failonerror = TRUE,
    noprogress = FALSE
  )
  
  # Ensure the downloaded object has the same ETag
  # as the resource verified during preflight.
  
  curl::handle_setheaders(
    download_handle,
    "If-Match" = paste0(
      '"',
      EXPECTED_ETAG,
      '"'
    )
  )
  
  cat("\n[DOWNLOAD] Retrieving official pext TSV\n")
  
  downloaded <- curl::curl_fetch_disk(
    RESOURCE_URL,
    path = temporary_path,
    handle = download_handle
  )
  
  download_headers <- curl::parse_headers_list(
    downloaded$headers
  )
  
  download_etag <- gsub(
    '"',
    "",
    get_header(download_headers, "etag"),
    fixed = TRUE
  )
  
  stopifnot(
    downloaded$status_code == 200L,
    file.exists(temporary_path),
    file.info(temporary_path)$size ==
      EXPECTED_BYTES,
    identical(
      download_etag,
      EXPECTED_ETAG
    )
  )
  
  validation_path <- temporary_path
  
  download_performed <- TRUE
  
} else {
  
  cat("\n[DOWNLOAD] Existing resource found\n")
  cat("Existing raw resource will not be overwritten.\n")
  
  stopifnot(
    file.info(RESOURCE_PATH)$size ==
      EXPECTED_BYTES
  )
  
  validation_path <- RESOURCE_PATH
}

# ------------------------------------------------------------
# 4. Validate gzip integrity
#
# gzip -t checks the compressed stream without writing
# the decompressed resource to disk.
# ------------------------------------------------------------

gzip_executable <- unname(
  Sys.which("gzip")
)

stopifnot(nzchar(gzip_executable))

cat("\n[VALIDATION] Checking gzip integrity\n")

gzip_result <- system2(
  gzip_executable,
  args = c(
    "-t",
    shQuote(validation_path)
  ),
  stdout = TRUE,
  stderr = TRUE
)

gzip_status <- attr(
  gzip_result,
  "status"
)

gzip_pass <- is.null(gzip_status) ||
  identical(as.integer(gzip_status), 0L)

if (!gzip_pass) {
  
  print(gzip_result)
  
  stop(
    "Compressed pext resource failed integrity validation."
  )
}

local_md5 <- unname(
  tools::md5sum(validation_path)
)

stopifnot(
  !is.na(local_md5),
  nzchar(local_md5)
)

# Compare with any previously recorded local checksum.

if (file.exists(PROVENANCE_PATH)) {
  
  previous_provenance <- readr::read_csv(
    PROVENANCE_PATH,
    show_col_types = FALSE,
    col_types = readr::cols(
      .default = readr::col_character()
    )
  )
  
  stopifnot(
    nrow(previous_provenance) == 1L,
    "local_md5" %in%
      names(previous_provenance),
    identical(
      previous_provenance$local_md5,
      local_md5
    )
  )
}

if (download_performed) {
  
  stopifnot(
    !file.exists(RESOURCE_PATH),
    file.rename(
      validation_path,
      RESOURCE_PATH
    )
  )
}

stopifnot(
  file.exists(RESOURCE_PATH),
  file.info(RESOURCE_PATH)$size ==
    EXPECTED_BYTES,
  identical(
    unname(
      tools::md5sum(RESOURCE_PATH)
    ),
    local_md5
  )
)

resource_qc <- tibble::tibble(
  resource_path = RESOURCE_PATH,
  expected_bytes = EXPECTED_BYTES,
  local_bytes =
    file.info(RESOURCE_PATH)$size,
  local_md5 = local_md5,
  remote_etag = remote_etag,
  local_md5_equals_remote_etag =
    local_md5 == remote_etag,
  gzip_integrity_passed = gzip_pass,
  download_performed =
    download_performed
)

cat("\nCHECK 2: LOCAL RESOURCE VALIDATION\n")

print(
  resource_qc,
  width = Inf
)

# ------------------------------------------------------------
# 5. Preserve resource provenance
# ------------------------------------------------------------

provenance <- tibble::tibble(
  resource_name = RESOURCE_NAME,
  resource_url = RESOURCE_URL,
  gnomad_release_directory = "4.1",
  expression_release = "GTEx v10",
  expected_reference_assembly = "GRCh38",
  resource_type = "Annotation-level pext TSV",
  local_path = RESOURCE_PATH,
  local_bytes =
    file.info(RESOURCE_PATH)$size,
  local_md5 = local_md5,
  remote_etag = remote_etag,
  remote_last_modified =
    remote_last_modified,
  remote_generation = remote_generation,
  remote_reported_hash = remote_hash,
  gzip_integrity_passed = gzip_pass,
  provenance_recorded_utc = format(
    Sys.time(),
    tz = "UTC",
    usetz = TRUE
  )
)

if (!file.exists(PROVENANCE_PATH)) {
  
  readr::write_csv(
    provenance,
    PROVENANCE_PATH
  )
}

# ------------------------------------------------------------
# 6. Inspect resource header
# ------------------------------------------------------------

header <- names(
  readr::read_tsv(
    RESOURCE_PATH,
    n_max = 0L,
    show_col_types = FALSE,
    col_types = readr::cols(
      .default = readr::col_character()
    )
  )
)

stopifnot(
  length(header) > 0L,
  !anyDuplicated(header)
)

header_inventory <- tibble::tibble(
  column_index = seq_along(header),
  column_name = header
)

cat("\nCHECK 3: COMPLETE RESOURCE HEADER\n")

print(
  header_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Check anticipated annotation fields
#
# Report missing fields without assuming the resource
# has exactly the schema expected by historical scripts.
# ------------------------------------------------------------

expected_fields <- c(
  "locus",
  "alleles",
  "gene_id",
  "gene_symbol",
  "most_severe_consequence",
  "lof",
  "lof_flags",
  "exp_prop_mean"
)

field_inventory <- tibble::tibble(
  field = expected_fields,
  available =
    expected_fields %in% header
)

cat("\nCHECK 4: EXPECTED ANNOTATION FIELDS\n")

print(
  field_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Read the first 10000 annotation rows
#
# Preserve original string representations of
# loci, alleles, identifiers and missing values.
#
# This is an initial schema sample, not a random
# or genome-wide representative sample.
# ------------------------------------------------------------

sample_raw <- readr::read_tsv(
  RESOURCE_PATH,
  n_max = N_INSPECT,
  show_col_types = FALSE,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  na = c("", "NA")
)

stopifnot(
  nrow(sample_raw) == N_INSPECT,
  identical(
    names(sample_raw),
    header
  )
)

parse_problems <- readr::problems(
  sample_raw
)

stopifnot(
  nrow(parse_problems) == 0L
)

sample_completeness <- tibble::tibble(
  column = names(sample_raw),
  n_missing = vapply(
    sample_raw,
    function(x) sum(is.na(x)),
    integer(1)
  ),
  n_distinct = vapply(
    sample_raw,
    dplyr::n_distinct,
    integer(1)
  )
)

cat("\nCHECK 5: SAMPLE FIELD COMPLETENESS\n")

print(
  sample_completeness,
  n = Inf,
  width = Inf
)

cat("\nCHECK 6: EXAMPLE ANNOTATION RECORDS\n")

available_fields <- intersect(
  expected_fields,
  names(sample_raw)
)

print(
  sample_raw %>%
    dplyr::select(
      dplyr::all_of(available_fields)
    ) %>%
    utils::head(15L),
  width = Inf
)

# ------------------------------------------------------------
# 9. Inspect mean pext values
#
# Distinguish missing values, genuine zeros,
# non-numeric annotations and values outside [0,1].
#
# Do not clip values or replace missing annotations.
# ------------------------------------------------------------

pext_qc <- NULL

if ("exp_prop_mean" %in% names(sample_raw)) {
  
  x_raw <- sample_raw$exp_prop_mean
  
  x_num <- suppressWarnings(
    as.numeric(x_raw)
  )
  
  numeric_available <- is.finite(x_num)
  
  pext_qc <- tibble::tibble(
    n_sample_rows = length(x_raw),
    n_missing_raw =
      sum(is.na(x_raw)),
    n_non_numeric_nonmissing =
      sum(
        !is.na(x_raw) &
          is.na(x_num)
      ),
    n_nonfinite_numeric =
      sum(
        !is.na(x_num) &
          !is.finite(x_num)
      ),
    n_finite_numeric =
      sum(numeric_available),
    n_zero =
      sum(x_num == 0, na.rm = TRUE),
    n_below_zero =
      sum(x_num < 0, na.rm = TRUE),
    n_above_one =
      sum(x_num > 1, na.rm = TRUE),
    n_below_0_2 =
      sum(
        numeric_available &
          x_num < 0.2,
        na.rm = TRUE
      ),
    minimum = if (any(numeric_available)) {
      min(x_num[numeric_available])
    } else {
      NA_real_
    },
    maximum = if (any(numeric_available)) {
      max(x_num[numeric_available])
    } else {
      NA_real_
    }
  )
  
  cat("\nCHECK 7: PEXT NUMERIC INTEGRITY\n")
  
  print(
    pext_qc,
    width = Inf
  )
  
  cat("\nSample pext distribution:\n")
  
  print(
    summary(
      x_num[numeric_available]
    )
  )
}

# ------------------------------------------------------------
# 10. Inspect consequence and LOFTEE annotation strata
#
# These are descriptive counts from the initial sample.
# ------------------------------------------------------------

consequence_inventory <- NULL
loftee_inventory <- NULL

if (
  "most_severe_consequence" %in%
  names(sample_raw)
) {
  
  consequence_inventory <- sample_raw %>%
    dplyr::count(
      most_severe_consequence,
      name = "n_rows",
      sort = TRUE
    )
  
  cat("\nCHECK 8: SAMPLE CONSEQUENCE INVENTORY\n")
  
  print(
    consequence_inventory,
    n = Inf,
    width = Inf
  )
}

if (
  all(
    c("lof", "lof_flags") %in%
    names(sample_raw)
  )
) {
  
  loftee_inventory <- sample_raw %>%
    dplyr::count(
      lof,
      lof_flags,
      name = "n_rows",
      sort = TRUE
    )
  
  cat("\nCHECK 9: SAMPLE LOFTEE STRATA\n")
  
  print(
    loftee_inventory,
    n = Inf,
    width = Inf
  )
}

# ------------------------------------------------------------
# 11. Inspect annotation key structure
#
# Test uniqueness at progressively more specific
# annotation levels.
#
# Sample uniqueness does not prove global uniqueness.
# ------------------------------------------------------------

candidate_keys <- list(
  allele = c(
    "locus",
    "alleles"
  ),
  
  allele_gene = c(
    "locus",
    "alleles",
    "gene_id"
  ),
  
  allele_gene_consequence = c(
    "locus",
    "alleles",
    "gene_id",
    "most_severe_consequence"
  ),
  
  allele_gene_consequence_loftee = c(
    "locus",
    "alleles",
    "gene_id",
    "most_severe_consequence",
    "lof",
    "lof_flags"
  )
)

key_inventory <- dplyr::bind_rows(
  lapply(
    names(candidate_keys),
    function(nm) {
      
      fields <- candidate_keys[[nm]]
      
      available <- all(
        fields %in% names(sample_raw)
      )
      
      if (!available) {
        
        return(
          tibble::tibble(
            candidate_key = nm,
            fields = paste(
              fields,
              collapse = ";"
            ),
            available = FALSE,
            n_rows = nrow(sample_raw),
            n_distinct_keys = NA_integer_,
            n_repeated_keys = NA_integer_,
            maximum_rows_per_key = NA_integer_
          )
        )
      }
      
      counts <- sample_raw %>%
        dplyr::group_by(
          dplyr::across(
            dplyr::all_of(fields)
          )
        ) %>%
        dplyr::summarise(
          n_rows = dplyr::n(),
          .groups = "drop"
        )
      
      tibble::tibble(
        candidate_key = nm,
        fields = paste(
          fields,
          collapse = ";"
        ),
        available = TRUE,
        n_rows = nrow(sample_raw),
        n_distinct_keys = nrow(counts),
        n_repeated_keys =
          sum(counts$n_rows > 1L),
        maximum_rows_per_key =
          max(counts$n_rows)
      )
    }
  )
)

cat("\nCHECK 10: SAMPLE ANNOTATION KEY STRUCTURE\n")

print(
  key_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 12. Inspect repeated consequence annotations
#
# Retain all LOFTEE strata for inspection.
# Do not collapse or aggregate pext values.
# ------------------------------------------------------------

repeated_annotation_examples <- NULL

required_key <- candidate_keys$
  allele_gene_consequence

if (
  all(
    required_key %in%
    names(sample_raw)
  )
) {
  
  repeated_annotations <- sample_raw %>%
    dplyr::group_by(
      dplyr::across(
        dplyr::all_of(required_key)
      )
    ) %>%
    dplyr::filter(
      dplyr::n() > 1L
    ) %>%
    dplyr::ungroup()
  
  repeated_annotation_examples <-
    repeated_annotations %>%
    dplyr::select(
      dplyr::all_of(available_fields)
    ) %>%
    utils::head(30L)
  
  cat("\nCHECK 11: REPEATED ANNOTATION EXAMPLES\n")
  
  cat(
    "Rows sharing an allele-gene-consequence key:",
    nrow(repeated_annotations),
    "\n"
  )
  
  print(
    repeated_annotation_examples,
    n = Inf,
    width = Inf
  )
}

# ------------------------------------------------------------
# 13. Final validation
#
# This confirms resource retrieval and inspection only.
# Annotation compatibility remains to be established.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  remote_resource_verified =
    remote$status_code == 200L,
  expected_size_verified =
    file.info(RESOURCE_PATH)$size ==
    EXPECTED_BYTES,
  expected_remote_etag_verified =
    remote_etag == EXPECTED_ETAG,
  gzip_integrity_verified =
    gzip_pass,
  local_md5_recorded =
    nzchar(local_md5),
  n_resource_columns =
    length(header),
  n_expected_fields_available =
    sum(field_inventory$available),
  all_expected_fields_available =
    all(field_inventory$available),
  n_sample_rows =
    nrow(sample_raw),
  n_sample_parse_problems =
    nrow(parse_problems),
  full_resource_extraction_performed =
    FALSE,
  observed_variant_annotation_performed =
    FALSE,
  opportunity_annotation_performed =
    FALSE,
  pext_aggregation_performed =
    FALSE,
  hypothesis_tests_performed =
    FALSE
)

validation_summary$
  pext_resource_inspection_complete <-
  validation_summary$remote_resource_verified &
  validation_summary$expected_size_verified &
  validation_summary$expected_remote_etag_verified &
  validation_summary$gzip_integrity_verified &
  validation_summary$local_md5_recorded &
  validation_summary$n_sample_rows == N_INSPECT &
  validation_summary$n_sample_parse_problems == 0L

stopifnot(
  isTRUE(
    validation_summary$
      pext_resource_inspection_complete
  )
)

cat("\nCHECK 12: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 14. Save QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "10b2_remote_resource_qc.csv" =
    remote_qc,
  
  "10b2_local_resource_qc.csv" =
    resource_qc,
  
  "10b2_resource_header.csv" =
    header_inventory,
  
  "10b2_expected_field_inventory.csv" =
    field_inventory,
  
  "10b2_sample_completeness.csv" =
    sample_completeness,
  
  "10b2_sample_pext_numeric_qc.csv" =
    pext_qc,
  
  "10b2_sample_consequence_inventory.csv" =
    consequence_inventory,
  
  "10b2_sample_loftee_inventory.csv" =
    loftee_inventory,
  
  "10b2_sample_key_inventory.csv" =
    key_inventory,
  
  "10b2_repeated_annotation_examples.csv" =
    repeated_annotation_examples,
  
  "10b2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  if (!is.null(qc_outputs[[nm]])) {
    
    readr::write_csv(
      qc_outputs[[nm]],
      file.path(QC_DIR, nm)
    )
  }
}

# ------------------------------------------------------------
# 15. Save resource inspection cache
# ------------------------------------------------------------

result <- list(
  resource_name = RESOURCE_NAME,
  resource_url = RESOURCE_URL,
  resource_path = RESOURCE_PATH,
  resource_provenance = provenance,
  remote_qc = remote_qc,
  resource_qc = resource_qc,
  header = header,
  header_inventory = header_inventory,
  field_inventory = field_inventory,
  sample_raw = sample_raw,
  sample_completeness = sample_completeness,
  pext_qc = pext_qc,
  consequence_inventory =
    consequence_inventory,
  loftee_inventory = loftee_inventory,
  candidate_keys = candidate_keys,
  key_inventory = key_inventory,
  repeated_annotation_examples =
    repeated_annotation_examples,
  validation_summary =
    validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE_DIR,
  fileext = ".rds"
)

saveRDS(
  result,
  tmp
)

stopifnot(
  file.rename(tmp, OUTPUT_PATH),
  file.exists(OUTPUT_PATH),
  identical(
    unname(
      tools::md5sum(RESOURCE_PATH)
    ),
    local_md5
  )
)

# ------------------------------------------------------------
# 16. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("PEXT RESOURCE DOWNLOAD AND INSPECTION COMPLETE\n")
cat("============================================\n")

cat("\nResource:", RESOURCE_PATH, "\n")

cat(
  "Resource bytes:",
  file.info(RESOURCE_PATH)$size,
  "\n"
)

cat("Local MD5:", local_md5, "\n")
cat("Remote ETag:", remote_etag, "\n")
cat("Gzip integrity verified: TRUE\n")

cat(
  "Resource columns:",
  length(header),
  "\n"
)

cat(
  "Expected annotation fields available:",
  sum(field_inventory$available),
  "/",
  nrow(field_inventory),
  "\n"
)

cat("Sample rows inspected: 10000\n")
cat("Sample parse problems: 0\n")
cat("Full resource extraction: FALSE\n")
cat("Observed variant annotation: FALSE\n")
cat("Opportunity annotation: FALSE\n")
cat("PEXT aggregation performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")

cat("\nProvenance file:\n")
cat(PROVENANCE_PATH, "\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
