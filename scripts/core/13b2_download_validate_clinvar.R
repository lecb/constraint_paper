
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13b2: CLINVAR RESOURCE ACQUISITION
#
# Freeze dated GRCh38 VCF and Tabix index.
# Verify NCBI-published VCF checksum.
# Inspect annotation schema and local index functionality.
# No variant matching or enrichment tests.
# ============================================================

suppressPackageStartupMessages({
  library(curl)
  library(dplyr)
  library(tibble)
  library(readr)
  library(Rsamtools)
  library(GenomicRanges)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
RAW <- file.path(BASE, "raw", "clinvar")

INPUTS <- c(
  preflight = file.path(
    CACHE, "13_clinvar_release_preflight.rds"
  ),
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["preflight"]])
selected <- x$selected

stopifnot(
  isTRUE(x$validation_summary$clinvar_preflight_complete),
  nrow(selected) == 1L,
  selected$release_date == as.Date("2026-11-29")
)

# ------------------------------------------------------------
# 1. Define frozen resource manifest
# ------------------------------------------------------------

resources <- tibble::tibble(
  resource = c("VCF", "Index", "Published MD5"),
  
  url = c(
    selected$vcf_url,
    selected$index_url,
    paste0(selected$vcf_url, ".md5")
  ),
  
  expected_bytes = c(
    201641562,
    612010,
    NA_real_
  )
) %>%
  dplyr::mutate(
    path = file.path(RAW, basename(url))
  )

cat("\nCHECK 1: FROZEN RESOURCE MANIFEST\n")

print(resources, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Download with local checkpoint reuse
# ------------------------------------------------------------

download_one <- function(j) {
  
  z <- resources[j, ]
  
  if (file.exists(z$path)) {
    
    cat("Reusing:", basename(z$path), "\n")
    
    origin <- "Existing local file"
    effective_url <- NA_character_
    
  } else {
    
    tmp <- tempfile(tmpdir = RAW)
    
    on.exit(
      if (file.exists(tmp)) unlink(tmp),
      add = TRUE
    )
    
    cat("Downloading:", basename(z$path), "\n")
    
    response <- curl::curl_fetch_disk(
      z$url,
      path = tmp,
      handle = curl::new_handle(
        followlocation = TRUE,
        failonerror = TRUE,
        connecttimeout = 30,
        timeout = 900
      )
    )
    
    stopifnot(
      response$status_code == 200L,
      file.info(tmp)$size > 0
    )
    
    if (!is.na(z$expected_bytes)) {
      
      stopifnot(
        file.info(tmp)$size ==
          z$expected_bytes
      )
    }
    
    stopifnot(file.rename(tmp, z$path))
    
    origin <- "New download"
    effective_url <- response$url
  }
  
  if (!is.na(z$expected_bytes)) {
    
    stopifnot(
      file.info(z$path)$size ==
        z$expected_bytes
    )
  }
  
  tibble::tibble(
    resource = z$resource,
    source_url = z$url,
    effective_url = effective_url,
    path = z$path,
    
    expected_bytes = z$expected_bytes,
    actual_bytes = file.info(z$path)$size,
    
    md5 = unname(tools::md5sum(z$path)),
    retrieval_origin = origin,
    
    validated_utc = format(
      Sys.time(),
      tz = "UTC",
      usetz = TRUE
    )
  )
}

# Retrieve published checksum first.

provenance <- dplyr::bind_rows(
  lapply(c(3L, 1L, 2L), download_one)
)

vcf_path <- resources$path[1]
index_path <- resources$path[2]
md5_path <- resources$path[3]

cat("\nCHECK 2: LOCAL RESOURCE PROVENANCE\n")

print(provenance, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Verify official NCBI checksum
# ------------------------------------------------------------

md5_text <- paste(
  readLines(md5_path, warn = FALSE),
  collapse = "\n"
)

published_md5 <- regmatches(
  md5_text,
  gregexpr(
    "\\b[[:xdigit:]]{32}\\b",
    md5_text,
    perl = TRUE
  )
)[[1]]

stopifnot(length(published_md5) == 1L)

published_md5 <- tolower(published_md5)

local_md5 <- tolower(
  unname(tools::md5sum(vcf_path))
)

checksum_verified <- identical(
  published_md5,
  local_md5
)

cat("\nCHECK 3: OFFICIAL CHECKSUM VERIFICATION\n")

cat("Published checksum:", published_md5, "\n")
cat("Local VCF checksum:", local_md5, "\n")
cat("Exact match:", checksum_verified, "\n")

stopifnot(checksum_verified)

# ------------------------------------------------------------
# 4. Inspect local Tabix header
# ------------------------------------------------------------

tbx <- Rsamtools::TabixFile(
  file = vcf_path,
  index = index_path
)

header_object <- Rsamtools::headerTabix(tbx)

header <- header_object$header
chromosomes <- Rsamtools::seqnamesTabix(tbx)

stopifnot(
  length(header) > 0L,
  length(chromosomes) > 0L
)

header_path <- file.path(
  RAW,
  "clinvar_20261129_vcf_header.txt"
)

writeLines(header, header_path)

cat("\nCHECK 4: VCF RELEASE AND ASSEMBLY HEADER\n")

release_header <- grep(
  "^##(fileformat|fileDate|reference|source|assembly)=",
  header,
  value = TRUE
)

cat(
  paste(release_header, collapse = "\n"),
  "\n"
)

cat("\nIndexed chromosomes:\n")
print(chromosomes)

reference_header <- grep(
  "^##(reference|assembly)=",
  header,
  value = TRUE
)

assembly_verified <- any(
  grepl(
    "GRCh38|hg38",
    reference_header,
    ignore.case = TRUE
  )
)

cat("\nGRCh38 assembly verified:", assembly_verified, "\n")

# ------------------------------------------------------------
# 5. Inspect INFO definitions
# ------------------------------------------------------------

info_lines <- grep(
  "^##INFO=<ID=",
  header,
  value = TRUE
)

info_schema <- tibble::tibble(
  field = sub(
    "^##INFO=<ID=([^,]+),.*$",
    "\\1",
    info_lines
  ),
  definition = info_lines
)

stopifnot(!anyDuplicated(info_schema$field))

cat("\nCHECK 5: COMPLETE INFO FIELD INVENTORY\n")

print(info_schema$field)

important_fields <- c(
  "ALLELEID",
  "CLNSIG",
  "CLNREVSTAT",
  "CLNSIGCONF",
  "CLNDN",
  "CLNDISDB",
  "CLNVC",
  "CLNVCSO",
  "GENEINFO",
  "MC",
  "ORIGIN",
  "CLNHGVS",
  "CLNVI",
  "CLNSIGINCL",
  "CLNDNINCL",
  "SCI",
  "SCIREVSTAT",
  "ONC",
  "ONCREVSTAT"
)

important_schema <- info_schema %>%
  dplyr::filter(field %in% important_fields)

cat("\nClinical annotation field definitions:\n")

print(
  important_schema,
  n = Inf,
  width = Inf
)

required_fields <- c(
  "ALLELEID",
  "CLNSIG",
  "CLNREVSTAT",
  "GENEINFO",
  "MC"
)

stopifnot(
  all(required_fields %in% info_schema$field)
)

# ------------------------------------------------------------
# 6. Local Tabix pilot query
#
# UBE4B region: schema and index validation only.
# No allele matching or clinical filtering.
# ------------------------------------------------------------

chr1 <- intersect(
  c("1", "chr1"),
  chromosomes
)

stopifnot(length(chr1) == 1L)

pilot_region <- GenomicRanges::GRanges(
  seqnames = chr1,
  ranges = IRanges::IRanges(
    start = 10000000L,
    end = 10200000L
  )
)

pilot_records <- unlist(
  Rsamtools::scanTabix(
    tbx,
    param = pilot_region
  ),
  use.names = FALSE
)

stopifnot(length(pilot_records) > 0L)

pilot_fields <- strsplit(
  pilot_records,
  "\t",
  fixed = TRUE
)

stopifnot(
  all(lengths(pilot_fields) >= 8L)
)

pilot <- dplyr::bind_rows(
  lapply(pilot_fields, function(z) {
    
    tibble::tibble(
      chrom = z[1],
      pos = as.integer(z[2]),
      variation_id = z[3],
      ref = z[4],
      alt = z[5],
      qual = z[6],
      filter = z[7],
      info = z[8]
    )
  })
)

stopifnot(
  all(pilot$chrom == chr1),
  all(pilot$pos >= 10000000L),
  all(pilot$pos <= 10200000L)
)

cat("\nCHECK 6: LOCAL TABIX PILOT\n")

cat("Records retrieved:", nrow(pilot), "\n")

print(
  utils::head(
    pilot %>% dplyr::select(-info),
    10
  ),
  width = Inf
)

cat("\nFirst three complete INFO strings:\n")

cat(
  paste(
    utils::head(pilot$info, 3),
    collapse = "\n\n"
  ),
  "\n"
)

# ------------------------------------------------------------
# 7. Inspect pilot classification vocabulary
#
# Inventory only; no eligibility assignments.
# ------------------------------------------------------------

extract_info <- function(info, field) {
  
  tokens <- strsplit(
    info,
    ";",
    fixed = TRUE
  )[[1]]
  
  prefix <- paste0(field, "=")
  
  hits <- tokens[startsWith(tokens, prefix)]
  
  if (!length(hits)) return(NA_character_)
  
  stopifnot(length(hits) == 1L)
  
  substring(hits, nchar(prefix) + 1L)
}

pilot_vocab <- dplyr::bind_rows(
  lapply(
    c(
      "CLNSIG",
      "CLNREVSTAT",
      "CLNVC",
      "ORIGIN"
    ),
    function(field_name) {
      
      values <- vapply(
        pilot$info,
        extract_info,
        character(1),
        field = field_name
      )
      
      tibble::tibble(
        field = field_name,
        value = values
      ) %>%
        dplyr::count(field, value, sort = TRUE)
    }
  )
)

cat("\nCHECK 7: PILOT ANNOTATION VOCABULARY\n")

print(pilot_vocab, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  release_date = as.character(selected$release_date),
  
  n_local_resources = nrow(provenance),
  
  VCF_size_verified =
    file.info(vcf_path)$size == 201641562,
  
  index_size_verified =
    file.info(index_path)$size == 612010,
  
  official_VCF_MD5_verified =
    checksum_verified,
  
  GRCh38_assembly_verified =
    assembly_verified,
  
  n_indexed_chromosomes =
    length(chromosomes),
  
  n_INFO_fields =
    nrow(info_schema),
  
  required_INFO_fields_available =
    all(required_fields %in% info_schema$field),
  
  local_tabix_query_successful =
    nrow(pilot) > 0L,
  
  n_pilot_records =
    nrow(pilot),
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  variant_matching_performed = FALSE,
  clinical_filtering_performed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$clinvar_resource_complete <-
  validation_summary$n_local_resources == 3L &
  validation_summary$VCF_size_verified &
  validation_summary$index_size_verified &
  validation_summary$official_VCF_MD5_verified &
  validation_summary$GRCh38_assembly_verified &
  validation_summary$required_INFO_fields_available &
  validation_summary$local_tabix_query_successful &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "13b2_resource_provenance.csv" = provenance,
  "13b2_INFO_schema.csv" = info_schema,
  "13b2_important_INFO_fields.csv" = important_schema,
  "13b2_pilot_vocabulary.csv" = pilot_vocab,
  "13b2_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

stopifnot(
  isTRUE(validation_summary$clinvar_resource_complete)
)

OUT <- file.path(
  CACHE,
  "13_clinvar_validated_resource.rds"
)

saveRDS(
  list(
    release_date = selected$release_date,
    assembly = "GRCh38",
    
    vcf_path = vcf_path,
    index_path = index_path,
    published_md5 = published_md5,
    
    provenance = provenance,
    header_path = header_path,
    header = header,
    chromosomes = chromosomes,
    info_schema = info_schema,
    
    pilot_region = pilot_region,
    pilot_records = pilot,
    pilot_vocabulary = pilot_vocab,
    
    validation_summary = validation_summary
  ),
  OUT
)

stopifnot(file.exists(OUT))

cat("\n============================================\n")
cat("CLINVAR RESOURCE VALIDATION COMPLETE\n")
cat("============================================\n")

cat("Release: 2026-11-29\n")
cat("Assembly: GRCh38\n")
cat("Official VCF checksum verified: TRUE\n")
cat("Local Tabix query successful: TRUE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Variant matching performed: FALSE\n")
cat("Clinical filtering performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
