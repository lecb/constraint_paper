#!/usr/bin/env Rscript

# ============================================================
# MODULE 12b1: CLINICAL ANNOTATION RESOURCE INSPECTION
#
# Download and freeze ClinGen dosage sensitivity and G2P.
# Inspect resource schemas and annotation vocabularies.
#
# No enrichment tests.
# No gene classification changes.
# No existing raw files overwritten.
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

for (p in c(RAW, CACHE, QC)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

PRIMARY <- file.path(CACHE, "primary_burden_scores.rds")

stopifnot(file.exists(PRIMARY))

primary_md5 <- unname(tools::md5sum(PRIMARY))
primary <- readRDS(PRIMARY)

stopifnot(
  nrow(primary) == 360L,
  !anyDuplicated(primary$gene),
  sum(primary$group == "Discordant") == 32L,
  sum(primary$group == "Background") == 328L
)

resources <- tibble::tribble(
  ~resource, ~url, ~filename,
  
  "ClinGen_dosage",
  paste0(
    "https://ftp.clinicalgenome.org/",
    "ClinGen_gene_curation_list_GRCh38.tsv"
  ),
  "ClinGen_gene_curation_list_GRCh38.tsv",
  
  "G2P_all",
  paste0(
    "https://www.ebi.ac.uk/",
    "gene2phenotype/api/panel/all/download/"
  ),
  "G2P_all.csv"
) %>%
  dplyr::mutate(
    path = file.path(RAW, filename)
  )

# ------------------------------------------------------------
# 1. Freeze original source files
#
# Existing files are never silently replaced.
# Each resource receives its own provenance sidecar.
# ------------------------------------------------------------

download_resource <- function(i) {
  
  resource <- resources[i, ]
  
  path <- resource$path
  url <- resource$url
  
  sidecar <- paste0(path, ".provenance.csv")
  
  if (file.exists(path)) {
    
    if (!file.exists(sidecar)) {
      stop(
        "Existing resource lacks provenance: ",
        path
      )
    }
    
    provenance <- readr::read_csv(
      sidecar,
      col_types = readr::cols(
        .default = readr::col_character()
      ),
      show_col_types = FALSE
    )
    
    stopifnot(
      nrow(provenance) == 1L,
      provenance$md5 ==
        unname(tools::md5sum(path)),
      provenance$source_url == url
    )
    
    return(provenance)
  }
  
  tmp <- tempfile(tmpdir = RAW)
  
  handle <- curl::new_handle(
    followlocation = TRUE,
    timeout = 300,
    connecttimeout = 30,
    failonerror = TRUE
  )
  
  response <- curl::curl_fetch_disk(
    url,
    path = tmp,
    handle = handle
  )
  
  stopifnot(
    response$status_code == 200L,
    file.exists(tmp),
    file.info(tmp)$size > 1000
  )
  
  headers <- curl::parse_headers_list(
    response$headers
  )
  
  header_value <- function(key) {
    
    i <- match(
      tolower(key),
      tolower(names(headers))
    )
    
    if (is.na(i)) {
      return(NA_character_)
    }
    
    paste(headers[[i]], collapse = "; ")
  }
  
  con <- file(tmp, "rb")
  magic <- readBin(con, "raw", n = 2L)
  close(con)
  
  is_gzip <- identical(
    as.integer(magic),
    c(31L, 139L)
  )
  
  # Reject HTML error pages masquerading as data.
  
  con <- if (is_gzip) {
    gzfile(tmp, "rt")
  } else {
    file(tmp, "rt")
  }
  
  preview <- readLines(
    con,
    n = 10L,
    warn = FALSE
  )
  
  close(con)
  
  if (any(grepl(
    "<!DOCTYPE html|<html",
    preview,
    ignore.case = TRUE
  ))) {
    unlink(tmp)
    stop("Unexpected HTML response: ", url)
  }
  
  stopifnot(file.rename(tmp, path))
  
  provenance <- tibble::tibble(
    resource = resource$resource,
    source_url = url,
    effective_url = response$url,
    path = path,
    
    retrieved_utc = format(
      Sys.time(),
      tz = "UTC",
      usetz = TRUE
    ),
    
    http_status = as.character(
      response$status_code
    ),
    
    content_type =
      header_value("content-type"),
    
    content_disposition =
      header_value("content-disposition"),
    
    last_modified =
      header_value("last-modified"),
    
    etag = header_value("etag"),
    
    gzip_encoded = as.character(is_gzip),
    
    size_bytes = as.character(
      file.info(path)$size
    ),
    
    md5 = unname(tools::md5sum(path))
  )
  
  readr::write_csv(provenance, sidecar)
  
  provenance
}

provenance <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(resources)),
    download_resource
  )
)

cat("\nCHECK 1: RESOURCE PROVENANCE\n")

print(provenance, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Inspect ClinGen metadata and actual header
# ------------------------------------------------------------

clingen_path <- resources$path[
  resources$resource == "ClinGen_dosage"
]

clingen_preview <- readLines(
  clingen_path,
  n = 40L,
  warn = FALSE
)

cat("\nCHECK 2: CLINGEN RAW FILE HEADER\n")

cat(
  paste(
    seq_along(clingen_preview),
    clingen_preview,
    sep = ": ",
    collapse = "\n"
  ),
  "\n"
)

header_index <- grep(
  "^#?Gene Symbol\\t",
  clingen_preview
)

stopifnot(length(header_index) == 1L)

clingen_metadata <- if (header_index > 1L) {
  clingen_preview[seq_len(header_index - 1L)]
} else {
  character()
}

clingen <- readr::read_tsv(
  clingen_path,
  skip = header_index - 1L,
  col_types = readr::cols(
    .default = readr::col_character()
  ),
  show_col_types = FALSE,
  progress = FALSE
)

names(clingen) <- sub(
  "^#",
  "",
  names(clingen)
)

stopifnot(
  nrow(clingen) > 0L,
  !anyDuplicated(names(clingen)),
  nrow(readr::problems(clingen)) == 0L
)

cat("\nCHECK 3: CLINGEN TABLE STRUCTURE\n")

cat("Rows:", nrow(clingen), "\n")
cat("Columns:", ncol(clingen), "\n")

print(names(clingen))

print(
  utils::head(clingen, 3L),
  width = Inf
)

# ------------------------------------------------------------
# 3. Inspect ClinGen dosage classifications
# ------------------------------------------------------------

clingen_score_fields <- grep(
  "score|description",
  names(clingen),
  value = TRUE,
  ignore.case = TRUE
)

cat("\nCHECK 4: CLINGEN CLASSIFICATION VOCABULARY\n")

for (field in clingen_score_fields) {
  
  cat("\nFIELD:", field, "\n")
  
  print(
    table(
      clingen[[field]],
      useNA = "ifany"
    )
  )
}

# ------------------------------------------------------------
# 4. Read G2P, allowing compressed CSV responses
# ------------------------------------------------------------

g2p_path <- resources$path[
  resources$resource == "G2P_all"
]

con <- file(g2p_path, "rb")
magic <- readBin(con, "raw", n = 2L)
close(con)

g2p_is_gzip <- identical(
  as.integer(magic),
  c(31L, 139L)
)

g2p_connection <- if (g2p_is_gzip) {
  gzfile(g2p_path, open = "rb")
} else {
  file(g2p_path, open = "rb")
}

g2p <- tryCatch(
  readr::read_csv(
    g2p_connection,
    col_types = readr::cols(
      .default = readr::col_character()
    ),
    show_col_types = FALSE,
    progress = FALSE
  ),
  finally = close(g2p_connection)
)

stopifnot(
  nrow(g2p) > 0L,
  !anyDuplicated(names(g2p)),
  nrow(readr::problems(g2p)) == 0L
)

cat("\nCHECK 5: G2P TABLE STRUCTURE\n")

cat("Rows:", nrow(g2p), "\n")
cat("Columns:", ncol(g2p), "\n")

print(names(g2p))

print(
  utils::head(g2p, 3L),
  width = Inf
)

# ------------------------------------------------------------
# 5. Inspect disease annotation vocabularies
#
# Do not assume historical G2P labels remain current.
# ------------------------------------------------------------

g2p_fields <- grep(
  paste(
    c(
      "confidence",
      "allelic requirement",
      "molecular mechanism",
      "variant consequence",
      "^panel$"
    ),
    collapse = "|"
  ),
  names(g2p),
  ignore.case = TRUE,
  value = TRUE
)

cat("\nCHECK 6: G2P ANNOTATION VOCABULARIES\n")

for (field in g2p_fields) {
  
  cat("\nFIELD:", field, "\n")
  
  print(
    sort(
      table(
        g2p[[field]],
        useNA = "ifany"
      ),
      decreasing = TRUE
    )
  )
}

# ------------------------------------------------------------
# 6. Resource schema and missingness inventory
# ------------------------------------------------------------

make_inventory <- function(x, resource) {
  
  tibble::tibble(
    resource = resource,
    field = names(x),
    
    n_records = nrow(x),
    
    n_missing = vapply(
      x,
      function(z) {
        sum(is.na(z) | trimws(z) == "")
      },
      integer(1)
    ),
    
    n_distinct = vapply(
      x,
      function(z) {
        dplyr::n_distinct(z, na.rm = TRUE)
      },
      integer(1)
    )
  )
}

schema_inventory <- dplyr::bind_rows(
  make_inventory(clingen, "ClinGen_dosage"),
  make_inventory(g2p, "G2P_all")
)

cat("\nCHECK 7: RESOURCE SCHEMA AND MISSINGNESS\n")

print(
  schema_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Preliminary identifier inventory
#
# No gene matching at this stage.
# ------------------------------------------------------------

identifier_pattern <- paste(
  c(
    "gene symbol",
    "gene id",
    "hgnc",
    "ensembl",
    "previous gene",
    "gene mim"
  ),
  collapse = "|"
)

identifier_inventory <- schema_inventory %>%
  dplyr::filter(
    grepl(
      identifier_pattern,
      field,
      ignore.case = TRUE
    )
  )

cat("\nCHECK 8: AVAILABLE GENE IDENTIFIERS\n")

print(
  identifier_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_resources = nrow(provenance),
  n_clingen_records = nrow(clingen),
  n_g2p_records = nrow(g2p),
  
  n_clingen_columns = ncol(clingen),
  n_g2p_columns = ncol(g2p),
  
  n_clingen_parsing_problems =
    nrow(readr::problems(clingen)),
  
  n_g2p_parsing_problems =
    nrow(readr::problems(g2p)),
  
  raw_checksums_verified = all(
    provenance$md5 ==
      unname(tools::md5sum(provenance$path))
  ),
  
  primary_input_unchanged = identical(
    unname(tools::md5sum(PRIMARY)),
    primary_md5
  ),
  
  gene_membership_changed = FALSE,
  gene_matching_performed = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$disease_resource_inspection_complete <-
  validation_summary$n_resources == 2L &
  validation_summary$n_clingen_records > 0L &
  validation_summary$n_g2p_records > 0L &
  validation_summary$n_clingen_parsing_problems == 0L &
  validation_summary$n_g2p_parsing_problems == 0L &
  validation_summary$raw_checksums_verified &
  validation_summary$primary_input_unchanged

stopifnot(
  isTRUE(
    validation_summary$disease_resource_inspection_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 9. Save provenance and inspection cache
# ------------------------------------------------------------

readr::write_csv(
  provenance,
  file.path(RAW, "resource_provenance.csv")
)

readr::write_csv(
  schema_inventory,
  file.path(QC, "12b1_resource_schema_inventory.csv")
)

readr::write_csv(
  identifier_inventory,
  file.path(QC, "12b1_identifier_inventory.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "12b1_validation_summary.csv")
)

OUT <- file.path(
  CACHE,
  "12_disease_resource_inspection.rds"
)

result <- list(
  resource_provenance = provenance,
  clingen_metadata = clingen_metadata,
  clingen = clingen,
  g2p = g2p,
  schema_inventory = schema_inventory,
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
cat("DISEASE RESOURCE INSPECTION COMPLETE\n")
cat("============================================\n")

cat("Resources frozen: 2\n")
cat("Raw resource checksums verified: TRUE\n")
cat("Original primary gene cache unchanged: TRUE\n")
cat("Gene matching performed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")