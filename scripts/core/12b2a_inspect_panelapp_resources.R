
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12b2a: PANELAPP RESOURCE PREFLIGHT
#
# Inspect signed-off panel catalogue and API schema.
# Freeze retrieved JSON responses and provenance.
# No gene matching or enrichment tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(curl)
  library(jsonlite)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
RAW <- file.path(BASE, "raw", "disease_annotations", "panelapp")

dir.create(RAW, recursive = TRUE, showWarnings = FALSE)

API <- "https://panelapp.genomicsengland.co.uk/api/v1"

INPUTS <- c(
  file.path(CACHE, "12_disease_resource_inspection.rds"),
  file.path(CACHE, "12_clingen_hgnc_verification.rds")
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

# ------------------------------------------------------------
# 1. Frozen JSON retrieval
# ------------------------------------------------------------

fetch_json <- function(url, filename) {
  
  path <- file.path(RAW, filename)
  sidecar <- paste0(path, ".provenance.csv")
  
  if (file.exists(path)) {
    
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
      p$source_url == url,
      p$md5 == unname(tools::md5sum(path))
    )
    
  } else {
    
    tmp <- tempfile(tmpdir = RAW)
    
    response <- curl::curl_fetch_disk(
      url,
      path = tmp,
      handle = curl::new_handle(
        followlocation = TRUE,
        failonerror = TRUE,
        timeout = 120,
        connecttimeout = 30,
        httpheader = c(
          Accept = "application/json"
        )
      )
    )
    
    stopifnot(response$status_code == 200L)
    
    # Validate JSON before accepting the file.
    jsonlite::fromJSON(
      tmp, simplifyVector = FALSE
    )
    
    stopifnot(file.rename(tmp, path))
    
    p <- tibble::tibble(
      source_url = url,
      effective_url = response$url,
      path = path,
      retrieved_utc = format(
        Sys.time(), tz = "UTC", usetz = TRUE
      ),
      size_bytes = as.character(file.info(path)$size),
      md5 = unname(tools::md5sum(path))
    )
    
    readr::write_csv(p, sidecar)
  }
  
  list(
    data = jsonlite::fromJSON(
      path, simplifyVector = FALSE
    ),
    provenance = p
  )
}

# ------------------------------------------------------------
# 2. Retrieve paginated catalogues
# ------------------------------------------------------------

fetch_catalogue <- function(url, prefix) {
  
  records <- list()
  provenance <- list()
  visited <- character()
  page <- 0L
  expected_count <- NULL
  
  while (
    !is.null(url) &&
    length(url) == 1L &&
    nzchar(url)
  ) {
    
    stopifnot(
      !url %in% visited,
      startsWith(
        url,
        "https://panelapp.genomicsengland.co.uk/"
      )
    )
    
    visited <- c(visited, url)
    page <- page + 1L
    
    response <- fetch_json(
      url,
      sprintf("%s_page_%03d.json", prefix, page)
    )
    
    z <- response$data
    
    stopifnot(
      all(c("count", "results", "next") %in% names(z))
    )
    
    if (is.null(expected_count)) {
      expected_count <- z$count
    }
    
    stopifnot(z$count == expected_count)
    
    records <- c(records, z$results)
    provenance[[page]] <- response$provenance
    
    cat(
      prefix, "- page", page,
      "- cumulative records:", length(records), "\n"
    )
    
    url <- z[["next"]]
    
    Sys.sleep(0.25)
  }
  
  stopifnot(length(records) == expected_count)
  
  list(
    records = records,
    n_pages = page,
    expected_count = expected_count,
    provenance = dplyr::bind_rows(provenance)
  )
}

signed <- fetch_catalogue(
  paste0(API, "/panels/signedoff/?display=all"),
  "signedoff"
)

cat("\nCHECK 1: SIGNED-OFF CATALOGUE\n")

cat("Reported records:", signed$expected_count, "\n")
cat("Retrieved records:", length(signed$records), "\n")
cat("Pages:", signed$n_pages, "\n")

cat("\nFirst signed-off record:\n")

str(signed$records[[1]], max.level = 3)

# ------------------------------------------------------------
# 3. Current panel metadata catalogue
#
# Used for eligibility assessment, not gene content.
# ------------------------------------------------------------

catalogue <- fetch_catalogue(
  paste0(API, "/panels/"),
  "panel_metadata"
)

cat("\nCHECK 2: PANEL METADATA CATALOGUE\n")

cat("Reported records:", catalogue$expected_count, "\n")
cat("Retrieved records:", length(catalogue$records), "\n")
cat("Pages:", catalogue$n_pages, "\n")

cat("\nFirst panel metadata record:\n")

str(catalogue$records[[1]], max.level = 3)

# ------------------------------------------------------------
# 4. Inspect catalogue field coverage
# ------------------------------------------------------------

field_inventory <- function(records, resource) {
  
  fields <- sort(unique(unlist(
    lapply(records, names)
  )))
  
  tibble::tibble(
    resource = resource,
    field = fields,
    n_present = vapply(
      fields,
      function(f) {
        sum(vapply(
          records,
          function(z) {
            !is.null(z[[f]]) &&
              length(z[[f]]) > 0L
          },
          logical(1)
        ))
      },
      integer(1)
    ),
    n_records = length(records)
  )
}

schema <- dplyr::bind_rows(
  field_inventory(
    signed$records, "Signed-off catalogue"
  ),
  field_inventory(
    catalogue$records, "Panel metadata"
  )
)

cat("\nCHECK 3: CATALOGUE SCHEMA\n")

print(schema, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Inspect panel types
# ------------------------------------------------------------

panel_types <- lapply(
  catalogue$records,
  function(z) z$panel_types
)

cat("\nCHECK 4: PANEL TYPE STRUCTURE\n")

nonempty <- which(lengths(panel_types) > 0L)

if (length(nonempty)) {
  str(
    panel_types[[nonempty[1]]],
    max.level = 3
  )
}

type_records <- dplyr::bind_rows(
  lapply(catalogue$records, function(z) {
    
    types <- z$panel_types
    
    if (is.null(types) || !length(types)) {
      return(NULL)
    }
    
    dplyr::bind_rows(
      lapply(types, function(t) {
        
        tibble::tibble(
          panel_id = as.character(z$id),
          panel_name = as.character(z$name),
          panel_type = jsonlite::toJSON(
            t, auto_unbox = TRUE
          )
        )
      })
    )
  })
)

cat("\nPanel type combinations:\n")

if (nrow(type_records)) {
  
  print(
    type_records %>%
      dplyr::count(
        panel_type,
        sort = TRUE
      ),
    n = Inf,
    width = Inf
  )
}

# ------------------------------------------------------------
# 6. Version-specific pilot response
#
# Documented PanelApp example:
# panel 846, version 7.0.
# Used only to inspect the response schema.
# ------------------------------------------------------------

pilot <- fetch_json(
  paste0(API, "/panels/846/?version=7.0"),
  "pilot_panel_846_version_7.0.json"
)

cat("\nCHECK 5: VERSION-SPECIFIC PANEL RESPONSE\n")

cat("Top-level fields:\n")
print(names(pilot$data))

cat("\nPanel ID and version:\n")
print(pilot$data$id)
print(pilot$data$version)

cat("\nGene entity count:\n")
print(length(pilot$data$genes))

if (length(pilot$data$genes)) {
  
  cat("\nFirst gene record:\n")
  
  str(
    pilot$data$genes[[1]],
    max.level = 5
  )
  
  cat("\nGene confidence classifications:\n")
  
  print(table(
    vapply(
      pilot$data$genes,
      function(z) {
        if (is.null(z$confidence_level)) {
          return(NA_character_)
        }
        as.character(z$confidence_level)
      },
      character(1)
    ),
    useNA = "ifany"
  ))
}

# ------------------------------------------------------------
# 7. Provenance and validation
# ------------------------------------------------------------

provenance <- dplyr::bind_rows(
  signed$provenance,
  catalogue$provenance,
  pilot$provenance
)

validation_summary <- tibble::tibble(
  n_signedoff_records = length(signed$records),
  n_signedoff_pages = signed$n_pages,
  n_panel_metadata_records = length(catalogue$records),
  n_panel_metadata_pages = catalogue$n_pages,
  n_frozen_json_files = nrow(provenance),
  
  signedoff_count_reconciled =
    length(signed$records) == signed$expected_count,
  
  panel_metadata_count_reconciled =
    length(catalogue$records) == catalogue$expected_count,
  
  pilot_version_verified =
    identical(as.character(pilot$data$version), "7.0"),
  
  raw_checksums_verified = all(
    provenance$md5 ==
      unname(tools::md5sum(provenance$path))
  ),
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  gene_matching_performed = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$panelapp_preflight_complete <-
  validation_summary$signedoff_count_reconciled &
  validation_summary$panel_metadata_count_reconciled &
  validation_summary$pilot_version_verified &
  validation_summary$raw_checksums_verified &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 6: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

stopifnot(
  isTRUE(
    validation_summary$panelapp_preflight_complete
  )
)

readr::write_csv(
  schema,
  file.path(QC, "12b2a_panelapp_schema.csv")
)

readr::write_csv(
  type_records,
  file.path(QC, "12b2a_panelapp_panel_types.csv")
)

readr::write_csv(
  provenance,
  file.path(QC, "12b2a_panelapp_provenance.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "12b2a_validation_summary.csv")
)

OUT <- file.path(
  CACHE, "12_panelapp_preflight.rds"
)

saveRDS(
  list(
    signedoff = signed$records,
    panel_metadata = catalogue$records,
    pilot_panel = pilot$data,
    schema = schema,
    panel_types = type_records,
    provenance = provenance,
    validation_summary = validation_summary
  ),
  OUT
)

stopifnot(file.exists(OUT))

cat("\n============================================\n")
cat("PANELAPP PREFLIGHT COMPLETE\n")
cat("============================================\n")

cat("Gene matching performed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Output cache:", OUT, "\n")
