
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13b1: CLINVAR RELEASE PREFLIGHT
#
# Identify latest eligible archived GRCh38 release.
# Inspect VCF and index availability.
# No full VCF download or variant analysis.
# ============================================================

suppressPackageStartupMessages({
  library(curl)
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
RAW <- file.path(BASE, "raw", "clinvar")

dir.create(RAW, recursive = TRUE, showWarnings = FALSE)

CUTOFF <- as.Date("2026-12-02")

ROOT <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/pub/",
  "clinvar/vcf_GRCh38/"
)

INPUT <- file.path(
  CACHE, "06_constraint_aligned_variants_final.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

# ------------------------------------------------------------
# 1. Inspect official directory listing
# ------------------------------------------------------------

fetch_listing <- function(url, filename) {
  
  path <- file.path(RAW, filename)
  
  if (file.exists(path)) {
    
    body <- paste(
      readLines(path, warn = FALSE),
      collapse = "\n"
    )
    
  } else {
    
    r <- curl::curl_fetch_memory(
      url,
      handle = curl::new_handle(
        followlocation = TRUE,
        failonerror = TRUE,
        timeout = 120,
        connecttimeout = 30
      )
    )
    
    stopifnot(r$status_code == 200L)
    
    body <- rawToChar(r$content)
    
    writeLines(body, path)
  }
  
  matches <- regmatches(
    body,
    gregexpr(
      'href="[^"]+"',
      body,
      perl = TRUE
    )
  )[[1]]
  
  links <- sub('^href="', "", matches)
  links <- sub('"$', "", links)
  
  list(
    url = url,
    path = path,
    links = unique(links),
    md5 = unname(tools::md5sum(path))
  )
}

root_listing <- fetch_listing(
  ROOT,
  "GRCh38_directory_listing.html"
)

cat("\nCHECK 1: OFFICIAL GRCh38 DIRECTORY\n")

print(root_listing$links)

# ------------------------------------------------------------
# 2. Locate archived dated VCF releases
# ------------------------------------------------------------

archive_url <- paste0(ROOT, "archive_2.0/")

archive_listing <- tryCatch(
  fetch_listing(
    archive_url,
    "GRCh38_archive_2.0_listing.html"
  ),
  error = function(e) NULL
)

listings <- list(root_listing)

if (!is.null(archive_listing)) {
  
  listings[[length(listings) + 1L]] <-
    archive_listing
}

release_inventory <- dplyr::bind_rows(
  lapply(listings, function(z) {
    
    filenames <- z$links[
      grepl(
        "^clinvar_[0-9]{8}\\.vcf\\.gz$",
        z$links
      )
    ]
    
    if (!length(filenames)) return(NULL)
    
    dates <- sub(
      "^clinvar_([0-9]{8})\\.vcf\\.gz$",
      "\\1",
      filenames
    )
    
    tibble::tibble(
      filename = filenames,
      release_date = as.Date(
        dates, format = "%Y%m%d"
      ),
      directory = z$url,
      vcf_url = paste0(z$url, filenames),
      
      index_url = paste0(
        z$url, filenames, ".tbi"
      ),
      
      index_listed = paste0(
        filenames, ".tbi"
      ) %in% z$links
    )
  })
)

stopifnot(nrow(release_inventory) > 0L)

release_inventory <- release_inventory %>%
  dplyr::distinct(vcf_url, .keep_all = TRUE) %>%
  dplyr::arrange(desc(release_date))

cat("\nCHECK 2: MOST RECENT ARCHIVED RELEASES\n")

print(
  utils::head(release_inventory, 10),
  n = 10,
  width = Inf
)

# ------------------------------------------------------------
# 3. Select latest archived release before cutoff
# ------------------------------------------------------------

eligible <- release_inventory %>%
  dplyr::filter(
    release_date <= CUTOFF,
    index_listed
  )

stopifnot(nrow(eligible) > 0L)

selected <- eligible %>%
  dplyr::arrange(
    desc(release_date),
    directory
  ) %>%
  dplyr::slice_head(n = 1L)

stopifnot(
  nrow(selected) == 1L,
  selected$release_date <= CUTOFF
)

cat("\nCHECK 3: SELECTED CLINVAR RELEASE\n")

print(selected, width = Inf)

# ------------------------------------------------------------
# 4. Inspect remote HTTP metadata
# ------------------------------------------------------------

inspect_remote <- function(url, resource) {
  
  r <- curl::curl_fetch_memory(
    url,
    handle = curl::new_handle(
      nobody = TRUE,
      followlocation = TRUE,
      failonerror = FALSE,
      timeout = 120,
      connecttimeout = 30
    )
  )
  
  h <- curl::parse_headers_list(r$headers)
  
  get_header <- function(field) {
    
    idx <- match(
      tolower(field),
      tolower(names(h))
    )
    
    if (is.na(idx)) return(NA_character_)
    
    paste(h[[idx]], collapse = "; ")
  }
  
  tibble::tibble(
    resource = resource,
    url = url,
    effective_url = r$url,
    http_status = r$status_code,
    content_length = get_header("content-length"),
    last_modified = get_header("last-modified"),
    etag = get_header("etag"),
    accept_ranges = get_header("accept-ranges")
  )
}

remote_inventory <- dplyr::bind_rows(
  inspect_remote(selected$vcf_url, "ClinVar VCF"),
  inspect_remote(selected$index_url, "Tabix index")
)

cat("\nCHECK 4: REMOTE RESOURCE METADATA\n")

print(remote_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Freeze listing provenance and validation
# ------------------------------------------------------------

listing_provenance <- dplyr::bind_rows(
  lapply(listings, function(z) {
    
    tibble::tibble(
      url = z$url,
      path = z$path,
      md5 = z$md5
    )
  })
)

validation_summary <- tibble::tibble(
  n_archived_releases = nrow(release_inventory),
  
  selected_release_date =
    as.character(selected$release_date),
  
  selected_release_before_cutoff =
    selected$release_date <= CUTOFF,
  
  selected_index_listed =
    selected$index_listed,
  
  both_remote_resources_available =
    all(remote_inventory$http_status == 200L),
  
  directory_checksums_verified =
    all(
      listing_provenance$md5 ==
        unname(
          tools::md5sum(listing_provenance$path)
        )
    ),
  
  original_variant_cache_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUT))
    ),
  
  full_VCF_downloaded = FALSE,
  variant_matching_performed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$clinvar_preflight_complete <-
  validation_summary$selected_release_before_cutoff &
  validation_summary$selected_index_listed &
  validation_summary$both_remote_resources_available &
  validation_summary$directory_checksums_verified &
  validation_summary$original_variant_cache_unchanged

cat("\nCHECK 5: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

readr::write_csv(
  release_inventory,
  file.path(QC, "13b1_clinvar_release_inventory.csv")
)

readr::write_csv(
  selected,
  file.path(QC, "13b1_selected_clinvar_release.csv")
)

readr::write_csv(
  remote_inventory,
  file.path(QC, "13b1_remote_resource_inventory.csv")
)

readr::write_csv(
  listing_provenance,
  file.path(QC, "13b1_directory_provenance.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "13b1_validation_summary.csv")
)

OUT <- file.path(
  CACHE, "13_clinvar_release_preflight.rds"
)

saveRDS(
  list(
    cutoff = CUTOFF,
    release_inventory = release_inventory,
    selected = selected,
    remote_inventory = remote_inventory,
    listing_provenance = listing_provenance,
    validation_summary = validation_summary
  ),
  OUT
)

stopifnot(
  isTRUE(
    validation_summary$clinvar_preflight_complete
  )
)

cat("\n============================================\n")
cat("CLINVAR RELEASE PREFLIGHT COMPLETE\n")
cat("============================================\n")

cat(
  "Selected release:",
  as.character(selected$release_date), "\n"
)

cat("VCF:", selected$vcf_url, "\n")
cat("Index:", selected$index_url, "\n")
cat("Full VCF downloaded: FALSE\n")
cat("Variant matching performed: FALSE\n")
cat("Original variant cache unchanged: TRUE\n")
cat("Output cache:", OUT, "\n")
