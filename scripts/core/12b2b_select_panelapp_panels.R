
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12b2b: PANELAPP PANEL SELECTION
#
# Freeze eligible signed-off panel versions.
# Correct panel-type field: types, not panel_types.
# No API retrieval, gene matching or enrichment tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUT <- file.path(
  CACHE, "12_panelapp_preflight.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)

stopifnot(
  isTRUE(
    x$validation_summary$panelapp_preflight_complete
  ),
  length(x$signedoff) == 1330L,
  length(x$panel_metadata) == 433L
)

ELIGIBLE_TYPES <- c(
  "gms-rare-disease",
  "gms-rare-disease-virtual"
)

# ------------------------------------------------------------
# 1. Flatten catalogue records
# ------------------------------------------------------------

scalar <- function(z) {
  
  if (is.null(z) || length(z) == 0L) {
    return(NA_character_)
  }
  
  stopifnot(length(z) == 1L)
  
  as.character(z)
}

get_types <- function(z) {
  
  if (is.null(z$types)) {
    return(character())
  }
  
  unique(vapply(
    z$types,
    function(t) scalar(t$slug),
    character(1)
  ))
}

flatten_catalogue <- function(records) {
  
  dplyr::bind_rows(
    lapply(records, function(z) {
      
      types <- get_types(z)
      
      tibble::tibble(
        panel_id = scalar(z$id),
        panel_name = scalar(z$name),
        version = scalar(z$version),
        hash_id = scalar(z$hash_id),
        status = scalar(z$status),
        signed_off = scalar(z$signed_off),
        version_created = scalar(z$version_created),
        disease_group = scalar(z$disease_group),
        disease_sub_group =
          scalar(z$disease_sub_group),
        
        panel_types = paste(
          sort(types),
          collapse = ";"
        ),
        
        rare_disease_type =
          any(types %in% ELIGIBLE_TYPES),
        
        gms_signedoff_type =
          "gms-signed-off" %in% types,
        
        n_genes = as.integer(
          scalar(z$stats$number_of_genes)
        ),
        
        n_strs = as.integer(
          scalar(z$stats$number_of_strs)
        ),
        
        n_regions = as.integer(
          scalar(z$stats$number_of_regions)
        )
      )
    })
  )
}

signed <- flatten_catalogue(x$signedoff)
current <- flatten_catalogue(x$panel_metadata)

stopifnot(
  nrow(signed) == 1330L,
  nrow(current) == 433L,
  !anyNA(signed$panel_id),
  !anyNA(signed$version),
  !anyNA(signed$signed_off),
  !anyDuplicated(current$panel_id)
)

cat("\nCHECK 1: CATALOGUE INVENTORY\n")

print(
  tibble::tibble(
    signedoff_records = nrow(signed),
    unique_signedoff_panels =
      dplyr::n_distinct(signed$panel_id),
    current_panels = nrow(current),
    signedoff_panel_version_duplicates =
      sum(duplicated(signed[c("panel_id", "version")])),
    signedoff_panels_absent_from_current =
      length(setdiff(signed$panel_id, current$panel_id))
  ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Correct panel-type inventory
# ------------------------------------------------------------

make_type_inventory <- function(records, resource) {
  
  dplyr::bind_rows(
    lapply(records, function(z) {
      
      types <- get_types(z)
      
      if (!length(types)) return(NULL)
      
      tibble::tibble(
        resource = resource,
        panel_id = scalar(z$id),
        version = scalar(z$version),
        panel_type = types
      )
    })
  )
}

type_records <- dplyr::bind_rows(
  make_type_inventory(
    x$signedoff, "Signed-off"
  ),
  make_type_inventory(
    x$panel_metadata, "Current"
  )
)

type_inventory <- type_records %>%
  dplyr::group_by(resource, panel_type) %>%
  dplyr::summarise(
    n_panel_versions = dplyr::n(),
    n_unique_panels =
      dplyr::n_distinct(panel_id),
    .groups = "drop"
  )

cat("\nCHECK 2: CORRECTED PANEL TYPE INVENTORY\n")

print(type_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Validate signed-off panel-version identities
# ------------------------------------------------------------

duplicate_versions <- signed %>%
  dplyr::group_by(panel_id, version) %>%
  dplyr::filter(dplyr::n() > 1L) %>%
  dplyr::ungroup()

cat("\nCHECK 3: DUPLICATED PANEL-VERSION RECORDS\n")

print(
  duplicate_versions,
  n = Inf,
  width = Inf
)

# Collapse only completely identical flattened records.
# Conflicting records must be investigated separately.

signed_unique <- dplyr::distinct(signed)

stopifnot(
  !anyDuplicated(
    signed_unique[c("panel_id", "version")]
  )
)

# Validate component-based version ordering.

stopifnot(
  all(grepl(
    "^[0-9]+(\\.[0-9]+)*$",
    signed_unique$version
  )),
  numeric_version("4.11") > numeric_version("4.9")
)

# ------------------------------------------------------------
# 4. Panel-version eligibility
# ------------------------------------------------------------

current_public_ids <- current$panel_id[
  !is.na(current$status) &
    current$status == "public"
]

signed_unique <- signed_unique %>%
  dplyr::mutate(
    current_public_panel =
      panel_id %in% current_public_ids,
    
    public_signedoff_version =
      !is.na(status) &
      status == "public" &
      !is.na(signed_off) &
      nzchar(signed_off),
    
    eligible =
      public_signedoff_version &
      rare_disease_type &
      current_public_panel,
    
    exclusion_reason = dplyr::case_when(
      !public_signedoff_version ~
        "Not a public signed-off version",
      
      !rare_disease_type ~
        "No eligible GMS rare-disease type",
      
      !current_public_panel ~
        "Absent from current public catalogue",
      
      TRUE ~ "Eligible"
    )
  )

eligibility_inventory <- signed_unique %>%
  dplyr::group_by(exclusion_reason) %>%
  dplyr::summarise(
    n_panel_versions = dplyr::n(),
    n_unique_panels =
      dplyr::n_distinct(panel_id),
    .groups = "drop"
  )

cat("\nCHECK 4: PANEL ELIGIBILITY INVENTORY\n")

print(
  eligibility_inventory,
  n = Inf,
  width = Inf
)

candidates <- signed_unique %>%
  dplyr::filter(eligible)

stopifnot(nrow(candidates) > 0L)

# ------------------------------------------------------------
# 5. Select latest eligible signed-off version
# ------------------------------------------------------------

select_latest <- function(z) {
  
  versions <- numeric_version(z$version)
  
  idx <- order(
    versions,
    decreasing = TRUE
  )[1L]
  
  z[idx, , drop = FALSE]
}

manifest <- dplyr::bind_rows(
  lapply(
    split(candidates, candidates$panel_id),
    select_latest
  )
) %>%
  dplyr::arrange(as.integer(panel_id)) %>%
  dplyr::mutate(
    source_url = paste0(
      "https://panelapp.genomicsengland.co.uk/api/v1/panels/",
      panel_id,
      "/?version=",
      version
    ),
    
    filename = paste0(
      "panel_", panel_id,
      "_version_", version,
      ".json"
    )
  )

stopifnot(
  nrow(manifest) ==
    dplyr::n_distinct(candidates$panel_id),
  
  !anyDuplicated(manifest$panel_id),
  !anyDuplicated(manifest$filename),
  
  all(manifest$eligible),
  all(manifest$rare_disease_type),
  all(manifest$current_public_panel)
)

# Independently verify latest-version selection.

latest_version_qc <- vapply(
  seq_len(nrow(manifest)),
  function(i) {
    
    available <- candidates$version[
      candidates$panel_id ==
        manifest$panel_id[i]
    ]
    
    all(
      numeric_version(manifest$version[i]) >=
        numeric_version(available)
    )
  },
  logical(1)
)

stopifnot(all(latest_version_qc))

cat("\nCHECK 5: SELECTED PANEL MANIFEST\n")

cat("Eligible panel-version records:",
    nrow(candidates), "\n")

cat("Selected unique panels:",
    nrow(manifest), "\n")

cat("Reported gene entities across selected panels:",
    sum(manifest$n_genes, na.rm = TRUE), "\n")

cat("Latest eligible versions verified:",
    sum(latest_version_qc), "/", nrow(manifest), "\n")

print(
  manifest %>%
    dplyr::select(
      panel_id, panel_name,
      version, signed_off,
      n_genes, panel_types
    ) %>%
    utils::head(20),
  n = 20,
  width = Inf
)

# ------------------------------------------------------------
# 6. Compare selected signed-off and current versions
# ------------------------------------------------------------

version_comparison <- manifest %>%
  dplyr::select(
    panel_id, panel_name,
    selected_version = version,
    signed_off
  ) %>%
  dplyr::left_join(
    current %>%
      dplyr::select(
        panel_id,
        current_version = version,
        current_rare_disease_type = rare_disease_type
      ),
    by = "panel_id"
  ) %>%
  dplyr::mutate(
    same_version =
      selected_version == current_version
  )

stopifnot(
  nrow(version_comparison) == nrow(manifest),
  !anyNA(version_comparison$current_version)
)

cat("\nCHECK 6: SIGNED-OFF VERSUS CURRENT VERSIONS\n")

print(
  version_comparison %>%
    dplyr::count(
      same_version,
      current_rare_disease_type
    ),
  width = Inf
)

# ------------------------------------------------------------
# 7. Disease-group and panel-type inventory
# ------------------------------------------------------------

disease_group_inventory <- manifest %>%
  dplyr::group_by(disease_group) %>%
  dplyr::summarise(
    n_panels = dplyr::n(),
    n_reported_gene_entities =
      sum(n_genes, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(n_panels))

cat("\nCHECK 7: SELECTED DISEASE GROUPS\n")

print(
  disease_group_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Save manifest and validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_signedoff_records = nrow(signed),
  n_current_panels = nrow(current),
  
  n_eligible_panel_versions =
    nrow(candidates),
  
  n_selected_panels =
    nrow(manifest),
  
  n_duplicate_selected_panel_ids =
    sum(duplicated(manifest$panel_id)),
  
  n_latest_versions_verified =
    sum(latest_version_qc),
  
  all_selected_panels_current_public =
    all(manifest$current_public_panel),
  
  all_selected_versions_eligible =
    all(manifest$eligible),
  
  original_input_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUT))
  ),
  
  new_API_requests = FALSE,
  gene_matching_performed = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$panel_selection_complete <-
  validation_summary$n_selected_panels > 0L &
  validation_summary$n_duplicate_selected_panel_ids == 0L &
  validation_summary$n_latest_versions_verified ==
  validation_summary$n_selected_panels &
  validation_summary$all_selected_panels_current_public &
  validation_summary$all_selected_versions_eligible &
  validation_summary$original_input_unchanged

stopifnot(
  isTRUE(
    validation_summary$panel_selection_complete
  )
)

cat("\nCHECK 8: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12b2b_panel_type_inventory.csv" =
    type_inventory,
  
  "12b2b_panel_eligibility_inventory.csv" =
    eligibility_inventory,
  
  "12b2b_selected_panel_manifest.csv" =
    manifest,
  
  "12b2b_version_comparison.csv" =
    version_comparison,
  
  "12b2b_disease_group_inventory.csv" =
    disease_group_inventory,
  
  "12b2b_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

OUT <- file.path(
  CACHE, "12_panelapp_selected_manifest.rds"
)

saveRDS(
  list(
    eligible_types = ELIGIBLE_TYPES,
    signedoff_catalogue = signed_unique,
    current_catalogue = current,
    type_inventory = type_inventory,
    eligibility_inventory = eligibility_inventory,
    candidates = candidates,
    manifest = manifest,
    version_comparison = version_comparison,
    disease_group_inventory = disease_group_inventory,
    validation_summary = validation_summary
  ),
  OUT
)

stopifnot(file.exists(OUT))

cat("\n============================================\n")
cat("PANELAPP PANEL SELECTION COMPLETE\n")
cat("============================================\n")

cat("Selected panels:", nrow(manifest), "\n")
cat("Latest eligible versions verified: TRUE\n")
cat("Original input unchanged: TRUE\n")
cat("New API requests: FALSE\n")
cat("Gene matching performed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
