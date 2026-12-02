
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12b2c: VERSION-SPECIFIC PANELAPP RETRIEVAL
#
# Retrieve frozen manifest of 285 signed-off panels.
# Resumable JSON checkpoints and checksum verification.
# Preserve panel-level gene annotations.
#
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

RAW <- file.path(
  BASE, "raw", "disease_annotations",
  "panelapp", "selected_panels"
)

dir.create(RAW, recursive = TRUE, showWarnings = FALSE)

INPUT <- file.path(
  CACHE, "12_panelapp_selected_manifest.rds"
)

OUT <- file.path(
  CACHE, "12_panelapp_gene_annotations.rds"
)

stopifnot(file.exists(INPUT))

input_md5 <- unname(tools::md5sum(INPUT))

x <- readRDS(INPUT)
manifest <- x$manifest

stopifnot(
  isTRUE(
    x$validation_summary$panel_selection_complete
  ),
  nrow(manifest) == 285L,
  !anyDuplicated(manifest$panel_id),
  !anyDuplicated(manifest$filename),
  sum(manifest$n_genes) == 49186L,
  all(manifest$eligible)
)

scalar <- function(z) {
  
  if (is.null(z) || length(z) == 0L) {
    return(NA_character_)
  }
  
  stopifnot(length(z) == 1L)
  
  as.character(z)
}

collapse_values <- function(z) {
  
  v <- unique(as.character(
    unlist(z, use.names = FALSE)
  ))
  
  v <- v[!is.na(v) & nzchar(v)]
  
  if (!length(v)) return(NA_character_)
  
  paste(v, collapse = "; ")
}

cat("\nCHECK 1: FROZEN MANIFEST VERIFIED\n")

cat("Selected panels:", nrow(manifest), "\n")
cat("Reported gene entities:", sum(manifest$n_genes), "\n")

# ------------------------------------------------------------
# 1. Validate identity of individual panel responses
# ------------------------------------------------------------

validate_identity <- function(z, m) {
  
  stopifnot(
    identical(scalar(z$id), m$panel_id),
    identical(scalar(z$version), m$version),
    identical(scalar(z$status), "public"),
    "genes" %in% names(z),
    "stats" %in% names(z)
  )
  
  invisible(TRUE)
}

# ------------------------------------------------------------
# 2. Resumable version-specific JSON retrieval
# ------------------------------------------------------------

retrieve_panel <- function(m) {
  
  path <- file.path(RAW, m$filename)
  sidecar <- paste0(path, ".provenance.csv")
  
  if (file.exists(path)) {
    
    if (!file.exists(sidecar)) {
      stop("Checkpoint missing provenance: ", path)
    }
    
    p <- readr::read_csv(
      sidecar,
      col_types = readr::cols(
        .default = readr::col_character()
      ),
      show_col_types = FALSE
    )
    
    stopifnot(
      nrow(p) == 1L,
      p$panel_id == m$panel_id,
      p$version == m$version,
      p$source_url == m$source_url,
      p$md5 == unname(tools::md5sum(path))
    )
    
    z <- jsonlite::fromJSON(
      path, simplifyVector = FALSE
    )
    
    validate_identity(z, m)
    
    return(list(
      panel = z,
      provenance = p,
      retrieval_origin = "Existing checkpoint"
    ))
  }
  
  tmp <- tempfile(tmpdir = RAW)
  
  on.exit(
    if (file.exists(tmp)) unlink(tmp),
    add = TRUE
  )
  
  response <- NULL
  last_error <- NULL
  
  for (attempt in seq_len(3L)) {
    
    response <- tryCatch(
      curl::curl_fetch_disk(
        m$source_url,
        path = tmp,
        handle = curl::new_handle(
          followlocation = TRUE,
          failonerror = TRUE,
          timeout = 180,
          connecttimeout = 30,
          httpheader = c(
            Accept = "application/json"
          )
        )
      ),
      error = function(e) {
        last_error <<- conditionMessage(e)
        NULL
      }
    )
    
    if (!is.null(response)) break
    
    Sys.sleep(attempt * 3)
  }
  
  if (is.null(response)) {
    stop("Retrieval failed: ", last_error)
  }
  
  stopifnot(
    response$status_code == 200L,
    file.info(tmp)$size > 0
  )
  
  z <- jsonlite::fromJSON(
    tmp, simplifyVector = FALSE
  )
  
  validate_identity(z, m)
  
  stopifnot(file.rename(tmp, path))
  
  p <- tibble::tibble(
    panel_id = m$panel_id,
    version = m$version,
    source_url = m$source_url,
    effective_url = response$url,
    path = path,
    
    retrieved_utc = format(
      Sys.time(), tz = "UTC", usetz = TRUE
    ),
    
    http_status = as.character(
      response$status_code
    ),
    
    size_bytes = as.character(
      file.info(path)$size
    ),
    
    md5 = unname(tools::md5sum(path))
  )
  
  readr::write_csv(p, sidecar)
  
  Sys.sleep(0.25)
  
  list(
    panel = z,
    provenance = p,
    retrieval_origin = "New download"
  )
}

# ------------------------------------------------------------
# 3. Retrieve all selected panels
# ------------------------------------------------------------

results <- vector("list", nrow(manifest))
failures <- list()

for (i in seq_len(nrow(manifest))) {
  
  m <- manifest[i, ]
  
  results[[i]] <- tryCatch(
    retrieve_panel(m),
    error = function(e) {
      
      failures[[length(failures) + 1L]] <<-
        tibble::tibble(
          panel_id = m$panel_id,
          version = m$version,
          source_url = m$source_url,
          error = conditionMessage(e)
        )
      
      NULL
    }
  )
  
  cat(
    sprintf(
      "[%03d/%03d] Panel %s v%s: %s\n",
      i,
      nrow(manifest),
      m$panel_id,
      m$version,
      if (is.null(results[[i]])) {
        "FAILED"
      } else {
        results[[i]]$retrieval_origin
      }
    )
  )
}

failure_table <- if (length(failures)) {
  dplyr::bind_rows(failures)
} else {
  tibble::tibble(
    panel_id = character(),
    version = character(),
    source_url = character(),
    error = character()
  )
}

readr::write_csv(
  failure_table,
  file.path(QC, "12b2c_retrieval_failures.csv")
)

cat("\nCHECK 2: RETRIEVAL STATUS\n")

cat(
  "Successful panels:",
  sum(!vapply(results, is.null, logical(1))),
  "\n"
)

cat("Failed panels:", nrow(failure_table), "\n")

if (nrow(failure_table) > 0L) {
  
  print(failure_table, n = Inf, width = Inf)
  
  stop(
    "Incomplete retrieval. Rerun to resume ",
    "using verified local checkpoints."
  )
}

# ------------------------------------------------------------
# 4. Reconcile panel entity counts
# ------------------------------------------------------------

panel_qc <- dplyr::bind_rows(
  lapply(seq_len(nrow(manifest)), function(i) {
    
    m <- manifest[i, ]
    z <- results[[i]]$panel
    
    tibble::tibble(
      panel_id = m$panel_id,
      panel_name = m$panel_name,
      version = m$version,
      
      expected_genes = m$n_genes,
      returned_genes = length(z$genes),
      reported_genes = as.integer(
        scalar(z$stats$number_of_genes)
      ),
      
      expected_strs = m$n_strs,
      returned_strs = length(z$strs),
      
      expected_regions = m$n_regions,
      returned_regions = length(z$regions),
      
      retrieval_origin =
        results[[i]]$retrieval_origin,
      
      id_matches =
        scalar(z$id) == m$panel_id,
      
      version_matches =
        scalar(z$version) == m$version,
      
      signedoff_date_matches =
        scalar(z$signed_off) == m$signed_off
    )
  })
) %>%
  dplyr::mutate(
    gene_count_exact =
      expected_genes == returned_genes &
      reported_genes == returned_genes,
    
    str_count_exact =
      expected_strs == returned_strs,
    
    region_count_exact =
      expected_regions == returned_regions
  )

readr::write_csv(
  panel_qc,
  file.path(QC, "12b2c_panel_reconciliation.csv")
)

cat("\nCHECK 3: PANEL RECONCILIATION\n")

print(
  panel_qc %>%
    dplyr::summarise(
      n_panels = dplyr::n(),
      n_id_matches = sum(id_matches),
      n_version_matches = sum(version_matches),
      n_gene_count_matches = sum(gene_count_exact),
      n_str_count_matches = sum(str_count_exact),
      n_region_count_matches = sum(region_count_exact),
      n_signedoff_date_matches =
        sum(signedoff_date_matches, na.rm = TRUE),
      total_returned_genes = sum(returned_genes)
    ),
  width = Inf
)

mismatches <- panel_qc %>%
  dplyr::filter(
    !id_matches |
      !version_matches |
      !gene_count_exact |
      !str_count_exact |
      !region_count_exact
  )

if (nrow(mismatches)) {
  
  print(mismatches, n = Inf, width = Inf)
  
  stop("Panel count reconciliation requires review.")
}

stopifnot(
  nrow(panel_qc) == 285L,
  all(panel_qc$id_matches),
  all(panel_qc$version_matches),
  all(panel_qc$gene_count_exact),
  sum(panel_qc$returned_genes) == 49186L
)

# ------------------------------------------------------------
# 5. Extract stable Ensembl IDs
#
# Retain all available IDs across builds/releases.
# Do not arbitrarily select an Ensembl release.
# ------------------------------------------------------------

get_ensembl_ids <- function(gene_data, build) {
  
  records <- gene_data$ensembl_genes[[build]]
  
  if (is.null(records) || !length(records)) {
    return(NA_character_)
  }
  
  collapse_values(
    lapply(records, function(z) z$ensembl_id)
  )
}

# ------------------------------------------------------------
# 6. Preserve panel-level gene annotations
# ------------------------------------------------------------

flatten_genes <- function(i) {
  
  m <- manifest[i, ]
  panel <- results[[i]]$panel
  
  if (!length(panel$genes)) return(NULL)
  
  dplyr::bind_rows(
    lapply(seq_along(panel$genes), function(j) {
      
      g <- panel$genes[[j]]
      gd <- g$gene_data
      
      tibble::tibble(
        panel_id = m$panel_id,
        panel_name = m$panel_name,
        panel_version = m$version,
        signed_off = m$signed_off,
        disease_group = m$disease_group,
        panel_types = m$panel_types,
        entity_index = j,
        
        entity_name = scalar(g$entity_name),
        entity_type = scalar(g$entity_type),
        
        gene_symbol = scalar(gd$gene_symbol),
        hgnc_symbol = scalar(gd$hgnc_symbol),
        hgnc_id = scalar(gd$hgnc_id),
        biotype = scalar(gd$biotype),
        
        ensembl_GRCh38 = get_ensembl_ids(
          gd, "GRch38"
        ),
        
        ensembl_GRCh37 = get_ensembl_ids(
          gd, "GRch37"
        ),
        
        hgnc_release = scalar(gd$hgnc_release),
        
        confidence_level =
          scalar(g$confidence_level),
        
        mode_of_inheritance =
          scalar(g$mode_of_inheritance),
        
        mode_of_pathogenicity =
          collapse_values(g$mode_of_pathogenicity),
        
        penetrance = scalar(g$penetrance),
        
        phenotypes = collapse_values(g$phenotypes),
        publications = collapse_values(g$publications),
        evidence = collapse_values(g$evidence),
        tags = collapse_values(g$tags)
      )
    })
  )
}

annotations <- dplyr::bind_rows(
  lapply(seq_len(nrow(manifest)), flatten_genes)
)

annotations <- annotations %>%
  dplyr::left_join(
    x$version_comparison %>%
      dplyr::select(
        panel_id,
        current_rare_disease_type
      ),
    by = "panel_id"
  ) %>%
  dplyr::mutate(
    green_gene =
      !is.na(entity_type) &
      entity_type == "gene" &
      !is.na(confidence_level) &
      confidence_level == "3"
  )

stopifnot(
  nrow(annotations) == 49186L,
  !anyDuplicated(
    annotations[
      c("panel_id", "panel_version", "entity_index")
    ]
  ),
  !anyNA(annotations$current_rare_disease_type)
)

green <- annotations %>%
  dplyr::filter(green_gene)

stopifnot(nrow(green) > 0L)

cat("\nCHECK 4: GENE ENTITY ANNOTATIONS\n")

print(
  annotations %>%
    dplyr::count(
      entity_type,
      confidence_level,
      sort = TRUE
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Identifier coverage
#
# These are source identifiers, not yet reconciled
# against the current HGNC crosswalk.
# ------------------------------------------------------------

identifier_fields <- c(
  "gene_symbol",
  "hgnc_symbol",
  "hgnc_id",
  "ensembl_GRCh38",
  "ensembl_GRCh37"
)

make_identifier_inventory <- function(z, label) {
  
  dplyr::bind_rows(
    lapply(identifier_fields, function(field) {
      
      v <- z[[field]]
      
      present <- !is.na(v) & nzchar(v)
      
      tibble::tibble(
        population = label,
        field = field,
        n_records = nrow(z),
        n_present = sum(present),
        n_missing = sum(!present),
        n_distinct_present =
          length(unique(v[present]))
      )
    })
  )
}

identifier_inventory <- dplyr::bind_rows(
  make_identifier_inventory(
    annotations, "All gene entities"
  ),
  make_identifier_inventory(
    green, "Green gene entities"
  )
)

cat("\nCHECK 5: SOURCE IDENTIFIER COVERAGE\n")

print(
  identifier_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Green evidence inventory
#
# No assumption that source identifiers correspond
# one-to-one with current approved genes.
# ------------------------------------------------------------

green_inventory <- tibble::tibble(
  n_green_gene_panel_records = nrow(green),
  
  n_panels_with_green_genes =
    dplyr::n_distinct(green$panel_id),
  
  n_distinct_source_hgnc_ids =
    dplyr::n_distinct(
      green$hgnc_id, na.rm = TRUE
    ),
  
  n_distinct_source_gene_symbols =
    dplyr::n_distinct(
      green$gene_symbol, na.rm = TRUE
    ),
  
  n_green_records_without_HGNC =
    sum(is.na(green$hgnc_id)),
  
  n_green_records_without_GRCh38_Ensembl =
    sum(is.na(green$ensembl_GRCh38)),
  
  n_green_records_without_either_stable_ID =
    sum(
      is.na(green$hgnc_id) &
        is.na(green$ensembl_GRCh38)
    ),
  
  n_green_records_from_current_non_RD_panels =
    sum(!green$current_rare_disease_type)
)

cat("\nCHECK 6: GREEN GENE EVIDENCE INVENTORY\n")

print(green_inventory, width = Inf)

cat("\nMode of inheritance classifications:\n")

print(
  green %>%
    dplyr::count(
      mode_of_inheritance,
      sort = TRUE
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Checkpoint provenance
# ------------------------------------------------------------

provenance <- dplyr::bind_rows(
  lapply(results, function(z) z$provenance)
)

stopifnot(
  nrow(provenance) == 285L,
  !anyDuplicated(provenance$path),
  all(file.exists(provenance$path)),
  all(
    provenance$md5 ==
      unname(tools::md5sum(provenance$path))
  )
)

# ------------------------------------------------------------
# 10. Final validation and cache
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_selected_panels = nrow(manifest),
  n_retrieved_panels = length(results),
  n_failed_panels = nrow(failure_table),
  
  n_panel_ids_reconciled =
    sum(panel_qc$id_matches),
  
  n_panel_versions_reconciled =
    sum(panel_qc$version_matches),
  
  n_panel_gene_counts_reconciled =
    sum(panel_qc$gene_count_exact),
  
  n_gene_panel_records = nrow(annotations),
  
  n_green_gene_panel_records = nrow(green),
  
  n_checkpoint_checksums_verified =
    sum(
      provenance$md5 ==
        unname(tools::md5sum(provenance$path))
    ),
  
  original_manifest_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUT))
    ),
  
  gene_matching_performed = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$panelapp_retrieval_complete <-
  validation_summary$n_retrieved_panels == 285L &
  validation_summary$n_failed_panels == 0L &
  validation_summary$n_panel_ids_reconciled == 285L &
  validation_summary$n_panel_versions_reconciled == 285L &
  validation_summary$n_panel_gene_counts_reconciled == 285L &
  validation_summary$n_gene_panel_records == 49186L &
  validation_summary$n_checkpoint_checksums_verified == 285L &
  validation_summary$original_manifest_unchanged

stopifnot(
  isTRUE(
    validation_summary$panelapp_retrieval_complete
  )
)

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12b2c_panel_reconciliation.csv" =
    panel_qc,
  
  "12b2c_identifier_inventory.csv" =
    identifier_inventory,
  
  "12b2c_green_evidence_inventory.csv" =
    green_inventory,
  
  "12b2c_checkpoint_provenance.csv" =
    provenance,
  
  "12b2c_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

result <- list(
  analytical_definition = paste(
    "Gene entities with confidence level 3",
    "on at least one eligible signed-off",
    "GMS rare-disease panel version."
  ),
  
  manifest = manifest,
  annotations = annotations,
  green_annotations = green,
  panel_qc = panel_qc,
  identifier_inventory = identifier_inventory,
  green_inventory = green_inventory,
  provenance = provenance,
  failures = failure_table,
  
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE, fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("PANELAPP ANNOTATION RETRIEVAL COMPLETE\n")
cat("============================================\n")

cat("Panels retrieved: 285/285\n")
cat("Panel gene counts reconciled: 285/285\n")
cat("Gene-panel records: 49186\n")
cat("Green gene-panel records:", nrow(green), "\n")
cat("Checkpoint checksums verified: 285/285\n")
cat("Original manifest unchanged: TRUE\n")
cat("Gene matching performed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
