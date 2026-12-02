
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12c1: STABLE GENE IDENTIFIER RECONCILIATION
#
# Reconcile gnomAD, ClinGen, G2P and PanelApp through HGNC.
# Preserve ambiguous and unresolved identifiers.
# No new retrieval, gene selection or enrichment tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  primary = file.path(
    CACHE, "primary_burden_scores.rds"
  ),
  genomewide = file.path(
    CACHE, "gene_features_ensembl.rds"
  ),
  clinical = file.path(
    CACHE, "12_disease_resource_inspection.rds"
  ),
  verification = file.path(
    CACHE, "12_clingen_hgnc_verification.rds"
  ),
  panelapp = file.path(
    CACHE, "12_panelapp_gene_annotations.rds"
  )
)

OUT <- file.path(
  CACHE, "12_gene_identifier_reconciliation.rds"
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

primary <- readRDS(INPUTS[["primary"]])
genomewide <- readRDS(INPUTS[["genomewide"]])
clinical <- readRDS(INPUTS[["clinical"]])
verification <- readRDS(INPUTS[["verification"]])
panelapp <- readRDS(INPUTS[["panelapp"]])

stopifnot(
  nrow(primary) == 360L,
  !anyDuplicated(primary$gene),
  nrow(genomewide) == 17877L,
  isTRUE(
    clinical$validation_summary$disease_resource_inspection_complete
  ),
  isTRUE(
    verification$validation_summary$resource_verification_complete
  ),
  isTRUE(
    panelapp$validation_summary$panelapp_retrieval_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Prepare HGNC crosswalk
# ------------------------------------------------------------

normalise_id <- function(x) {
  
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  
  x
}

normalise_hgnc <- function(x) {
  
  x <- normalise_id(x)
  
  # Standardise an optional existing prefix.
  x <- sub(
    "^HGNC:\\s*",
    "",
    x,
    ignore.case = TRUE,
    perl = TRUE
  )
  
  x <- trimws(x)
  
  present <- !is.na(x)
  
  stopifnot(
    all(grepl("^[0-9]+$", x[present]))
  )
  
  x[present] <- paste0(
    "HGNC:", x[present]
  )
  
  x
}

normalise_ensembl <- function(x) {
  
  sub("\\.[0-9]+$", "", normalise_id(x))
}

normalise_header <- function(x) {
  
  gsub(
    "[^a-z0-9]",
    "",
    tolower(x)
  )
}

find_field <- function(z, alternatives) {
  
  hits <- which(
    normalise_header(names(z)) %in%
      normalise_header(alternatives)
  )
  
  if (length(hits) != 1L) {
    
    stop(
      "Could not identify a unique field: ",
      paste(alternatives, collapse = "; "),
      "\nAvailable fields: ",
      paste(names(z), collapse = "; ")
    )
  }
  
  names(z)[hits]
}

hgnc <- verification$hgnc %>%
  dplyr::transmute(
    hgnc_id = normalise_id(hgnc_id),
    approved_symbol = symbol,
    status,
    locus_group,
    locus_type,
    ensembl_id =
      normalise_ensembl(ensembl_gene_id),
    entrez_id = normalise_id(entrez_id),
    previous_symbols = prev_symbol,
    alias_symbols = alias_symbol
  )

stopifnot(
  nrow(hgnc) == 45585L,
  all(hgnc$status == "Approved"),
  !anyNA(hgnc$hgnc_id),
  !anyDuplicated(hgnc$hgnc_id),
  !anyDuplicated(hgnc$approved_symbol),
  !anyDuplicated(
    hgnc$entrez_id[!is.na(hgnc$entrez_id)]
  )
)

ambiguous_ensembl <- hgnc %>%
  dplyr::filter(!is.na(ensembl_id)) %>%
  dplyr::group_by(ensembl_id) %>%
  dplyr::filter(dplyr::n() > 1L) %>%
  dplyr::ungroup()

cat("\nCHECK 2: AMBIGUOUS HGNC ENSEMBL IDENTIFIERS\n")

print(
  ambiguous_ensembl %>%
    dplyr::select(
      hgnc_id, approved_symbol,
      ensembl_id, entrez_id,
      locus_group
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 2. Symbol concordance helper
#
# Symbols are supporting evidence, not the primary
# matching key. Previous and alias fields are tokenised.
# ------------------------------------------------------------

symbol_status <- function(
    source, approved, previous, aliases
) {
  
  if (is.na(source) || !nzchar(source)) {
    return("Source symbol unavailable")
  }
  
  if (is.na(approved)) {
    return("HGNC mapping unavailable")
  }
  
  if (source == approved) {
    return("Approved symbol")
  }
  
  tokenise <- function(z) {
    
    if (is.na(z) || !nzchar(z)) {
      return(character())
    }
    
    trimws(
      unlist(strsplit(z, "\\|"))
    )
  }
  
  if (source %in% tokenise(previous)) {
    return("Previous symbol")
  }
  
  if (source %in% tokenise(aliases)) {
    return("Alias symbol")
  }
  
  "Unexplained symbol disagreement"
}

add_symbol_qc <- function(z) {
  
  z$symbol_status <- vapply(
    seq_len(nrow(z)),
    function(i) {
      
      symbol_status(
        z$source_symbol[i],
        z$approved_symbol[i],
        z$previous_symbols[i],
        z$alias_symbols[i]
      )
    },
    character(1)
  )
  
  z
}

# ------------------------------------------------------------
# 3. Match frozen gnomAD genes by stable Ensembl ID
#
# Do not resolve duplicated Ensembl IDs automatically.
# ------------------------------------------------------------

ambiguous_ids <- unique(
  ambiguous_ensembl$ensembl_id
)

unique_ensembl_reference <- hgnc %>%
  dplyr::filter(
    !is.na(ensembl_id),
    !ensembl_id %in% ambiguous_ids
  )

stopifnot(
  !anyDuplicated(
    unique_ensembl_reference$ensembl_id
  )
)

map_gnomad <- function(z) {
  
  out <- z %>%
    dplyr::transmute(
      gene,
      source_symbol = gene,
      source_gene_id = gene_id,
      ensembl_id = normalise_ensembl(gene_id)
    ) %>%
    dplyr::left_join(
      unique_ensembl_reference,
      by = "ensembl_id"
    ) %>%
    dplyr::mutate(
      mapping_status = dplyr::case_when(
        ensembl_id %in% ambiguous_ids ~
          "Ambiguous Ensembl ID",
        
        is.na(hgnc_id) ~
          "No Ensembl ID match",
        
        TRUE ~ "Unique Ensembl ID match"
      )
    )
  
  stopifnot(
    nrow(out) == nrow(z),
    !anyDuplicated(out$gene)
  )
  
  add_symbol_qc(out)
}

primary_map <- map_gnomad(primary)
genomewide_map <- map_gnomad(genomewide)

stopifnot(
  nrow(primary_map) == 360L,
  nrow(genomewide_map) == 17877L
)

gnomad_inventory <- dplyr::bind_rows(
  primary_map %>%
    dplyr::count(
      mapping_status, symbol_status
    ) %>%
    dplyr::mutate(
      population = "Primary 360"
    ),
  
  genomewide_map %>%
    dplyr::count(
      mapping_status, symbol_status
    ) %>%
    dplyr::mutate(
      population = "Genome-wide"
    )
)

cat("\nCHECK 3: GNOMAD IDENTIFIER RECONCILIATION\n")

print(
  gnomad_inventory,
  n = Inf,
  width = Inf
)

primary_issues <- primary_map %>%
  dplyr::filter(
    mapping_status != "Unique Ensembl ID match" |
      symbol_status ==
      "Unexplained symbol disagreement"
  )

cat("\nPrimary genes requiring review:\n")

print(
  primary_issues,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 4. Match ClinGen through Entrez Gene ID
# ------------------------------------------------------------

clingen <- clinical$clingen

stopifnot(
  nrow(clingen) == 1541L,
  !anyDuplicated(clingen$`Gene ID`)
)

entrez_reference <- hgnc %>%
  dplyr::filter(!is.na(entrez_id))

clingen_map <- clingen %>%
  dplyr::transmute(
    source_record = dplyr::row_number(),
    source_symbol = `Gene Symbol`,
    entrez_id = normalise_id(`Gene ID`)
  ) %>%
  dplyr::left_join(
    entrez_reference,
    by = "entrez_id"
  ) %>%
  dplyr::mutate(
    mapping_status = dplyr::if_else(
      is.na(hgnc_id),
      "No Entrez ID match",
      "Unique Entrez ID match"
    )
  )

clingen_map <- add_symbol_qc(clingen_map)

stopifnot(
  nrow(clingen_map) == nrow(clingen),
  !anyDuplicated(clingen_map$source_record)
)

cat("\nCHECK 4: CLINGEN IDENTIFIER RECONCILIATION\n")

print(
  clingen_map %>%
    dplyr::count(
      mapping_status, symbol_status
    ),
  n = Inf,
  width = Inf
)

clingen_issues <- clingen_map %>%
  dplyr::filter(
    is.na(hgnc_id) |
      symbol_status ==
      "Unexplained symbol disagreement"
  )

cat("\nClinGen records requiring review:\n")

print(
  clingen_issues,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 5. Match G2P through HGNC ID
# ------------------------------------------------------------

g2p <- clinical$g2p

g2p_id_field <- find_field(
  g2p,
  c("HGNC ID", "HGNC identifier")
)

g2p_symbol_field <- find_field(
  g2p,
  c("gene symbol", "gene_symbol")
)

g2p_map <- tibble::tibble(
  source_record = seq_len(nrow(g2p)),
  source_symbol = g2p[[g2p_symbol_field]],
  
  source_hgnc_id_raw =
    g2p[[g2p_id_field]],
  
  source_hgnc_id =
    normalise_hgnc(g2p[[g2p_id_field]])
) %>%
  dplyr::left_join(
    hgnc,
    by = c("source_hgnc_id" = "hgnc_id")
  ) %>%
  dplyr::mutate(
    mapping_status = dplyr::if_else(
      is.na(approved_symbol),
      "No HGNC ID match",
      "Unique HGNC ID match"
    )
  )

g2p_map <- add_symbol_qc(g2p_map)

stopifnot(
  nrow(g2p_map) == 3860L,
  !anyDuplicated(g2p_map$source_record)
)

cat("\nCHECK 5: G2P IDENTIFIER RECONCILIATION\n")

print(
  g2p_map %>%
    dplyr::count(
      mapping_status, symbol_status
    ),
  n = Inf,
  width = Inf
)

g2p_issues <- g2p_map %>%
  dplyr::filter(
    is.na(approved_symbol) |
      symbol_status ==
      "Unexplained symbol disagreement"
  )

cat("\nG2P records requiring review:\n")

print(
  g2p_issues %>%
    dplyr::select(
      source_record,
      source_symbol,
      source_hgnc_id,
      approved_symbol,
      mapping_status,
      symbol_status
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. PanelApp stable identifier reconciliation
#
# Map unique identifier combinations rather than all
# repeated gene-panel memberships.
# ------------------------------------------------------------

green <- panelapp$green_annotations

stopifnot(
  nrow(green) == 30788L,
  all(green$green_gene)
)

panelapp_identifiers <- green %>%
  dplyr::transmute(
    source_hgnc_id = normalise_id(hgnc_id),
    source_symbol = gene_symbol,
    source_hgnc_symbol = hgnc_symbol,
    source_ensembl = ensembl_GRCh38
  ) %>%
  dplyr::distinct()

panelapp_map <- panelapp_identifiers %>%
  dplyr::left_join(
    hgnc,
    by = c("source_hgnc_id" = "hgnc_id")
  ) %>%
  dplyr::mutate(
    mapping_status = dplyr::if_else(
      is.na(approved_symbol),
      "No HGNC ID match",
      "Unique HGNC ID match"
    )
  )

panelapp_map <- add_symbol_qc(panelapp_map)

ensembl_status <- function(source, reference) {
  
  if (is.na(source) || !nzchar(source)) {
    return("Source Ensembl ID unavailable")
  }
  
  if (is.na(reference) || !nzchar(reference)) {
    return("HGNC Ensembl ID unavailable")
  }
  
  ids <- normalise_ensembl(
    trimws(
      unlist(strsplit(source, ";", fixed = TRUE))
    )
  )
  
  ids <- unique(ids[!is.na(ids)])
  
  if (
    length(ids) == 1L &&
    identical(ids, reference)
  ) {
    return("Exact Ensembl concordance")
  }
  
  if (reference %in% ids) {
    return("Concordant with additional IDs")
  }
  
  "Ensembl ID disagreement"
}

panelapp_map$ensembl_status <- vapply(
  seq_len(nrow(panelapp_map)),
  function(i) {
    
    ensembl_status(
      panelapp_map$source_ensembl[i],
      panelapp_map$ensembl_id[i]
    )
  },
  character(1)
)

stopifnot(
  nrow(panelapp_map) ==
    nrow(panelapp_identifiers)
)

cat("\nCHECK 6: PANELAPP IDENTIFIER RECONCILIATION\n")

print(
  panelapp_map %>%
    dplyr::count(
      mapping_status,
      symbol_status,
      ensembl_status
    ),
  n = Inf,
  width = Inf
)

panelapp_issues <- panelapp_map %>%
  dplyr::filter(
    is.na(approved_symbol) |
      symbol_status ==
      "Unexplained symbol disagreement" |
      ensembl_status !=
      "Exact Ensembl concordance"
  )

cat("\nPanelApp identifiers requiring review:\n")

print(
  panelapp_issues %>%
    dplyr::select(
      source_hgnc_id,
      source_symbol,
      approved_symbol,
      source_ensembl,
      ensembl_id,
      mapping_status,
      symbol_status,
      ensembl_status
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Determine whether unresolved annotations could
# affect the primary analytical population.
#
# Do not compare discordant and background counts.
# ------------------------------------------------------------

primary_hgnc_ids <- unique(
  primary_map$hgnc_id[
    !is.na(primary_map$hgnc_id)
  ]
)

primary_symbols <- unique(c(
  primary_map$source_symbol,
  primary_map$approved_symbol
))

primary_symbols <- primary_symbols[
  !is.na(primary_symbols)
]

primary_ensembl <- unique(
  primary_map$ensembl_id[
    !is.na(primary_map$ensembl_id)
  ]
)

clingen_primary_issues <- clingen_issues %>%
  dplyr::filter(
    hgnc_id %in% primary_hgnc_ids |
      source_symbol %in% primary_symbols |
      ensembl_id %in% primary_ensembl
  )

g2p_primary_issues <- g2p_issues %>%
  dplyr::filter(
    source_hgnc_id %in% primary_hgnc_ids |
      source_symbol %in% primary_symbols |
      ensembl_id %in% primary_ensembl
  )

source_ensembl_overlap <- function(z) {
  
  if (is.na(z) || !nzchar(z)) {
    return(FALSE)
  }
  
  ids <- normalise_ensembl(
    trimws(
      unlist(strsplit(z, ";", fixed = TRUE))
    )
  )
  
  any(ids %in% primary_ensembl)
}

panelapp_primary_issues <- panelapp_issues %>%
  dplyr::filter(
    source_hgnc_id %in% primary_hgnc_ids |
      source_symbol %in% primary_symbols |
      source_hgnc_symbol %in% primary_symbols |
      ensembl_id %in% primary_ensembl |
      vapply(
        source_ensembl,
        source_ensembl_overlap,
        logical(1)
      )
  )

issue_inventory <- tibble::tibble(
  resource = c(
    "gnomAD primary",
    "ClinGen",
    "G2P",
    "PanelApp"
  ),
  
  n_records_requiring_review = c(
    nrow(primary_issues),
    nrow(clingen_issues),
    nrow(g2p_issues),
    nrow(panelapp_issues)
  ),
  
  n_potential_primary_population_issues = c(
    nrow(primary_issues),
    nrow(clingen_primary_issues),
    nrow(g2p_primary_issues),
    nrow(panelapp_primary_issues)
  )
)

cat("\nCHECK 7: POTENTIAL PRIMARY POPULATION ISSUES\n")

print(issue_inventory, width = Inf)

cat("\nClinGen primary-population issues:\n")
print(clingen_primary_issues, n = Inf, width = Inf)

cat("\nG2P primary-population issues:\n")
print(g2p_primary_issues, n = Inf, width = Inf)

cat("\nPanelApp primary-population issues:\n")
print(panelapp_primary_issues, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Validate primary stable identifier uniqueness
# ------------------------------------------------------------

mapped_primary <- primary_map %>%
  dplyr::filter(!is.na(hgnc_id))

primary_duplicate_hgnc <- mapped_primary %>%
  dplyr::group_by(hgnc_id) %>%
  dplyr::filter(dplyr::n() > 1L) %>%
  dplyr::ungroup()

cat("\nCHECK 8: PRIMARY HGNC ID UNIQUENESS\n")

print(
  tibble::tibble(
    n_primary_genes = nrow(primary_map),
    n_primary_genes_with_HGNC_ID =
      nrow(mapped_primary),
    n_distinct_mapped_HGNC_IDs =
      dplyr::n_distinct(mapped_primary$hgnc_id),
    n_primary_records_with_duplicate_HGNC_ID =
      nrow(primary_duplicate_hgnc)
  ),
  width = Inf
)

if (nrow(primary_duplicate_hgnc)) {
  
  print(
    primary_duplicate_hgnc,
    n = Inf,
    width = Inf
  )
}

# ------------------------------------------------------------
# 9. Export reconciliation evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "12c1_ambiguous_HGNC_ensembl.csv" =
    ambiguous_ensembl,
  
  "12c1_gnomad_mapping_inventory.csv" =
    gnomad_inventory,
  
  "12c1_primary_identifier_map.csv" =
    primary_map,
  
  "12c1_primary_mapping_issues.csv" =
    primary_issues,
  
  "12c1_clingen_mapping_issues.csv" =
    clingen_issues,
  
  "12c1_g2p_mapping_issues.csv" =
    g2p_issues,
  
  "12c1_panelapp_mapping_issues.csv" =
    panelapp_issues,
  
  "12c1_primary_issue_inventory.csv" =
    issue_inventory
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 10. Final validation
#
# Completion of the reconciliation audit is distinct
# from approval of all identifier mappings.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_primary_genes = nrow(primary_map),
  n_genomewide_genes = nrow(genomewide_map),
  
  n_clingen_records = nrow(clingen_map),
  n_g2p_records = nrow(g2p_map),
  
  n_panelapp_identifier_combinations =
    nrow(panelapp_map),
  
  n_panelapp_green_records = nrow(green),
  
  n_primary_HGNC_matches =
    nrow(mapped_primary),
  
  n_primary_duplicate_HGNC_records =
    nrow(primary_duplicate_hgnc),
  
  n_potential_primary_mapping_issues =
    sum(
      issue_inventory$
        n_potential_primary_population_issues
    ),
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  gene_membership_changed = FALSE,
  new_resource_retrieval = FALSE,
  enrichment_tests_performed = FALSE
)

validation_summary$identifier_audit_complete <-
  validation_summary$n_primary_genes == 360L &
  validation_summary$n_genomewide_genes == 17877L &
  validation_summary$n_clingen_records == 1541L &
  validation_summary$n_g2p_records == 3860L &
  validation_summary$n_panelapp_green_records == 30788L &
  validation_summary$original_inputs_unchanged

validation_summary$primary_identifier_reconciliation_ready <-
  validation_summary$identifier_audit_complete &
  validation_summary$n_primary_HGNC_matches == 360L &
  validation_summary$n_primary_duplicate_HGNC_records == 0L &
  validation_summary$n_potential_primary_mapping_issues == 0L

stopifnot(
  isTRUE(
    validation_summary$identifier_audit_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

readr::write_csv(
  validation_summary,
  file.path(QC, "12c1_validation_summary.csv")
)

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  hgnc_reference = hgnc,
  ambiguous_ensembl = ambiguous_ensembl,
  
  primary_map = primary_map,
  genomewide_map = genomewide_map,
  clingen_map = clingen_map,
  g2p_map = g2p_map,
  panelapp_map = panelapp_map,
  
  gnomad_inventory = gnomad_inventory,
  primary_issues = primary_issues,
  clingen_issues = clingen_issues,
  g2p_issues = g2p_issues,
  panelapp_issues = panelapp_issues,
  
  clingen_primary_issues = clingen_primary_issues,
  g2p_primary_issues = g2p_primary_issues,
  panelapp_primary_issues = panelapp_primary_issues,
  
  primary_duplicate_hgnc = primary_duplicate_hgnc,
  issue_inventory = issue_inventory,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE, fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("GENE IDENTIFIER RECONCILIATION AUDIT COMPLETE\n")
cat("============================================\n")

cat(
  "Primary HGNC matches:",
  nrow(mapped_primary), "/ 360\n"
)

cat(
  "Potential primary mapping issues:",
  validation_summary$n_potential_primary_mapping_issues,
  "\n"
)

cat(
  "Primary identifier reconciliation ready:",
  validation_summary$primary_identifier_reconciliation_ready,
  "\n"
)

cat("Original inputs unchanged: TRUE\n")
cat("Gene membership changed: FALSE\n")
cat("Enrichment tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
