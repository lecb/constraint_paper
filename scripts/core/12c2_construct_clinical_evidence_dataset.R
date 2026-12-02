
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12c2: GENE-LEVEL CLINICAL EVIDENCE
#
# Construct prespecified clinical evidence endpoints.
# Preserve disease-level and panel-level annotations.
# No enrichment tests or between-group comparisons.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")
TABLES <- file.path(BASE, "tables")

INPUTS <- c(
  primary = file.path(
    CACHE, "primary_burden_scores.rds"
  ),
  clinical = file.path(
    CACHE, "12_disease_resource_inspection.rds"
  ),
  identifiers = file.path(
    CACHE, "12_gene_identifier_reconciliation.rds"
  ),
  panelapp = file.path(
    CACHE, "12_panelapp_gene_annotations.rds"
  )
)

OUT <- file.path(
  CACHE, "12_primary_clinical_evidence.rds"
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

primary <- readRDS(INPUTS[["primary"]])
c <- readRDS(INPUTS[["clinical"]])
i <- readRDS(INPUTS[["identifiers"]])
p <- readRDS(INPUTS[["panelapp"]])

stopifnot(
  isTRUE(
    i$validation_summary$primary_identifier_reconciliation_ready
  ),
  isTRUE(
    c$validation_summary$disease_resource_inspection_complete
  ),
  isTRUE(
    p$validation_summary$panelapp_retrieval_complete
  ),
  nrow(primary) == 360L,
  nrow(i$primary_map) == 360L,
  !anyDuplicated(i$primary_map$hgnc_id),
  !anyNA(i$primary_map$hgnc_id)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Attach validated stable gene identifiers
# ------------------------------------------------------------

genes <- primary %>%
  dplyr::left_join(
    i$primary_map %>%
      dplyr::select(
        gene,
        hgnc_id,
        approved_symbol,
        entrez_id,
        ensembl_id,
        symbol_status
      ),
    by = "gene"
  )

stopifnot(
  nrow(genes) == 360L,
  identical(genes$gene, primary$gene),
  identical(genes$group, primary$group),
  !anyNA(genes$hgnc_id),
  !anyDuplicated(genes$hgnc_id)
)

primary_ids <- genes$hgnc_id

# ------------------------------------------------------------
# 2. ClinGen dosage sensitivity
#
# Preserve original score categories.
# Evidence-set membership is distinct from
# biological absence of dosage sensitivity.
# ------------------------------------------------------------

cg <- c$clingen
cg_map <- i$clingen_map

stopifnot(
  nrow(cg) == 1541L,
  identical(
    cg_map$source_record,
    seq_len(nrow(cg))
  ),
  identical(
    cg_map$source_symbol,
    cg$`Gene Symbol`
  ),
  !anyNA(cg_map$hgnc_id),
  !anyDuplicated(cg_map$hgnc_id)
)

clingen_records <- cg %>%
  dplyr::mutate(
    hgnc_id = cg_map$hgnc_id,
    approved_symbol = cg_map$approved_symbol
  )

clingen_gene <- clingen_records %>%
  dplyr::transmute(
    hgnc_id,
    
    clingen_record_available = TRUE,
    
    HI_score = `Haploinsufficiency Score`,
    HI_description = `Haploinsufficiency Description`,
    
    TS_score = `Triplosensitivity Score`,
    TS_description = `Triplosensitivity Description`,
    
    clingen_evaluation_date =
      `Date Last Evaluated`,
    
    HI_evaluated =
      HI_score %in% c(
        "0", "1", "2", "3", "30", "40"
      ),
    
    HI_evidence_scale_evaluable =
      HI_score %in% c("0", "1", "2", "3"),
    
    HI3 = HI_score %in% "3",
    
    HI2plus = HI_score %in% c("2", "3"),
    
    HI_recessive_category =
      HI_score %in% "30",
    
    HI_unlikely_category =
      HI_score %in% "40",
    
    TS_evaluated =
      TS_score %in% c(
        "0", "1", "2", "3", "40"
      ),
    
    TS3 = TS_score %in% "3"
  )

stopifnot(
  sum(clingen_gene$HI3) == 424L,
  sum(clingen_gene$HI2plus) == 439L,
  sum(clingen_gene$TS3) == 3L
)

# ------------------------------------------------------------
# 3. G2P disease-level endpoints
#
# Evaluate inheritance and mechanism on the
# same disease record before aggregating.
# ------------------------------------------------------------

g2p <- c$g2p
g2p_map <- i$g2p_map

stopifnot(
  nrow(g2p) == 3860L,
  identical(
    g2p_map$source_record,
    seq_len(nrow(g2p))
  ),
  identical(
    g2p_map$source_symbol,
    g2p$`gene symbol`
  ),
  !anyNA(g2p_map$source_hgnc_id),
  all(
    g2p_map$mapping_status ==
      "Unique HGNC ID match"
  )
)

stopifnot(
  setequal(
    unique(g2p$confidence),
    c(
      "definitive", "strong", "moderate",
      "limited", "disputed", "refuted"
    )
  ),
  setequal(
    unique(g2p$`molecular mechanism`),
    c(
      "loss of function",
      "gain of function",
      "dominant negative",
      "undetermined",
      "undetermined non-loss-of-function"
    )
  ),
  setequal(
    unique(g2p$`molecular mechanism support`),
    c("inferred", "evidence")
  )
)

g2p_records <- g2p %>%
  dplyr::mutate(
    hgnc_id = g2p_map$source_hgnc_id,
    approved_symbol = g2p_map$approved_symbol,
    
    established =
      confidence %in% c("definitive", "strong"),
    
    broader =
      confidence %in%
      c("definitive", "strong", "moderate"),
    
    established_monoallelic =
      established &
      `allelic requirement` ==
      "monoallelic_autosomal",
    
    established_biallelic =
      established &
      `allelic requirement` ==
      "biallelic_autosomal",
    
    established_monoallelic_LoF =
      established_monoallelic &
      `molecular mechanism` ==
      "loss of function",
    
    established_monoallelic_GOF_DN =
      established_monoallelic &
      `molecular mechanism` %in%
      c("gain of function", "dominant negative"),
    
    mechanism_evidence =
      `molecular mechanism support` == "evidence"
  )

stopifnot(
  sum(g2p_records$established) == 2929L,
  sum(g2p_records$broader) == 3269L,
  sum(g2p_records$mechanism_evidence) == 215L,
  
  all(
    !g2p_records$established_monoallelic_LoF |
      g2p_records$established_monoallelic
  ),
  
  all(
    !g2p_records$established_monoallelic_GOF_DN |
      g2p_records$established_monoallelic
  )
)

# ------------------------------------------------------------
# 4. Aggregate G2P to unique HGNC genes
# ------------------------------------------------------------

g2p_gene <- g2p_records %>%
  dplyr::group_by(hgnc_id) %>%
  dplyr::summarise(
    G2P_record_available = TRUE,
    
    n_G2P_records = dplyr::n(),
    
    n_G2P_established_records =
      sum(established),
    
    n_G2P_broader_records =
      sum(broader),
    
    G2P_established =
      any(established),
    
    G2P_broader =
      any(broader),
    
    G2P_monoallelic =
      any(established_monoallelic),
    
    G2P_biallelic =
      any(established_biallelic),
    
    G2P_monoallelic_LoF =
      any(established_monoallelic_LoF),
    
    G2P_monoallelic_GOF_DN =
      any(established_monoallelic_GOF_DN),
    
    G2P_monoallelic_LoF_evidence =
      any(
        established_monoallelic_LoF &
          mechanism_evidence
      ),
    
    G2P_monoallelic_GOF_DN_evidence =
      any(
        established_monoallelic_GOF_DN &
          mechanism_evidence
      ),
    
    .groups = "drop"
  )

stopifnot(
  !anyDuplicated(g2p_gene$hgnc_id),
  sum(g2p_gene$n_G2P_records) == 3860L,
  sum(g2p_gene$n_G2P_established_records) == 2929L
)

cat("\nCHECK 2: G2P RECORD AGGREGATION\n")

print(
  tibble::tibble(
    n_disease_records = nrow(g2p_records),
    n_unique_HGNC_genes = nrow(g2p_gene),
    n_established_records =
      sum(g2p_records$established),
    n_established_genes =
      sum(g2p_gene$G2P_established),
    n_broader_records =
      sum(g2p_records$broader),
    n_broader_genes =
      sum(g2p_gene$G2P_broader)
  ),
  width = Inf
)

# ------------------------------------------------------------
# 5. PanelApp evidence
#
# Retain original panel eligibility.
# Preserve a secondary restriction excluding
# the 16 currently non-RD-classified panels.
# ------------------------------------------------------------

pa_map <- i$panelapp_map
green <- p$green_annotations

stopifnot(
  nrow(green) == 30788L,
  nrow(pa_map) == 4202L,
  !anyDuplicated(pa_map$source_hgnc_id),
  all(green$green_gene)
)

# Confirm the source HGNC IDs used by green records.
green <- green %>%
  dplyr::mutate(
    hgnc_id = trimws(hgnc_id)
  )

stopifnot(
  all(green$hgnc_id %in% pa_map$source_hgnc_id),
  nrow(i$panelapp_primary_issues) == 0L
)

panelapp_gene <- green %>%
  dplyr::group_by(hgnc_id) %>%
  dplyr::summarise(
    PanelApp_green = TRUE,
    
    n_green_panels =
      dplyr::n_distinct(panel_id),
    
    PanelApp_green_current_RD =
      any(current_rare_disease_type),
    
    n_green_current_RD_panels =
      dplyr::n_distinct(
        panel_id[current_rare_disease_type]
      ),
    
    .groups = "drop"
  )

stopifnot(
  nrow(panelapp_gene) == 4202L,
  !anyDuplicated(panelapp_gene$hgnc_id)
)

# All confidence classifications, for descriptive
# coverage of the selected PanelApp panels.

panelapp_coverage <- p$annotations %>%
  dplyr::mutate(
    hgnc_id = trimws(hgnc_id)
  ) %>%
  dplyr::filter(hgnc_id %in% primary_ids) %>%
  dplyr::group_by(hgnc_id) %>%
  dplyr::summarise(
    PanelApp_record_available = TRUE,
    
    n_panelapp_panels =
      dplyr::n_distinct(panel_id),
    
    .groups = "drop"
  )

cat("\nCHECK 3: PANELAPP EVIDENCE AGGREGATION\n")

print(
  tibble::tibble(
    n_green_records = nrow(green),
    n_unique_green_genes =
      nrow(panelapp_gene),
    n_green_genes_current_RD =
      sum(panelapp_gene$PanelApp_green_current_RD),
    n_green_genes_only_non_current_RD =
      sum(!panelapp_gene$PanelApp_green_current_RD)
  ),
  width = Inf
)

# ------------------------------------------------------------
# 6. Construct frozen gene-level evidence dataset
# ------------------------------------------------------------

clinical_genes <- genes %>%
  dplyr::left_join(
    clingen_gene,
    by = "hgnc_id"
  ) %>%
  dplyr::left_join(
    g2p_gene,
    by = "hgnc_id"
  ) %>%
  dplyr::left_join(
    panelapp_gene,
    by = "hgnc_id"
  ) %>%
  dplyr::left_join(
    panelapp_coverage,
    by = "hgnc_id"
  )

# FALSE indicates no qualifying record in the
# specified resource, NOT proven biological absence.

boolean_fields <- c(
  "clingen_record_available",
  "HI_evaluated",
  "HI_evidence_scale_evaluable",
  "HI3",
  "HI2plus",
  "HI_recessive_category",
  "HI_unlikely_category",
  "TS_evaluated",
  "TS3",
  "G2P_record_available",
  "G2P_established",
  "G2P_broader",
  "G2P_monoallelic",
  "G2P_biallelic",
  "G2P_monoallelic_LoF",
  "G2P_monoallelic_GOF_DN",
  "G2P_monoallelic_LoF_evidence",
  "G2P_monoallelic_GOF_DN_evidence",
  "PanelApp_record_available",
  "PanelApp_green",
  "PanelApp_green_current_RD"
)

count_fields <- c(
  "n_G2P_records",
  "n_G2P_established_records",
  "n_G2P_broader_records",
  "n_panelapp_panels",
  "n_green_panels",
  "n_green_current_RD_panels"
)

clinical_genes <- clinical_genes %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(boolean_fields),
      ~ dplyr::coalesce(.x, FALSE)
    ),
    
    dplyr::across(
      dplyr::all_of(count_fields),
      ~ dplyr::coalesce(.x, 0L)
    ),
    
    HI_category = dplyr::case_when(
      !clingen_record_available ~ "Unannotated",
      is.na(HI_score) ~ "Unavailable",
      HI_score == "Not yet evaluated" ~ "Unevaluated",
      TRUE ~ HI_score
    ),
    
    TS_category = dplyr::case_when(
      !clingen_record_available ~ "Unannotated",
      is.na(TS_score) ~ "Unavailable",
      TS_score == "-1" ~ "Unresolved",
      TS_score == "Not yet evaluated" ~ "Unevaluated",
      TRUE ~ TS_score
    )
  )

stopifnot(
  nrow(clinical_genes) == 360L,
  identical(clinical_genes$gene, primary$gene),
  identical(clinical_genes$group, primary$group),
  !anyDuplicated(clinical_genes$hgnc_id),
  !anyNA(clinical_genes[boolean_fields]),
  !anyNA(clinical_genes[count_fields])
)

# ------------------------------------------------------------
# 7. Endpoint consistency checks
# ------------------------------------------------------------

endpoint_qc <- tibble::tibble(
  check = c(
    "HI3 implies HI2plus",
    "HI2plus implies evaluated HI",
    "Established G2P implies broader G2P",
    "Monoallelic implies established G2P",
    "Biallelic implies established G2P",
    "Monoallelic LoF implies monoallelic G2P",
    "Monoallelic GOF/DN implies monoallelic G2P",
    "Evidence-supported LoF implies LoF",
    "Evidence-supported GOF/DN implies GOF/DN",
    "Green PanelApp implies panel annotation",
    "Current-RD green implies primary green"
  ),
  
  passed = c(
    all(!clinical_genes$HI3 |
          clinical_genes$HI2plus),
    
    all(!clinical_genes$HI2plus |
          clinical_genes$HI_evaluated),
    
    all(!clinical_genes$G2P_established |
          clinical_genes$G2P_broader),
    
    all(!clinical_genes$G2P_monoallelic |
          clinical_genes$G2P_established),
    
    all(!clinical_genes$G2P_biallelic |
          clinical_genes$G2P_established),
    
    all(!clinical_genes$G2P_monoallelic_LoF |
          clinical_genes$G2P_monoallelic),
    
    all(!clinical_genes$G2P_monoallelic_GOF_DN |
          clinical_genes$G2P_monoallelic),
    
    all(!clinical_genes$G2P_monoallelic_LoF_evidence |
          clinical_genes$G2P_monoallelic_LoF),
    
    all(!clinical_genes$G2P_monoallelic_GOF_DN_evidence |
          clinical_genes$G2P_monoallelic_GOF_DN),
    
    all(!clinical_genes$PanelApp_green |
          clinical_genes$PanelApp_record_available),
    
    all(!clinical_genes$PanelApp_green_current_RD |
          clinical_genes$PanelApp_green)
  )
)

stopifnot(all(endpoint_qc$passed))

cat("\nCHECK 4: ENDPOINT CONSISTENCY\n")

print(endpoint_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Prespecified endpoint definitions
# ------------------------------------------------------------

endpoint_spec <- tibble::tribble(
  ~endpoint, ~field, ~priority,
  
  "Established G2P association",
  "G2P_established",
  "Primary",
  
  "Sufficient ClinGen HI evidence",
  "HI3",
  "Primary",
  
  "Broader G2P association",
  "G2P_broader",
  "Sensitivity",
  
  "Some or sufficient ClinGen HI evidence",
  "HI2plus",
  "Sensitivity",
  
  "Established autosomal monoallelic association",
  "G2P_monoallelic",
  "Secondary",
  
  "Established autosomal biallelic association",
  "G2P_biallelic",
  "Secondary",
  
  "Established autosomal monoallelic LoF association",
  "G2P_monoallelic_LoF",
  "Secondary",
  
  "Established autosomal monoallelic GOF/DN association",
  "G2P_monoallelic_GOF_DN",
  "Secondary",
  
  "PanelApp green association",
  "PanelApp_green",
  "Secondary"
)

stopifnot(
  nrow(endpoint_spec) == 9L,
  all(endpoint_spec$field %in% names(clinical_genes))
)

# ------------------------------------------------------------
# 9. Overall annotation coverage
#
# Deliberately no discordant/background stratification.
# ------------------------------------------------------------

coverage_inventory <- dplyr::bind_rows(
  lapply(boolean_fields, function(field) {
    
    tibble::tibble(
      field = field,
      n_genes = nrow(clinical_genes),
      n_positive = sum(clinical_genes[[field]]),
      n_negative = sum(!clinical_genes[[field]]),
      proportion_positive =
        mean(clinical_genes[[field]])
    )
  })
)

cat("\nCHECK 5: OVERALL CLINICAL EVIDENCE COVERAGE\n")

print(
  coverage_inventory,
  n = Inf,
  width = Inf
)

cat("\nCHECK 6: CLINGEN SCORE CATEGORIES\n")

print(
  clinical_genes %>%
    dplyr::count(HI_category),
  n = Inf
)

print(
  clinical_genes %>%
    dplyr::count(TS_category),
  n = Inf
)

# ------------------------------------------------------------
# 10. Overlapping clinical evidence definitions
#
# Descriptive, not independent replication.
# ------------------------------------------------------------

overlap_inventory <- clinical_genes %>%
  dplyr::count(
    G2P_established,
    HI3,
    PanelApp_green,
    name = "n_genes"
  )

stopifnot(
  sum(overlap_inventory$n_genes) == 360L
)

cat("\nCHECK 7: CLINICAL EVIDENCE OVERLAP\n")

print(
  overlap_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Preserve primary-population source records
# ------------------------------------------------------------

primary_clingen <- clingen_records %>%
  dplyr::filter(hgnc_id %in% primary_ids)

primary_g2p <- g2p_records %>%
  dplyr::filter(hgnc_id %in% primary_ids)

primary_panelapp_green <- green %>%
  dplyr::filter(hgnc_id %in% primary_ids)

stopifnot(
  nrow(primary_clingen) ==
    sum(clinical_genes$clingen_record_available),
  
  nrow(primary_g2p) ==
    sum(clinical_genes$n_G2P_records),
  
  dplyr::n_distinct(primary_panelapp_green$hgnc_id) ==
    sum(clinical_genes$PanelApp_green)
)

cat("\nCHECK 8: SOURCE RECORD RECONCILIATION\n")

print(
  tibble::tibble(
    n_primary_clingen_records =
      nrow(primary_clingen),
    
    n_primary_G2P_disease_records =
      nrow(primary_g2p),
    
    n_primary_PanelApp_green_records =
      nrow(primary_panelapp_green),
    
    source_record_counts_reconciled = TRUE
  ),
  width = Inf
)

# ------------------------------------------------------------
# 12. Export supplementary annotation table
# ------------------------------------------------------------

table_s49 <- clinical_genes %>%
  dplyr::select(
    gene, group, gene_id, transcript,
    hgnc_id, approved_symbol, entrez_id,
    loeuf, oe_lof, cds_length,
    HI_score, HI_description, HI_category,
    TS_score, TS_description, TS_category,
    clingen_evaluation_date,
    dplyr::all_of(boolean_fields),
    dplyr::all_of(count_fields)
  )

table_path <- file.path(
  TABLES,
  "Table_S49_primary_gene_clinical_evidence.csv"
)

readr::write_csv(table_s49, table_path)

stopifnot(
  file.exists(table_path),
  nrow(table_s49) == 360L
)

# ------------------------------------------------------------
# 13. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_primary_genes = nrow(clinical_genes),
  
  n_unique_HGNC_IDs =
    dplyr::n_distinct(clinical_genes$hgnc_id),
  
  n_primary_endpoints =
    sum(endpoint_spec$priority == "Primary"),
  
  n_secondary_endpoints =
    sum(endpoint_spec$priority == "Secondary"),
  
  n_sensitivity_endpoints =
    sum(endpoint_spec$priority == "Sensitivity"),
  
  n_endpoint_consistency_checks =
    nrow(endpoint_qc),
  
  n_endpoint_consistency_checks_passed =
    sum(endpoint_qc$passed),
  
  n_missing_binary_annotations =
    sum(is.na(clinical_genes[boolean_fields])),
  
  source_record_counts_reconciled = TRUE,
  
  original_inputs_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUTS))
    ),
  
  original_membership_preserved =
    identical(clinical_genes$gene, primary$gene) &
    identical(clinical_genes$group, primary$group),
  
  new_resource_retrieval = FALSE,
  enrichment_tests_performed = FALSE,
  between_group_comparisons_performed = FALSE
)

validation_summary$clinical_evidence_dataset_complete <-
  validation_summary$n_primary_genes == 360L &
  validation_summary$n_unique_HGNC_IDs == 360L &
  validation_summary$n_endpoint_consistency_checks_passed ==
  validation_summary$n_endpoint_consistency_checks &
  validation_summary$n_missing_binary_annotations == 0L &
  validation_summary$source_record_counts_reconciled &
  validation_summary$original_inputs_unchanged &
  validation_summary$original_membership_preserved

stopifnot(
  isTRUE(
    validation_summary$clinical_evidence_dataset_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12c2_endpoint_definitions.csv" =
    endpoint_spec,
  
  "12c2_endpoint_consistency.csv" =
    endpoint_qc,
  
  "12c2_annotation_coverage.csv" =
    coverage_inventory,
  
  "12c2_evidence_overlap.csv" =
    overlap_inventory,
  
  "12c2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  interpretation = paste(
    "Binary evidence flags indicate membership",
    "in specified curated evidence sets.",
    "Negative flags do not establish biological",
    "absence of disease association or dosage sensitivity."
  ),
  
  clinical_genes = clinical_genes,
  endpoint_spec = endpoint_spec,
  
  clingen_gene = clingen_gene,
  g2p_gene = g2p_gene,
  panelapp_gene = panelapp_gene,
  
  primary_clingen = primary_clingen,
  primary_g2p = primary_g2p,
  primary_panelapp_green = primary_panelapp_green,
  
  coverage_inventory = coverage_inventory,
  overlap_inventory = overlap_inventory,
  endpoint_qc = endpoint_qc,
  
  table_path = table_path,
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
cat("CLINICAL EVIDENCE DATASET COMPLETE\n")
cat("============================================\n")

cat("Primary genes: 360\n")
cat("Unique HGNC identifiers: 360\n")
cat("Prespecified enrichment endpoints: 9\n")
cat("Endpoint consistency checks: 11/11\n")
cat("Original membership preserved: TRUE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Enrichment tests performed: FALSE\n")
cat("Between-group comparisons performed: FALSE\n")
cat("Supplementary table:", table_path, "\n")
cat("Output cache:", OUT, "\n")
