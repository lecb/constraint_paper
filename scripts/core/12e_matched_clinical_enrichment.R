
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12e: MATCHED CLINICAL EVIDENCE COMPARISONS
#
# Reuse frozen matching designs A and B.
# Exact paired binary comparisons.
# No new matching or regression models.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
TABLES <- file.path(BASE, "tables")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  clinical = file.path(
    CACHE, "12_primary_clinical_evidence.rds"
  ),
  enrichment = file.path(
    CACHE, "12_disease_dosage_enrichment.rds"
  ),
  matched = file.path(
    CACHE, "loeuf_matched_membership.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["clinical"]])
e <- readRDS(INPUTS[["enrichment"]])
matched <- readRDS(INPUTS[["matched"]])

genes <- x$clinical_genes
spec <- x$endpoint_spec

stopifnot(
  isTRUE(
    x$validation_summary$clinical_evidence_dataset_complete
  ),
  isTRUE(
    e$validation_summary$disease_dosage_enrichment_complete
  ),
  identical(genes, e$clinical_genes),
  nrow(genes) == 360L,
  nrow(spec) == 9L,
  nrow(matched) == 102L,
  setequal(matched$design, c("A", "B")),
  all(matched$gene %in% genes$gene),
  !anyDuplicated(matched[c("design", "gene")])
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Reconstruct and validate frozen pairs
# ------------------------------------------------------------

pair_qc <- matched %>%
  dplyr::group_by(design, pair_id) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    n_discordant = sum(group == "Discordant"),
    n_background = sum(group == "Background"),
    reciprocal_partners = setequal(
      gene, partner_gene
    ),
    .groups = "drop"
  )

stopifnot(
  nrow(pair_qc) == 51L,
  all(pair_qc$n_genes == 2L),
  all(pair_qc$n_discordant == 1L),
  all(pair_qc$n_background == 1L),
  all(pair_qc$reciprocal_partners)
)

pairs <- matched %>%
  dplyr::filter(group == "Discordant") %>%
  dplyr::transmute(
    design,
    pair_id,
    discordant_gene = gene,
    background_gene = partner_gene
  )

stopifnot(
  sum(pairs$design == "A") == 31L,
  sum(pairs$design == "B") == 20L,
  all(
    genes$group[
      match(pairs$discordant_gene, genes$gene)
    ] == "Discordant"
  ),
  all(
    genes$group[
      match(pairs$background_gene, genes$gene)
    ] == "Background"
  )
)

cat("\nCHECK 2: FROZEN PAIR INVENTORY\n")

print(
  pairs %>%
    dplyr::count(design, name = "n_pairs"),
  width = Inf
)

# ------------------------------------------------------------
# 2. Extract endpoint values for each frozen pair
# ------------------------------------------------------------

pair_data <- dplyr::bind_rows(
  lapply(seq_len(nrow(spec)), function(j) {
    
    field <- spec$field[j]
    
    d <- genes[[field]][
      match(pairs$discordant_gene, genes$gene)
    ]
    
    b <- genes[[field]][
      match(pairs$background_gene, genes$gene)
    ]
    
    stopifnot(
      is.logical(d),
      is.logical(b),
      !anyNA(d),
      !anyNA(b)
    )
    
    pairs %>%
      dplyr::mutate(
        endpoint = spec$endpoint[j],
        field = field,
        priority = spec$priority[j],
        discordant_positive = d,
        background_positive = b,
        
        pair_outcome = dplyr::case_when(
          d & b ~ "Both positive",
          d & !b ~ "Discordant gene only",
          !d & b ~ "Background gene only",
          TRUE ~ "Both negative"
        )
      )
  })
)

stopifnot(
  nrow(pair_data) == 459L,
  !anyDuplicated(
    pair_data[c("design", "pair_id", "field")]
  )
)

# ------------------------------------------------------------
# 3. Exact paired binary comparison
#
# Matched OR = D-only / B-only pairs.
# Exact CI obtained by transforming the binomial CI.
#
# No pseudocounts.
# No informative pairs: OR and CI not estimable,
# P = 1 by convention.
# ------------------------------------------------------------

compare_pairs <- function(z) {
  
  d <- z$discordant_positive
  b <- z$background_positive
  
  both_positive <- sum(d & b)
  d_only <- sum(d & !b)
  b_only <- sum(!d & b)
  both_negative <- sum(!d & !b)
  
  n <- length(d)
  informative <- d_only + b_only
  
  if (informative > 0L) {
    
    fit <- stats::binom.test(
      d_only,
      informative,
      p = 0.5,
      alternative = "two.sided",
      conf.level = 0.95
    )
    
    odds_ratio <- d_only / b_only
    
    ci <- unname(fit$conf.int)
    
    CI_lower <- ci[1] / (1 - ci[1])
    CI_upper <- ci[2] / (1 - ci[2])
    
    nominal_p <- fit$p.value
    
  } else {
    
    odds_ratio <- NA_real_
    CI_lower <- NA_real_
    CI_upper <- NA_real_
    nominal_p <- 1
  }
  
  tibble::tibble(
    design = unique(z$design),
    endpoint = unique(z$endpoint),
    field = unique(z$field),
    priority = unique(z$priority),
    
    n_pairs = n,
    
    discordant_positive = sum(d),
    background_positive = sum(b),
    
    discordant_proportion = mean(d),
    background_proportion = mean(b),
    
    difference_pp =
      100 * (mean(d) - mean(b)),
    
    both_positive = both_positive,
    discordant_only = d_only,
    background_only = b_only,
    both_negative = both_negative,
    
    n_informative_pairs = informative,
    
    matched_OR = odds_ratio,
    CI_lower = CI_lower,
    CI_upper = CI_upper,
    
    nominal_p = nominal_p,
    OR_estimable = informative > 0L
  )
}

comparisons <- dplyr::bind_rows(
  lapply(c("A", "B"), function(design_name) {
    
    dplyr::bind_rows(
      lapply(spec$field, function(f) {
        
        z <- pair_data %>%
          dplyr::filter(
            design == design_name,
            field == f
          )
        
        compare_pairs(z)
      })
    )
  })
)

stopifnot(
  nrow(comparisons) == 18L,
  all(comparisons$n_pairs[
    comparisons$design == "A"
  ] == 31L),
  all(comparisons$n_pairs[
    comparisons$design == "B"
  ] == 20L)
)

display_fields <- c(
  "design", "endpoint", "n_pairs",
  "discordant_positive", "background_positive",
  "discordant_only", "background_only",
  "difference_pp", "matched_OR",
  "CI_lower", "CI_upper", "nominal_p"
)

cat("\nCHECK 3: MATCHED PRIMARY COMPARISONS\n")

print(
  comparisons %>%
    dplyr::filter(priority == "Primary") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

cat("\nCHECK 4: MATCHED SECONDARY COMPARISONS\n")

print(
  comparisons %>%
    dplyr::filter(priority == "Secondary") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

cat("\nCHECK 5: MATCHED SENSITIVITY COMPARISONS\n")

print(
  comparisons %>%
    dplyr::filter(priority == "Sensitivity") %>%
    dplyr::select(dplyr::all_of(display_fields)),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 4. Descriptive inventory of the six biallelic genes
#
# Preserve disease-level annotations.
# Do not perform additional hypothesis tests.
# ------------------------------------------------------------

biallelic_genes <- genes %>%
  dplyr::filter(G2P_biallelic) %>%
  dplyr::select(
    gene, group, hgnc_id,
    loeuf, oe_lof, cds_length,
    G2P_monoallelic,
    G2P_monoallelic_LoF,
    G2P_monoallelic_GOF_DN,
    HI_category,
    PanelApp_green
  ) %>%
  dplyr::mutate(
    in_design_A = gene %in%
      matched$gene[matched$design == "A"],
    
    in_design_B = gene %in%
      matched$gene[matched$design == "B"]
  )

stopifnot(
  nrow(biallelic_genes) == 6L,
  sum(biallelic_genes$group == "Discordant") == 3L,
  sum(biallelic_genes$group == "Background") == 3L
)

biallelic_records <- x$primary_g2p %>%
  dplyr::filter(
    hgnc_id %in% biallelic_genes$hgnc_id,
    established
  ) %>%
  dplyr::left_join(
    biallelic_genes %>%
      dplyr::select(gene, group, hgnc_id),
    by = "hgnc_id"
  ) %>%
  dplyr::select(
    gene, group, hgnc_id,
    `g2p id`,
    `disease name`,
    `disease MONDO`,
    confidence,
    `allelic requirement`,
    `molecular mechanism`,
    `molecular mechanism support`,
    established_biallelic,
    established_monoallelic
  )

stopifnot(
  setequal(
    biallelic_records$hgnc_id[
      biallelic_records$established_biallelic
    ],
    biallelic_genes$hgnc_id
  )
)

cat("\nCHECK 6: BIALLELIC DISEASE GENE INVENTORY\n")

print(
  biallelic_genes,
  n = Inf, width = Inf
)

cat("\nEstablished disease records for these genes:\n")

print(
  biallelic_records,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 5. Compare matched and unpaired effect directions
#
# Descriptive reconciliation only.
# ------------------------------------------------------------

direction_inventory <- comparisons %>%
  dplyr::left_join(
    e$comparisons %>%
      dplyr::select(
        field,
        unpaired_difference_pp = difference_pp,
        unpaired_OR = odds_ratio,
        unpaired_nominal_p = nominal_p
      ),
    by = "field"
  ) %>%
  dplyr::mutate(
    direction_agreement = dplyr::case_when(
      difference_pp == 0 ~ "Matched tie",
      
      sign(difference_pp) ==
        sign(unpaired_difference_pp) ~ "Same",
      
      TRUE ~ "Opposite"
    )
  )

cat("\nCHECK 7: MATCHED VERSUS UNPAIRED DIRECTIONS\n")

print(
  direction_inventory %>%
    dplyr::select(
      design, field,
      unpaired_difference_pp,
      difference_pp,
      direction_agreement
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 6. Pair-count and endpoint reconciliation
# ------------------------------------------------------------

count_qc <- comparisons %>%
  dplyr::transmute(
    design, field,
    
    pair_counts_exact =
      both_positive +
      discordant_only +
      background_only +
      both_negative == n_pairs,
    
    discordant_counts_exact =
      both_positive +
      discordant_only == discordant_positive,
    
    background_counts_exact =
      both_positive +
      background_only == background_positive,
    
    informative_counts_exact =
      discordant_only +
      background_only == n_informative_pairs,
    
    OR_direction_exact =
      dplyr::case_when(
        !OR_estimable ~ is.na(matched_OR),
        difference_pp > 0 ~ matched_OR > 1,
        difference_pp < 0 ~ matched_OR < 1,
        TRUE ~ matched_OR == 1
      )
  )

stopifnot(
  nrow(count_qc) == 18L,
  all(count_qc$pair_counts_exact),
  all(count_qc$discordant_counts_exact),
  all(count_qc$background_counts_exact),
  all(count_qc$informative_counts_exact),
  all(count_qc$OR_direction_exact),
  all(comparisons$nominal_p >= 0),
  all(comparisons$nominal_p <= 1)
)

cat("\nCHECK 8: MATCHED COUNT RECONCILIATION\n")

print(count_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 7. Export and verify supplementary table
# ------------------------------------------------------------

table_path <- file.path(
  TABLES,
  "Table_S55_matched_clinical_enrichment.csv"
)

readr::write_csv(comparisons, table_path)

types <- lapply(comparisons, function(v) {
  
  if (is.character(v)) {
    readr::col_character()
  } else if (is.logical(v)) {
    readr::col_logical()
  } else {
    readr::col_double()
  }
})

recovered <- readr::read_csv(
  table_path,
  col_types = do.call(readr::cols, types),
  show_col_types = FALSE
)

table_reconciled <- isTRUE(
  all.equal(
    as.data.frame(comparisons),
    as.data.frame(recovered),
    check.attributes = FALSE,
    tolerance = 1e-12
  )
)

stopifnot(
  nrow(readr::problems(recovered)) == 0L,
  table_reconciled
)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_frozen_pairs = nrow(pairs),
  n_design_A_pairs = sum(pairs$design == "A"),
  n_design_B_pairs = sum(pairs$design == "B"),
  
  n_endpoints = nrow(spec),
  n_matched_comparisons = nrow(comparisons),
  n_pair_endpoint_records = nrow(pair_data),
  
  n_count_reconciliations = nrow(count_qc),
  
  n_OR_estimable =
    sum(comparisons$OR_estimable),
  
  n_biallelic_genes =
    nrow(biallelic_genes),
  
  n_biallelic_gene_disease_records =
    nrow(biallelic_records),
  
  supplementary_table_reconciled =
    table_reconciled,
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  new_matching_performed = FALSE,
  regression_models_fitted = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$matched_clinical_enrichment_complete <-
  validation_summary$n_frozen_pairs == 51L &
  validation_summary$n_design_A_pairs == 31L &
  validation_summary$n_design_B_pairs == 20L &
  validation_summary$n_matched_comparisons == 18L &
  validation_summary$n_pair_endpoint_records == 459L &
  validation_summary$n_count_reconciliations == 18L &
  validation_summary$n_biallelic_genes == 6L &
  validation_summary$supplementary_table_reconciled &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$matched_clinical_enrichment_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12e_frozen_pair_qc.csv" = pair_qc,
  "12e_pair_endpoint_data.csv" = pair_data,
  "12e_count_reconciliation.csv" = count_qc,
  "12e_direction_inventory.csv" = direction_inventory,
  "12e_biallelic_gene_inventory.csv" = biallelic_genes,
  "12e_biallelic_disease_records.csv" = biallelic_records,
  "12e_validation_summary.csv" = validation_summary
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
  
  endpoint_spec = spec,
  pairs = pairs,
  pair_qc = pair_qc,
  pair_data = pair_data,
  comparisons = comparisons,
  direction_inventory = direction_inventory,
  biallelic_genes = biallelic_genes,
  biallelic_records = biallelic_records,
  count_qc = count_qc,
  table_path = table_path,
  validation_summary = validation_summary
)

OUT <- file.path(
  CACHE, "12_matched_clinical_enrichment.rds"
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
cat("MATCHED CLINICAL ENRICHMENT COMPLETE\n")
cat("============================================\n")

cat("Frozen pairs: 51\n")
cat("Matched comparisons: 18\n")
cat("Pair-endpoint records: 459\n")
cat("Count reconciliations: 18/18\n")
cat("Biallelic disease genes: 6\n")
cat("Supplementary table reconciled: TRUE\n")
cat("Original inputs unchanged: TRUE\n")
cat("New matching performed: FALSE\n")
cat("Regression models fitted: FALSE\n")
cat("Supplementary table:", table_path, "\n")
cat("Output cache:", OUT, "\n")
