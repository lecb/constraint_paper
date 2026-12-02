#!/usr/bin/env Rscript

# ============================================================
# MODULE 11e3: FINAL DESCRIPTIVE SUMMARY TABLES
#
# Reuse validated technical and population analyses.
# No new regression models or hypothesis tests.
# No new variant retrieval or matching.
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
  technical = file.path(
    CACHE, "11_validated_technical_annotations.rds"
  ),
  population = file.path(
    CACHE, "11_archived_population_annotations.rds"
  ),
  eligibility = file.path(
    CACHE, "11_population_analysis_eligibility.rds"
  ),
  burden = file.path(
    CACHE, "11_population_burden_sensitivity.rds"
  ),
  ancestry = file.path(
    CACHE, "11_ancestry_representation.rds"
  )
)

OUT <- file.path(
  CACHE, "11_population_summary_tables.rds"
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

t <- readRDS(INPUTS[["technical"]])
p <- readRDS(INPUTS[["population"]])
e <- readRDS(INPUTS[["eligibility"]])
b <- readRDS(INPUTS[["burden"]])
a <- readRDS(INPUTS[["ancestry"]])

stopifnot(
  isTRUE(
    t$validation_summary$technical_annotation_validation_complete
  ),
  isTRUE(
    p$validation_summary$population_annotation_recovery_complete
  ),
  isTRUE(
    e$validation_summary$population_eligibility_complete
  ),
  isTRUE(
    b$validation_summary$population_burden_sensitivity_complete
  ),
  isTRUE(
    a$validation_summary$ancestry_representation_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Technical and population retention tables
# ------------------------------------------------------------

table_s45 <- t$retention_summary
table_s46 <- e$retention_summary

stopifnot(
  nrow(table_s45) == 24L,
  nrow(table_s46) == 20L,
  !anyDuplicated(
    table_s45[c("design", "variant_class", "group")]
  ),
  !anyDuplicated(
    table_s46[c("design", "variant_class", "group")]
  ),
  all(
    table_s45$n_original ==
      table_s45$n_retained + table_s45$n_excluded
  ),
  all(
    table_s46$n_original ==
      table_s46$n_retained + table_s46$n_removed
  ),
  all(
    abs(
      table_s45$proportion_retained -
        table_s45$n_retained / table_s45$n_original
    ) < 1e-12
  ),
  all(
    abs(
      table_s46$proportion_retained -
        table_s46$n_retained / table_s46$n_original
    ) < 1e-12
  )
)

cat("\nCHECK 2: TECHNICAL RETENTION TABLE\n")

print(table_s45, n = Inf, width = Inf)

cat("\nCHECK 3: POPULATION RETENTION TABLE\n")

print(table_s46, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Recover exact population annotations
# ------------------------------------------------------------

anc <- p$ancestry_groups

stopifnot(
  length(anc) == 9L,
  !anyDuplicated(p$annotations$variant_id),
  !anyDuplicated(e$frequency_endpoints$variant_id)
)

rarity_ids <- b$rarity_exclusions$variant_id
homozygote_ids <- p$homozygotes$variant_id

stopifnot(
  length(rarity_ids) == 4L,
  length(homozygote_ids) == 3L,
  length(intersect(rarity_ids, homozygote_ids)) == 2L
)

selected_ids <- union(
  rarity_ids, homozygote_ids
)

selected <- p$annotations %>%
  dplyr::filter(variant_id %in% selected_ids) %>%
  dplyr::left_join(
    e$frequency_endpoints %>%
      dplyr::select(
        variant_id,
        max_nine_AF,
        max_six_AF,
        max_min_AN_AF
      ),
    by = "variant_id"
  )

stopifnot(
  nrow(selected) == 5L,
  !anyDuplicated(selected$variant_id),
  all(selected$variant_class == "pLoF"),
  all(selected$group == "Background"),
  !anyNA(selected$max_nine_AF),
  !anyNA(selected$max_min_AN_AF)
)

cat("\nCHECK 4: SELECTED VARIANT INVENTORY\n")

print(
  selected %>%
    dplyr::select(
      gene, variant_id,
      AC, AN, AF, nhomalt,
      grpmax, AF_grpmax,
      max_nine_AF, max_min_AN_AF
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 3. Create ancestry-specific descriptive records
# ------------------------------------------------------------

make_ancestry_table <- function(ids) {
  
  z <- selected %>%
    dplyr::filter(variant_id %in% ids)
  
  out <- dplyr::bind_rows(
    lapply(anc, function(ancestry_name) {
      
      tibble::tibble(
        gene = z$gene,
        group = z$group,
        transcript = z$transcript,
        variant_id = z$variant_id,
        consequence = z$Consequence,
        LoF_flags = z$LoF_flags,
        segdup = z$segdup,
        lcr = z$lcr,
        median_depth = z$median_depth,
        
        global_AC = z$AC,
        global_AN = z$AN,
        global_AF = z$AF,
        global_nhomalt = z$nhomalt,
        
        global_AC_raw = z$AC_raw,
        global_AN_raw = z$AN_raw,
        global_nhomalt_raw = z$nhomalt_raw,
        
        published_grpmax = z$grpmax,
        published_grpmax_AF = z$AF_grpmax,
        
        max_nine_AF = z$max_nine_AF,
        max_six_AF = z$max_six_AF,
        max_min_AN_AF = z$max_min_AN_AF,
        
        ancestry = ancestry_name,
        
        ancestry_AC =
          z[[paste0("AC_", ancestry_name)]],
        
        ancestry_AN =
          z[[paste0("AN_", ancestry_name)]],
        
        ancestry_AF_published =
          z[[paste0("AF_", ancestry_name)]],
        
        ancestry_nhomalt =
          z[[paste0("nhomalt_", ancestry_name)]],
        
        non_ukb_global_AC = z$AC_non_ukb,
        non_ukb_global_AN = z$AN_non_ukb,
        non_ukb_global_AF = z$AF_non_ukb,
        non_ukb_global_nhomalt = z$nhomalt_non_ukb,
        
        non_ukb_ancestry_AC =
          z[[paste0("AC_non_ukb_", ancestry_name)]],
        
        non_ukb_ancestry_AN =
          z[[paste0("AN_non_ukb_", ancestry_name)]],
        
        non_ukb_ancestry_AF =
          z[[paste0("AF_non_ukb_", ancestry_name)]],
        
        non_ukb_ancestry_nhomalt =
          z[[paste0("nhomalt_non_ukb_", ancestry_name)]]
      )
    })
  ) %>%
    dplyr::mutate(
      ancestry_AF_calculated =
        ancestry_AC / ancestry_AN,
      
      ancestry_AF_above_threshold =
        ancestry_AF_calculated > e$parameters$AF_threshold,
      
      minimum_AN_eligible =
        ancestry_AN >= e$parameters$minimum_ancestry_AN,
      
      is_nine_category_maximum =
        abs(
          ancestry_AF_calculated - max_nine_AF
        ) < 1e-12,
      
      is_published_grpmax =
        !is.na(published_grpmax) &
        ancestry == published_grpmax
    ) %>%
    dplyr::arrange(gene, ancestry)
  
  stopifnot(
    nrow(out) == 9L * length(ids),
    !anyDuplicated(out[c("variant_id", "ancestry")]),
    all(out$ancestry_AN > 0),
    all(out$ancestry_AC <= out$ancestry_AN)
  )
  
  out
}

table_s47 <- make_ancestry_table(rarity_ids)

table_s48 <- make_ancestry_table(homozygote_ids)

stopifnot(
  nrow(table_s47) == 36L,
  nrow(table_s48) == 27L
)

# ------------------------------------------------------------
# 4. Reconcile ancestry sums independently
# ------------------------------------------------------------

reconcile_ancestry <- function(z, table_id) {
  
  z %>%
    dplyr::group_by(gene, variant_id) %>%
    dplyr::summarise(
      table = table_id,
      n_categories = dplyr::n(),
      
      AC_exact =
        sum(ancestry_AC) ==
        dplyr::first(global_AC),
      
      AN_exact =
        sum(ancestry_AN) ==
        dplyr::first(global_AN),
      
      nhomalt_exact =
        sum(ancestry_nhomalt) ==
        dplyr::first(global_nhomalt),
      
      non_ukb_AC_exact =
        sum(non_ukb_ancestry_AC) ==
        dplyr::first(non_ukb_global_AC),
      
      non_ukb_AN_exact =
        sum(non_ukb_ancestry_AN) ==
        dplyr::first(non_ukb_global_AN),
      
      non_ukb_nhomalt_exact =
        sum(non_ukb_ancestry_nhomalt) ==
        dplyr::first(non_ukb_global_nhomalt),
      
      max_AF_exact =
        abs(
          max(ancestry_AF_calculated) -
            dplyr::first(max_nine_AF)
        ) < 1e-12,
      
      .groups = "drop"
    )
}

ancestry_qc <- dplyr::bind_rows(
  reconcile_ancestry(table_s47, "S47"),
  reconcile_ancestry(table_s48, "S48")
)

qc_fields <- c(
  "AC_exact",
  "AN_exact",
  "nhomalt_exact",
  "non_ukb_AC_exact",
  "non_ukb_AN_exact",
  "non_ukb_nhomalt_exact",
  "max_AF_exact"
)

stopifnot(
  nrow(ancestry_qc) == 7L,
  all(ancestry_qc$n_categories == 9L),
  all(as.matrix(ancestry_qc[qc_fields]))
)

cat("\nCHECK 5: ANCESTRY COUNT RECONCILIATION\n")

print(ancestry_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Identify ancestry-frequency exclusions
# ------------------------------------------------------------

rarity_display <- table_s47 %>%
  dplyr::filter(ancestry_AF_above_threshold) %>%
  dplyr::select(
    gene, variant_id, ancestry,
    ancestry_AC, ancestry_AN,
    ancestry_AF_calculated,
    published_grpmax,
    published_grpmax_AF,
    minimum_AN_eligible,
    is_nine_category_maximum
  )

stopifnot(
  dplyr::n_distinct(rarity_display$variant_id) == 4L
)

cat("\nCHECK 6: ANCESTRY FREQUENCY EXCLUSIONS\n")

print(rarity_display, n = Inf, width = Inf)

tp63_max <- table_s47 %>%
  dplyr::filter(
    gene == "TP63",
    is_nine_category_maximum
  )

stopifnot(
  nrow(tp63_max) >= 1L,
  all(tp63_max$ancestry_AF_above_threshold),
  all(
    tp63_max$ancestry_AF_calculated >
      tp63_max$published_grpmax_AF
  )
)

cat("\nTP63 maximum-frequency ancestry:\n")

print(
  tp63_max %>%
    dplyr::select(
      gene, variant_id,
      ancestry, ancestry_AC,
      ancestry_AN,
      ancestry_AF_calculated,
      published_grpmax,
      published_grpmax_AF
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Homozygote inventory
# ------------------------------------------------------------

homozygote_display <- table_s48 %>%
  dplyr::filter(ancestry_nhomalt > 0) %>%
  dplyr::select(
    gene, variant_id, ancestry,
    ancestry_AC, ancestry_AN,
    ancestry_AF_calculated,
    ancestry_nhomalt,
    non_ukb_ancestry_nhomalt
  )

stopifnot(
  sum(table_s48$ancestry_nhomalt) == 9L,
  sum(table_s48$non_ukb_ancestry_nhomalt) == 7L,
  dplyr::n_distinct(
    homozygote_display$variant_id
  ) == 3L
)

cat("\nCHECK 7: HOMOZYGOTE ANCESTRY INVENTORY\n")

print(homozygote_display, n = Inf, width = Inf)

# ------------------------------------------------------------
# 7. Write and reconcile supplementary tables
# ------------------------------------------------------------

tables <- list(
  S45 = table_s45,
  S46 = table_s46,
  S47 = table_s47,
  S48 = table_s48
)

table_paths <- c(
  S45 = file.path(
    TABLES,
    "Table_S45_technical_variant_retention.csv"
  ),
  S46 = file.path(
    TABLES,
    "Table_S46_population_variant_retention.csv"
  ),
  S47 = file.path(
    TABLES,
    "Table_S47_ancestry_frequency_excluded_variants.csv"
  ),
  S48 = file.path(
    TABLES,
    "Table_S48_homozygote_ancestry_annotations.csv"
  )
)

for (nm in names(tables)) {
  readr::write_csv(
    tables[[nm]], table_paths[[nm]]
  )
}

# Verify CSV contents after writing.
# Preserve empty character fields rather than treating
# them as missing numeric annotations.

check_written_table <- function(nm) {
  
  original <- tables[[nm]]
  
  column_types <- lapply(
    original,
    function(x) {
      
      if (is.character(x)) {
        readr::col_character()
      } else if (is.logical(x)) {
        readr::col_logical()
      } else {
        readr::col_double()
      }
    }
  )
  
  recovered <- readr::read_csv(
    table_paths[[nm]],
    col_types = do.call(
      readr::cols, column_types
    ),
    na = "NA",
    trim_ws = FALSE,
    show_col_types = FALSE
  )
  
  matches <- isTRUE(
    all.equal(
      as.data.frame(original),
      as.data.frame(recovered),
      check.attributes = FALSE,
      tolerance = 1e-12
    )
  )
  
  tibble::tibble(
    table = nm,
    path = unname(table_paths[[nm]]),
    n_rows = nrow(recovered),
    exists = file.exists(table_paths[[nm]]),
    reconciled = matches
  )
}

table_inventory <- dplyr::bind_rows(
  lapply(names(tables), check_written_table)
)

stopifnot(
  nrow(table_inventory) == 4L,
  all(table_inventory$exists),
  all(table_inventory$reconciled),
  identical(
    table_inventory$n_rows,
    c(24L, 20L, 36L, 27L)
  )
)

cat("\nCHECK 8: SUPPLEMENTARY TABLE RECONCILIATION\n")

print(table_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_technical_retention_records = nrow(table_s45),
  n_population_retention_records = nrow(table_s46),
  
  n_frequency_excluded_variants = length(rarity_ids),
  n_frequency_excluded_ancestry_records = nrow(table_s47),
  
  n_homozygote_variants = length(homozygote_ids),
  n_homozygote_ancestry_records = nrow(table_s48),
  
  n_reported_homozygotes =
    sum(table_s48$ancestry_nhomalt),
  
  n_non_ukb_reported_homozygotes =
    sum(table_s48$non_ukb_ancestry_nhomalt),
  
  n_ancestry_reconciliation_records =
    nrow(ancestry_qc),
  
  n_ancestry_reconciliation_checks_passed =
    sum(as.matrix(ancestry_qc[qc_fields])),
  
  n_supplementary_tables_reconciled =
    sum(table_inventory$reconciled),
  
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  
  new_regression_models_fitted = FALSE,
  new_hypothesis_tests_performed = FALSE,
  new_variant_retrieval_performed = FALSE
)

validation_summary$population_summary_tables_complete <-
  validation_summary$n_supplementary_tables_reconciled == 4L &
  validation_summary$n_ancestry_reconciliation_checks_passed == 49L &
  validation_summary$n_reported_homozygotes == 9L &
  validation_summary$n_non_ukb_reported_homozygotes == 7L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$population_summary_tables_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

readr::write_csv(
  ancestry_qc,
  file.path(QC, "11e3_ancestry_reconciliation.csv")
)

readr::write_csv(
  table_inventory,
  file.path(QC, "11e3_table_inventory.csv")
)

readr::write_csv(
  validation_summary,
  file.path(QC, "11e3_validation_summary.csv")
)

# ------------------------------------------------------------
# 9. Save authoritative presentation cache
# ------------------------------------------------------------

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  table_s45 = table_s45,
  table_s46 = table_s46,
  table_s47 = table_s47,
  table_s48 = table_s48,
  
  rarity_display = rarity_display,
  homozygote_display = homozygote_display,
  tp63_max = tp63_max,
  
  ancestry_qc = ancestry_qc,
  table_inventory = table_inventory,
  table_paths = table_paths,
  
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
cat("POPULATION SUMMARY TABLES COMPLETE\n")
cat("============================================\n")

cat("Supplementary tables reconciled: 4/4\n")
cat("Ancestry reconciliation checks: 49/49\n")
cat("Ancestry-frequency-excluded pLoF variants: 4\n")
cat("Homozygote-bearing pLoF variants: 3\n")
cat("Reported alternate homozygotes: 9\n")
cat("Reported non-UKB alternate homozygotes: 7\n")
cat("Original inputs unchanged: TRUE\n")
cat("New regression models fitted: FALSE\n")
cat("New hypothesis tests performed: FALSE\n")
cat("New variant retrieval performed: FALSE\n")

cat("\nSupplementary tables:\n")
print(table_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")