
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13d: CLINVAR CLINICAL ELIGIBILITY
#
# Define exact aggregate germline P/LP classifications
# and review-status eligibility.
#
# Preserve all reconstructed consequence-defined alleles.
# Construct complete primary population annotation.
#
# No hypothesis tests or regression models.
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
  consequences = file.path(
    CACHE, "13_clinvar_reconciled_consequences.rds"
  ),
  candidates = file.path(
    CACHE, "13_clinvar_transcript_candidates.rds"
  ),
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  ),
  clinical = file.path(
    CACHE, "12_primary_clinical_evidence.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["consequences"]])
cv <- readRDS(INPUTS[["candidates"]])
v <- readRDS(INPUTS[["variants"]])
g <- readRDS(INPUTS[["clinical"]])

alleles <- x$clinvar_plof

stopifnot(
  isTRUE(
    x$validation_summary$clinvar_consequence_reconciliation_complete
  ),
  nrow(alleles) == 13618L,
  nrow(v$primary_plof) == 4394L,
  nrow(g$clinical_genes) == 360L,
  !anyDuplicated(alleles$variant_id),
  sum(alleles$in_primary_gnomAD) == 594L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Define exact clinical vocabulary
# ------------------------------------------------------------

PLP_CLASSES <- c(
  "Pathogenic",
  "Likely_pathogenic",
  "Pathogenic/Likely_pathogenic"
)

BENIGN_CLASSES <- c(
  "Benign",
  "Likely_benign",
  "Benign/Likely_benign"
)

VUS_CLASSES <- c(
  "Uncertain_significance",
  "VUS-high",
  "VUS-mid",
  "VUS-low",
  "Uncertain_significance/VUS-high"
)

REVIEW_MAP <- c(
  "practice_guideline" = 4L,
  "reviewed_by_expert_panel" = 3L,
  
  "criteria_provided,_multiple_submitters,_no_conflicts" = 2L,
  
  "criteria_provided,_single_submitter" = 1L,
  "criteria_provided,_conflicting_classifications" = 1L,
  
  "no_assertion_criteria_provided" = 0L,
  "no_classification_provided" = 0L,
  "no_classification_for_the_single_variant" = 0L
)

observed_review <- unique(
  cv$candidates$CLNREVSTAT[
    !is.na(cv$candidates$CLNREVSTAT)
  ]
)

unknown_review <- setdiff(
  observed_review,
  names(REVIEW_MAP)
)

stopifnot(length(unknown_review) == 0L)

# ------------------------------------------------------------
# 2. Assign clinical classification categories
# ------------------------------------------------------------

alleles <- alleles %>%
  dplyr::mutate(
    germline_classification_missing =
      is.na(CLNSIG) | CLNSIG == "",
    
    exact_PLP =
      !germline_classification_missing &
      CLNSIG %in% PLP_CLASSES,
    
    aggregate_conflict =
      grepl(
        "Conflicting_classifications",
        CLNSIG,
        fixed = TRUE
      ) |
      CLNREVSTAT %in%
      "criteria_provided,_conflicting_classifications",
    
    conflict_detail_present =
      !is.na(CLNSIGCONF) &
      CLNSIGCONF != "" &
      CLNSIGCONF != ".",
    
    mixed_PLP_classification =
      !exact_PLP &
      grepl(
        "(^|\\|)(Pathogenic|Likely_pathogenic)(\\||$)",
        CLNSIG,
        perl = TRUE
      ),
    
    classification_category = dplyr::case_when(
      germline_classification_missing ~
        "Missing germline classification",
      
      aggregate_conflict ~
        "Conflicting classification",
      
      CLNSIG == "Pathogenic" ~
        "Pathogenic",
      
      CLNSIG == "Likely_pathogenic" ~
        "Likely pathogenic",
      
      CLNSIG == "Pathogenic/Likely_pathogenic" ~
        "Pathogenic/Likely pathogenic",
      
      mixed_PLP_classification ~
        "Mixed P/LP classification",
      
      CLNSIG %in% BENIGN_CLASSES ~
        "Benign/Likely benign",
      
      CLNSIG %in% VUS_CLASSES ~
        "Uncertain significance",
      
      CLNSIG %in% c(
        "not_provided",
        "no_classification_for_the_single_variant"
      ) ~ "No classification provided",
      
      TRUE ~ "Other germline classification"
    ),
    
    review_stars = as.integer(
      unname(REVIEW_MAP[CLNREVSTAT])
    ),
    
    review_status_missing =
      is.na(CLNREVSTAT) |
      CLNREVSTAT == ""
  )

stopifnot(
  !anyNA(alleles$exact_PLP),
  !anyNA(alleles$aggregate_conflict),
  !anyNA(alleles$classification_category),
  
  all(
    is.na(alleles$review_stars) ==
      alleles$review_status_missing
  ),
  
  all(
    alleles$review_stars[
      !is.na(alleles$review_stars)
    ] %in% 0:4
  )
)

classification_inventory <- alleles %>%
  dplyr::count(
    group,
    classification_category,
    name = "n_variants"
  )

cat("\nCHECK 2: GERMLINE CLASSIFICATION INVENTORY\n")

print(
  classification_inventory,
  n = Inf, width = Inf
)

review_inventory <- alleles %>%
  dplyr::count(
    CLNREVSTAT,
    review_stars,
    name = "n_variants",
    sort = TRUE
  )

cat("\nCHECK 3: REVIEW STATUS INVENTORY\n")

print(review_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 3. Audit conflict annotations
#
# Distinguish explicit aggregate conflicts from
# detailed conflicting classification annotations.
# ------------------------------------------------------------

conflict_inventory <- alleles %>%
  dplyr::count(
    exact_PLP,
    aggregate_conflict,
    conflict_detail_present,
    name = "n_variants"
  )

plp_conflict_records <- alleles %>%
  dplyr::filter(
    exact_PLP &
      (aggregate_conflict | conflict_detail_present)
  ) %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    group,
    variant_id,
    ALLELEID,
    variation_id,
    CLNSIG,
    CLNREVSTAT,
    CLNSIGCONF,
    aggregate_conflict,
    conflict_detail_present
  )

cat("\nCHECK 4: CONFLICT ANNOTATION AUDIT\n")

print(
  conflict_inventory,
  n = Inf, width = Inf
)

cat(
  "Exact P/LP alleles carrying conflict indicators:",
  nrow(plp_conflict_records), "\n"
)

if (nrow(plp_conflict_records) > 0L) {
  print(
    plp_conflict_records,
    n = Inf, width = Inf
  )
}

# ------------------------------------------------------------
# 4. Corroborate gene identity using GENEINFO
#
# Stable Entrez identifier, not symbol alone.
# This is corroboration, not disease-specific proof.
# ------------------------------------------------------------

gene_identifiers <- g$clinical_genes %>%
  dplyr::transmute(
    requested_gene = gene,
    requested_transcript = transcript,
    
    approved_symbol,
    hgnc_id,
    
    expected_entrez_id =
      as.character(entrez_id)
  )

stopifnot(
  nrow(gene_identifiers) == 360L,
  !anyDuplicated(
    gene_identifiers$requested_gene
  )
)

alleles <- alleles %>%
  dplyr::left_join(
    gene_identifiers,
    by = c(
      "requested_gene",
      "requested_transcript"
    )
  )

stopifnot(
  nrow(alleles) == 13618L,
  !anyNA(alleles$hgnc_id)
)

parse_geneinfo <- function(z) {
  
  if (is.na(z) || z == "" || z == ".") {
    return(character(0))
  }
  
  entries <- strsplit(
    z, "|", fixed = TRUE
  )[[1]]
  
  entries[
    grepl(":[0-9]+$", entries)
  ]
}

geneinfo_lists <- lapply(
  alleles$GENEINFO,
  parse_geneinfo
)

alleles$GENEINFO_parseable <-
  lengths(geneinfo_lists) > 0L

alleles$GENEINFO_entrez_match <- vapply(
  seq_len(nrow(alleles)),
  function(i) {
    
    expected <- alleles$expected_entrez_id[i]
    
    if (
      is.na(expected) ||
      expected == "" ||
      !length(geneinfo_lists[[i]])
    ) {
      return(FALSE)
    }
    
    ids <- sub(
      "^.*:", "",
      geneinfo_lists[[i]]
    )
    
    expected %in% ids
  },
  logical(1)
)

alleles$GENEINFO_symbol_match <- vapply(
  seq_len(nrow(alleles)),
  function(i) {
    
    symbols <- sub(
      ":[0-9]+$", "",
      geneinfo_lists[[i]]
    )
    
    any(
      symbols %in% c(
        alleles$requested_gene[i],
        alleles$approved_symbol[i]
      )
    )
  },
  logical(1)
)

alleles <- alleles %>%
  dplyr::mutate(
    gene_corroboration_status =
      dplyr::case_when(
        GENEINFO_entrez_match ~
          "Entrez identifier corroborated",
        
        is.na(expected_entrez_id) |
          expected_entrez_id == "" ~
          "Expected Entrez unavailable",
        
        !GENEINFO_parseable ~
          "GENEINFO missing or unparseable",
        
        GENEINFO_symbol_match ~
          "Symbol only",
        
        TRUE ~ "Gene identifier not corroborated"
      )
  )

geneinfo_inventory <- alleles %>%
  dplyr::count(
    group,
    gene_corroboration_status,
    name = "n_variants"
  )

geneinfo_discrepancies <- alleles %>%
  dplyr::filter(!GENEINFO_entrez_match) %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    group,
    variant_id,
    ALLELEID,
    variation_id,
    approved_symbol,
    expected_entrez_id,
    GENEINFO,
    CLNSIG,
    CLNREVSTAT,
    gene_corroboration_status
  )

cat("\nCHECK 5: CLINVAR GENE IDENTITY CORROBORATION\n")

print(
  geneinfo_inventory,
  n = Inf, width = Inf
)

cat(
  "Alleles without Entrez corroboration:",
  nrow(geneinfo_discrepancies), "\n"
)

if (nrow(geneinfo_discrepancies) > 0L) {
  print(
    utils::head(geneinfo_discrepancies, 15),
    width = Inf
  )
}

# ------------------------------------------------------------
# 5. Define nested clinical eligibility populations
#
# Exclude explicit aggregate conflicts and records
# with detailed conflicting classifications.
# ------------------------------------------------------------

alleles <- alleles %>%
  dplyr::mutate(
    nonconflicting_PLP =
      exact_PLP &
      !aggregate_conflict &
      !conflict_detail_present,
    
    eligible_any_stars =
      nonconflicting_PLP &
      !is.na(review_stars),
    
    eligible_ge1 =
      eligible_any_stars &
      dplyr::coalesce(
        review_stars >= 1L,
        FALSE
      ),
    
    eligible_ge2 =
      eligible_any_stars &
      dplyr::coalesce(
        review_stars >= 2L,
        FALSE
      ),
    
    eligible_ge2_gene_corroborated =
      eligible_ge2 &
      GENEINFO_entrez_match
  )

stopifnot(
  all(
    !alleles$eligible_ge2_gene_corroborated |
      alleles$eligible_ge2
  ),
  
  all(
    !alleles$eligible_ge2 |
      alleles$eligible_ge1
  ),
  
  all(
    !alleles$eligible_ge1 |
      alleles$eligible_any_stars
  ),
  
  all(
    !alleles$eligible_any_stars |
      alleles$exact_PLP
  )
)

endpoint_spec <- tibble::tribble(
  ~definition, ~field, ~priority,
  
  "P/LP with >=2 review stars",
  "eligible_ge2",
  "Primary",
  
  "P/LP with >=1 review star",
  "eligible_ge1",
  "Sensitivity",
  
  "P/LP with any recognised review status",
  "eligible_any_stars",
  "Sensitivity",
  
  "P/LP with >=2 stars and Entrez corroboration",
  "eligible_ge2_gene_corroborated",
  "Sensitivity"
)

eligibility_inventory <- dplyr::bind_rows(
  lapply(seq_len(nrow(endpoint_spec)), function(i) {
    
    f <- endpoint_spec$field[i]
    
    alleles %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        n_reconstructed_ClinVar =
          dplyr::n(),
        
        n_eligible =
          sum(.data[[f]]),
        
        n_eligible_genes =
          dplyr::n_distinct(
            requested_gene[.data[[f]]]
          ),
        
        n_eligible_in_primary_gnomAD =
          sum(
            .data[[f]] &
              in_primary_gnomAD
          ),
        
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        definition = endpoint_spec$definition[i],
        field = f,
        priority = endpoint_spec$priority[i]
      )
  })
)

cat("\nCHECK 6: CLINICAL ELIGIBILITY INVENTORY\n")

print(
  eligibility_inventory,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 6. Primary eligibility composition
# ------------------------------------------------------------

primary_eligible <- alleles %>%
  dplyr::filter(eligible_ge2)

primary_composition <- primary_eligible %>%
  dplyr::group_by(
    group,
    consequence_class,
    classification_category
  ) %>%
  dplyr::summarise(
    n_eligible = dplyr::n(),
    
    n_primary_gnomAD_overlap =
      sum(in_primary_gnomAD),
    
    .groups = "drop"
  )

primary_review_inventory <- primary_eligible %>%
  dplyr::count(
    group,
    review_stars,
    in_primary_gnomAD,
    name = "n_variants"
  )

stopifnot(
  nrow(primary_eligible) > 0L,
  !anyDuplicated(primary_eligible$variant_id),
  all(primary_eligible$CLNSIG %in% PLP_CLASSES),
  all(primary_eligible$review_stars >= 2L),
  !any(primary_eligible$aggregate_conflict),
  !any(primary_eligible$conflict_detail_present)
)

cat("\nCHECK 7: PRIMARY ELIGIBLE CLINVAR COMPOSITION\n")

print(
  primary_composition,
  n = Inf, width = Inf
)

cat("\nPrimary review-status distribution:\n")

print(
  primary_review_inventory,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 7. Annotate all 4,394 primary gnomAD alleles
#
# Absence of ClinVar evidence is not benignity.
# Preserve missing clinical classifications.
# ------------------------------------------------------------

eligibility_fields <- endpoint_spec$field

clinvar_index <- alleles %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    variant_id,
    
    ALLELEID,
    variation_id,
    CLNSIG,
    CLNREVSTAT,
    CLNSIGCONF,
    CLNDN,
    CLNDISDB,
    GENEINFO,
    MC,
    
    classification_category,
    review_stars,
    exact_PLP,
    aggregate_conflict,
    conflict_detail_present,
    
    GENEINFO_entrez_match,
    
    dplyr::all_of(eligibility_fields)
  ) %>%
  dplyr::mutate(
    ClinVar_record_available = TRUE
  )

population <- v$primary_plof %>%
  dplyr::left_join(
    clinvar_index,
    by = c(
      "requested_gene",
      "requested_transcript",
      "variant_id"
    )
  ) %>%
  dplyr::mutate(
    ClinVar_record_available =
      dplyr::coalesce(
        ClinVar_record_available,
        FALSE
      ),
    
    classification_category =
      dplyr::if_else(
        !ClinVar_record_available,
        "No ClinVar allele record",
        classification_category
      ),
    
    dplyr::across(
      dplyr::all_of(eligibility_fields),
      ~ dplyr::coalesce(.x, FALSE)
    )
  )

stopifnot(
  nrow(population) == 4394L,
  identical(
    population$variant_id,
    v$primary_plof$variant_id
  ),
  sum(population$ClinVar_record_available) == 594L,
  !anyNA(population$classification_category)
)

population_classification_inventory <- population %>%
  dplyr::count(
    group,
    classification_category,
    name = "n_variants"
  )

cat("\nCHECK 8: PRIMARY GNOMAD CLASSIFICATION INVENTORY\n")

print(
  population_classification_inventory,
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 8. Reconcile bidirectional eligible intersections
#
# Descriptive counts only.
# Both directions must recover exactly the same alleles.
# ------------------------------------------------------------

intersection_qc <- dplyr::bind_rows(
  lapply(seq_len(nrow(endpoint_spec)), function(i) {
    
    f <- endpoint_spec$field[i]
    
    dplyr::bind_rows(
      lapply(
        c("Discordant", "Background"),
        function(grp) {
          
          a <- alleles[
            alleles$group == grp,
            ,
            drop = FALSE
          ]
          
          p <- population[
            population$group == grp,
            ,
            drop = FALSE
          ]
          
          clinvar_overlap_ids <-
            a$variant_id[
              a[[f]] &
                a$in_primary_gnomAD
            ]
          
          population_overlap_ids <-
            p$variant_id[p[[f]]]
          
          tibble::tibble(
            definition =
              endpoint_spec$definition[i],
            
            field = f,
            priority = endpoint_spec$priority[i],
            group = grp,
            
            n_primary_gnomAD =
              nrow(p),
            
            n_eligible_ClinVar =
              sum(a[[f]]),
            
            n_overlap_from_ClinVar =
              length(clinvar_overlap_ids),
            
            n_overlap_from_gnomAD =
              length(population_overlap_ids),
            
            exact_intersection =
              setequal(
                clinvar_overlap_ids,
                population_overlap_ids
              )
          )
        }
      )
    )
  })
)

stopifnot(
  nrow(intersection_qc) == 8L,
  all(intersection_qc$exact_intersection),
  
  all(
    intersection_qc$n_overlap_from_ClinVar ==
      intersection_qc$n_overlap_from_gnomAD
  )
)

cat("\nCHECK 9: BIDIRECTIONAL INTERSECTION RECONCILIATION\n")

print(intersection_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_reconstructed_ClinVar_pLoF =
    nrow(alleles),
  
  n_primary_gnomAD_pLoF =
    nrow(population),
  
  n_unfiltered_overlap =
    sum(population$ClinVar_record_available),
  
  n_exact_PLP =
    sum(alleles$exact_PLP),
  
  n_primary_eligible_ClinVar =
    sum(alleles$eligible_ge2),
  
  n_primary_eligible_overlap =
    sum(population$eligible_ge2),
  
  n_sensitivity_ge1 =
    sum(alleles$eligible_ge1),
  
  n_sensitivity_any_stars =
    sum(alleles$eligible_any_stars),
  
  n_primary_gene_corroborated =
    sum(alleles$eligible_ge2_gene_corroborated),
  
  n_intersections_reconciled =
    sum(intersection_qc$exact_intersection),
  
  n_unknown_review_statuses =
    length(unknown_review),
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  hypothesis_tests_performed = FALSE,
  regression_models_fitted = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinvar_eligibility_complete <-
  validation_summary$n_reconstructed_ClinVar_pLoF == 13618L &
  validation_summary$n_primary_gnomAD_pLoF == 4394L &
  validation_summary$n_unfiltered_overlap == 594L &
  validation_summary$n_primary_eligible_ClinVar > 0L &
  validation_summary$n_intersections_reconciled == 8L &
  validation_summary$n_unknown_review_statuses == 0L &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

stopifnot(
  isTRUE(
    validation_summary$clinvar_eligibility_complete
  )
)

# ------------------------------------------------------------
# 10. Export QC outputs
# ------------------------------------------------------------

qc_outputs <- list(
  "13d_classification_inventory.csv" =
    classification_inventory,
  
  "13d_review_inventory.csv" =
    review_inventory,
  
  "13d_conflict_inventory.csv" =
    conflict_inventory,
  
  "13d_plp_conflict_records.csv" =
    plp_conflict_records,
  
  "13d_geneinfo_inventory.csv" =
    geneinfo_inventory,
  
  "13d_geneinfo_discrepancies.csv" =
    geneinfo_discrepancies,
  
  "13d_endpoint_definitions.csv" =
    endpoint_spec,
  
  "13d_eligibility_inventory.csv" =
    eligibility_inventory,
  
  "13d_primary_composition.csv" =
    primary_composition,
  
  "13d_primary_review_inventory.csv" =
    primary_review_inventory,
  
  "13d_population_classification_inventory.csv" =
    population_classification_inventory,
  
  "13d_intersection_reconciliation.csv" =
    intersection_qc,
  
  "13d_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 11. Save authoritative eligibility cache
# ------------------------------------------------------------

OUT <- file.path(
  CACHE,
  "13_clinvar_clinical_eligibility.rds"
)

result <- list(
  release_date = x$release_date,
  assembly = x$assembly,
  
  interpretation = paste(
    "Aggregate germline clinical classification",
    "of representative-transcript consequence-defined",
    "ClinVar SNVs. Not independent functional validation",
    "or disease-specific pathogenicity assessment."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  PLP_classes = PLP_CLASSES,
  review_map = REVIEW_MAP,
  endpoint_spec = endpoint_spec,
  
  clinvar_alleles = alleles,
  primary_eligible_ClinVar = primary_eligible,
  population_alleles = population,
  
  classification_inventory =
    classification_inventory,
  
  review_inventory = review_inventory,
  
  conflict_inventory = conflict_inventory,
  plp_conflict_records = plp_conflict_records,
  
  geneinfo_inventory = geneinfo_inventory,
  geneinfo_discrepancies =
    geneinfo_discrepancies,
  
  eligibility_inventory =
    eligibility_inventory,
  
  primary_composition =
    primary_composition,
  
  primary_review_inventory =
    primary_review_inventory,
  
  population_classification_inventory =
    population_classification_inventory,
  
  intersection_qc = intersection_qc,
  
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
cat("CLINVAR CLINICAL ELIGIBILITY COMPLETE\n")
cat("============================================\n")

cat("Reconstructed ClinVar pLoF SNVs: 13618\n")
cat("Primary gnomAD pLoF SNVs: 4394\n")
cat("Unfiltered exact overlap: 594\n")

cat(
  "Primary eligible ClinVar P/LP SNVs:",
  nrow(primary_eligible), "\n"
)

cat(
  "Primary eligible overlapping SNVs:",
  sum(population$eligible_ge2), "\n"
)

cat(
  "Bidirectional intersections reconciled:",
  sum(intersection_qc$exact_intersection),
  "/8\n"
)

cat("Original inputs unchanged: TRUE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Regression models fitted: FALSE\n")
cat("New resource retrieval: FALSE\n")
cat("Output cache:", OUT, "\n")
