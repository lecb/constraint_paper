
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: PILOT VARIANT FILTERING AND RECONCILIATION
#
# Uses previously downloaded pilot data.
# No additional API calls.
# No final analytical filtering.
# No changes to gene membership.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(jsonlite)
})

# ------------------------------------------------------------
# 1. Paths and source data
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

pilot_results <- readRDS(
  file.path(
    CACHE_DIR,
    "06_pilot_transcript_variants.rds"
  )
)

v <- pilot_results$variants
pilot <- pilot_results$pilot

stopifnot(
  nrow(v) == 34355,
  
  sum(v$provisional_hc_plof) == 729,
  
  all(v$transcript_match),
  all(v$gene_match),
  all(v$valid_allele),
  
  !anyDuplicated(
    v[c("requested_gene", "genomic_key")]
  )
)

# ------------------------------------------------------------
# 2. Provisional PASS and positive AC definitions
#
# Empty filter list is treated as a candidate PASS
# representation for this diagnostic analysis.
#
# Missing filter lists are NOT treated as PASS.
# ------------------------------------------------------------

is_pass <- function(filters) {
  
  !is.na(filters) &
    filters %in% c("", "PASS")
}

positive_ac <- function(ac) {
  
  !is.na(ac) &
    is.finite(ac) &
    ac > 0
}

v <- v %>%
  mutate(
    
    exome_pass =
      exome_present &
      is_pass(exome_filters),
    
    genome_pass =
      genome_present &
      is_pass(genome_filters),
    
    joint_pass =
      joint_present &
      is_pass(joint_filters),
    
    exome_positive =
      positive_ac(exome_ac),
    
    genome_positive =
      positive_ac(genome_ac),
    
    joint_positive =
      positive_ac(joint_ac),
    
    exome_observed_pass =
      exome_pass & exome_positive,
    
    genome_observed_pass =
      genome_pass & genome_positive,
    
    joint_observed_pass =
      joint_pass & joint_positive,
    
    either_observed_pass =
      exome_observed_pass |
      genome_observed_pass,
    
    joint_af = if_else(
      !is.na(joint_an) &
        joint_an > 0,
      joint_ac / joint_an,
      NA_real_
    ),
    
    loftee_flagged =
      !is.na(lof_flags) &
      nzchar(trimws(lof_flags)),
    
    loftee_filter_present =
      !is.na(lof_filter) &
      nzchar(trimws(lof_filter)),
    
    is_stop =
      consequence == "stop_gained",
    
    is_frameshift =
      consequence == "frameshift_variant",
    
    is_protein_truncating =
      is_stop | is_frameshift,
    
    is_essential_splice =
      consequence %in% c(
        "splice_acceptor_variant",
        "splice_donor_variant"
      )
  )

hc <- v %>%
  filter(provisional_hc_plof)

# ------------------------------------------------------------
# 3. Validate filter and AC relationships
# ------------------------------------------------------------

filter_ac_qc <- bind_rows(
  
  hc %>%
    transmute(
      gene = requested_gene,
      dataset = "Exome",
      present = exome_present,
      filters = exome_filters,
      ac = exome_ac
    ),
  
  hc %>%
    transmute(
      gene = requested_gene,
      dataset = "Genome",
      present = genome_present,
      filters = genome_filters,
      ac = genome_ac
    ),
  
  hc %>%
    transmute(
      gene = requested_gene,
      dataset = "Joint",
      present = joint_present,
      filters = joint_filters,
      ac = joint_ac
    )
  
) %>%
  
  mutate(
    
    filter_label = case_when(
      is.na(filters) ~ "[NULL]",
      filters == "" ~ "[EMPTY]",
      TRUE ~ filters
    ),
    
    ac_status = case_when(
      is.na(ac) ~ "Missing",
      ac < 0 ~ "Negative",
      ac == 0 ~ "Zero",
      ac > 0 ~ "Positive",
      TRUE ~ "Other"
    )
  ) %>%
  
  count(
    dataset,
    filter_label,
    ac_status,
    name = "n"
  ) %>%
  
  arrange(
    dataset,
    filter_label,
    ac_status
  )

cat("\nCHECK 1: FILTER STATUS VERSUS AC\n")

print(
  filter_ac_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 4. Alternative filtering regimes
#
# These are parallel diagnostic counts,
# not necessarily sequential exclusions.
# ------------------------------------------------------------

filtering_summary <- hc %>%
  
  group_by(requested_gene) %>%
  
  summarise(
    
    n_unfiltered_HC =
      n(),
    
    n_exome_positive =
      sum(exome_positive),
    
    n_exome_pass =
      sum(exome_pass),
    
    n_exome_pass_positive =
      sum(exome_observed_pass),
    
    n_genome_pass_positive =
      sum(genome_observed_pass),
    
    n_either_pass_positive =
      sum(either_observed_pass),
    
    n_joint_pass =
      sum(joint_pass),
    
    n_joint_positive =
      sum(joint_positive),
    
    n_joint_pass_positive =
      sum(joint_observed_pass),
    
    n_joint_pass_and_either =
      sum(
        joint_observed_pass &
          either_observed_pass
      ),
    
    n_joint_pass_flagfree =
      sum(
        joint_observed_pass &
          !loftee_flagged &
          !loftee_filter_present
      ),
    
    n_joint_pass_protein_trunc =
      sum(
        joint_observed_pass &
          is_protein_truncating
      ),
    
    n_joint_pass_essential_splice =
      sum(
        joint_observed_pass &
          is_essential_splice
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 2: ALTERNATIVE FILTERING REGIMES\n")

print(
  filtering_summary,
  width = Inf
)

# ------------------------------------------------------------
# 5. Agreement between joint and sequencing-type filters
# ------------------------------------------------------------

joint_agreement <- hc %>%
  
  count(
    requested_gene,
    exome_observed_pass,
    genome_observed_pass,
    joint_observed_pass,
    name = "n"
  ) %>%
  
  arrange(
    requested_gene,
    desc(n)
  )

cat("\nCHECK 3: JOINT AND COMPONENT DATASET AGREEMENT\n")

print(
  joint_agreement,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Frequency completeness and consistency
# ------------------------------------------------------------

frequency_qc <- hc %>%
  
  filter(joint_observed_pass) %>%
  
  group_by(requested_gene) %>%
  
  summarise(
    
    n_variants = n(),
    
    min_joint_ac =
      min(joint_ac),
    
    median_joint_ac =
      median(joint_ac),
    
    max_joint_ac =
      max(joint_ac),
    
    n_joint_ac_1 =
      sum(joint_ac == 1),
    
    n_missing_joint_af =
      sum(is.na(joint_af)),
    
    n_invalid_joint_af =
      sum(
        !is.na(joint_af) &
          (
            joint_af < 0 |
              joint_af > 1
          )
      ),
    
    n_ac_gt_an =
      sum(
        joint_ac > joint_an,
        na.rm = TRUE
      ),
    
    median_joint_af =
      median(joint_af, na.rm = TRUE),
    
    max_joint_af =
      max(joint_af, na.rm = TRUE),
    
    n_with_homozygotes =
      sum(
        joint_hom > 0,
        na.rm = TRUE
      ),
    
    n_with_hemizygotes =
      sum(
        joint_hemi > 0,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 4: FREQUENCY COMPLETENESS\n")

print(
  frequency_qc,
  width = Inf
)

# ------------------------------------------------------------
# 7. Inspect structured transcript annotations
#
# Parse all records, not only those classified as
# pLoF by the browser's flat consequence field.
# ------------------------------------------------------------

parse_tc <- function(x) {
  
  if (is.na(x) || !nzchar(x)) {
    return(NULL)
  }
  
  tryCatch(
    jsonlite::fromJSON(
      x,
      simplifyVector = FALSE
    ),
    error = function(e) NULL
  )
}

get_text <- function(x) {
  
  if (is.null(x) || length(x) == 0) {
    return(NA_character_)
  }
  
  paste(
    unlist(x, use.names = FALSE),
    collapse = ";"
  )
}

tc <- lapply(
  v$structured_tc_json,
  parse_tc
)

v$tc_present <- !vapply(
  tc,
  is.null,
  logical(1)
)

v$tc_transcript <- vapply(
  tc,
  function(x) get_text(x$transcript_id),
  character(1)
)

v$tc_major_consequence <- vapply(
  tc,
  function(x) get_text(x$major_consequence),
  character(1)
)

v$tc_consequence_terms <- vapply(
  tc,
  function(x) get_text(x$consequence_terms),
  character(1)
)

v$tc_lof <- vapply(
  tc,
  function(x) get_text(x$lof),
  character(1)
)

v$tc_lof_filter <- vapply(
  tc,
  function(x) get_text(x$lof_filter),
  character(1)
)

v$tc_lof_flags <- vapply(
  tc,
  function(x) get_text(x$lof_flags),
  character(1)
)

PLOF_CSQS <- c(
  "stop_gained",
  "frameshift_variant",
  "splice_acceptor_variant",
  "splice_donor_variant"
)

has_plof_term <- function(x) {
  
  if (is.na(x)) {
    return(FALSE)
  }
  
  terms <- trimws(
    strsplit(
      tolower(x),
      "[,;&|]"
    )[[1]]
  )
  
  any(terms %in% PLOF_CSQS)
}

v$tc_plof_consequence <- vapply(
  v$tc_consequence_terms,
  has_plof_term,
  logical(1)
)

v <- v %>%
  
  mutate(
    
    tc_transcript_match =
      !is.na(tc_transcript) &
      
      sub("\\.[0-9]+$", "", tc_transcript) ==
      sub("\\.[0-9]+$", "", requested_transcript),
    
    tc_hc =
      !is.na(tc_lof) &
      toupper(tc_lof) == "HC",
    
    tc_lc =
      !is.na(tc_lof) &
      toupper(tc_lof) == "LC"
  )

structured_qc <- v %>%
  
  group_by(requested_gene) %>%
  
  summarise(
    
    n_rows = n(),
    
    n_structured_annotations =
      sum(tc_present),
    
    n_structured_transcript_matches =
      sum(tc_transcript_match),
    
    n_structured_nonmatching =
      sum(
        tc_present &
          !is.na(tc_transcript) &
          !tc_transcript_match
      ),
    
    n_flat_plof =
      sum(is_plof_consequence),
    
    n_structured_plof =
      sum(tc_plof_consequence),
    
    n_structured_HC_plof =
      sum(tc_plof_consequence & tc_hc),
    
    n_structured_LC_plof =
      sum(tc_plof_consequence & tc_lc),
    
    n_structured_only_plof =
      sum(
        tc_plof_consequence &
          !is_plof_consequence
      ),
    
    n_flat_only_plof =
      sum(
        is_plof_consequence &
          !tc_plof_consequence
      ),
    
    n_lof_disagreement =
      sum(
        coalesce(lof, "[NULL]") !=
          coalesce(tc_lof, "[NULL]")
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 5: STRUCTURED TRANSCRIPT ANNOTATIONS\n")

print(
  structured_qc,
  width = Inf
)

# ------------------------------------------------------------
# 8. Inspect all LC annotations
# ------------------------------------------------------------

lc_qc <- v %>%
  
  filter(
    tc_lc |
      lof_lc
  ) %>%
  
  count(
    requested_gene,
    consequence,
    tc_major_consequence,
    tc_lof,
    tc_lof_filter,
    sort = TRUE
  )

cat("\nCHECK 6: LOW-CONFIDENCE ANNOTATIONS\n")

print(
  lc_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Constraint count reconciliation
#
# Current browser counts and frozen local counts
# are deliberately kept separate.
# ------------------------------------------------------------

live_constraint <- bind_rows(
  
  lapply(
    names(pilot_results$raw_results),
    
    function(g) {
      
      x <- pilot_results$raw_results[[g]]$constraint
      
      tibble(
        gene = g,
        live_obs_lof = as.numeric(x$obs_lof),
        live_obs_syn = as.numeric(x$obs_syn),
        live_oe_lof = as.numeric(x$oe_lof),
        live_loeuf = as.numeric(x$oe_lof_upper)
      )
    }
  )
)

reconciliation <- pilot %>%
  
  transmute(
    gene,
    transcript,
    frozen_obs_lof = plof_obs,
    frozen_obs_syn = syn_obs,
    frozen_oe_lof = oe_lof,
    frozen_loeuf = loeuf
  ) %>%
  
  left_join(
    live_constraint,
    by = "gene"
  ) %>%
  
  left_join(
    filtering_summary,
    by = c("gene" = "requested_gene")
  ) %>%
  
  mutate(
    
    live_minus_frozen_obs =
      live_obs_lof - frozen_obs_lof,
    
    exome_pass_minus_frozen =
      n_exome_pass_positive -
      frozen_obs_lof,
    
    exome_pass_minus_live =
      n_exome_pass_positive -
      live_obs_lof,
    
    joint_pass_minus_live =
      n_joint_pass_positive -
      live_obs_lof
  )

cat("\nCHECK 7: CONSTRAINT RECONCILIATION\n")

reconciliation %>%
  
  select(
    gene,
    frozen_obs_lof,
    live_obs_lof,
    n_exome_pass_positive,
    n_genome_pass_positive,
    n_joint_pass_positive,
    n_joint_pass_flagfree,
    exome_pass_minus_live,
    exome_pass_minus_frozen
  ) %>%
  
  print(width = Inf)

cat("\nCHECK 8: FROZEN VERSUS LIVE CONSTRAINT METRICS\n")

reconciliation %>%
  
  select(
    gene,
    frozen_obs_lof,
    live_obs_lof,
    frozen_obs_syn,
    live_obs_syn,
    frozen_oe_lof,
    live_oe_lof,
    frozen_loeuf,
    live_loeuf
  ) %>%
  
  print(width = Inf)

# ------------------------------------------------------------
# 10. Frequency threshold sensitivity
#
# Diagnostic only.
# These thresholds are not final constraint
# replication or analytical eligibility criteria.
# ------------------------------------------------------------

af_thresholds <- c(
  0.01,
  0.001,
  0.0001,
  0.00001
)

af_sensitivity <- bind_rows(
  
  lapply(af_thresholds, function(cutoff) {
    
    hc %>%
      
      group_by(requested_gene) %>%
      
      summarise(
        
        af_threshold = cutoff,
        
        n_exome_pass_below_threshold =
          sum(
            exome_observed_pass &
              !is.na(exome_af) &
              exome_af < cutoff,
            na.rm = TRUE
          ),
        
        n_joint_pass_below_threshold =
          sum(
            joint_observed_pass &
              !is.na(joint_af) &
              joint_af < cutoff,
            na.rm = TRUE
          ),
        
        .groups = "drop"
      )
  })
)

cat("\nCHECK 9: FREQUENCY THRESHOLD SENSITIVITY\n")

print(
  af_sensitivity,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Preserve diagnostic outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_pilot_filter_ac_qc.csv" =
    filter_ac_qc,
  
  "06_pilot_filtering_summary.csv" =
    filtering_summary,
  
  "06_pilot_joint_agreement.csv" =
    joint_agreement,
  
  "06_pilot_filtered_frequency_qc.csv" =
    frequency_qc,
  
  "06_pilot_structured_annotation_qc.csv" =
    structured_qc,
  
  "06_pilot_lc_annotation_qc.csv" =
    lc_qc,
  
  "06_pilot_detailed_reconciliation.csv" =
    reconciliation,
  
  "06_pilot_af_sensitivity.csv" =
    af_sensitivity
)

for (nm in names(outputs)) {
  
  write_csv(
    outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

saveRDS(
  
  list(
    variants = v,
    filtering_summary = filtering_summary,
    filter_ac_qc = filter_ac_qc,
    joint_agreement = joint_agreement,
    frequency_qc = frequency_qc,
    structured_qc = structured_qc,
    lc_qc = lc_qc,
    reconciliation = reconciliation,
    af_sensitivity = af_sensitivity
  ),
  
  file.path(
    CACHE_DIR,
    "06_pilot_filtering_results.rds"
  )
)

cat("\n============================================\n")
cat("PILOT FILTERING AND RECONCILIATION COMPLETE\n")
cat("============================================\n")

# END OF SCRIPT
