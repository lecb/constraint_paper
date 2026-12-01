
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08f.2b: STOP-GENERATING SNV OPPORTUNITY NULL
#
# Sequence reference:
#   Ensembl 105 / GENCODE v39
#   Verified representative coding sequences
#
# Domain reference:
#   Ensembl 105 feature coordinates
#   InterPro 86.0 Domain-type classifications
#
# Objectives:
#   1. Enumerate all possible stop-generating SNVs.
#   2. Exclude initiating and native terminal codons.
#   3. Verify recovery of every observed primary SNV.
#   4. Construct protein-specific opportunity references.
#   5. Simulate gene-level statistics while preserving
#      observed variant counts and domain architecture.
#   6. Compare with the uniform-residue reference model.
#
# Each distinct possible stop-generating SNV receives
# equal weight. Sampling is without replacement.
#
# This is a sequence-opportunity reference, NOT a
# context-specific mutation-rate-adjusted null.
#
# Hypothetical opportunities are not individually
# filtered for coverage, LOFTEE, allele frequency
# or sequencing quality.
#
# Primary endpoint:
#   Median consolidated boundary distance.
#
# Secondary exploratory endpoints:
#   Domain overlap
#   After-last-domain proportion
#   Median downstream coverage
#
# Additional post hoc exploratory endpoint:
#   Mean downstream coverage.
#
# No modification of upstream analytical caches.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(Biostrings)
})

# ------------------------------------------------------------
# 1. Paths and parameters
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")
TABLE_DIR <- file.path(BASE_DIR, "tables")

CDS_PATH <- file.path(
  CACHE_DIR,
  "08_verified_coding_sequences.rds"
)

ARCHITECTURE_PATH <- file.path(
  CACHE_DIR,
  "08_primary_domain_architecture.rds"
)

OBSERVED_PATH <- file.path(
  CACHE_DIR,
  "08_observed_variant_domain_context.rds"
)

UNIFORM_PATH <- file.path(
  CACHE_DIR,
  "08_uniform_residue_architecture_null.rds"
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "08_stop_snv_opportunity_null.rds"
)

TABLE_PATH <- file.path(
  TABLE_DIR,
  "Table_S21_stop_snv_opportunity_comparisons.csv"
)

N_SIM <- 10000L
RANDOM_SEED <- 42L

BASES <- c("A", "C", "G", "T")

STOP_CODONS <- c(
  "TAA",
  "TAG",
  "TGA"
)

input_paths <- c(
  CDS_PATH,
  ARCHITECTURE_PATH,
  OBSERVED_PATH,
  UNIFORM_PATH
)

stopifnot(
  all(file.exists(input_paths))
)

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  TABLE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative analytical inputs
# ------------------------------------------------------------

cds <- readRDS(CDS_PATH)

architecture <- readRDS(ARCHITECTURE_PATH)

observed <- readRDS(OBSERVED_PATH)

uniform <- readRDS(UNIFORM_PATH)

stopifnot(
  
  isTRUE(
    cds$validation_summary$
      coding_sequence_verification_complete
  ),
  
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  
  isTRUE(
    observed$validation_summary$
      observed_variant_domain_annotation_complete
  ),
  
  isTRUE(
    uniform$validation_summary$
      uniform_residue_architecture_null_complete
  )
)

coding_sequences <- cds$coding_sequences

observed_snvs <- cds$observed_stop_snv_verification

all_genes <- observed$gene_summary

genes <- all_genes %>%
  dplyr::filter(
    observed_domain_evaluable
  ) %>%
  dplyr::arrange(gene)

residue_reference <- architecture$residue_architecture

stopifnot(
  
  nrow(coding_sequences) == 360L,
  
  nrow(observed_snvs) == 2912L,
  
  nrow(all_genes) == 360L,
  
  nrow(genes) == 301L,
  
  all(coding_sequences$cds_verified),
  
  all(
    observed_snvs$complete_variant_verification
  ),
  
  all(observed_snvs$aa_position > 1L),
  
  sum(
    coding_sequences$coding_length
  ) == 1419714L,
  
  sum(
    coding_sequences$protein_length_aa
  ) == 473238L,
  
  !anyDuplicated(coding_sequences$gene),
  
  !anyDuplicated(
    coding_sequences$archived_transcript_id
  ),
  
  sum(
    genes$group == "Discordant"
  ) == 31L,
  
  sum(
    genes$group == "Background"
  ) == 270L,
  
  sum(
    genes$n_domain_evaluable_variants
  ) == 2780L,
  
  identical(
    genes$gene,
    uniform$genes$gene
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Enumerate all possible sense-to-stop codon changes
#
# Enumerate every possible single-base substitution
# across the 61 sense codons.
#
# The standard nuclear genetic code has 23 distinct
# directed sense-to-stop single-base substitutions.
# ------------------------------------------------------------

all_codons <- expand.grid(
  
  base1 = BASES,
  
  base2 = BASES,
  
  base3 = BASES,
  
  stringsAsFactors = FALSE
)

all_codons$codon <- paste0(
  
  all_codons$base1,
  
  all_codons$base2,
  
  all_codons$base3
)

sense_codons <- setdiff(
  
  all_codons$codon,
  
  STOP_CODONS
)

stopifnot(
  
  length(all_codons$codon) == 64L,
  
  length(sense_codons) == 61L
)

enumerate_codon_changes <- function(codon) {
  
  ref_bases <- strsplit(
    
    codon,
    
    "",
    
    fixed = TRUE
    
  )[[1]]
  
  result <- list()
  
  k <- 0L
  
  for (offset in 1:3) {
    
    for (alt_base in setdiff(
      BASES,
      ref_bases[offset]
    )) {
      
      alt_bases <- ref_bases
      
      alt_bases[offset] <- alt_base
      
      alt_codon <- paste0(
        
        alt_bases,
        
        collapse = ""
      )
      
      if (alt_codon %in% STOP_CODONS) {
        
        k <- k + 1L
        
        result[[k]] <- tibble::tibble(
          
          reference_codon = codon,
          
          alternative_codon = alt_codon,
          
          codon_offset = offset,
          
          coding_ref = ref_bases[offset],
          
          coding_alt = alt_base
        )
      }
    }
  }
  
  if (length(result) == 0L) {
    
    return(
      
      tibble::tibble(
        
        reference_codon = character(),
        
        alternative_codon = character(),
        
        codon_offset = integer(),
        
        coding_ref = character(),
        
        coding_alt = character()
      )
    )
  }
  
  dplyr::bind_rows(result)
}

codon_lookup <- dplyr::bind_rows(
  
  lapply(
    
    sense_codons,
    
    enumerate_codon_changes
  )
) %>%
  
  dplyr::arrange(
    
    reference_codon,
    
    codon_offset,
    
    coding_alt
  )

stopifnot(
  
  nrow(codon_lookup) == 23L,
  
  !anyDuplicated(
    
    codon_lookup[
      c(
        "reference_codon",
        "codon_offset",
        "coding_alt"
      )
    ]
  ),
  
  all(
    
    codon_lookup$reference_codon %in%
      sense_codons
  ),
  
  all(
    
    codon_lookup$alternative_codon %in%
      STOP_CODONS
  ),
  
  all(
    
    codon_lookup$coding_ref !=
      codon_lookup$coding_alt
  )
)

# ------------------------------------------------------------
# 4. Independently validate the codon lookup
#
# Alternative enumeration:
# Compare every sense codon directly against each
# stop codon using Hamming distance.
# ------------------------------------------------------------

independent_lookup <- dplyr::bind_rows(
  
  lapply(
    
    sense_codons,
    
    function(ref_codon) {
      
      ref_bases <- strsplit(
        ref_codon,
        "",
        fixed = TRUE
      )[[1]]
      
      dplyr::bind_rows(
        
        lapply(
          
          STOP_CODONS,
          
          function(alt_codon) {
            
            alt_bases <- strsplit(
              
              alt_codon,
              
              "",
              
              fixed = TRUE
              
            )[[1]]
            
            differing_positions <- which(
              
              ref_bases != alt_bases
            )
            
            if (
              length(differing_positions) != 1L
            ) {
              
              return(NULL)
            }
            
            offset <- differing_positions[[1]]
            
            tibble::tibble(
              
              reference_codon =
                ref_codon,
              
              alternative_codon =
                alt_codon,
              
              codon_offset =
                offset,
              
              coding_ref =
                ref_bases[offset],
              
              coding_alt =
                alt_bases[offset]
            )
          }
        )
      )
    }
  )
)

lookup_fields <- names(codon_lookup)

lookup_original_only <- dplyr::anti_join(
  
  codon_lookup,
  
  independent_lookup,
  
  by = lookup_fields
)

lookup_independent_only <- dplyr::anti_join(
  
  independent_lookup,
  
  codon_lookup,
  
  by = lookup_fields
)

stopifnot(
  
  nrow(independent_lookup) == 23L,
  
  nrow(lookup_original_only) == 0L,
  
  nrow(lookup_independent_only) == 0L
)

codon_lookup$reference_aa <- as.character(
  
  Biostrings::translate(
    
    Biostrings::DNAStringSet(
      
      codon_lookup$reference_codon
    ),
    
    no.init.codon = TRUE
  )
)

codon_lookup$alternative_aa <- as.character(
  
  Biostrings::translate(
    
    Biostrings::DNAStringSet(
      
      codon_lookup$alternative_codon
    ),
    
    no.init.codon = TRUE
  )
)

stopifnot(
  
  all(codon_lookup$reference_aa != "*"),
  
  all(codon_lookup$alternative_aa == "*")
)

codon_opportunity_counts <- tibble::tibble(
  
  reference_codon =
    sort(sense_codons)
  
) %>%
  
  dplyr::left_join(
    
    codon_lookup %>%
      
      dplyr::count(
        
        reference_codon,
        
        name = "n_stop_snv_opportunities"
      ),
    
    by = "reference_codon"
  ) %>%
  
  dplyr::mutate(
    
    n_stop_snv_opportunities =
      
      dplyr::coalesce(
        
        n_stop_snv_opportunities,
        
        0L
      )
  )

stopifnot(
  
  nrow(codon_opportunity_counts) == 61L,
  
  sum(
    
    codon_opportunity_counts$
      n_stop_snv_opportunities
    
  ) == 23L,
  
  codon_opportunity_counts$
    n_stop_snv_opportunities[
      codon_opportunity_counts$
        reference_codon == "TGG"
    ] == 2L,
  
  codon_opportunity_counts$
    n_stop_snv_opportunities[
      codon_opportunity_counts$
        reference_codon == "GCT"
    ] == 0L
)

cat("\nCHECK 2: GENETIC CODE OPPORTUNITY LOOKUP\n")

print(
  
  codon_opportunity_counts %>%
    
    dplyr::count(
      
      n_stop_snv_opportunities,
      
      name = "n_sense_codons"
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\nDistinct sense-to-stop SNV changes: 23\n")

cat("Independent lookup reconciliation: PASS\n")

# ------------------------------------------------------------
# 5. Enumerate opportunities in each representative CDS
#
# Every opportunity is defined by:
#   Exact representative transcript
#   CDS nucleotide position
#   Coding-strand reference base
#   Coding-strand alternative base
#
# Exclude codon 1.
# The native terminal stop has already been removed.
# ------------------------------------------------------------

enumerate_one_gene <- function(i) {
  
  x <- coding_sequences[i, ]
  
  dna <- x$coding_sequence[[1]]
  
  L <- as.integer(
    
    x$protein_length_aa[[1]]
  )
  
  stopifnot(
    
    nchar(dna) == 3L * L,
    
    L > 1L,
    
    grepl("^[ACGT]+$", dna)
  )
  
  codon_starts <- seq.int(
    
    from = 1L,
    
    to = nchar(dna),
    
    by = 3L
  )
  
  codons <- substring(
    
    dna,
    
    codon_starts,
    
    codon_starts + 2L
  )
  
  stopifnot(
    
    length(codons) == L,
    
    all(codons %in% sense_codons)
  )
  
  codon_table <- tibble::tibble(
    
    aa_position = seq_len(L),
    
    reference_codon = codons
  )
  
  # Record the theoretical opportunities at
  # initiating codons before excluding them.
  
  initiation_lookup <- codon_lookup %>%
    
    dplyr::filter(
      
      reference_codon == codons[1L]
    )
  
  eligible_codons <- codon_table %>%
    
    dplyr::filter(
      aa_position > 1L
    )
  
  opportunities <- eligible_codons %>%
    
    dplyr::inner_join(
      
      codon_lookup,
      
      by = "reference_codon",
      
      relationship = "many-to-many"
    ) %>%
    
    dplyr::mutate(
      
      gene = x$gene[[1]],
      
      group = x$group[[1]],
      
      transcript = x$transcript[[1]],
      
      archived_transcript_id =
        x$archived_transcript_id[[1]],
      
      versioned_protein_id =
        x$versioned_protein_id[[1]],
      
      protein_length_aa = L,
      
      cds_position =
        
        (aa_position - 1L) * 3L +
        
        codon_offset,
      
      .before = 1
    )
  
  # Independently calculate the expected number
  # of opportunities by summing the codon weights.
  
  expected_n <- sum(
    
    codon_opportunity_counts$
      n_stop_snv_opportunities[
        
        match(
          
          eligible_codons$reference_codon,
          
          codon_opportunity_counts$
            reference_codon
        )
      ]
  )
  
  stopifnot(
    
    nrow(opportunities) == expected_n,
    
    all(opportunities$aa_position > 1L),
    
    all(opportunities$aa_position <= L),
    
    all(opportunities$cds_position > 3L),
    
    all(
      
      opportunities$cds_position <=
        nchar(dna)
    ),
    
    all(
      
      substring(
        
        dna,
        
        opportunities$cds_position,
        
        opportunities$cds_position
        
      ) == opportunities$coding_ref
    )
  )
  
  inventory <- tibble::tibble(
    
    gene = x$gene[[1]],
    
    group = x$group[[1]],
    
    transcript = x$transcript[[1]],
    
    archived_transcript_id =
      x$archived_transcript_id[[1]],
    
    protein_length_aa = L,
    
    n_coding_nucleotides =
      nchar(dna),
    
    first_codon = codons[1L],
    
    n_initiating_codon_opportunities_excluded =
      nrow(initiation_lookup),
    
    n_eligible_codons =
      nrow(eligible_codons),
    
    n_stop_snv_opportunities =
      nrow(opportunities),
    
    n_expected_opportunities =
      expected_n,
    
    n_positions_with_opportunities =
      
      dplyr::n_distinct(
        
        opportunities$aa_position
      ),
    
    opportunity_count_matches =
      nrow(opportunities) == expected_n
  )
  
  list(
    
    opportunities =
      opportunities,
    
    inventory =
      inventory
  )
}

enumeration_results <- lapply(
  
  seq_len(nrow(coding_sequences)),
  
  enumerate_one_gene
)

opportunities <- dplyr::bind_rows(
  
  lapply(
    
    enumeration_results,
    
    function(x) x$opportunities
  )
) %>%
  
  dplyr::arrange(
    
    gene,
    
    cds_position,
    
    coding_alt
  ) %>%
  
  dplyr::mutate(
    
    opportunity_id = sprintf(
      
      "STOP_SNV_%07d",
      
      dplyr::row_number()
    ),
    
    .before = 1
  )

opportunity_inventory <- dplyr::bind_rows(
  
  lapply(
    
    enumeration_results,
    
    function(x) x$inventory
  )
)

stopifnot(
  
  nrow(opportunity_inventory) == 360L,
  
  all(
    
    opportunity_inventory$
      opportunity_count_matches
  ),
  
  all(
    
    opportunity_inventory$
      n_stop_snv_opportunities > 0L
  ),
  
  sum(
    
    opportunity_inventory$
      n_stop_snv_opportunities
    
  ) == nrow(opportunities),
  
  !anyDuplicated(
    
    opportunities[
      c(
        
        "gene",
        
        "archived_transcript_id",
        
        "cds_position",
        
        "coding_ref",
        
        "coding_alt"
      )
    ]
  ),
  
  all(opportunities$aa_position > 1L),
  
  all(
    
    opportunities$alternative_codon %in%
      STOP_CODONS
  ),
  
  sum(
    
    opportunity_inventory$
      n_eligible_codons
    
  ) == 473238L - 360L
)

opportunity_group_qc <- opportunity_inventory %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes = dplyr::n(),
    
    median_opportunities_per_gene =
      
      stats::median(
        n_stop_snv_opportunities
      ),
    
    median_opportunity_fraction =
      
      stats::median(
        
        n_positions_with_opportunities /
          n_eligible_codons
      ),
    
    n_eligible_codons =
      sum(n_eligible_codons),
    
    n_stop_snv_opportunities =
      sum(n_stop_snv_opportunities),
    
    n_positions_with_opportunities =
      sum(n_positions_with_opportunities),
    
    n_initiating_codon_opportunities_excluded =
      
      sum(
        n_initiating_codon_opportunities_excluded
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 3: COMPLETE STOP-SNV OPPORTUNITY INVENTORY\n")

print(
  
  opportunity_group_qc,
  
  width = Inf
)

cat(
  
  "\nTotal distinct theoretical opportunities:",
  
  nrow(opportunities),
  
  "\n"
)

# ------------------------------------------------------------
# 6. Reconcile all observed stop-gained SNVs
#
# Every observed variant must correspond to one
# exact enumerated opportunity in coding orientation.
#
# Verify nucleotide and codon identity.
# ------------------------------------------------------------

opportunity_keys <- c(
  
  "gene",
  
  "transcript",
  
  "cds_position",
  
  "coding_ref",
  
  "coding_alt"
)

stopifnot(
  
  !anyDuplicated(
    
    opportunities[opportunity_keys]
  ),
  
  !anyDuplicated(
    
    observed_snvs[opportunity_keys]
  )
)

observed_reconciliation <- observed_snvs %>%
  
  dplyr::left_join(
    
    opportunities %>%
      
      dplyr::transmute(
        
        gene,
        
        transcript,
        
        cds_position,
        
        coding_ref,
        
        coding_alt,
        
        opportunity_id,
        
        opportunity_protein_id =
          versioned_protein_id,
        
        opportunity_aa_position =
          aa_position,
        
        opportunity_codon_offset =
          codon_offset,
        
        opportunity_reference_codon =
          reference_codon,
        
        opportunity_alternative_codon =
          alternative_codon,
        
        opportunity_reference_aa =
          reference_aa
      ),
    
    by = opportunity_keys
  ) %>%
  
  dplyr::mutate(
    
    opportunity_recovered =
      !is.na(opportunity_id),
    
    protein_id_matches =
      
      versioned_protein_id ==
      opportunity_protein_id,
    
    aa_position_matches =
      
      aa_position ==
      opportunity_aa_position,
    
    codon_offset_matches =
      
      codon_offset ==
      opportunity_codon_offset,
    
    reference_codon_matches =
      
      reference_codon ==
      opportunity_reference_codon,
    
    alternative_codon_matches =
      
      alternative_codon ==
      opportunity_alternative_codon,
    
    reference_aa_matches =
      
      expected_reference_aa ==
      opportunity_reference_aa,
    
    full_opportunity_match =
      
      opportunity_recovered &
      
      protein_id_matches &
      
      aa_position_matches &
      
      codon_offset_matches &
      
      reference_codon_matches &
      
      alternative_codon_matches &
      
      reference_aa_matches
  )

reconciliation_problems <-
  
  observed_reconciliation %>%
  
  dplyr::filter(
    
    is.na(full_opportunity_match) |
      
      !full_opportunity_match
  )

reconciliation_qc <-
  
  observed_reconciliation %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_observed_variants =
      dplyr::n(),
    
    n_opportunities_recovered =
      
      sum(
        opportunity_recovered,
        na.rm = TRUE
      ),
    
    n_full_matches =
      
      sum(
        full_opportunity_match,
        na.rm = TRUE
      ),
    
    n_unique_opportunity_ids =
      
      dplyr::n_distinct(
        
        opportunity_id,
        
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 4: OBSERVED VARIANT OPPORTUNITY RECOVERY\n")

print(
  
  reconciliation_qc,
  
  width = Inf
)

readr::write_csv(
  
  reconciliation_problems,
  
  file.path(
    
    QC_DIR,
    
    "08f2b_opportunity_reconciliation_problems.csv"
  )
)

if (nrow(reconciliation_problems) > 0L) {
  
  print(
    
    reconciliation_problems,
    
    n = Inf,
    
    width = Inf
  )
  
  stop(
    
    "Observed variants not fully recovered ",
    
    "in the opportunity universe."
  )
}

stopifnot(
  
  nrow(observed_reconciliation) == 2912L,
  
  all(
    
    observed_reconciliation$
      full_opportunity_match
  ),
  
  !anyDuplicated(
    
    observed_reconciliation$
      opportunity_id
  )
)

# ------------------------------------------------------------
# 7. Establish domain-evaluable opportunity population
#
# Preserve all opportunities across the 360 genes.
# The statistical analysis uses the same 301 genes
# and 2780 observed SNVs as Module 08f.1.
# ------------------------------------------------------------

opportunity_inventory <- opportunity_inventory %>%
  
  dplyr::left_join(
    
    all_genes %>%
      
      dplyr::select(
        
        gene,
        
        has_domain_annotation,
        
        observed_domain_evaluable,
        
        n_primary_stop_gained,
        
        n_domain_evaluable_variants
      ),
    
    by = "gene"
  )

analysis_inventory <- opportunity_inventory %>%
  
  dplyr::filter(
    
    observed_domain_evaluable
  ) %>%
  
  dplyr::arrange(gene)

analysis_opportunities <- opportunities %>%
  
  dplyr::filter(
    
    gene %in% genes$gene
  )

analysis_observed <- observed_reconciliation %>%
  
  dplyr::filter(
    
    gene %in% genes$gene
  )

stopifnot(
  
  nrow(analysis_inventory) == 301L,
  
  nrow(analysis_observed) == 2780L,
  
  identical(
    
    analysis_inventory$gene,
    
    genes$gene
  ),
  
  all(
    
    analysis_inventory$
      n_stop_snv_opportunities >=
      
      analysis_inventory$
      n_domain_evaluable_variants
  ),
  
  all(
    
    analysis_inventory$
      n_domain_evaluable_variants ==
      
      genes$n_domain_evaluable_variants
  )
)

opportunities_by_gene <- split(
  
  analysis_opportunities,
  
  analysis_opportunities$gene
)

observed_by_gene <- split(
  
  analysis_observed,
  
  analysis_observed$gene
)

analysis_denominator_qc <- analysis_inventory %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    n_observed_variants =
      
      sum(
        
        n_domain_evaluable_variants
      ),
    
    n_theoretical_opportunities =
      
      sum(
        
        n_stop_snv_opportunities
      ),
    
    median_opportunities_per_gene =
      
      stats::median(
        
        n_stop_snv_opportunities
      ),
    
    median_observed_fraction_of_opportunities =
      
      stats::median(
        
        n_domain_evaluable_variants /
          
          n_stop_snv_opportunities
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 5: DOMAIN-EVALUABLE OPPORTUNITY POPULATION\n")

print(
  
  analysis_denominator_qc,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Define statistical endpoints
#
# Preserve the four original endpoints.
#
# Add a separately labelled post hoc mean-based
# downstream coverage endpoint because the
# median-based uniform null was degenerate.
# ------------------------------------------------------------

endpoint_spec <- uniform$endpoint_spec

stopifnot(
  
  identical(
    
    endpoint_spec$endpoint,
    
    c(
      
      "boundary_distance",
      
      "domain_overlap",
      
      "after_last_domain",
      
      "downstream_coverage"
    )
  )
)

endpoint_spec <- dplyr::bind_rows(
  
  endpoint_spec,
  
  tibble::tibble(
    
    endpoint =
      "mean_downstream_coverage",
    
    label =
      "Mean downstream domain coverage fraction",
    
    observed_column =
      "mean_downstream_domain_fraction",
    
    residue_column =
      "fraction_domain_coverage_downstream",
    
    summary_type =
      "mean",
    
    units =
      "fraction",
    
    analysis_status =
      "Additional post hoc exploratory"
  )
)

N_ENDPOINTS <- nrow(endpoint_spec)

stopifnot(
  
  N_ENDPOINTS == 5L,
  
  all(
    
    endpoint_spec$observed_column %in%
      names(genes)
  )
)

calculate_summary <- function(
    x,
    summary_type
) {
  
  stopifnot(
    
    length(x) > 0L,
    
    !anyNA(x)
  )
  
  if (summary_type == "median") {
    
    return(stats::median(x))
  }
  
  if (summary_type == "mean") {
    
    return(mean(x))
  }
  
  stop("Unknown summary type.")
}

# ------------------------------------------------------------
# 9. Construct opportunity-specific metric vectors
#
# Each opportunity is represented independently,
# even when several possible SNVs affect the same
# amino acid position.
#
# This gives codons with multiple stop-generating
# substitutions their appropriate opportunity weight.
# ------------------------------------------------------------

opportunity_metrics <- vector(
  
  "list",
  
  nrow(genes)
)

names(opportunity_metrics) <- genes$gene

reference_matrix <- matrix(
  
  NA_real_,
  
  nrow = nrow(genes),
  
  ncol = N_ENDPOINTS,
  
  dimnames = list(
    
    genes$gene,
    
    endpoint_spec$endpoint
  )
)

observed_matrix <- reference_matrix

recalculated_observed_matrix <- reference_matrix

for (i in seq_len(nrow(genes))) {
  
  g <- genes$gene[[i]]
  
  o <- opportunities_by_gene[[g]]
  
  v <- observed_by_gene[[g]]
  
  r <- residue_reference[[g]]
  
  stopifnot(
    
    nrow(o) ==
      
      analysis_inventory$
      n_stop_snv_opportunities[[i]],
    
    nrow(v) ==
      
      genes$n_domain_evaluable_variants[[i]],
    
    nrow(r) ==
      
      genes$protein_length_aa[[i]],
    
    all(o$aa_position > 1L),
    
    all(
      
      o$aa_position <= nrow(r)
    )
  )
  
  observed_indices <- match(
    
    v$opportunity_id,
    
    o$opportunity_id
  )
  
  stopifnot(
    
    !anyNA(observed_indices),
    
    !anyDuplicated(observed_indices),
    
    all(
      
      o$aa_position[observed_indices] ==
        
        v$aa_position
    )
  )
  
  metric_vectors <- setNames(
    
    lapply(
      
      seq_len(N_ENDPOINTS),
      
      function(j) {
        
        values <- r[[
          
          endpoint_spec$residue_column[[j]]
          
        ]][o$aa_position]
        
        stopifnot(
          
          length(values) == nrow(o),
          
          all(is.finite(values))
        )
        
        as.numeric(values)
      }
    ),
    
    endpoint_spec$endpoint
  )
  
  opportunity_metrics[[g]] <-
    
    metric_vectors
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    summary_type <-
      
      endpoint_spec$summary_type[[j]]
    
    reference_matrix[i, j] <-
      
      calculate_summary(
        
        metric_vectors[[nm]],
        
        summary_type
      )
    
    observed_matrix[i, j] <-
      
      genes[[
        
        endpoint_spec$observed_column[[j]]
        
      ]][[i]]
    
    recalculated_observed_matrix[i, j] <-
      
      calculate_summary(
        
        metric_vectors[[nm]][observed_indices],
        
        summary_type
      )
  }
}

stopifnot(
  
  all(is.finite(reference_matrix)),
  
  all(is.finite(observed_matrix)),
  
  all(
    
    abs(
      
      observed_matrix -
        
        recalculated_observed_matrix
      
    ) < 1e-12
  ),
  
  all(
    
    abs(
      
      observed_matrix[
        
        ,
        
        uniform$endpoint_spec$endpoint,
        
        drop = FALSE
        
      ] -
        
        uniform$observed_matrix
      
    ) < 1e-12
  )
)

# ------------------------------------------------------------
# 10. Compare deterministic opportunity references
#     with uniform-residue references
#
# Same genes and same observed variants.
#
# Differences in references reflect:
#   Codon-specific opportunity weights
#   Exclusion of initiating codons
# ------------------------------------------------------------

uniform_reference_matrix <- reference_matrix

uniform_reference_matrix[, 1:4] <-
  
  uniform$reference_matrix

uniform_reference_matrix[
  
  ,
  
  "mean_downstream_coverage"
  
] <- vapply(
  
  genes$gene,
  
  function(g) {
    
    mean(
      
      residue_reference[[g]]$
        fraction_domain_coverage_downstream
    )
  },
  
  numeric(1)
)

reference_comparison <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      tibble::tibble(
        
        gene =
          genes$gene,
        
        group =
          genes$group,
        
        endpoint =
          endpoint_spec$endpoint[[j]],
        
        n_observed_variants =
          
          genes$n_domain_evaluable_variants,
        
        n_stop_snv_opportunities =
          
          analysis_inventory$
          n_stop_snv_opportunities,
        
        observed_value =
          observed_matrix[, j],
        
        recalculated_observed_value =
          
          recalculated_observed_matrix[, j],
        
        uniform_residue_reference =
          
          uniform_reference_matrix[, j],
        
        stop_snv_opportunity_reference =
          
          reference_matrix[, j],
        
        reference_difference =
          
          reference_matrix[, j] -
          
          uniform_reference_matrix[, j]
      )
    }
  )
)

reference_group_qc <- reference_comparison %>%
  
  dplyr::group_by(
    
    endpoint,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    median_uniform_reference =
      
      stats::median(
        
        uniform_residue_reference
      ),
    
    median_opportunity_reference =
      
      stats::median(
        
        stop_snv_opportunity_reference
      ),
    
    median_within_gene_reference_difference =
      
      stats::median(
        
        reference_difference
      ),
    
    maximum_absolute_reference_difference =
      
      max(
        
        abs(reference_difference)
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 6: OPPORTUNITY-SPECIFIC REFERENCE STATISTICS\n")

print(
  
  reference_group_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Define observed architecture-centred contrasts
# ------------------------------------------------------------

observed_centred <- observed_matrix -
  
  reference_matrix

discordant_index <- which(
  
  genes$group == "Discordant"
)

background_index <- which(
  
  genes$group == "Background"
)

median_group_contrast <- function(x) {
  
  stats::median(
    
    x[discordant_index]
    
  ) -
    
    stats::median(
      
      x[background_index]
    )
}

observed_raw_contrast <- apply(
  
  observed_matrix,
  
  2,
  
  median_group_contrast
)

observed_centred_contrast <- apply(
  
  observed_centred,
  
  2,
  
  median_group_contrast
)

# ------------------------------------------------------------
# 12. Sampling and summary helpers
#
# Each column is an independent replicate.
#
# Distinct opportunities are sampled without
# replacement within a replicate.
#
# The same opportunity draws are reused across
# all five endpoints.
# ------------------------------------------------------------

sample_opportunities <- function(
    
  n_opportunities,
  
  n_observed,
  
  n_replicates
  
) {
  
  stopifnot(
    
    n_observed >= 1L,
    
    n_observed <= n_opportunities,
    
    n_replicates >= 1L
  )
  
  draws <- replicate(
    
    n_replicates,
    
    sample.int(
      
      n = n_opportunities,
      
      size = n_observed,
      
      replace = FALSE
    )
  )
  
  matrix(
    
    draws,
    
    nrow = n_observed,
    
    ncol = n_replicates
  )
}

summarise_draws <- function(
    
  values,
  
  sampled_indices,
  
  summary_type
  
) {
  
  sampled_values <- matrix(
    
    values[as.vector(sampled_indices)],
    
    nrow = nrow(sampled_indices),
    
    ncol = ncol(sampled_indices)
  )
  
  if (summary_type == "mean") {
    
    return(colMeans(sampled_values))
  }
  
  if (summary_type == "median") {
    
    return(
      
      apply(
        
        sampled_values,
        
        2,
        
        stats::median
      )
    )
  }
  
  stop("Unknown summary type.")
}

# ------------------------------------------------------------
# 13. Validate sampling helpers
# ------------------------------------------------------------

set.seed(100L)

toy_draws <- sample_opportunities(
  
  n_opportunities = 10L,
  
  n_observed = 5L,
  
  n_replicates = 100L
)

stopifnot(
  
  identical(
    
    dim(toy_draws),
    
    c(5L, 100L)
  ),
  
  all(toy_draws >= 1L),
  
  all(toy_draws <= 10L),
  
  all(
    
    apply(
      
      toy_draws,
      
      2,
      
      function(x) {
        
        !anyDuplicated(x)
      }
    )
  )
)

toy_single <- sample_opportunities(
  
  n_opportunities = 10L,
  
  n_observed = 1L,
  
  n_replicates = 100L
)

stopifnot(
  
  identical(
    
    dim(toy_single),
    
    c(1L, 100L)
  )
)

toy_complete <- sample_opportunities(
  
  n_opportunities = 5L,
  
  n_observed = 5L,
  
  n_replicates = 100L
)

stopifnot(
  
  all(
    
    summarise_draws(
      
      values = 1:5,
      
      sampled_indices = toy_complete,
      
      summary_type = "median"
      
    ) == 3
  ),
  
  all(
    
    summarise_draws(
      
      values = 1:5,
      
      sampled_indices = toy_complete,
      
      summary_type = "mean"
      
    ) == 3
  )
)

cat("\nCHECK 7: SIMULATION HELPER UNIT TESTS\n")

cat("Without-replacement sampling: PASS\n")

cat("Single-variant genes: PASS\n")

cat("Complete opportunity sampling: PASS\n")

cat("Observed endpoint reconciliation: PASS\n")

# ------------------------------------------------------------
# 14. Simulate stop-generating SNV opportunities
# ------------------------------------------------------------

RNGkind(
  
  kind = "Mersenne-Twister",
  
  normal.kind = "Inversion",
  
  sample.kind = "Rejection"
)

set.seed(RANDOM_SEED)

simulation_matrices <- setNames(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      matrix(
        
        NA_real_,
        
        nrow = nrow(genes),
        
        ncol = N_SIM,
        
        dimnames = list(
          
          genes$gene,
          
          NULL
        )
      )
    }
  ),
  
  endpoint_spec$endpoint
)

simulation_manifest <- vector(
  
  "list",
  
  nrow(genes)
)

for (i in seq_len(nrow(genes))) {
  
  g <- genes$gene[[i]]
  
  n_opportunities <-
    
    analysis_inventory$
    n_stop_snv_opportunities[[i]]
  
  n_observed <-
    
    genes$n_domain_evaluable_variants[[i]]
  
  sampled_indices <- sample_opportunities(
    
    n_opportunities = n_opportunities,
    
    n_observed = n_observed,
    
    n_replicates = N_SIM
  )
  
  stopifnot(
    
    nrow(sampled_indices) == n_observed,
    
    ncol(sampled_indices) == N_SIM,
    
    all(sampled_indices >= 1L),
    
    all(
      
      sampled_indices <= n_opportunities
    )
  )
  
  # Independently verify that every replicate
  # contains distinct opportunity indices.
  
  all_draws_unique <- all(
    
    apply(
      
      sampled_indices,
      
      2,
      
      function(x) {
        
        !anyDuplicated(x)
      }
    )
  )
  
  stopifnot(all_draws_unique)
  
  for (j in seq_len(N_ENDPOINTS)) {
    
    nm <- endpoint_spec$endpoint[[j]]
    
    simulation_matrices[[nm]][i, ] <-
      
      summarise_draws(
        
        values =
          
          opportunity_metrics[[g]][[nm]],
        
        sampled_indices =
          sampled_indices,
        
        summary_type =
          
          endpoint_spec$summary_type[[j]]
      )
  }
  
  simulation_manifest[[i]] <- tibble::tibble(
    
    gene = g,
    
    group =
      genes$group[[i]],
    
    n_theoretical_opportunities =
      n_opportunities,
    
    observed_variant_count =
      n_observed,
    
    simulated_variants_per_replicate =
      
      nrow(sampled_indices),
    
    n_replicates =
      ncol(sampled_indices),
    
    n_total_sampled_opportunities =
      length(sampled_indices),
    
    all_draws_unique =
      all_draws_unique
  )
  
  if (
    
    i %% 25L == 0L ||
    
    i == nrow(genes)
    
  ) {
    
    cat(
      
      "[SIMULATION]",
      
      i,
      
      "/",
      
      nrow(genes),
      
      "|",
      
      g,
      
      "\n"
    )
  }
}

simulation_manifest <- dplyr::bind_rows(
  
  simulation_manifest
)

stopifnot(
  
  nrow(simulation_manifest) == 301L,
  
  all(
    
    simulation_manifest$
      all_draws_unique
  ),
  
  all(
    
    simulation_manifest$
      observed_variant_count ==
      
      simulation_manifest$
      simulated_variants_per_replicate
  ),
  
  all(
    
    simulation_manifest$n_replicates ==
      N_SIM
  ),
  
  sum(
    
    simulation_manifest$
      n_total_sampled_opportunities
    
  ) == 27800000,
  
  all(
    
    vapply(
      
      simulation_matrices,
      
      function(x) {
        
        identical(
          
          dim(x),
          
          c(301L, N_SIM)
          
        ) && all(is.finite(x))
      },
      
      logical(1)
    )
  )
)

for (nm in setdiff(
  
  endpoint_spec$endpoint,
  
  "boundary_distance"
  
)) {
  
  stopifnot(
    
    all(simulation_matrices[[nm]] >= 0),
    
    all(simulation_matrices[[nm]] <= 1)
  )
}

stopifnot(
  
  all(
    
    simulation_matrices$
      boundary_distance >= 0
  )
)

cat("\nCHECK 8: SIMULATION COMPLETENESS\n")

print(
  
  simulation_manifest %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      n_observed_variants =
        
        sum(observed_variant_count),
      
      n_sampled_opportunities =
        
        sum(n_total_sampled_opportunities),
      
      all_draws_unique =
        all(all_draws_unique),
      
      minimum_replicates =
        min(n_replicates),
      
      maximum_replicates =
        max(n_replicates),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 15. Construct group-level null distributions
#
# Retain both raw and opportunity-centred contrasts.
# ------------------------------------------------------------

null_distributions <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      sim <- simulation_matrices[[nm]]
      
      centred_sim <- sweep(
        
        sim,
        
        MARGIN = 1,
        
        STATS = reference_matrix[, j],
        
        FUN = "-"
      )
      
      raw_discordant <- apply(
        
        sim[
          
          discordant_index,
          
          ,
          
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      raw_background <- apply(
        
        sim[
          
          background_index,
          
          ,
          
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      centred_discordant <- apply(
        
        centred_sim[
          
          discordant_index,
          
          ,
          
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      centred_background <- apply(
        
        centred_sim[
          
          background_index,
          
          ,
          
          drop = FALSE
        ],
        
        2,
        
        stats::median
      )
      
      tibble::tibble(
        
        replicate =
          seq_len(N_SIM),
        
        endpoint = nm,
        
        raw_discordant_median =
          raw_discordant,
        
        raw_background_median =
          raw_background,
        
        raw_contrast =
          
          raw_discordant -
          
          raw_background,
        
        centred_discordant_median =
          centred_discordant,
        
        centred_background_median =
          centred_background,
        
        centred_contrast =
          
          centred_discordant -
          
          centred_background
      )
    }
  )
)

stopifnot(
  
  nrow(null_distributions) ==
    
    N_SIM * N_ENDPOINTS,
  
  all(
    
    is.finite(
      
      null_distributions$
        centred_contrast
    )
  )
)

# ------------------------------------------------------------
# 16. Empirical Monte Carlo P-values
#
# Same equal-tail method as Module 08f.1.
#
# Inclusive tails and +1 correction.
# ------------------------------------------------------------

empirical_p <- function(
    
  observed_value,
  
  null_values
  
) {
  
  stopifnot(
    
    is.finite(observed_value),
    
    all(is.finite(null_values))
  )
  
  B <- length(null_values)
  
  p_lower <- (
    
    1 + sum(
      
      null_values <= observed_value
    )
    
  ) / (B + 1)
  
  p_upper <- (
    
    1 + sum(
      
      null_values >= observed_value
    )
    
  ) / (B + 1)
  
  c(
    
    p_lower =
      p_lower,
    
    p_upper =
      p_upper,
    
    p_two_sided = min(
      
      1,
      
      2 * min(p_lower, p_upper)
    )
  )
}

stopifnot(
  
  isTRUE(
    
    all.equal(
      
      unname(
        
        empirical_p(
          
          10,
          
          1:9
          
        )["p_two_sided"]
      ),
      
      0.2
    )
  )
)

# ------------------------------------------------------------
# 17. Construct definitive group comparisons
# ------------------------------------------------------------

comparison_results <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      null <- null_distributions %>%
        
        dplyr::filter(
          
          endpoint == nm
        )
      
      stopifnot(
        
        nrow(null) == N_SIM
      )
      
      observed_t <-
        
        observed_centred_contrast[[nm]]
      
      p <- empirical_p(
        
        observed_t,
        
        null$centred_contrast
      )
      
      q <- stats::quantile(
        
        null$centred_contrast,
        
        probs = c(
          
          0.025,
          
          0.5,
          
          0.975
        ),
        
        type = 7,
        
        names = FALSE
      )
      
      raw_q <- stats::quantile(
        
        null$raw_contrast,
        
        probs = c(
          
          0.025,
          
          0.5,
          
          0.975
        ),
        
        type = 7,
        
        names = FALSE
      )
      
      tibble::tibble(
        
        endpoint = nm,
        
        label =
          endpoint_spec$label[[j]],
        
        analysis_status =
          endpoint_spec$analysis_status[[j]],
        
        units =
          endpoint_spec$units[[j]],
        
        n_discordant =
          length(discordant_index),
        
        n_background =
          length(background_index),
        
        observed_discordant_median =
          
          stats::median(
            
            observed_matrix[
              
              discordant_index,
              
              j
            ]
          ),
        
        observed_background_median =
          
          stats::median(
            
            observed_matrix[
              
              background_index,
              
              j
            ]
          ),
        
        reference_discordant_median =
          
          stats::median(
            
            reference_matrix[
              
              discordant_index,
              
              j
            ]
          ),
        
        reference_background_median =
          
          stats::median(
            
            reference_matrix[
              
              background_index,
              
              j
            ]
          ),
        
        centred_discordant_median =
          
          stats::median(
            
            observed_centred[
              
              discordant_index,
              
              j
            ]
          ),
        
        centred_background_median =
          
          stats::median(
            
            observed_centred[
              
              background_index,
              
              j
            ]
          ),
        
        observed_raw_contrast =
          observed_raw_contrast[[nm]],
        
        raw_null_q025 =
          raw_q[[1]],
        
        raw_null_median =
          raw_q[[2]],
        
        raw_null_q975 =
          raw_q[[3]],
        
        observed_centred_contrast =
          observed_t,
        
        centred_null_q025 =
          q[[1]],
        
        centred_null_median =
          q[[2]],
        
        centred_null_q975 =
          q[[3]],
        
        deviation_from_null_median =
          
          observed_t - q[[2]],
        
        centred_null_sd =
          
          stats::sd(
            
            null$centred_contrast
          ),
        
        n_distinct_null_statistics =
          
          dplyr::n_distinct(
            
            round(
              
              null$centred_contrast,
              
              digits = 12L
            )
          ),
        
        central_null_interval_degenerate =
          
          abs(q[[3]] - q[[1]]) < 1e-12,
        
        p_lower =
          unname(p["p_lower"]),
        
        p_upper =
          unname(p["p_upper"]),
        
        empirical_p =
          unname(p["p_two_sided"]),
        
        n_simulations =
          N_SIM
      )
    }
  )
)

# Same BH family as Module 08f.1.
# The added mean-based endpoint remains explicitly
# post hoc and nominal; do not treat it as confirmatory.

comparison_results$p_BH_secondary <-
  
  NA_real_

secondary_index <- which(
  
  comparison_results$analysis_status ==
    
    "Secondary exploratory"
)

comparison_results$p_BH_secondary[
  
  secondary_index
  
] <- stats::p.adjust(
  
  comparison_results$empirical_p[
    
    secondary_index
  ],
  
  method = "BH"
)

stopifnot(
  
  nrow(comparison_results) == 5L,
  
  length(secondary_index) == 3L,
  
  all(comparison_results$empirical_p > 0),
  
  all(comparison_results$empirical_p <= 1),
  
  all(
    
    comparison_results$
      p_BH_secondary[secondary_index] >=
      
      comparison_results$
      empirical_p[secondary_index]
  )
)

cat("\nCHECK 9: RAW AND OPPORTUNITY-CENTRED CONTRASTS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      observed_discordant_median,
      
      observed_background_median,
      
      observed_raw_contrast,
      
      reference_discordant_median,
      
      reference_background_median,
      
      centred_discordant_median,
      
      centred_background_median,
      
      observed_centred_contrast
    ),
  
  n = Inf,
  
  width = Inf
)

cat("\nCHECK 10: STOP-SNV OPPORTUNITY EMPIRICAL TESTS\n")

print(
  
  comparison_results %>%
    
    dplyr::select(
      
      endpoint,
      
      analysis_status,
      
      observed_centred_contrast,
      
      centred_null_q025,
      
      centred_null_median,
      
      centred_null_q975,
      
      empirical_p,
      
      p_BH_secondary,
      
      central_null_interval_degenerate
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 18. Compare with the uniform-residue analysis
#
# Compare the four original endpoints only.
#
# The additional mean-based endpoint was not
# tested in Module 08f.1.
# ------------------------------------------------------------

reference_model_comparison <-
  
  comparison_results %>%
  
  dplyr::select(
    
    endpoint,
    
    label,
    
    analysis_status,
    
    observed_raw_contrast,
    
    opportunity_centred_contrast =
      observed_centred_contrast,
    
    opportunity_null_q025 =
      centred_null_q025,
    
    opportunity_null_median =
      centred_null_median,
    
    opportunity_null_q975 =
      centred_null_q975,
    
    opportunity_empirical_p =
      empirical_p,
    
    opportunity_p_BH_secondary =
      p_BH_secondary,
    
    opportunity_degenerate_interval =
      central_null_interval_degenerate
  ) %>%
  
  dplyr::left_join(
    
    uniform$comparison_results %>%
      
      dplyr::transmute(
        
        endpoint,
        
        uniform_raw_contrast =
          observed_raw_contrast,
        
        uniform_centred_contrast =
          observed_centred_contrast,
        
        uniform_null_q025 =
          centred_null_q025,
        
        uniform_null_median =
          centred_null_median,
        
        uniform_null_q975 =
          centred_null_q975,
        
        uniform_empirical_p =
          empirical_p,
        
        uniform_p_BH_secondary =
          p_BH_secondary,
        
        uniform_degenerate_interval =
          
          abs(
            
            centred_null_q975 -
              
              centred_null_q025
            
          ) < 1e-12
      ),
    
    by = "endpoint"
  ) %>%
  
  dplyr::mutate(
    
    difference_in_centred_contrast =
      
      opportunity_centred_contrast -
      
      uniform_centred_contrast,
    
    raw_contrast_matches =
      
      abs(
        
        observed_raw_contrast -
          
          uniform_raw_contrast
        
      ) < 1e-12
  )

original_endpoint_comparison <-
  
  reference_model_comparison %>%
  
  dplyr::filter(
    
    endpoint != "mean_downstream_coverage"
  )

stopifnot(
  
  nrow(original_endpoint_comparison) == 4L,
  
  all(
    
    original_endpoint_comparison$
      raw_contrast_matches
  )
)

cat("\nCHECK 11: COMPARISON WITH UNIFORM-RESIDUE NULL\n")

print(
  
  reference_model_comparison %>%
    
    dplyr::select(
      
      endpoint,
      
      observed_raw_contrast,
      
      uniform_centred_contrast,
      
      opportunity_centred_contrast,
      
      uniform_empirical_p,
      
      opportunity_empirical_p
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 19. Gene-level observed and reference summaries
#
# Preserve finite-sample simulation diagnostics.
# No individual gene hypothesis tests.
# ------------------------------------------------------------

gene_reference_results <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      sim <- simulation_matrices[[nm]]
      
      q <- t(
        
        apply(
          
          sim,
          
          1,
          
          stats::quantile,
          
          probs = c(
            
            0.025,
            
            0.5,
            
            0.975
          ),
          
          type = 7,
          
          names = FALSE
        )
      )
      
      tibble::tibble(
        
        gene =
          genes$gene,
        
        group =
          genes$group,
        
        endpoint = nm,
        
        protein_length_aa =
          
          genes$protein_length_aa,
        
        n_observed_variants =
          
          genes$n_domain_evaluable_variants,
        
        n_stop_snv_opportunities =
          
          analysis_inventory$
          n_stop_snv_opportunities,
        
        observed_value =
          observed_matrix[, j],
        
        uniform_residue_reference =
          
          uniform_reference_matrix[, j],
        
        stop_snv_opportunity_reference =
          reference_matrix[, j],
        
        architecture_centred_value =
          observed_centred[, j],
        
        finite_sample_null_mean =
          rowMeans(sim),
        
        finite_sample_null_q025 =
          q[, 1],
        
        finite_sample_null_median =
          q[, 2],
        
        finite_sample_null_q975 =
          q[, 3],
        
        finite_sample_null_sd =
          
          apply(
            
            sim,
            
            1,
            
            stats::sd
          ),
        
        observed_minus_finite_sample_median =
          
          observed_matrix[, j] -
          
          q[, 2]
      )
    }
  )
)

stopifnot(
  
  nrow(gene_reference_results) ==
    
    301L * N_ENDPOINTS,
  
  !anyDuplicated(
    
    gene_reference_results[
      c("gene", "endpoint")
    ]
  )
)

gene_reference_group_summary <-
  
  gene_reference_results %>%
  
  dplyr::group_by(
    
    endpoint,
    
    group
  ) %>%
  
  dplyr::summarise(
    
    n_genes =
      dplyr::n(),
    
    median_observed =
      
      stats::median(
        
        observed_value
      ),
    
    median_reference =
      
      stats::median(
        
        stop_snv_opportunity_reference
      ),
    
    median_centred =
      
      stats::median(
        
        architecture_centred_value
      ),
    
    centred_q1 =
      
      as.numeric(
        
        stats::quantile(
          
          architecture_centred_value,
          
          0.25,
          
          type = 7
        )
      ),
    
    centred_q3 =
      
      as.numeric(
        
        stats::quantile(
          
          architecture_centred_value,
          
          0.75,
          
          type = 7
        )
      ),
    
    median_finite_sample_null_median =
      
      stats::median(
        
        finite_sample_null_median
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 12: GENE-LEVEL CENTRED DISTRIBUTIONS\n")

print(
  
  gene_reference_group_summary,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 20. Monte Carlo stability diagnostic
# ------------------------------------------------------------

half_B <- N_SIM %/% 2L

monte_carlo_qc <- dplyr::bind_rows(
  
  lapply(
    
    seq_len(N_ENDPOINTS),
    
    function(j) {
      
      nm <- endpoint_spec$endpoint[[j]]
      
      null <- null_distributions %>%
        
        dplyr::filter(
          
          endpoint == nm
        ) %>%
        
        dplyr::arrange(replicate)
      
      obs <- observed_centred_contrast[[nm]]
      
      p1 <- empirical_p(
        
        obs,
        
        null$centred_contrast[
          
          seq_len(half_B)
        ]
      )
      
      p2 <- empirical_p(
        
        obs,
        
        null$centred_contrast[
          
          seq.int(
            
            half_B + 1L,
            
            N_SIM
          )
        ]
      )
      
      tibble::tibble(
        
        endpoint = nm,
        
        n_simulations_per_half =
          half_B,
        
        p_first_half =
          unname(p1["p_two_sided"]),
        
        p_second_half =
          unname(p2["p_two_sided"]),
        
        p_full =
          
          comparison_results$empirical_p[
            
            comparison_results$endpoint == nm
          ],
        
        absolute_half_difference =
          
          abs(
            
            unname(p1["p_two_sided"]) -
              
              unname(p2["p_two_sided"])
          )
      )
    }
  )
)

cat("\nCHECK 13: MONTE CARLO STABILITY\n")

print(
  
  monte_carlo_qc,
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 21. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_original_genes =
    nrow(coding_sequences),
  
  n_verified_CDS =
    sum(coding_sequences$cds_verified),
  
  n_sense_codons =
    length(sense_codons),
  
  n_distinct_codon_stop_changes =
    nrow(codon_lookup),
  
  n_total_coding_nucleotides =
    
    sum(coding_sequences$coding_length),
  
  n_eligible_codons =
    
    sum(
      
      opportunity_inventory$n_eligible_codons
    ),
  
  n_total_stop_snv_opportunities =
    nrow(opportunities),
  
  n_initiating_codon_opportunities_excluded =
    
    sum(
      
      opportunity_inventory$
        n_initiating_codon_opportunities_excluded
    ),
  
  n_proteins_with_exact_opportunity_counts =
    
    sum(
      
      opportunity_inventory$
        opportunity_count_matches
    ),
  
  n_original_observed_variants =
    nrow(observed_snvs),
  
  n_observed_variants_recovered =
    
    sum(
      
      observed_reconciliation$
        full_opportunity_match
    ),
  
  n_observed_reconciliation_problems =
    nrow(reconciliation_problems),
  
  n_domain_evaluable_genes =
    nrow(genes),
  
  n_discordant =
    length(discordant_index),
  
  n_background =
    length(background_index),
  
  n_domain_evaluable_observed =
    nrow(analysis_observed),
  
  n_domain_evaluable_opportunities =
    nrow(analysis_opportunities),
  
  n_endpoints =
    N_ENDPOINTS,
  
  n_simulations =
    N_SIM,
  
  random_seed =
    RANDOM_SEED,
  
  n_total_sampled_opportunities =
    
    sum(
      
      simulation_manifest$
        n_total_sampled_opportunities
    ),
  
  n_observed_endpoint_checks =
    
    length(observed_matrix),
  
  n_observed_endpoint_matches =
    
    sum(
      
      abs(
        
        observed_matrix -
          
          recalculated_observed_matrix
        
      ) < 1e-12
    ),
  
  n_null_contrast_records =
    nrow(null_distributions),
  
  all_sampled_opportunities_unique =
    
    all(
      
      simulation_manifest$
        all_draws_unique
    ),
  
  all_gene_variant_counts_preserved =
    
    all(
      
      simulation_manifest$
        observed_variant_count ==
        
        simulation_manifest$
        simulated_variants_per_replicate
    ),
  
  initiating_codons_excluded =
    TRUE,
  
  native_terminal_stop_excluded =
    TRUE,
  
  sampling_without_replacement =
    TRUE,
  
  protein_architecture_preserved =
    TRUE,
  
  original_four_endpoints_preserved =
    TRUE,
  
  additional_post_hoc_endpoint_tested =
    TRUE,
  
  mutation_rate_adjustment_performed =
    FALSE,
  
  hypothetical_allele_coverage_filter_applied =
    FALSE,
  
  hypothetical_allele_LOFTEE_filter_applied =
    FALSE,
  
  original_inputs_unchanged =
    
    identical(
      
      unname(
        
        tools::md5sum(input_paths)
      ),
      
      input_md5
    )
)

validation_summary$
  stop_snv_opportunity_null_complete <-
  
  validation_summary$n_original_genes ==
  360L &
  
  validation_summary$n_verified_CDS ==
  360L &
  
  validation_summary$n_distinct_codon_stop_changes ==
  23L &
  
  validation_summary$n_eligible_codons ==
  472878L &
  
  validation_summary$
  n_proteins_with_exact_opportunity_counts ==
  360L &
  
  validation_summary$
  n_original_observed_variants ==
  2912L &
  
  validation_summary$
  n_observed_variants_recovered ==
  2912L &
  
  validation_summary$
  n_observed_reconciliation_problems ==
  0L &
  
  validation_summary$
  n_domain_evaluable_genes ==
  301L &
  
  validation_summary$n_discordant ==
  31L &
  
  validation_summary$n_background ==
  270L &
  
  validation_summary$
  n_domain_evaluable_observed ==
  2780L &
  
  validation_summary$n_endpoints ==
  5L &
  
  validation_summary$n_simulations ==
  10000L &
  
  validation_summary$
  n_total_sampled_opportunities ==
  27800000 &
  
  validation_summary$
  n_observed_endpoint_matches ==
  1505L &
  
  validation_summary$
  n_null_contrast_records ==
  50000L &
  
  validation_summary$
  all_sampled_opportunities_unique &
  
  validation_summary$
  all_gene_variant_counts_preserved &
  
  validation_summary$
  original_inputs_unchanged

cat("\nCHECK 14: FINAL VALIDATION SUMMARY\n")

print(
  
  validation_summary,
  
  width = Inf
)

# ------------------------------------------------------------
# 22. Export QC records
#
# Full opportunity-level data are preserved in
# the RDS cache rather than duplicated in CSV.
# ------------------------------------------------------------

qc_outputs <- list(
  
  "08f2b_codon_opportunity_lookup.csv" =
    codon_lookup,
  
  "08f2b_codon_opportunity_counts.csv" =
    codon_opportunity_counts,
  
  "08f2b_gene_opportunity_inventory.csv" =
    opportunity_inventory,
  
  "08f2b_group_opportunity_inventory.csv" =
    opportunity_group_qc,
  
  "08f2b_observed_opportunity_reconciliation.csv" =
    observed_reconciliation,
  
  "08f2b_observed_opportunity_reconciliation_summary.csv" =
    reconciliation_qc,
  
  "08f2b_opportunity_analysis_denominators.csv" =
    analysis_denominator_qc,
  
  "08f2b_reference_model_gene_comparisons.csv" =
    reference_comparison,
  
  "08f2b_reference_model_group_summary.csv" =
    reference_group_qc,
  
  "08f2b_simulation_manifest.csv" =
    simulation_manifest,
  
  "08f2b_null_distributions.csv" =
    null_distributions,
  
  "08f2b_comparison_results.csv" =
    comparison_results,
  
  "08f2b_uniform_vs_opportunity_results.csv" =
    reference_model_comparison,
  
  "08f2b_gene_level_reference_results.csv" =
    gene_reference_results,
  
  "08f2b_gene_reference_group_summary.csv" =
    gene_reference_group_summary,
  
  "08f2b_monte_carlo_stability.csv" =
    monte_carlo_qc,
  
  "08f2b_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    
    qc_outputs[[nm]],
    
    file.path(QC_DIR, nm)
  )
}

if (
  
  !isTRUE(
    
    validation_summary$
    stop_snv_opportunity_null_complete
  )
  
) {
  
  stop(
    
    "Stop-SNV opportunity analysis requires review.\n",
    
    "Inspect the printed checks and QC records.\n",
    
    "Original analytical inputs remain unchanged."
  )
}

# ------------------------------------------------------------
# 23. Export supplementary comparison table
# ------------------------------------------------------------

readr::write_csv(
  
  comparison_results,
  
  TABLE_PATH
)

# ------------------------------------------------------------
# 24. Save authoritative opportunity analysis cache
#
# Store all theoretical opportunities across 360
# proteins, including non-evaluable genes.
#
# Full simulation matrices need not be retained:
# reproducible from the fixed input order,
# random seed and recorded sampling procedure.
# ------------------------------------------------------------

result <- list(
  
  analytical_population = paste(
    
    "All 360 representative coding sequences;",
    
    "301 domain-evaluable genes and",
    
    "2780 observed stop-gained SNVs",
    
    "in the conditional reference analysis."
  ),
  
  opportunity_definition = paste(
    
    "Each distinct single-nucleotide substitution",
    
    "that converts an eligible sense codon",
    
    "into TAA, TAG or TGA.",
    
    "Initiating codons and native terminal stops",
    
    "are excluded."
  ),
  
  null_definition = paste(
    
    "Equal-weight sampling of distinct possible",
    
    "stop-generating SNVs without replacement",
    
    "within each gene, preserving the number",
    
    "of observed variants and protein architecture."
  ),
  
  centring_definition = paste(
    
    "Subtract the protein-specific summary",
    
    "across all eligible stop-generating",
    
    "SNV opportunities from each observed",
    
    "or simulated gene-level statistic."
  ),
  
  interpretation = paste(
    
    "Codon-specific sequence-opportunity reference.",
    
    "Not a calibrated mutation-rate, coverage,",
    
    "LOFTEE or ascertainment-adjusted null."
  ),
  
  post_hoc_endpoint_definition = paste(
    
    "Mean downstream coverage included as",
    
    "an additional exploratory endpoint following",
    
    "the degenerate median-based uniform null.",
    
    "Its nominal P-value is not confirmatory."
  ),
  
  parameters = list(
    
    n_simulations =
      N_SIM,
    
    seed =
      RANDOM_SEED,
    
    sampling_with_replacement =
      FALSE,
    
    RNG_kind =
      RNGkind(),
    
    R_version =
      R.version.string,
    
    gene_order =
      genes$gene,
    
    opportunity_order =
      
      "Gene, CDS position, coding alternate"
  ),
  
  input_provenance = tibble::tibble(
    
    input_file =
      input_paths,
    
    md5 =
      input_md5
  ),
  
  endpoint_spec =
    endpoint_spec,
  
  codon_lookup =
    codon_lookup,
  
  codon_opportunity_counts =
    codon_opportunity_counts,
  
  opportunities =
    opportunities,
  
  opportunity_inventory =
    opportunity_inventory,
  
  opportunity_group_qc =
    opportunity_group_qc,
  
  observed_reconciliation =
    observed_reconciliation,
  
  reconciliation_problems =
    reconciliation_problems,
  
  reconciliation_qc =
    reconciliation_qc,
  
  analysis_inventory =
    analysis_inventory,
  
  analysis_denominator_qc =
    analysis_denominator_qc,
  
  genes =
    genes,
  
  reference_matrix =
    reference_matrix,
  
  uniform_reference_matrix =
    uniform_reference_matrix,
  
  observed_matrix =
    observed_matrix,
  
  recalculated_observed_matrix =
    recalculated_observed_matrix,
  
  observed_centred =
    observed_centred,
  
  reference_comparison =
    reference_comparison,
  
  reference_group_qc =
    reference_group_qc,
  
  simulation_manifest =
    simulation_manifest,
  
  null_distributions =
    null_distributions,
  
  comparison_results =
    comparison_results,
  
  reference_model_comparison =
    reference_model_comparison,
  
  gene_reference_results =
    gene_reference_results,
  
  gene_reference_group_summary =
    gene_reference_group_summary,
  
  monte_carlo_qc =
    monte_carlo_qc,
  
  table_path =
    TABLE_PATH,
  
  validation_summary =
    validation_summary
)

temporary_cache <- tempfile(
  
  pattern = "08f2b_stop_snv_opportunity_",
  
  tmpdir = CACHE_DIR,
  
  fileext = ".rds"
)

saveRDS(
  
  result,
  
  temporary_cache
)

stopifnot(
  
  file.rename(
    
    temporary_cache,
    
    OUTPUT_PATH
  ),
  
  file.exists(OUTPUT_PATH),
  
  file.exists(TABLE_PATH),
  
  identical(
    
    unname(
      
      tools::md5sum(input_paths)
    ),
    
    input_md5
  )
)

# ------------------------------------------------------------
# 25. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")

cat("STOP-SNV OPPORTUNITY ANALYSIS COMPLETE\n")

cat("============================================\n")

cat("\nRepresentative proteins: 360\n")

cat("Distinct sense-to-stop codon changes: 23\n")

cat("Eligible coding codons: 472878\n")

cat(
  
  "Total theoretical stop-SNV opportunities:",
  
  nrow(opportunities),
  
  "\n"
)

cat(
  
  "Domain-evaluable opportunities:",
  
  nrow(analysis_opportunities),
  
  "\n"
)

cat("Observed stop-gained SNVs recovered: 2912/2912\n")

cat("Observed reconciliation discrepancies: 0\n")

cat("Domain-evaluable genes: 301\n")

cat("Domain-evaluable observed variants: 2780\n")

cat("Simulations per gene: 10000\n")

cat("Total sampled opportunities: 27800000\n")

cat("Observed endpoint checks: 1505/1505\n")

cat("Sampling without replacement: TRUE\n")

cat("Gene-specific variant counts preserved: TRUE\n")

cat("Initiating codons excluded: TRUE\n")

cat("Additional post hoc endpoint tested: TRUE\n")

cat("Mutation rate adjustment performed: FALSE\n")

cat("Hypothetical allele coverage filtering: FALSE\n")

cat("Hypothetical allele LOFTEE filtering: FALSE\n")

cat("Original analytical inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")

cat(OUTPUT_PATH, "\n")

cat("\nSupplementary table:\n")

cat(TABLE_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
