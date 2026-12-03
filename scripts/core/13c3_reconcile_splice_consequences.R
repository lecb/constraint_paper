
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13c3: ESSENTIAL SPLICE CONSEQUENCE RECONCILIATION
#
# Construct strand-aware essential splice positions.
# Reconcile all observed primary gnomAD splice SNVs.
# Combine sequence-defined stop-gained and splice consequences.
#
# No clinical eligibility filtering or hypothesis tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(GenomicRanges)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  candidates = file.path(
    CACHE, "13_clinvar_transcript_candidates.rds"
  ),
  architecture = file.path(
    CACHE, "06_gencode_v39_transcript_annotation.rds"
  ),
  stop_mapping = file.path(
    CACHE, "13_genomic_stop_snv_opportunities.rds"
  ),
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

cv <- readRDS(INPUTS[["candidates"]])
a <- readRDS(INPUTS[["architecture"]])
s <- readRDS(INPUTS[["stop_mapping"]])
v <- readRDS(INPUTS[["variants"]])

targets <- a$architecture
gr <- a$selected_granges

stopifnot(
  isTRUE(
    cv$validation_summary$clinvar_candidate_extraction_complete
  ),
  isTRUE(
    s$validation_summary$genomic_stop_mapping_complete
  ),
  nrow(targets) == 360L,
  nrow(cv$candidates) == 269779L,
  nrow(s$clinvar_stop) == 8159L,
  nrow(v$primary_plof) == 4394L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Extract archived exon, CDS and native stop ranges
# ------------------------------------------------------------

annotation <- tibble::tibble(
  chromosome = sub(
    "^chr", "",
    as.character(GenomicRanges::seqnames(gr))
  ),
  start = BiocGenerics::start(gr),
  end = BiocGenerics::end(gr),
  strand = as.character(
    GenomicRanges::strand(gr)
  ),
  type = as.character(gr$type),
  archived_transcript_id =
    as.character(gr$transcript_id)
)

exons <- annotation %>%
  dplyr::filter(type == "exon")

translated <- annotation %>%
  dplyr::filter(
    type %in% c("CDS", "stop_codon")
  )

stopifnot(
  nrow(exons) == 7442L,
  sum(translated$type == "CDS") == 7180L,
  sum(translated$type == "stop_codon") == 361L,
  !anyDuplicated(exons)
)

exon_split <- split(
  exons,
  exons$archived_transcript_id
)

translation_split <- split(
  translated,
  translated$archived_transcript_id
)

cat("\nCHECK 2: ARCHIVED EXON INVENTORY\n")

cat("Exons:", nrow(exons), "\n")
cat("CDS segments:", sum(translated$type == "CDS"), "\n")
cat("Native stop segments:",
    sum(translated$type == "stop_codon"), "\n")

# ------------------------------------------------------------
# 2. Construct exon junction architecture
#
# Junctions are ordered in the transcriptional direction.
# A translated-region junction has translated bases
# on both sides of the junction in spliced coordinates.
# ------------------------------------------------------------

make_junctions <- function(i) {
  
  target <- targets[i, ]
  
  tx <- target$archived_transcript_id
  
  e <- exon_split[[tx]]
  t <- translation_split[[tx]]
  
  stopifnot(
    !is.null(e),
    !is.null(t),
    nrow(e) == target$n_exons,
    all(e$strand == target$strand),
    all(t$strand == target$strand),
    length(unique(e$chromosome)) == 1L,
    all(t$chromosome == e$chromosome[1])
  )
  
  if (target$strand == "+") {
    
    e <- e[order(e$start), , drop = FALSE]
    
    transcript_positions <- unlist(
      Map(seq.int, e$start, e$end),
      use.names = FALSE
    )
    
  } else if (target$strand == "-") {
    
    e <- e[
      order(e$end, decreasing = TRUE),
      ,
      drop = FALSE
    ]
    
    transcript_positions <- unlist(
      Map(seq.int, e$end, e$start),
      use.names = FALSE
    )
    
  } else {
    stop("Invalid transcript strand")
  }
  
  stopifnot(!anyDuplicated(transcript_positions))
  
  translated_positions <- unique(
    unlist(
      Map(seq.int, t$start, t$end),
      use.names = FALSE
    )
  )
  
  translated_tx_positions <- sort(
    match(
      translated_positions,
      transcript_positions
    )
  )
  
  stopifnot(
    !anyNA(translated_tx_positions),
    length(translated_tx_positions) ==
      target$cds_length + target$stop_codon_bases,
    all(diff(translated_tx_positions) == 1L)
  )
  
  translation_start <- min(translated_tx_positions)
  translation_end <- max(translated_tx_positions)
  
  if (nrow(e) < 2L) {
    return(tibble::tibble())
  }
  
  exon_widths <- e$end - e$start + 1L
  
  junction_tx_positions <- cumsum(
    exon_widths
  )[-nrow(e)]
  
  j <- seq_len(nrow(e) - 1L)
  
  if (target$strand == "+") {
    
    upstream_boundary <- e$end[j]
    downstream_boundary <- e$start[j + 1L]
    
    donor_1 <- upstream_boundary + 1L
    donor_2 <- upstream_boundary + 2L
    
    acceptor_1 <- downstream_boundary - 1L
    acceptor_2 <- downstream_boundary - 2L
    
    intron_length <-
      downstream_boundary -
      upstream_boundary - 1L
    
  } else {
    
    upstream_boundary <- e$start[j]
    downstream_boundary <- e$end[j + 1L]
    
    donor_1 <- upstream_boundary - 1L
    donor_2 <- upstream_boundary - 2L
    
    acceptor_1 <- downstream_boundary + 1L
    acceptor_2 <- downstream_boundary + 2L
    
    intron_length <-
      upstream_boundary -
      downstream_boundary - 1L
  }
  
  stopifnot(all(intron_length >= 2L))
  
  tibble::tibble(
    gene = target$gene,
    transcript = target$transcript,
    archived_transcript_id = tx,
    group = target$group,
    chrom = e$chromosome[1],
    strand = target$strand,
    
    junction_number = j,
    junction_tx_position = junction_tx_positions,
    
    translation_start_tx = translation_start,
    translation_end_tx = translation_end,
    
    upstream_boundary = upstream_boundary,
    downstream_boundary = downstream_boundary,
    
    intron_length = intron_length,
    
    donor_1 = donor_1,
    donor_2 = donor_2,
    acceptor_1 = acceptor_1,
    acceptor_2 = acceptor_2,
    
    translated_region_junction =
      junction_tx_positions >= translation_start &
      junction_tx_positions < translation_end
  )
}

junctions <- dplyr::bind_rows(
  lapply(
    seq_len(nrow(targets)),
    make_junctions
  )
)

stopifnot(
  nrow(junctions) == 7082L,
  !anyDuplicated(
    junctions[c("gene", "junction_number")]
  )
)

junction_qc <- junctions %>%
  dplyr::group_by(group, strand) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene),
    n_junctions = dplyr::n(),
    n_translated_junctions =
      sum(translated_region_junction),
    n_other_junctions =
      sum(!translated_region_junction),
    .groups = "drop"
  )

cat("\nCHECK 3: JUNCTION ARCHITECTURE\n")

print(junction_qc, width = Inf)

cat("\nShortest introns:\n")

print(
  junctions %>%
    dplyr::arrange(intron_length) %>%
    dplyr::select(
      gene, transcript, strand,
      junction_number, intron_length
    ) %>%
    utils::head(10),
  width = Inf
)

# ------------------------------------------------------------
# 3. Expand to essential splice positions
# ------------------------------------------------------------

position_spec <- tibble::tribble(
  ~field, ~consequence, ~splice_offset,
  
  "donor_1", "splice_donor_variant", 1L,
  "donor_2", "splice_donor_variant", 2L,
  "acceptor_1", "splice_acceptor_variant", -1L,
  "acceptor_2", "splice_acceptor_variant", -2L
)

splice_positions <- dplyr::bind_rows(
  lapply(seq_len(nrow(position_spec)), function(i) {
    
    junctions %>%
      dplyr::transmute(
        gene,
        transcript,
        archived_transcript_id,
        group,
        chrom,
        strand,
        junction_number,
        intron_length,
        translated_region_junction,
        
        pos = .data[[position_spec$field[i]]],
        
        reconstructed_consequence =
          position_spec$consequence[i],
        
        splice_offset =
          position_spec$splice_offset[i]
      )
  })
)

stopifnot(
  nrow(splice_positions) == 4L * 7082L,
  all(splice_positions$pos > 0L)
)

# Retain all positional definitions for QC.
# Use translated-region junctions in the primary definition.

coding_splice_positions <- splice_positions %>%
  dplyr::filter(translated_region_junction)

position_collisions <- splice_positions %>%
  dplyr::count(
    gene, transcript, chrom, pos,
    name = "n_position_assignments"
  ) %>%
  dplyr::filter(n_position_assignments > 1L)

position_qc <- splice_positions %>%
  dplyr::group_by(
    group,
    reconstructed_consequence
  ) %>%
  dplyr::summarise(
    n_all_positions = dplyr::n(),
    
    n_translated_positions =
      sum(translated_region_junction),
    
    n_other_positions =
      sum(!translated_region_junction),
    
    .groups = "drop"
  )

cat("\nCHECK 4: ESSENTIAL SPLICE POSITION INVENTORY\n")

print(position_qc, width = Inf)

cat(
  "Multiple splice position assignments:",
  nrow(position_collisions), "\n"
)

# ------------------------------------------------------------
# 4. Reconcile all observed primary splice SNVs
#
# Exact allele identity is inherited from the frozen
# gnomAD dataset. This stage independently validates
# transcript-specific splice coordinates and consequence.
# ------------------------------------------------------------

observed_splice <- v$primary_plof %>%
  dplyr::filter(
    has_splice_acceptor | has_splice_donor
  ) %>%
  dplyr::transmute(
    gene = requested_gene,
    transcript = requested_transcript,
    group,
    variant_id,
    
    chrom = sub("^chr", "", chrom),
    
    pos, ref, alt,
    Consequence, HGVSc, EXON, INTRON,
    
    observed_consequence = dplyr::case_when(
      has_splice_acceptor & !has_splice_donor ~
        "splice_acceptor_variant",
      
      has_splice_donor & !has_splice_acceptor ~
        "splice_donor_variant",
      
      TRUE ~ NA_character_
    )
  )

stopifnot(
  nrow(observed_splice) == 1482L,
  !anyNA(observed_splice$observed_consequence),
  sum(
    observed_splice$observed_consequence ==
      "splice_acceptor_variant"
  ) == 802L,
  sum(
    observed_splice$observed_consequence ==
      "splice_donor_variant"
  ) == 680L
)

all_position_keys <- splice_positions %>%
  dplyr::distinct(
    gene, transcript, chrom, pos,
    reconstructed_consequence
  ) %>%
  dplyr::mutate(
    essential_position_found = TRUE
  )

coding_position_keys <- coding_splice_positions %>%
  dplyr::distinct(
    gene, transcript, chrom, pos,
    reconstructed_consequence
  ) %>%
  dplyr::mutate(
    translated_junction_found = TRUE
  )

join_keys <- c(
  "gene", "transcript", "chrom", "pos",
  "observed_consequence" =
    "reconstructed_consequence"
)

observed_reconciliation <- observed_splice %>%
  dplyr::left_join(
    all_position_keys,
    by = join_keys
  ) %>%
  dplyr::left_join(
    coding_position_keys,
    by = join_keys
  ) %>%
  dplyr::mutate(
    essential_position_found =
      dplyr::coalesce(
        essential_position_found, FALSE
      ),
    
    translated_junction_found =
      dplyr::coalesce(
        translated_junction_found, FALSE
      )
  )

stopifnot(
  nrow(observed_reconciliation) == 1482L
)

reconciliation_qc <- observed_reconciliation %>%
  dplyr::group_by(
    group, observed_consequence
  ) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    
    n_essential_positions_exact =
      sum(essential_position_found),
    
    n_translated_junctions_exact =
      sum(translated_junction_found),
    
    .groups = "drop"
  )

problems <- observed_reconciliation %>%
  dplyr::filter(
    !essential_position_found |
      !translated_junction_found
  )

cat("\nCHECK 5: OBSERVED SPLICE RECONCILIATION\n")

print(reconciliation_qc, width = Inf)

cat(
  "Unresolved observed splice SNVs:",
  nrow(problems), "\n"
)

readr::write_csv(
  problems,
  file.path(
    QC,
    "13c3_observed_splice_problems.csv"
  )
)

if (nrow(problems) > 0L) {
  print(problems, n = Inf, width = Inf)
}

# Stop before constructing the ClinVar denominator
# if the coding-junction definition is incomplete.

stopifnot(
  nrow(problems) == 0L,
  all(observed_reconciliation$essential_position_found),
  all(observed_reconciliation$translated_junction_found)
)

# ------------------------------------------------------------
# 5. Intersect essential splice positions with ClinVar
#
# The ClinVar records are already verified biallelic SNVs.
# Do not require ClinVar MC agreement for inclusion.
# ------------------------------------------------------------

splice_index <- coding_splice_positions %>%
  dplyr::select(
    gene, transcript, chrom, pos,
    reconstructed_consequence,
    junction_number, splice_offset,
    intron_length
  )

clinvar_splice_assignments <- cv$candidates %>%
  dplyr::inner_join(
    splice_index,
    by = c(
      "requested_gene" = "gene",
      "requested_transcript" = "transcript",
      "chrom",
      "pos"
    ),
    relationship = "many-to-many"
  )

clinvar_splice <- clinvar_splice_assignments %>%
  dplyr::group_by(variant_id) %>%
  dplyr::mutate(
    n_splice_assignments = dplyr::n()
  ) %>%
  dplyr::ungroup()

stopifnot(
  nrow(clinvar_splice) > 0L
)

# Stable Sequence Ontology identifiers.
# Avoid label-dependent MC parsing.

clinvar_splice <- clinvar_splice %>%
  dplyr::mutate(
    ClinVar_MC_donor =
      !is.na(MC) &
      grepl(
        "SO:0001575|", MC,
        fixed = TRUE
      ),
    
    ClinVar_MC_acceptor =
      !is.na(MC) &
      grepl(
        "SO:0001574|", MC,
        fixed = TRUE
      ),
    
    ClinVar_MC_consequence_agrees =
      dplyr::case_when(
        reconstructed_consequence ==
          "splice_donor_variant" ~
          ClinVar_MC_donor,
        
        reconstructed_consequence ==
          "splice_acceptor_variant" ~
          ClinVar_MC_acceptor,
        
        TRUE ~ FALSE
      ),
    
    in_primary_gnomAD_splice =
      variant_id %in% observed_splice$variant_id
  )

clinvar_splice_qc <- clinvar_splice %>%
  dplyr::group_by(
    group, reconstructed_consequence
  ) %>%
  dplyr::summarise(
    n_genes =
      dplyr::n_distinct(requested_gene),
    
    n_reconstructed_assignments =
      dplyr::n(),
    
    n_unique_alleles =
      dplyr::n_distinct(variant_id),
    
    n_MC_agreement =
      sum(ClinVar_MC_consequence_agrees),
    
    n_MC_disagreement =
      sum(!ClinVar_MC_consequence_agrees),
    
    n_primary_gnomAD_overlap =
      dplyr::n_distinct(
        variant_id[in_primary_gnomAD_splice]
      ),
    
    .groups = "drop"
  )

cat("\nCHECK 6: RECONSTRUCTED CLINVAR SPLICE SNVS\n")

print(clinvar_splice_qc, width = Inf)

# ------------------------------------------------------------
# 6. Audit ClinVar MC versus reconstructed splice annotation
# ------------------------------------------------------------

mc_audit <- cv$candidates %>%
  dplyr::transmute(
    requested_gene,
    requested_transcript,
    group,
    variant_id,
    ALLELEID,
    variation_id,
    CLNSIG,
    CLNREVSTAT,
    MC,
    
    MC_donor =
      !is.na(MC) &
      grepl(
        "SO:0001575|", MC,
        fixed = TRUE
      ),
    
    MC_acceptor =
      !is.na(MC) &
      grepl(
        "SO:0001574|", MC,
        fixed = TRUE
      ),
    
    reconstructed_donor =
      variant_id %in%
      clinvar_splice$variant_id[
        clinvar_splice$reconstructed_consequence ==
          "splice_donor_variant"
      ],
    
    reconstructed_acceptor =
      variant_id %in%
      clinvar_splice$variant_id[
        clinvar_splice$reconstructed_consequence ==
          "splice_acceptor_variant"
      ]
  )

stopifnot(
  any(mc_audit$MC_donor),
  any(mc_audit$MC_acceptor),
  
  sum(
    mc_audit$MC_donor &
      mc_audit$reconstructed_donor
  ) ==
    dplyr::n_distinct(
      clinvar_splice$variant_id[
        clinvar_splice$ClinVar_MC_consequence_agrees &
          clinvar_splice$reconstructed_consequence ==
          "splice_donor_variant"
      ]
    ),
  
  sum(
    mc_audit$MC_acceptor &
      mc_audit$reconstructed_acceptor
  ) ==
    dplyr::n_distinct(
      clinvar_splice$variant_id[
        clinvar_splice$ClinVar_MC_consequence_agrees &
          clinvar_splice$reconstructed_consequence ==
          "splice_acceptor_variant"
      ]
    )
)

mc_agreement <- dplyr::bind_rows(
  mc_audit %>%
    dplyr::transmute(
      group,
      consequence = "splice_donor_variant",
      MC_positive = MC_donor,
      reconstructed_positive =
        reconstructed_donor
    ),
  
  mc_audit %>%
    dplyr::transmute(
      group,
      consequence = "splice_acceptor_variant",
      MC_positive = MC_acceptor,
      reconstructed_positive =
        reconstructed_acceptor
    )
) %>%
  dplyr::count(
    group, consequence,
    MC_positive,
    reconstructed_positive,
    name = "n_variants"
  )

mc_discrepancies <- mc_audit %>%
  dplyr::filter(
    MC_donor != reconstructed_donor |
      MC_acceptor != reconstructed_acceptor
  )

cat("\nCHECK 7: CLINVAR SPLICE MC AGREEMENT\n")

print(mc_agreement, n = Inf, width = Inf)

cat("\nExample consequence disagreements:\n")

print(
  utils::head(mc_discrepancies, 10),
  width = Inf
)

# ------------------------------------------------------------
# 7. Reconcile observed splice allele overlap
# ------------------------------------------------------------

expected_splice_overlap <- cv$preliminary_overlap %>%
  dplyr::filter(
    ClinVar_any_allele_record,
    variant_id %in% observed_splice$variant_id
  )

reconstructed_splice_overlap <- clinvar_splice %>%
  dplyr::filter(in_primary_gnomAD_splice)

splice_overlap_exact <- setequal(
  expected_splice_overlap$variant_id,
  reconstructed_splice_overlap$variant_id
)

stopifnot(
  splice_overlap_exact,
  nrow(expected_splice_overlap) == 198L
)

cat("\nCHECK 8: EXACT SPLICE OVERLAP RECONCILIATION\n")

print(
  expected_splice_overlap %>%
    dplyr::count(group),
  width = Inf
)

cat(
  "Exact splice allele agreement:",
  splice_overlap_exact, "\n"
)

# ------------------------------------------------------------
# 8. Combine independently reconstructed consequences
#
# Retain one genomic allele per row.
# Multiple qualifying consequence classes, if present,
# are recorded rather than double-counted.
# ------------------------------------------------------------

stop_ids <- s$clinvar_stop$variant_id

donor_ids <- unique(
  clinvar_splice$variant_id[
    clinvar_splice$reconstructed_consequence ==
      "splice_donor_variant"
  ]
)

acceptor_ids <- unique(
  clinvar_splice$variant_id[
    clinvar_splice$reconstructed_consequence ==
      "splice_acceptor_variant"
  ]
)

clinvar_plof <- cv$candidates %>%
  dplyr::filter(
    variant_id %in%
      union(
        stop_ids,
        union(donor_ids, acceptor_ids)
      )
  ) %>%
  dplyr::mutate(
    reconstructed_stop =
      variant_id %in% stop_ids,
    
    reconstructed_donor =
      variant_id %in% donor_ids,
    
    reconstructed_acceptor =
      variant_id %in% acceptor_ids,
    
    n_reconstructed_consequences =
      as.integer(reconstructed_stop) +
      as.integer(reconstructed_donor) +
      as.integer(reconstructed_acceptor),
    
    consequence_class = dplyr::case_when(
      n_reconstructed_consequences > 1L ~
        "Multiple",
      
      reconstructed_stop ~ "Stop-gained",
      reconstructed_donor ~ "Splice donor",
      reconstructed_acceptor ~ "Splice acceptor",
      
      TRUE ~ NA_character_
    ),
    
    in_primary_gnomAD =
      variant_id %in% v$primary_plof$variant_id
  )

stopifnot(
  !anyDuplicated(clinvar_plof$variant_id),
  !anyNA(clinvar_plof$consequence_class),
  all(clinvar_plof$n_reconstructed_consequences >= 1L)
)

combined_overlap_exact <- setequal(
  clinvar_plof$variant_id[
    clinvar_plof$in_primary_gnomAD
  ],
  
  cv$preliminary_overlap$variant_id[
    cv$preliminary_overlap$ClinVar_any_allele_record
  ]
)

stopifnot(
  combined_overlap_exact,
  sum(clinvar_plof$in_primary_gnomAD) == 594L
)

combined_qc <- clinvar_plof %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes =
      dplyr::n_distinct(requested_gene),
    
    n_reconstructed_pLoF_SNVs =
      dplyr::n(),
    
    n_stop = sum(reconstructed_stop),
    n_donor = sum(reconstructed_donor),
    n_acceptor = sum(reconstructed_acceptor),
    
    n_multiple_consequences =
      sum(n_reconstructed_consequences > 1L),
    
    n_primary_gnomAD_overlap =
      sum(in_primary_gnomAD),
    
    .groups = "drop"
  )

cat("\nCHECK 9: COMBINED CLINVAR CONSEQUENCE INVENTORY\n")

print(combined_qc, width = Inf)

cat("\nMutually exclusive consequence classes:\n")

print(
  clinvar_plof %>%
    dplyr::count(group, consequence_class),
  n = Inf, width = Inf
)

cat(
  "Combined primary overlap exact:",
  combined_overlap_exact, "\n"
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_frozen_genes = nrow(targets),
  n_archived_exons = nrow(exons),
  n_archived_junctions = nrow(junctions),
  
  n_translated_junctions =
    sum(junctions$translated_region_junction),
  
  n_all_splice_position_assignments =
    nrow(splice_positions),
  
  n_translated_splice_position_assignments =
    nrow(coding_splice_positions),
  
  n_observed_splice_SNVs =
    nrow(observed_reconciliation),
  
  n_observed_essential_positions_exact =
    sum(observed_reconciliation$essential_position_found),
  
  n_observed_translated_junctions_exact =
    sum(observed_reconciliation$translated_junction_found),
  
  n_reconstructed_ClinVar_stop =
    length(unique(stop_ids)),
  
  n_reconstructed_ClinVar_splice =
    dplyr::n_distinct(clinvar_splice$variant_id),
  
  n_combined_ClinVar_pLoF =
    nrow(clinvar_plof),
  
  n_ClinVar_multiple_consequences =
    sum(clinvar_plof$n_reconstructed_consequences > 1L),
  
  n_primary_splice_overlap =
    nrow(expected_splice_overlap),
  
  n_primary_combined_overlap =
    sum(clinvar_plof$in_primary_gnomAD),
  
  splice_overlap_exact = splice_overlap_exact,
  
  combined_overlap_exact = combined_overlap_exact,
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  clinical_filtering_performed = FALSE,
  hypothesis_tests_performed = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinvar_consequence_reconciliation_complete <-
  validation_summary$n_frozen_genes == 360L &
  validation_summary$n_archived_exons == 7442L &
  validation_summary$n_archived_junctions == 7082L &
  validation_summary$n_observed_splice_SNVs == 1482L &
  validation_summary$n_observed_essential_positions_exact == 1482L &
  validation_summary$n_observed_translated_junctions_exact == 1482L &
  validation_summary$n_reconstructed_ClinVar_stop == 8159L &
  validation_summary$n_primary_splice_overlap == 198L &
  validation_summary$n_primary_combined_overlap == 594L &
  validation_summary$splice_overlap_exact &
  validation_summary$combined_overlap_exact &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 10: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

stopifnot(
  isTRUE(
    validation_summary$clinvar_consequence_reconciliation_complete
  )
)

# ------------------------------------------------------------
# 10. Export QC
# ------------------------------------------------------------

qc_outputs <- list(
  "13c3_junction_inventory.csv" = junction_qc,
  "13c3_splice_position_inventory.csv" = position_qc,
  "13c3_splice_position_collisions.csv" =
    position_collisions,
  "13c3_observed_splice_reconciliation.csv" =
    reconciliation_qc,
  "13c3_clinvar_splice_inventory.csv" =
    clinvar_splice_qc,
  "13c3_MC_agreement.csv" = mc_agreement,
  "13c3_MC_discrepancies.csv" = mc_discrepancies,
  "13c3_combined_consequence_inventory.csv" =
    combined_qc,
  "13c3_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 11. Save authoritative consequence cache
# ------------------------------------------------------------

OUT <- file.path(
  CACHE,
  "13_clinvar_reconciled_consequences.rds"
)

result <- list(
  release_date = cv$release_date,
  assembly = cv$assembly,
  
  interpretation = paste(
    "Sequence-defined stop-gained SNVs and",
    "essential splice-position SNVs at translated",
    "representative-transcript junctions.",
    "Not independent LOFTEE HC classifications."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  junctions = junctions,
  junction_qc = junction_qc,
  
  splice_positions = splice_positions,
  coding_splice_positions =
    coding_splice_positions,
  
  position_qc = position_qc,
  position_collisions = position_collisions,
  
  observed_reconciliation =
    observed_reconciliation,
  
  reconciliation_qc = reconciliation_qc,
  
  clinvar_splice = clinvar_splice,
  clinvar_splice_qc = clinvar_splice_qc,
  
  mc_agreement = mc_agreement,
  mc_discrepancies = mc_discrepancies,
  
  clinvar_plof = clinvar_plof,
  combined_qc = combined_qc,
  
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
cat("CLINVAR CONSEQUENCE RECONCILIATION COMPLETE\n")
cat("============================================\n")

cat("Frozen genes: 360\n")
cat("Archived exons: 7442\n")
cat("Archived junctions: 7082\n")
cat("Observed stop-SNVs reconciled: 2912/2912\n")
cat("Observed splice-SNVs reconciled: 1482/1482\n")
cat("Combined primary pLoF reconciliation: 4394/4394\n")

cat(
  "Reconstructed ClinVar pLoF SNVs:",
  nrow(clinvar_plof), "\n"
)

cat("Primary stop overlap: 396\n")
cat("Primary splice overlap: 198\n")
cat("Combined primary overlap: 594\n")
cat("Combined overlap exact: TRUE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Clinical filtering performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
