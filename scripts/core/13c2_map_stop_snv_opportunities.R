
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13c2: GENOMIC STOP-SNV OPPORTUNITY MAPPING
#
# Map frozen coding-sequence stop-SNV opportunities
# to exact GRCh38 genomic alleles.
#
# Validate against all observed primary stop-gained SNVs.
# Annotate ClinVar candidates using the reconstructed map.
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
  opportunities = file.path(
    CACHE, "08_stop_snv_opportunity_null.rds"
  ),
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

cv <- readRDS(INPUTS[["candidates"]])
a <- readRDS(INPUTS[["architecture"]])
o <- readRDS(INPUTS[["opportunities"]])
v <- readRDS(INPUTS[["variants"]])

targets <- a$architecture
opportunities <- o$opportunities
gr <- a$selected_granges

stopifnot(
  isTRUE(
    cv$validation_summary$clinvar_candidate_extraction_complete
  ),
  nrow(targets) == 360L,
  nrow(opportunities) == 180577L,
  nrow(cv$candidates) == 269779L,
  nrow(v$primary_plof) == 4394L,
  !anyDuplicated(targets$gene),
  !anyDuplicated(opportunities$opportunity_id)
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Extract archived CDS segments
# ------------------------------------------------------------

cds <- tibble::tibble(
  chromosome = as.character(
    GenomicRanges::seqnames(gr)
  ),
  start = BiocGenerics::start(gr),
  end = BiocGenerics::end(gr),
  strand = as.character(
    GenomicRanges::strand(gr)
  ),
  type = as.character(gr$type),
  archived_transcript_id =
    as.character(gr$transcript_id)
) %>%
  dplyr::filter(type == "CDS") %>%
  dplyr::select(-type) %>%
  dplyr::mutate(
    segment_width = end - start + 1L
  )

stopifnot(
  nrow(cds) == 7180L,
  all(cds$segment_width > 0L),
  setequal(
    cds$archived_transcript_id,
    targets$archived_transcript_id
  ),
  !anyDuplicated(cds)
)

cat("\nCHECK 2: ARCHIVED CDS SEGMENT INVENTORY\n")

cat("CDS segments:", nrow(cds), "\n")

print(
  cds %>%
    dplyr::group_by(strand) %>%
    dplyr::summarise(
      n_segments = dplyr::n(),
      n_transcripts =
        dplyr::n_distinct(archived_transcript_id),
      total_CDS_bases = sum(segment_width),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Construct coding-position to genomic-position maps
#
# Concatenate all CDS bases in transcriptional order.
# Do not trim CDS segments according to phase.
# ------------------------------------------------------------

cds_split <- split(
  cds,
  cds$archived_transcript_id
)

make_coordinate_map <- function(i) {
  
  target <- targets[i, ]
  
  z <- cds_split[[
    target$archived_transcript_id
  ]]
  
  stopifnot(
    !is.null(z),
    nrow(z) == target$n_CDS_segments,
    length(unique(z$strand)) == 1L,
    length(unique(z$chromosome)) == 1L,
    unique(z$strand) == target$strand,
    unique(z$chromosome) == target$chromosome
  )
  
  genomic_order <- z[
    order(z$start, z$end),
    ,
    drop = FALSE
  ]
  
  if (nrow(genomic_order) > 1L) {
    
    stopifnot(
      all(
        genomic_order$start[-1L] >
          genomic_order$end[
            -nrow(genomic_order)
          ]
      )
    )
  }
  
  if (target$strand == "+") {
    
    z <- z[
      order(z$start),
      ,
      drop = FALSE
    ]
    
    positions <- unlist(
      Map(seq.int, z$start, z$end),
      use.names = FALSE
    )
    
  } else if (target$strand == "-") {
    
    z <- z[
      order(z$end, decreasing = TRUE),
      ,
      drop = FALSE
    ]
    
    positions <- unlist(
      Map(seq.int, z$end, z$start),
      use.names = FALSE
    )
    
  } else {
    
    stop(
      "Invalid strand for ",
      target$gene
    )
  }
  
  stopifnot(
    length(positions) ==
      target$CDS_bases,
    length(positions) ==
      target$cds_length,
    !anyDuplicated(positions),
    all(positions >= target$transcript_start),
    all(positions <= target$transcript_end)
  )
  
  list(
    gene = target$gene,
    transcript = target$transcript,
    
    archived_transcript_id =
      target$archived_transcript_id,
    
    chromosome = sub(
      "^chr", "", target$chromosome
    ),
    
    strand = target$strand,
    
    genomic_positions = positions,
    
    n_CDS_segments = nrow(z),
    CDS_length = length(positions)
  )
}

coordinate_maps <- lapply(
  seq_len(nrow(targets)),
  make_coordinate_map
)

names(coordinate_maps) <- targets$gene

map_qc <- dplyr::bind_rows(
  lapply(coordinate_maps, function(z) {
    
    tibble::tibble(
      gene = z$gene,
      transcript = z$transcript,
      archived_transcript_id =
        z$archived_transcript_id,
      chromosome = z$chromosome,
      strand = z$strand,
      n_CDS_segments = z$n_CDS_segments,
      mapped_CDS_bases = z$CDS_length,
      
      unique_genomic_positions =
        !anyDuplicated(z$genomic_positions)
    )
  })
)

map_qc <- map_qc %>%
  dplyr::left_join(
    targets %>%
      dplyr::select(
        gene, cds_length, group
      ),
    by = "gene"
  ) %>%
  dplyr::mutate(
    CDS_length_exact =
      mapped_CDS_bases == cds_length
  )

stopifnot(
  nrow(map_qc) == 360L,
  all(map_qc$CDS_length_exact),
  all(map_qc$unique_genomic_positions)
)

cat("\nCHECK 3: CODING COORDINATE MAP VALIDATION\n")

print(
  map_qc %>%
    dplyr::group_by(group, strand) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_CDS_bases = sum(mapped_CDS_bases),
      n_exact_length =
        sum(CDS_length_exact),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 3. Map frozen stop-SNV opportunities
# ------------------------------------------------------------

opportunity_split <- split(
  opportunities,
  opportunities$gene
)

map_opportunities <- function(gene_name) {
  
  z <- opportunity_split[[gene_name]]
  
  mapping <- coordinate_maps[[gene_name]]
  
  stopifnot(
    !is.null(mapping),
    all(z$transcript == mapping$transcript),
    
    all(
      z$archived_transcript_id ==
        mapping$archived_transcript_id
    ),
    
    all(z$cds_position >= 1L),
    
    all(
      z$cds_position <= mapping$CDS_length
    ),
    
    all(grepl("^[ACGT]$", z$coding_ref)),
    all(grepl("^[ACGT]$", z$coding_alt)),
    all(z$coding_ref != z$coding_alt),
    
    all(z$alternative_aa == "*")
  )
  
  z$chrom <- mapping$chromosome
  z$strand <- mapping$strand
  
  z$pos <- mapping$genomic_positions[
    z$cds_position
  ]
  
  if (mapping$strand == "+") {
    
    z$ref <- z$coding_ref
    z$alt <- z$coding_alt
    
  } else {
    
    z$ref <- chartr(
      "ACGT", "TGCA", z$coding_ref
    )
    
    z$alt <- chartr(
      "ACGT", "TGCA", z$coding_alt
    )
  }
  
  z$variant_id <- paste(
    z$chrom,
    z$pos,
    z$ref,
    z$alt,
    sep = ":"
  )
  
  z
}

genomic_opportunities <- dplyr::bind_rows(
  lapply(
    names(opportunity_split),
    map_opportunities
  )
)

stopifnot(
  nrow(genomic_opportunities) == 180577L,
  
  setequal(
    genomic_opportunities$opportunity_id,
    opportunities$opportunity_id
  ),
  
  !anyNA(genomic_opportunities$pos),
  !anyNA(genomic_opportunities$variant_id),
  
  !anyDuplicated(
    genomic_opportunities[
      c("gene", "transcript", "variant_id")
    ]
  )
)

cat("\nCHECK 4: GENOMIC OPPORTUNITY INVENTORY\n")

opportunity_qc <- genomic_opportunities %>%
  dplyr::group_by(group, strand) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene),
    
    n_opportunities = dplyr::n(),
    
    n_unique_genomic_alleles =
      dplyr::n_distinct(variant_id),
    
    .groups = "drop"
  )

print(opportunity_qc, width = Inf)

cat("\nExample reconstructed genomic alleles:\n")

print(
  genomic_opportunities %>%
    dplyr::select(
      gene, transcript, strand,
      cds_position, aa_position,
      coding_ref, coding_alt,
      chrom, pos, ref, alt,
      variant_id
    ) %>%
    dplyr::group_by(strand) %>%
    dplyr::slice_head(n = 5L) %>%
    dplyr::ungroup(),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 4. Validate against observed primary stop-gained SNVs
# ------------------------------------------------------------

observed_stop <- v$primary_plof %>%
  dplyr::filter(has_stop_gained) %>%
  dplyr::transmute(
    gene = requested_gene,
    transcript = requested_transcript,
    group, variant_id,
    
    observed_chrom = sub(
      "^chr", "", chrom
    ),
    
    observed_pos = pos,
    observed_ref = ref,
    observed_alt = alt,
    
    observed_CDS_position = CDS_position,
    observed_Protein_position =
      Protein_position,
    
    HGVSc, HGVSp, Consequence
  )

stopifnot(
  nrow(observed_stop) == 2912L,
  !anyDuplicated(observed_stop$variant_id)
)

opportunity_index <- genomic_opportunities %>%
  dplyr::select(
    gene, transcript, variant_id,
    opportunity_id,
    chrom, pos, ref, alt,
    cds_position, aa_position,
    reference_codon,
    alternative_codon,
    reference_aa,
    alternative_aa
  )

observed_reconciliation <- observed_stop %>%
  dplyr::left_join(
    opportunity_index,
    
    by = c(
      "gene",
      "transcript",
      "variant_id"
    )
  ) %>%
  dplyr::mutate(
    opportunity_found =
      !is.na(opportunity_id),
    
    genomic_allele_exact =
      opportunity_found &
      observed_chrom == chrom &
      observed_pos == pos &
      observed_ref == ref &
      observed_alt == alt,
    
    observed_CDS_numeric = suppressWarnings(
      as.integer(observed_CDS_position)
    ),
    
    observed_protein_numeric = suppressWarnings(
      as.integer(observed_Protein_position)
    ),
    
    CDS_position_exact =
      opportunity_found &
      !is.na(observed_CDS_numeric) &
      observed_CDS_numeric == cds_position,
    
    protein_position_exact =
      opportunity_found &
      !is.na(observed_protein_numeric) &
      observed_protein_numeric == aa_position
  )

stopifnot(
  nrow(observed_reconciliation) == 2912L
)

reconciliation_qc <- observed_reconciliation %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    
    n_opportunities_found =
      sum(opportunity_found),
    
    n_genomic_alleles_exact =
      sum(genomic_allele_exact),
    
    n_CDS_positions_exact =
      sum(CDS_position_exact),
    
    n_protein_positions_exact =
      sum(protein_position_exact),
    
    .groups = "drop"
  )

problems <- observed_reconciliation %>%
  dplyr::filter(
    !opportunity_found |
      !genomic_allele_exact |
      !CDS_position_exact |
      !protein_position_exact
  )

cat("\nCHECK 5: OBSERVED STOP-SNV RECONCILIATION\n")

print(reconciliation_qc, width = Inf)

cat(
  "Unresolved observed stop-SNVs:",
  nrow(problems), "\n"
)

if (nrow(problems) > 0L) {
  
  print(
    utils::head(problems, 30),
    width = Inf
  )
  
  readr::write_csv(
    problems,
    file.path(
      QC,
      "13c2_observed_reconciliation_problems.csv"
    )
  )
}

stopifnot(
  nrow(problems) == 0L,
  all(observed_reconciliation$opportunity_found),
  all(observed_reconciliation$genomic_allele_exact),
  all(observed_reconciliation$CDS_position_exact),
  all(observed_reconciliation$protein_position_exact)
)

# ------------------------------------------------------------
# 5. Intersect reconstructed opportunities with ClinVar
#
# Classification and review status are retained,
# but are not used for filtering.
# ------------------------------------------------------------

clinvar_stop <- cv$candidates %>%
  dplyr::inner_join(
    genomic_opportunities %>%
      dplyr::select(
        gene, transcript,
        variant_id, opportunity_id,
        cds_position, aa_position,
        protein_length_aa,
        coding_ref, coding_alt,
        reference_codon,
        alternative_codon,
        reference_aa,
        alternative_aa
      ),
    
    by = c(
      "requested_gene" = "gene",
      "requested_transcript" = "transcript",
      "variant_id" = "variant_id"
    )
  ) %>%
  dplyr::mutate(
    reconstructed_consequence = "stop_gained",
    
    ClinVar_MC_stop_gained =
      !is.na(MC) &
      grepl(
        "(^|,)SO:0001587\\|",
        MC,
        perl = TRUE
      ),
    
    in_primary_gnomAD_stop =
      variant_id %in% observed_stop$variant_id
  )

stopifnot(
  nrow(clinvar_stop) > 0L,
  !anyDuplicated(clinvar_stop$variant_id),
  all(clinvar_stop$alternative_aa == "*")
)

clinvar_stop_qc <- clinvar_stop %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes =
      dplyr::n_distinct(requested_gene),
    
    n_reconstructed_stop_SNVs =
      dplyr::n(),
    
    n_MC_stop_gained =
      sum(ClinVar_MC_stop_gained),
    
    n_without_MC_stop_gained =
      sum(!ClinVar_MC_stop_gained),
    
    n_in_primary_gnomAD_stop =
      sum(in_primary_gnomAD_stop),
    
    .groups = "drop"
  )

cat("\nCHECK 6: RECONSTRUCTED CLINVAR STOP-SNVS\n")

print(clinvar_stop_qc, width = Inf)

# ------------------------------------------------------------
# 6. Audit ClinVar MC agreement
#
# ClinVar MC is supporting information, not
# the authoritative representative-transcript consequence.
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
    ClinVar_MC_stop_gained =
      !is.na(MC) &
      grepl("SO:0001587|", MC, fixed = TRUE),
    reconstructed_stop_gained =
      variant_id %in% clinvar_stop$variant_id
  )

mc_agreement <- mc_audit %>%
  dplyr::count(
    group,
    ClinVar_MC_stop_gained,
    reconstructed_stop_gained,
    name = "n_variants"
  )

mc_discrepancies <- mc_audit %>%
  dplyr::filter(
    ClinVar_MC_stop_gained !=
      reconstructed_stop_gained
  )

# Verify MC parser terminology and consistency

stopifnot(
  grepl(
    "(^|,)SO:0001587\\|",
    "SO:0001587|nonsense",
    perl = TRUE
  ),
  
  grepl(
    "(^|,)SO:0001587\\|",
    "SO:0001587|stop_gained",
    perl = TRUE
  ),
  
  grepl(
    "(^|,)SO:0001587\\|",
    paste0(
      "SO:0001627|intron_variant,",
      "SO:0001587|nonsense"
    ),
    perl = TRUE
  ),
  
  !grepl(
    "(^|,)SO:0001587\\|",
    "SO:0001583|missense_variant",
    perl = TRUE
  ),
  
  any(mc_audit$ClinVar_MC_stop_gained),
  
  sum(
    mc_audit$ClinVar_MC_stop_gained &
      mc_audit$reconstructed_stop_gained
  ) ==
    sum(clinvar_stop$ClinVar_MC_stop_gained)
)

cat("\nCHECK 7: CLINVAR MC CONSEQUENCE AGREEMENT\n")

print(mc_agreement, n = Inf, width = Inf)

cat("\nExample consequence disagreements:\n")

print(
  utils::head(mc_discrepancies, 10),
  width = Inf
)

# ------------------------------------------------------------
# 7. Reconcile exact observed overlap
#
# All observed stop-gained variants with a ClinVar
# allele record must occur in the reconstructed map.
# ------------------------------------------------------------

expected_overlap <- cv$preliminary_overlap %>%
  dplyr::filter(
    variant_id %in% observed_stop$variant_id,
    ClinVar_any_allele_record
  )

reconstructed_overlap <- clinvar_stop %>%
  dplyr::filter(in_primary_gnomAD_stop)

overlap_exact <- setequal(
  expected_overlap$variant_id,
  reconstructed_overlap$variant_id
)

stopifnot(overlap_exact)

overlap_qc <- dplyr::bind_rows(
  expected_overlap %>%
    dplyr::count(
      group,
      name = "n_overlap"
    ) %>%
    dplyr::mutate(
      source = "Frozen primary overlap"
    ),
  
  reconstructed_overlap %>%
    dplyr::count(
      group,
      name = "n_overlap"
    ) %>%
    dplyr::mutate(
      source = "Reconstructed stop opportunities"
    )
)

cat("\nCHECK 8: EXACT OBSERVED OVERLAP RECONCILIATION\n")

print(overlap_qc, n = Inf, width = Inf)

cat(
  "Exact overlapping allele agreement:",
  overlap_exact, "\n"
)

# ------------------------------------------------------------
# 8. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_frozen_genes = nrow(targets),
  
  n_CDS_segments = nrow(cds),
  
  n_coordinate_maps =
    length(coordinate_maps),
  
  n_CDS_lengths_exact =
    sum(map_qc$CDS_length_exact),
  
  n_genomic_stop_opportunities =
    nrow(genomic_opportunities),
  
  n_observed_stop_SNVs =
    nrow(observed_reconciliation),
  
  n_observed_genomic_alleles_exact =
    sum(
      observed_reconciliation$genomic_allele_exact
    ),
  
  n_observed_CDS_positions_exact =
    sum(
      observed_reconciliation$CDS_position_exact
    ),
  
  n_observed_protein_positions_exact =
    sum(
      observed_reconciliation$protein_position_exact
    ),
  
  n_reconstructed_ClinVar_stop_SNVs =
    nrow(clinvar_stop),
  
  n_observed_ClinVar_stop_overlap =
    nrow(reconstructed_overlap),
  
  observed_overlap_exact =
    overlap_exact,
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  clinical_filtering_performed = FALSE,
  hypothesis_tests_performed = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$genomic_stop_mapping_complete <-
  validation_summary$n_frozen_genes == 360L &
  validation_summary$n_CDS_segments == 7180L &
  validation_summary$n_coordinate_maps == 360L &
  validation_summary$n_CDS_lengths_exact == 360L &
  validation_summary$n_genomic_stop_opportunities == 180577L &
  validation_summary$n_observed_stop_SNVs == 2912L &
  validation_summary$n_observed_genomic_alleles_exact == 2912L &
  validation_summary$n_observed_CDS_positions_exact == 2912L &
  validation_summary$n_observed_protein_positions_exact == 2912L &
  validation_summary$observed_overlap_exact &
  validation_summary$original_inputs_unchanged

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

stopifnot(
  isTRUE(
    validation_summary$genomic_stop_mapping_complete
  )
)

# ------------------------------------------------------------
# 9. Export QC outputs
# ------------------------------------------------------------

qc_outputs <- list(
  "13c2_coordinate_map_qc.csv" =
    map_qc,
  
  "13c2_genomic_opportunity_inventory.csv" =
    opportunity_qc,
  
  "13c2_observed_reconciliation_qc.csv" =
    reconciliation_qc,
  
  "13c2_observed_reconciliation_problems.csv" =
    problems,
  
  "13c2_clinvar_stop_inventory.csv" =
    clinvar_stop_qc,
  
  "13c2_MC_agreement.csv" =
    mc_agreement,
  
  "13c2_MC_discrepancies.csv" =
    mc_discrepancies,
  
  "13c2_observed_overlap_reconciliation.csv" =
    overlap_qc,
  
  "13c2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 10. Save authoritative genomic stop-opportunity cache
# ------------------------------------------------------------

OUT <- file.path(
  CACHE,
  "13_genomic_stop_snv_opportunities.rds"
)

result <- list(
  release_date = cv$release_date,
  assembly = cv$assembly,
  
  interpretation = paste(
    "Sequence-defined stop-gained SNVs on frozen",
    "representative transcripts;",
    "not independent LOFTEE HC classifications."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  cds_segments = cds,
  coordinate_maps = coordinate_maps,
  map_qc = map_qc,
  
  genomic_opportunities =
    genomic_opportunities,
  
  opportunity_qc = opportunity_qc,
  
  observed_reconciliation =
    observed_reconciliation,
  
  reconciliation_qc = reconciliation_qc,
  
  clinvar_stop = clinvar_stop,
  clinvar_stop_qc = clinvar_stop_qc,
  
  mc_agreement = mc_agreement,
  mc_discrepancies = mc_discrepancies,
  
  overlap_qc = overlap_qc,
  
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
cat("GENOMIC STOP-SNV MAPPING COMPLETE\n")
cat("============================================\n")

cat("Frozen representative transcripts: 360\n")
cat("Exact CDS length reconciliation: 360/360\n")
cat("Genomic stop-SNV opportunities: 180577\n")
cat("Observed genomic alleles reconciled: 2912/2912\n")
cat("Observed CDS positions reconciled: 2912/2912\n")
cat("Observed protein positions reconciled: 2912/2912\n")

cat(
  "Reconstructed ClinVar stop-SNVs:",
  nrow(clinvar_stop), "\n"
)

cat(
  "Observed ClinVar stop-SNV overlap:",
  nrow(reconstructed_overlap), "\n"
)

cat("Observed overlap exact: TRUE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Clinical filtering performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Output cache:", OUT, "\n")
