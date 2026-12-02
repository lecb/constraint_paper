
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10b3: PREPARE PEXT ANNOTATION KEYS
#
# Convert theoretical coding-sequence stop-SNV opportunities
# into exact strand-aware genomic allele identities.
#
# Reconcile against all 2912 observed stop-gained SNVs.
# Construct a union of observed and theoretical target keys.
#
# No pext resource streaming or aggregation.
# No new variant selection.
# No hypothesis testing.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

INPUT_PATHS <- c(
  resource = file.path(
    CACHE_DIR, "10_pext_resource_inspection.rds"
  ),
  variants = file.path(
    CACHE_DIR, "06_constraint_aligned_variants_final.rds"
  ),
  positions = file.path(
    CACHE_DIR, "07_primary_truncation_positions.rds"
  ),
  opportunities = file.path(
    CACHE_DIR, "08_stop_snv_opportunity_null.rds"
  ),
  architecture = file.path(
    CACHE_DIR, "09_transcript_junction_architecture.rds"
  ),
  nmd = file.path(
    CACHE_DIR, "09_observed_nmd_escape.rds"
  )
)

OUTPUT_PATH <- file.path(
  CACHE_DIR, "10_pext_annotation_keys.rds"
)

stopifnot(all(file.exists(INPUT_PATHS)))

input_md5 <- unname(tools::md5sum(INPUT_PATHS))

inputs <- lapply(INPUT_PATHS, readRDS)

resource <- inputs$resource
variant_data <- inputs$variants
positions <- inputs$positions
opportunity_data <- inputs$opportunities
architecture <- inputs$architecture
nmd <- inputs$nmd

stopifnot(
  isTRUE(
    resource$validation_summary$
      pext_resource_inspection_complete
  ),
  isTRUE(
    resource$validation_summary$
      all_expected_fields_available
  ),
  isTRUE(
    opportunity_data$validation_summary$
      stop_snv_opportunity_null_complete
  ),
  isTRUE(
    architecture$validation_summary$
      transcript_junction_architecture_complete
  ),
  isTRUE(
    nmd$validation_summary$
      observed_nmd_annotation_complete
  )
)

stopifnot(
  file.exists(resource$resource_path),
  identical(
    unname(tools::md5sum(resource$resource_path)),
    resource$resource_provenance$local_md5
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Identifier and allele helpers
# ------------------------------------------------------------

stable_id <- function(x) {
  sub("\\.[0-9]+$", "", as.character(x))
}

normalise_chromosome <- function(x) {
  paste0(
    "chr",
    sub("^chr", "", as.character(x))
  )
}

complement_base <- function(x) {
  chartr("ACGT", "TGCA", x)
}

make_allele_key <- function(
    chromosome, position, ref, alt
) {
  paste(
    sub("^chr", "", chromosome),
    position,
    ref,
    alt,
    sep = ":"
  )
}

make_gene_key <- function(
    chromosome, position, ref, alt, gene_id
) {
  paste(
    make_allele_key(
      chromosome, position, ref, alt
    ),
    gene_id,
    sep = "|"
  )
}

# Simple strand-aware allele unit tests.

stopifnot(
  identical(
    complement_base(c("A", "C", "G", "T")),
    c("T", "G", "C", "A")
  ),
  identical(
    make_allele_key("chr1", 100L, "A", "T"),
    "1:100:A:T"
  ),
  identical(
    stable_id("ENSG00000123456.12"),
    "ENSG00000123456"
  )
)

# ------------------------------------------------------------
# 2. Verify frozen analytical populations
# ------------------------------------------------------------

primary <- variant_data$primary_plof

stops <- positions$validated_variants

opportunities <- opportunity_data$opportunities

tx <- architecture$transcript_architecture

exons <- architecture$exon_table

observed_nmd <- nmd$variants

stopifnot(
  nrow(primary) == 4394L,
  sum(primary$group == "Discordant") == 1052L,
  sum(primary$group == "Background") == 3342L,
  
  nrow(stops) == 2912L,
  sum(stops$group == "Discordant") == 709L,
  sum(stops$group == "Background") == 2203L,
  
  nrow(observed_nmd) == 2912L,
  all(observed_nmd$coordinate_validated),
  
  nrow(opportunities) == 180577L,
  sum(opportunities$group == "Discordant") == 29519L,
  sum(opportunities$group == "Background") == 151058L,
  
  nrow(tx) == 360L,
  all(tx$architecture_validated),
  !anyDuplicated(tx$gene),
  
  nrow(exons) == 7442L
)

required_tx_fields <- c(
  "gene", "group", "transcript",
  "archived_transcript_id",
  "archived_gene_id",
  "chromosome", "strand",
  "cds_length",
  "cds_start_tx", "cds_end_tx",
  "protein_length_aa"
)

required_exon_fields <- c(
  "gene", "archived_transcript_id",
  "chromosome", "strand",
  "exon_rank",
  "genomic_start", "genomic_end",
  "tx_start", "tx_end"
)

stopifnot(
  all(required_tx_fields %in% names(tx)),
  all(required_exon_fields %in% names(exons))
)

tx_reference <- tx %>%
  dplyr::transmute(
    gene,
    expected_group = group,
    expected_transcript = transcript,
    expected_archived_transcript =
      archived_transcript_id,
    gene_id = stable_id(archived_gene_id),
    chromosome = normalise_chromosome(chromosome),
    strand = as.character(strand),
    cds_length,
    cds_start_tx,
    cds_end_tx,
    expected_protein_length = protein_length_aa
  )

stopifnot(
  !anyNA(tx_reference$gene_id),
  all(grepl(
    "^ENSG[0-9]+$",
    tx_reference$gene_id
  )),
  !anyDuplicated(tx_reference$gene_id),
  all(tx_reference$strand %in% c("+", "-"))
)

population_inventory <- tibble::tibble(
  population = c(
    "Primary observed pLoF SNVs",
    "Validated observed stop-gained SNVs",
    "Theoretical stop-SNV opportunities",
    "Representative transcripts",
    "Representative transcript exons"
  ),
  n_records = c(
    nrow(primary),
    nrow(stops),
    nrow(opportunities),
    nrow(tx),
    nrow(exons)
  )
)

cat("\nCHECK 2: FROZEN POPULATIONS\n")

print(population_inventory, width = Inf)

# ------------------------------------------------------------
# 3. Construct observed genomic annotation keys
# ------------------------------------------------------------

required_observed_fields <- c(
  "requested_gene",
  "requested_transcript",
  "group",
  "variant_id",
  "chrom",
  "pos",
  "ref",
  "alt",
  "Gene",
  "Feature",
  "Consequence",
  "first_consequence",
  "has_stop_gained",
  "has_splice_acceptor",
  "has_splice_donor",
  "LoF",
  "LoF_flags"
)

stopifnot(
  all(
    required_observed_fields %in%
      names(primary)
  )
)

observed_keys <- primary %>%
  dplyr::transmute(
    gene = requested_gene,
    transcript = requested_transcript,
    group,
    variant_id,
    observed_gene_id = stable_id(Gene),
    observed_feature = stable_id(Feature),
    observed_chromosome =
      normalise_chromosome(chrom),
    genomic_position = as.integer(pos),
    genomic_ref = as.character(ref),
    genomic_alt = as.character(alt),
    archived_consequence = Consequence,
    first_consequence,
    has_stop_gained,
    has_splice_acceptor,
    has_splice_donor,
    archived_lof = LoF,
    archived_lof_flags = LoF_flags
  ) %>%
  dplyr::left_join(
    tx_reference,
    by = "gene"
  ) %>%
  dplyr::mutate(
    gene_identity_matches =
      observed_gene_id == gene_id,
    chromosome_matches =
      observed_chromosome == chromosome,
    transcript_matches =
      transcript == expected_transcript &
      observed_feature ==
      stable_id(expected_archived_transcript),
    group_matches =
      group == expected_group,
    allele_key = make_allele_key(
      chromosome, genomic_position,
      genomic_ref, genomic_alt
    ),
    annotation_key = make_gene_key(
      chromosome, genomic_position,
      genomic_ref, genomic_alt, gene_id
    )
  )

stopifnot(
  nrow(observed_keys) == 4394L,
  all(observed_keys$gene_identity_matches),
  all(observed_keys$chromosome_matches),
  all(observed_keys$transcript_matches),
  all(observed_keys$group_matches),
  all(observed_keys$genomic_position > 0L),
  all(observed_keys$genomic_ref %in% c("A","C","G","T")),
  all(observed_keys$genomic_alt %in% c("A","C","G","T")),
  all(
    observed_keys$genomic_ref !=
      observed_keys$genomic_alt
  ),
  all(
    observed_keys$allele_key ==
      observed_keys$variant_id
  ),
  !anyDuplicated(observed_keys$annotation_key),
  all(observed_keys$archived_lof == "HC")
)

observed_key_qc <- observed_keys %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_genes = dplyr::n_distinct(gene),
    n_gene_matches = sum(gene_identity_matches),
    n_transcript_matches = sum(transcript_matches),
    n_chromosome_matches = sum(chromosome_matches),
    n_stop_gained = sum(has_stop_gained),
    n_splice_acceptor = sum(has_splice_acceptor),
    n_splice_donor = sum(has_splice_donor),
    .groups = "drop"
  )

cat("\nCHECK 3: OBSERVED ANNOTATION KEYS\n")

print(observed_key_qc, width = Inf)

# ------------------------------------------------------------
# 4. Map theoretical stop-SNV opportunities
#
# CDS coordinate -> spliced transcript coordinate
# -> exon -> genomic coordinate
#
# Negative-strand alleles are complemented.
# ------------------------------------------------------------

required_opportunity_fields <- c(
  "opportunity_id", "gene", "group", "transcript",
  "archived_transcript_id",
  "protein_length_aa",
  "cds_position", "aa_position",
  "coding_ref", "coding_alt"
)

stopifnot(
  all(
    required_opportunity_fields %in%
      names(opportunities)
  )
)

opportunities <- opportunities %>%
  dplyr::left_join(
    tx_reference,
    by = "gene"
  ) %>%
  dplyr::mutate(
    architecture_matches =
      group == expected_group &
      transcript == expected_transcript &
      archived_transcript_id ==
      expected_archived_transcript &
      protein_length_aa ==
      expected_protein_length,
    
    variant_tx_position =
      cds_start_tx + cds_position - 1L
  )

stopifnot(
  nrow(opportunities) == 180577L,
  all(opportunities$architecture_matches),
  all(
    opportunities$variant_tx_position >=
      opportunities$cds_start_tx
  ),
  all(
    opportunities$variant_tx_position <=
      opportunities$cds_end_tx
  ),
  all(opportunities$coding_ref %in% c("A","C","G","T")),
  all(opportunities$coding_alt %in% c("A","C","G","T"))
)

opportunity_by_gene <- split(
  opportunities,
  opportunities$gene
)

exons_by_gene <- split(
  exons,
  exons$gene
)

map_gene_opportunities <- function(gene_name) {
  
  x <- opportunity_by_gene[[gene_name]]
  
  e <- exons_by_gene[[gene_name]] %>%
    dplyr::arrange(tx_start)
  
  stopifnot(
    nrow(x) > 0L,
    nrow(e) > 0L,
    dplyr::n_distinct(x$strand) == 1L,
    dplyr::n_distinct(e$strand) == 1L,
    all(as.character(e$strand) == x$strand[1L]),
    all(
      normalise_chromosome(e$chromosome) ==
        x$chromosome[1L]
    ),
    all(
      e$archived_transcript_id ==
        x$archived_transcript_id[1L]
    ),
    all(
      e$tx_end - e$tx_start ==
        e$genomic_end - e$genomic_start
    ),
    all(diff(e$tx_start) > 0L)
  )
  
  idx <- findInterval(
    x$variant_tx_position,
    e$tx_start
  )
  
  stopifnot(
    all(idx >= 1L),
    all(idx <= nrow(e)),
    all(
      x$variant_tx_position <=
        e$tx_end[idx]
    )
  )
  
  offset <-
    x$variant_tx_position -
    e$tx_start[idx]
  
  negative_strand <- x$strand[1L] == "-"
  
  genomic_position <- if (negative_strand) {
    
    e$genomic_end[idx] - offset
    
  } else {
    
    e$genomic_start[idx] + offset
  }
  
  genomic_ref <- if (negative_strand) {
    complement_base(x$coding_ref)
  } else {
    x$coding_ref
  }
  
  genomic_alt <- if (negative_strand) {
    complement_base(x$coding_alt)
  } else {
    x$coding_alt
  }
  
  # Independently reverse genomic coordinates back
  # into transcript and CDS coordinates.
  
  reverse_offset <- if (negative_strand) {
    
    e$genomic_end[idx] - genomic_position
    
  } else {
    
    genomic_position - e$genomic_start[idx]
  }
  
  recovered_tx_position <-
    e$tx_start[idx] + reverse_offset
  
  recovered_cds_position <-
    recovered_tx_position - x$cds_start_tx + 1L
  
  recovered_coding_ref <- if (negative_strand) {
    complement_base(genomic_ref)
  } else {
    genomic_ref
  }
  
  recovered_coding_alt <- if (negative_strand) {
    complement_base(genomic_alt)
  } else {
    genomic_alt
  }
  
  x %>%
    dplyr::mutate(
      genomic_position =
        as.integer(genomic_position),
      genomic_ref = genomic_ref,
      genomic_alt = genomic_alt,
      mapped_exon_rank = e$exon_rank[idx],
      mapped_exon_genomic_start =
        e$genomic_start[idx],
      mapped_exon_genomic_end =
        e$genomic_end[idx],
      
      recovered_tx_position =
        recovered_tx_position,
      recovered_cds_position =
        recovered_cds_position,
      recovered_coding_ref =
        recovered_coding_ref,
      recovered_coding_alt =
        recovered_coding_alt,
      
      coordinate_roundtrip_matches =
        recovered_tx_position ==
        variant_tx_position &
        recovered_cds_position ==
        cds_position,
      
      allele_roundtrip_matches =
        recovered_coding_ref == coding_ref &
        recovered_coding_alt == coding_alt,
      
      genomic_position_in_exon =
        genomic_position >=
        mapped_exon_genomic_start &
        genomic_position <=
        mapped_exon_genomic_end,
      
      allele_key = make_allele_key(
        chromosome, genomic_position,
        genomic_ref, genomic_alt
      ),
      
      annotation_key = make_gene_key(
        chromosome, genomic_position,
        genomic_ref, genomic_alt, gene_id
      )
    )
}

opportunity_keys <- dplyr::bind_rows(
  lapply(
    sort(names(opportunity_by_gene)),
    map_gene_opportunities
  )
)

stopifnot(
  nrow(opportunity_keys) == 180577L,
  all(opportunity_keys$coordinate_roundtrip_matches),
  all(opportunity_keys$allele_roundtrip_matches),
  all(opportunity_keys$genomic_position_in_exon),
  all(opportunity_keys$genomic_position > 0L),
  all(
    opportunity_keys$genomic_ref !=
      opportunity_keys$genomic_alt
  ),
  !anyDuplicated(opportunity_keys$annotation_key)
)

opportunity_key_qc <- opportunity_keys %>%
  dplyr::group_by(group, strand) %>%
  dplyr::summarise(
    n_genes = dplyr::n_distinct(gene),
    n_opportunities = dplyr::n(),
    n_architecture_matches =
      sum(architecture_matches),
    n_coordinate_roundtrips =
      sum(coordinate_roundtrip_matches),
    n_allele_roundtrips =
      sum(allele_roundtrip_matches),
    n_positions_in_exon =
      sum(genomic_position_in_exon),
    .groups = "drop"
  )

cat("\nCHECK 4: THEORETICAL GENOMIC KEYS\n")

print(opportunity_key_qc, width = Inf)

# ------------------------------------------------------------
# 5. Independent reconciliation against Module 09
#
# Confirm exact genomic allele, CDS coordinate,
# transcript coordinate and amino-acid position.
# ------------------------------------------------------------

observed_stop_reference <- observed_nmd %>%
  dplyr::transmute(
    gene = requested_gene,
    transcript = requested_transcript,
    group,
    variant_id,
    chromosome = normalise_chromosome(chrom),
    observed_genomic_position = as.integer(pos),
    observed_genomic_ref = ref,
    observed_genomic_alt = alt,
    observed_cds_position =
      archived_cds_position,
    observed_tx_position =
      observed_variant_tx_position,
    observed_aa_position = aa_position,
    observed_coding_ref,
    observed_coding_alt
  ) %>%
  dplyr::left_join(
    tx_reference %>%
      dplyr::select(gene, gene_id),
    by = "gene"
  ) %>%
  dplyr::mutate(
    annotation_key = make_gene_key(
      chromosome,
      observed_genomic_position,
      observed_genomic_ref,
      observed_genomic_alt,
      gene_id
    )
  )

stopifnot(
  nrow(observed_stop_reference) == 2912L,
  !anyDuplicated(
    observed_stop_reference$annotation_key
  )
)

opportunity_lookup <- opportunity_keys %>%
  dplyr::transmute(
    annotation_key,
    opportunity_id,
    opportunity_gene = gene,
    opportunity_group = group,
    opportunity_transcript = transcript,
    opportunity_cds_position = cds_position,
    opportunity_tx_position = variant_tx_position,
    opportunity_aa_position = aa_position,
    opportunity_coding_ref = coding_ref,
    opportunity_coding_alt = coding_alt
  )

stop_reconciliation <- observed_stop_reference %>%
  dplyr::left_join(
    opportunity_lookup,
    by = "annotation_key"
  ) %>%
  dplyr::mutate(
    opportunity_recovered =
      !is.na(opportunity_id),
    
    gene_matches =
      gene == opportunity_gene,
    
    group_matches =
      group == opportunity_group,
    
    transcript_matches =
      transcript == opportunity_transcript,
    
    cds_position_matches =
      observed_cds_position ==
      opportunity_cds_position,
    
    transcript_position_matches =
      observed_tx_position ==
      opportunity_tx_position,
    
    aa_position_matches =
      observed_aa_position ==
      opportunity_aa_position,
    
    coding_alleles_match =
      observed_coding_ref ==
      opportunity_coding_ref &
      observed_coding_alt ==
      opportunity_coding_alt,
    
    complete_match =
      opportunity_recovered &
      gene_matches &
      group_matches &
      transcript_matches &
      cds_position_matches &
      transcript_position_matches &
      aa_position_matches &
      coding_alleles_match
  )

reconciliation_problems <- stop_reconciliation %>%
  dplyr::filter(
    is.na(complete_match) | !complete_match
  )

if (nrow(reconciliation_problems) > 0L) {
  
  print(
    reconciliation_problems,
    n = 30,
    width = Inf
  )
  
  readr::write_csv(
    reconciliation_problems,
    file.path(
      QC_DIR,
      "10b3_genomic_reconciliation_problems.csv"
    )
  )
}

stopifnot(
  nrow(stop_reconciliation) == 2912L,
  nrow(reconciliation_problems) == 0L,
  all(stop_reconciliation$complete_match)
)

reconciliation_qc <- stop_reconciliation %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_observed = dplyr::n(),
    n_exact_genomic_keys =
      sum(opportunity_recovered),
    n_cds_matches =
      sum(cds_position_matches),
    n_transcript_position_matches =
      sum(transcript_position_matches),
    n_aa_matches =
      sum(aa_position_matches),
    n_coding_allele_matches =
      sum(coding_alleles_match),
    n_complete_matches =
      sum(complete_match),
    .groups = "drop"
  )

cat("\nCHECK 5: INDEPENDENT OBSERVED RECONCILIATION\n")

print(reconciliation_qc, width = Inf)

# ------------------------------------------------------------
# 6. Construct union of annotation target keys
#
# The same genomic allele can have several pext
# consequence or LOFTEE-specific annotation rows.
#
# Do not include consequence or LOFTEE in the
# extraction key at this stage.
# ------------------------------------------------------------

key_fields <- c(
  "annotation_key",
  "allele_key",
  "gene",
  "gene_id",
  "group",
  "chromosome",
  "genomic_position",
  "genomic_ref",
  "genomic_alt"
)

observed_target_keys <- observed_keys %>%
  dplyr::select(dplyr::all_of(key_fields)) %>%
  dplyr::mutate(
    source_observed = TRUE,
    source_theoretical = FALSE
  )

theoretical_target_keys <- opportunity_keys %>%
  dplyr::select(dplyr::all_of(key_fields)) %>%
  dplyr::mutate(
    source_observed = FALSE,
    source_theoretical = TRUE
  )

target_keys <- dplyr::bind_rows(
  observed_target_keys,
  theoretical_target_keys
) %>%
  dplyr::group_by(
    dplyr::across(dplyr::all_of(key_fields))
  ) %>%
  dplyr::summarise(
    source_observed = any(source_observed),
    source_theoretical = any(source_theoretical),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    locus = paste0(
      chromosome, ":", genomic_position
    ),
    alleles = sprintf(
      '["%s","%s"]',
      genomic_ref, genomic_alt
    ),
    resource_key = paste(
      locus,
      alleles,
      gene_id,
      sep = "|"
    )
  ) %>%
  dplyr::arrange(
    chromosome, genomic_position,
    genomic_ref, genomic_alt, gene_id
  )

n_shared_keys <- length(
  intersect(
    observed_keys$annotation_key,
    opportunity_keys$annotation_key
  )
)

n_expected_union <-
  nrow(observed_keys) +
  nrow(opportunity_keys) -
  n_shared_keys

stopifnot(
  nrow(target_keys) == n_expected_union,
  !anyDuplicated(target_keys$annotation_key),
  !anyDuplicated(target_keys$resource_key),
  sum(target_keys$source_observed) == 4394L,
  sum(target_keys$source_theoretical) == 180577L,
  
  all(
    observed_stop_reference$annotation_key %in%
      target_keys$annotation_key
  ),
  
  all(
    observed_stop_reference$annotation_key %in%
      opportunity_keys$annotation_key
  ),
  
  n_shared_keys >= 2912L
)

# Some observed essential-splice SNVs could also
# correspond to theoretical stop-SNV opportunities.
# Their possible overlap is reported, not discarded.

target_inventory <- target_keys %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_unique_target_keys = dplyr::n(),
    n_observed_keys =
      sum(source_observed),
    n_theoretical_keys =
      sum(source_theoretical),
    n_shared_keys =
      sum(source_observed & source_theoretical),
    n_observed_only =
      sum(source_observed & !source_theoretical),
    n_theoretical_only =
      sum(!source_observed & source_theoretical),
    .groups = "drop"
  )

cat("\nCHECK 6: UNION OF PEXT TARGET KEYS\n")

print(target_inventory, width = Inf)

cat("\nShared observed/theoretical keys:",
    n_shared_keys, "\n")

cat("Unique extraction keys:",
    nrow(target_keys), "\n")

# ------------------------------------------------------------
# 7. Inspect additional overlap beyond observed
#    stop-gained SNVs, if present
# ------------------------------------------------------------

additional_shared <- observed_keys %>%
  dplyr::filter(
    annotation_key %in%
      opportunity_keys$annotation_key,
    !annotation_key %in%
      observed_stop_reference$annotation_key
  )

cat("\nCHECK 7: ADDITIONAL SHARED KEY INVENTORY\n")

cat(
  "Shared keys outside validated observed stop SNVs:",
  nrow(additional_shared),
  "\n"
)

print(
  additional_shared %>%
    dplyr::select(
      gene, group, variant_id,
      archived_consequence,
      first_consequence
    ),
  n = 30,
  width = Inf
)

# ------------------------------------------------------------
# 8. Inspect example genomic keys
# ------------------------------------------------------------

cat("\nCHECK 8: EXAMPLE RESOURCE-COMPATIBLE KEYS\n")

print(
  target_keys %>%
    dplyr::select(
      gene,
      gene_id,
      locus,
      alleles,
      source_observed,
      source_theoretical,
      resource_key
    ) %>%
    utils::head(10L),
  width = Inf
)

# Explicitly inspect both strand orientations.

cat("\nStrand-aware mapping examples:\n")

mapping_examples <- opportunity_keys %>%
  dplyr::group_by(strand) %>%
  dplyr::slice_head(n = 5L) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    gene,
    strand,
    cds_position,
    variant_tx_position,
    coding_ref,
    coding_alt,
    chromosome,
    genomic_position,
    genomic_ref,
    genomic_alt
  )

print(mapping_examples, width = Inf)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes = nrow(tx),
  n_representative_exons = nrow(exons),
  
  n_observed_plof_keys =
    nrow(observed_keys),
  
  n_theoretical_stop_keys =
    nrow(opportunity_keys),
  
  n_coordinate_roundtrip_matches =
    sum(
      opportunity_keys$
        coordinate_roundtrip_matches
    ),
  
  n_allele_roundtrip_matches =
    sum(
      opportunity_keys$
        allele_roundtrip_matches
    ),
  
  n_observed_stop_variants =
    nrow(stop_reconciliation),
  
  n_observed_stop_complete_matches =
    sum(stop_reconciliation$complete_match),
  
  n_shared_keys = n_shared_keys,
  
  n_additional_shared_keys =
    nrow(additional_shared),
  
  n_unique_target_keys =
    nrow(target_keys),
  
  n_duplicate_target_keys =
    sum(duplicated(target_keys$resource_key)),
  
  union_cardinality_verified =
    nrow(target_keys) == n_expected_union,
  
  raw_resource_unchanged =
    identical(
      unname(
        tools::md5sum(resource$resource_path)
      ),
      resource$resource_provenance$local_md5
    ),
  
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(INPUT_PATHS)),
      input_md5
    ),
  
  pext_resource_streamed = FALSE,
  pext_values_aggregated = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$pext_annotation_keys_complete <-
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_representative_exons == 7442L &
  validation_summary$n_observed_plof_keys == 4394L &
  validation_summary$n_theoretical_stop_keys == 180577L &
  validation_summary$n_coordinate_roundtrip_matches ==
  180577L &
  validation_summary$n_allele_roundtrip_matches ==
  180577L &
  validation_summary$n_observed_stop_complete_matches ==
  2912L &
  validation_summary$n_duplicate_target_keys == 0L &
  validation_summary$union_cardinality_verified &
  validation_summary$raw_resource_unchanged &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      pext_annotation_keys_complete
  )
)

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 10. Export QC evidence
# ------------------------------------------------------------

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

qc_outputs <- list(
  "10b3_population_inventory.csv" =
    population_inventory,
  
  "10b3_observed_key_qc.csv" =
    observed_key_qc,
  
  "10b3_opportunity_key_qc.csv" =
    opportunity_key_qc,
  
  "10b3_observed_stop_reconciliation.csv" =
    reconciliation_qc,
  
  "10b3_target_key_inventory.csv" =
    target_inventory,
  
  "10b3_additional_shared_keys.csv" =
    additional_shared,
  
  "10b3_mapping_examples.csv" =
    mapping_examples,
  
  "10b3_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

# ------------------------------------------------------------
# 11. Save validated annotation-key cache
# ------------------------------------------------------------

result <- list(
  resource_path =
    resource$resource_path,
  
  resource_md5 =
    resource$resource_provenance$local_md5,
  
  reference_assembly = "GRCh38",
  
  annotation_release =
    "GENCODE v39 / Ensembl 105",
  
  analytical_population = paste(
    "4394 frozen primary observed pLoF SNVs;",
    "180577 theoretical stop-generating SNVs;",
    "360 representative genes"
  ),
  
  key_definition = paste(
    "Genomic chromosome, position, reference allele,",
    "alternate allele and stable Ensembl gene ID."
  ),
  
  interpretation = paste(
    "Extraction keys deliberately exclude consequence",
    "and LOFTEE strata so all matching annotation rows",
    "can be inspected before pext aggregation."
  ),
  
  input_provenance = tibble::tibble(
    input = names(INPUT_PATHS),
    path = unname(INPUT_PATHS),
    md5 = input_md5
  ),
  
  transcript_reference = tx_reference,
  
  observed_keys = observed_keys,
  
  opportunity_keys = opportunity_keys,
  
  observed_stop_reference =
    observed_stop_reference,
  
  stop_reconciliation =
    stop_reconciliation,
  
  reconciliation_qc =
    reconciliation_qc,
  
  target_keys = target_keys,
  
  target_inventory =
    target_inventory,
  
  additional_shared =
    additional_shared,
  
  observed_key_qc =
    observed_key_qc,
  
  opportunity_key_qc =
    opportunity_key_qc,
  
  mapping_examples =
    mapping_examples,
  
  validation_summary =
    validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE_DIR,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUTPUT_PATH),
  file.exists(OUTPUT_PATH)
)

cat("\n============================================\n")
cat("PEXT ANNOTATION KEY PREPARATION COMPLETE\n")
cat("============================================\n")

cat("\nRepresentative genes: 360\n")
cat("Observed pLoF SNV keys: 4394\n")
cat("Theoretical stop-SNV keys: 180577\n")
cat("Coordinate roundtrips: 180577/180577\n")
cat("Allele roundtrips: 180577/180577\n")
cat("Observed stop SNVs reconciled: 2912/2912\n")

cat("Shared keys:", n_shared_keys, "\n")

cat(
  "Unique annotation extraction keys:",
  nrow(target_keys),
  "\n"
)

cat("PEXT resource streamed: FALSE\n")
cat("PEXT aggregation performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")
