
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13c1: CLINVAR CANDIDATE EXTRACTION
#
# Extract ClinVar SNVs across frozen representative
# transcript spans.
#
# Preserve original clinical annotations.
# Preliminary exact allele overlap with primary gnomAD pLoFs.
#
# No clinical eligibility filtering.
# No independent transcript consequence classification.
# No hypothesis tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(Rsamtools)
  library(GenomicRanges)
})

BASE <- "gnomad_lof_discordance_out/revised"

CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  clinvar = file.path(
    CACHE, "13_clinvar_validated_resource.rds"
  ),
  
  architecture = file.path(
    CACHE, "06_gencode_v39_transcript_annotation.rds"
  ),
  
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  ),
  
  genes = file.path(
    CACHE, "primary_burden_scores.rds"
  ),
  
  opportunities = file.path(
    CACHE, "08_stop_snv_opportunity_null.rds"
  ),
  
  clinical = file.path(
    CACHE, "12_primary_clinical_evidence.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

cv <- readRDS(INPUTS[["clinvar"]])
a <- readRDS(INPUTS[["architecture"]])
v <- readRDS(INPUTS[["variants"]])
genes <- readRDS(INPUTS[["genes"]])
opp <- readRDS(INPUTS[["opportunities"]])
clinical <- readRDS(INPUTS[["clinical"]])

stopifnot(
  isTRUE(cv$validation_summary$clinvar_resource_complete),
  cv$assembly == "GRCh38",
  cv$release_date == as.Date("2026-11-29"),
  
  nrow(genes) == 360L,
  nrow(v$primary_plof) == 4394L,
  nrow(a$architecture) == 360L,
  !anyDuplicated(genes$gene)
)

raw_paths <- c(
  VCF = cv$vcf_path,
  Index = cv$index_path
)

stopifnot(all(file.exists(raw_paths)))

raw_md5 <- unname(tools::md5sum(raw_paths))

stopifnot(
  identical(raw_md5[1], cv$published_md5)
)

index_provenance <- cv$provenance %>%
  dplyr::filter(resource == "Index")

stopifnot(
  nrow(index_provenance) == 1L,
  identical(
    raw_md5[2],
    index_provenance$md5
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

cat("Primary genes:", nrow(genes), "\n")
cat("Primary pLoF SNVs:", nrow(v$primary_plof), "\n")
cat("ClinVar VCF checksum verified: TRUE\n")
cat("ClinVar index checksum verified: TRUE\n")

# ------------------------------------------------------------
# 1. Construct frozen representative transcript intervals
# ------------------------------------------------------------

required_architecture_fields <- c(
  "gene",
  "transcript",
  "archived_transcript_id",
  "chromosome",
  "transcript_start",
  "transcript_end",
  "strand"
)

stopifnot(
  all(
    required_architecture_fields %in%
      names(a$architecture)
  )
)

targets <- a$architecture %>%
  dplyr::select(
    dplyr::all_of(required_architecture_fields)
  ) %>%
  dplyr::left_join(
    genes %>%
      dplyr::select(
        gene,
        frozen_transcript = transcript,
        group
      ),
    by = "gene"
  ) %>%
  dplyr::mutate(
    query_chrom = sub(
      "^chr", "", as.character(chromosome)
    ),
    
    query_chrom = dplyr::if_else(
      query_chrom == "M",
      "MT",
      query_chrom
    ),
    
    query_start = as.integer(transcript_start),
    query_end = as.integer(transcript_end),
    
    span_bases = query_end - query_start + 1L
  )

stopifnot(
  nrow(targets) == 360L,
  !anyDuplicated(targets$gene),
  setequal(targets$gene, genes$gene),
  !anyNA(targets$group),
  all(targets$transcript == targets$frozen_transcript),
  all(targets$query_chrom %in% cv$chromosomes),
  all(targets$query_start > 0L),
  all(targets$query_end >= targets$query_start)
)

cat("\nCHECK 2: FROZEN TRANSCRIPT INTERVALS\n")

print(
  targets %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_chromosomes = dplyr::n_distinct(query_chrom),
      total_transcript_span_bases = sum(span_bases),
      median_span_bases = median(span_bases),
      maximum_span_bases = max(span_bases),
      .groups = "drop"
    ),
  width = Inf
)

cat("\nLargest queried transcript spans:\n")

print(
  targets %>%
    dplyr::arrange(desc(span_bases)) %>%
    dplyr::select(
      gene, transcript, group,
      query_chrom, query_start,
      query_end, span_bases
    ) %>%
    utils::head(10),
  width = Inf
)

# ------------------------------------------------------------
# 2. Local Tabix extraction
# ------------------------------------------------------------

query_ranges <- GenomicRanges::GRanges(
  seqnames = targets$query_chrom,
  
  ranges = IRanges::IRanges(
    start = targets$query_start,
    end = targets$query_end
  )
)

names(query_ranges) <- targets$gene

tbx <- Rsamtools::TabixFile(
  file = cv$vcf_path,
  index = cv$index_path
)

cat("\nRetrieving local ClinVar transcript intervals...\n")

raw_records <- Rsamtools::scanTabix(
  tbx,
  param = query_ranges
)

stopifnot(
  length(raw_records) == nrow(targets)
)

names(raw_records) <- targets$gene

# ------------------------------------------------------------
# 3. Parse VCF records and retain biallelic SNVs
# ------------------------------------------------------------

parse_gene_records <- function(i) {
  
  target <- targets[i, ]
  records <- raw_records[[i]]
  
  if (!length(records)) {
    
    return(list(
      variants = tibble::tibble(),
      
      qc = tibble::tibble(
        gene = target$gene,
        group = target$group,
        transcript = target$transcript,
        n_raw_records = 0L,
        n_biallelic_SNVs = 0L,
        n_duplicate_records = 0L,
        n_retained_records = 0L
      )
    ))
  }
  
  fields <- strsplit(
    records,
    "\t",
    fixed = TRUE
  )
  
  stopifnot(all(lengths(fields) >= 8L))
  
  z <- tibble::tibble(
    chrom = vapply(
      fields, `[[`, character(1), 1L
    ),
    
    pos = as.integer(vapply(
      fields, `[[`, character(1), 2L
    )),
    
    variation_id = vapply(
      fields, `[[`, character(1), 3L
    ),
    
    ref = vapply(
      fields, `[[`, character(1), 4L
    ),
    
    alt = vapply(
      fields, `[[`, character(1), 5L
    ),
    
    qual = vapply(
      fields, `[[`, character(1), 6L
    ),
    
    filter = vapply(
      fields, `[[`, character(1), 7L
    ),
    
    info = vapply(
      fields, `[[`, character(1), 8L
    ),
    
    raw_vcf_record = records
  )
  
  stopifnot(
    !anyNA(z$pos),
    all(z$chrom == target$query_chrom)
  )
  
  snv <- z %>%
    dplyr::filter(
      grepl("^[ACGT]$", ref),
      grepl("^[ACGT]$", alt),
      ref != alt
    )
  
  # Tabix may return overlapping non-SNV records
  # whose starts precede an interval.
  # A retained SNV must lie within the target span.
  
  stopifnot(
    all(snv$pos >= target$query_start),
    all(snv$pos <= target$query_end)
  )
  
  retained <- snv %>%
    dplyr::distinct(raw_vcf_record, .keep_all = TRUE) %>%
    dplyr::mutate(
      requested_gene = target$gene,
      requested_transcript = target$transcript,
      archived_transcript_id =
        target$archived_transcript_id,
      
      group = target$group,
      
      variant_id = paste(
        chrom, pos, ref, alt, sep = ":"
      )
    )
  
  list(
    variants = retained,
    
    qc = tibble::tibble(
      gene = target$gene,
      group = target$group,
      transcript = target$transcript,
      
      n_raw_records = nrow(z),
      n_biallelic_SNVs = nrow(snv),
      
      n_duplicate_records =
        nrow(snv) - nrow(retained),
      
      n_retained_records = nrow(retained)
    )
  )
}

parsed <- lapply(
  seq_len(nrow(targets)),
  parse_gene_records
)

candidates <- dplyr::bind_rows(
  lapply(parsed, function(z) z$variants)
)

gene_qc <- dplyr::bind_rows(
  lapply(parsed, function(z) z$qc)
)

stopifnot(
  nrow(gene_qc) == 360L,
  
  sum(gene_qc$n_retained_records) ==
    nrow(candidates),
  
  sum(gene_qc$n_raw_records) ==
    sum(lengths(raw_records)),
  
  all(
    gene_qc$n_raw_records >=
      gene_qc$n_biallelic_SNVs
  ),
  
  all(
    gene_qc$n_biallelic_SNVs -
      gene_qc$n_duplicate_records ==
      gene_qc$n_retained_records
  )
)

cat("\nCHECK 3: CLINVAR EXTRACTION FLOW\n")

group_qc <- gene_qc %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    n_genes_with_candidates =
      sum(n_retained_records > 0L),
    
    raw_VCF_records = sum(n_raw_records),
    
    biallelic_SNVs =
      sum(n_biallelic_SNVs),
    
    duplicate_records_removed =
      sum(n_duplicate_records),
    
    retained_gene_record_assignments =
      sum(n_retained_records),
    
    .groups = "drop"
  )

print(group_qc, width = Inf)

# ------------------------------------------------------------
# 4. Parse INFO annotations
#
# Split each unique raw INFO string once.
# Preserve exact source values.
# ------------------------------------------------------------

info_fields <- c(
  "ALLELEID",
  "CLNSIG",
  "CLNREVSTAT",
  "CLNSIGCONF",
  "CLNSIGSCV",
  "CLNDN",
  "CLNDISDB",
  "CLNHGVS",
  "CLNVC",
  "CLNVCSO",
  "GENEINFO",
  "MC",
  "ORIGIN",
  "CLNVI",
  "CLNSIGINCL",
  "CLNDNINCL",
  "SCI",
  "SCIREVSTAT",
  "ONC",
  "ONCREVSTAT"
)

stopifnot(
  all(info_fields %in% cv$info_schema$field)
)

parse_info <- function(s) {
  
  tokens <- strsplit(
    s, ";", fixed = TRUE
  )[[1]]
  
  key <- sub("=.*$", "", tokens)
  
  has_value <- grepl(
    "=", tokens, fixed = TRUE
  )
  
  key <- key[has_value]
  
  value <- sub(
    "^[^=]*=", "", tokens[has_value]
  )
  
  stopifnot(!anyDuplicated(key))
  
  result <- rep(
    NA_character_,
    length(info_fields)
  )
  
  names(result) <- info_fields
  
  idx <- match(info_fields, key)
  
  found <- !is.na(idx)
  
  result[found] <- value[idx[found]]
  
  result
}

unique_info <- unique(candidates$info)

info_matrix <- t(vapply(
  unique_info,
  parse_info,
  FUN.VALUE = setNames(
    rep(NA_character_, length(info_fields)),
    info_fields
  )
))

info_table <- tibble::as_tibble(info_matrix)

candidates <- dplyr::bind_cols(
  candidates,
  
  info_table[
    match(candidates$info, unique_info),
    ,
    drop = FALSE
  ]
)

stopifnot(
  !anyNA(candidates$ALLELEID),
  
  all(grepl(
    "^[0-9]+$",
    candidates$ALLELEID
  )),
  
  all(grepl(
    "^[0-9]+$",
    candidates$variation_id
  ))
)

cat("\nCHECK 4: INFO FIELD AVAILABILITY\n")

info_coverage <- dplyr::bind_rows(
  lapply(info_fields, function(f) {
    
    z <- candidates[[f]]
    
    tibble::tibble(
      field = f,
      
      n_available = sum(
        !is.na(z) & z != ""
      ),
      
      n_missing = sum(
        is.na(z) | z == ""
      ),
      
      n_distinct_nonmissing =
        dplyr::n_distinct(
          z[!is.na(z) & z != ""]
        )
    )
  })
)

print(info_coverage, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Audit exact allele identity and overlapping assignments
#
# Do not silently resolve multiple ClinVar records
# associated with one genomic allele.
# ------------------------------------------------------------

unique_records <- candidates %>%
  dplyr::distinct(
    raw_vcf_record,
    .keep_all = TRUE
  )

allele_qc <- unique_records %>%
  dplyr::group_by(variant_id) %>%
  dplyr::summarise(
    n_records = dplyr::n(),
    
    n_variation_ids =
      dplyr::n_distinct(variation_id),
    
    n_allele_ids =
      dplyr::n_distinct(ALLELEID),
    
    .groups = "drop"
  )

allele_collisions <- allele_qc %>%
  dplyr::filter(
    n_records > 1L |
      n_variation_ids > 1L |
      n_allele_ids > 1L
  )

gene_assignments <- candidates %>%
  dplyr::distinct(
    requested_gene,
    requested_transcript,
    group,
    variant_id
  )

multi_gene_alleles <- gene_assignments %>%
  dplyr::count(
    variant_id,
    name = "n_assigned_genes"
  ) %>%
  dplyr::filter(n_assigned_genes > 1L)

identity_summary <- tibble::tibble(
  n_gene_record_assignments = nrow(candidates),
  
  n_unique_VCF_records = nrow(unique_records),
  
  n_unique_genomic_alleles = nrow(allele_qc),
  
  n_unique_gene_allele_assignments =
    nrow(gene_assignments),
  
  n_allele_collisions =
    nrow(allele_collisions),
  
  n_alleles_assigned_to_multiple_genes =
    nrow(multi_gene_alleles)
)

cat("\nCHECK 5: ALLELE IDENTITY RECONCILIATION\n")

print(identity_summary, width = Inf)

if (nrow(allele_collisions) > 0L) {
  
  cat("\nAllele collisions requiring reconciliation:\n")
  
  print(
    utils::head(allele_collisions, 20),
    width = Inf
  )
}

# ------------------------------------------------------------
# 6. Inventory exact clinical classification vocabulary
#
# Count unique source records, rather than duplicated
# assignments to overlapping transcript spans.
#
# No eligibility filtering.
# ------------------------------------------------------------

vocabulary <- dplyr::bind_rows(
  lapply(
    c(
      "CLNSIG",
      "CLNREVSTAT",
      "CLNVC",
      "ORIGIN"
    ),
    
    function(f) {
      
      tibble::tibble(
        field = f,
        value = unique_records[[f]]
      ) %>%
        dplyr::count(
          field, value,
          sort = TRUE
        )
    }
  )
)

cat("\nCHECK 6: CLINVAR ANNOTATION VOCABULARY\n")

print(
  vocabulary %>%
    dplyr::filter(
      field %in% c("CLNSIG", "CLNREVSTAT")
    ),
  n = Inf, width = Inf
)

cat("\nVariant type vocabulary:\n")

print(
  vocabulary %>%
    dplyr::filter(field == "CLNVC"),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 7. Preliminary exact overlap with primary gnomAD pLoFs
#
# This is ANY ClinVar record overlap.
# No P/LP or review-status eligibility assigned.
# ------------------------------------------------------------

primary <- v$primary_plof %>%
  dplyr::select(
    requested_gene,
    requested_transcript,
    group,
    variant_id,
    chrom, pos, ref, alt,
    Consequence,
    LoF,
    AC, AN, AF
  )

stopifnot(
  !anyDuplicated(primary$variant_id),
  
  all(
    primary$variant_id ==
      paste(
        sub("^chr", "", primary$chrom),
        primary$pos,
        primary$ref,
        primary$alt,
        sep = ":"
      )
  )
)

# Allele-only overlap, independent of gene assignment.

allele_present <- primary$variant_id %in%
  allele_qc$variant_id

# Require the same frozen gene and representative transcript.

assignment_index <- gene_assignments %>%
  dplyr::mutate(
    ClinVar_same_transcript_span = TRUE
  )

preliminary_overlap <- primary %>%
  dplyr::left_join(
    assignment_index,
    by = c(
      "requested_gene",
      "requested_transcript",
      "group",
      "variant_id"
    )
  ) %>%
  dplyr::mutate(
    ClinVar_any_allele_record = allele_present,
    
    ClinVar_same_transcript_span =
      dplyr::coalesce(
        ClinVar_same_transcript_span,
        FALSE
      )
  )

stopifnot(
  nrow(preliminary_overlap) == 4394L,
  
  identical(
    preliminary_overlap$variant_id,
    primary$variant_id
  )
)

assignment_discrepancies <- preliminary_overlap %>%
  dplyr::filter(
    ClinVar_any_allele_record !=
      ClinVar_same_transcript_span
  )

cat("\nCHECK 7: PRELIMINARY EXACT ALLELE OVERLAP\n")

overlap_summary <- preliminary_overlap %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_primary_pLoF = dplyr::n(),
    
    n_any_ClinVar_record =
      sum(ClinVar_any_allele_record),
    
    n_same_transcript_span =
      sum(ClinVar_same_transcript_span),
    
    n_without_ClinVar_record =
      sum(!ClinVar_any_allele_record),
    
    .groups = "drop"
  )

print(overlap_summary, width = Inf)

cat(
  "Allele versus transcript-span discrepancies:",
  nrow(assignment_discrepancies),
  "\n"
)

if (nrow(assignment_discrepancies) > 0L) {
  
  print(
    assignment_discrepancies,
    n = Inf, width = Inf
  )
}

# ------------------------------------------------------------
# 8. Inspect frozen consequence annotation resources
#
# Prepare for independent stop-gained and essential
# splice-site classification in subsequent scripts.
# ------------------------------------------------------------

cat("\nCHECK 8: CONSEQUENCE RESOURCE INVENTORY\n")

cat("\nStop-SNV opportunity cache components:\n")
print(names(opp))

cat("\nStop-SNV opportunity dataset fields:\n")
print(names(opp$opportunities))

cat(
  "\nTheoretical stop-SNV opportunities:",
  nrow(opp$opportunities),
  "\n"
)

print(
  utils::head(opp$opportunities, 3),
  width = Inf
)

cat("\nTranscript annotation cache components:\n")
print(names(a))

cat("\nArchived annotation structure:\n")
str(a$annotation, max.level = 1)

cat("\nSelected transcript genomic ranges:\n")
print(utils::head(a$selected_granges, 3))

cat("\nRepresentative transcript architecture fields:\n")
print(names(a$architecture))

cat("\nReconciled clinical gene identifier fields:\n")

print(
  intersect(
    c(
      "gene", "approved_symbol",
      "hgnc_id", "entrez_id",
      "ensembl_id", "transcript"
    ),
    names(clinical$clinical_genes)
  )
)

stopifnot(
  nrow(opp$opportunities) == 180577L,
  nrow(clinical$clinical_genes) == 360L
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_frozen_genes = nrow(targets),
  
  n_gene_intervals_queried =
    length(raw_records),
  
  n_raw_records =
    sum(lengths(raw_records)),
  
  n_candidate_gene_record_assignments =
    nrow(candidates),
  
  n_unique_ClinVar_alleles =
    nrow(allele_qc),
  
  n_allele_collisions =
    nrow(allele_collisions),
  
  n_multi_gene_alleles =
    nrow(multi_gene_alleles),
  
  n_primary_gnomAD_pLoF =
    nrow(preliminary_overlap),
  
  n_primary_pLoF_with_ClinVar_record =
    sum(
      preliminary_overlap$ClinVar_any_allele_record
    ),
  
  n_primary_assignment_discrepancies =
    nrow(assignment_discrepancies),
  
  n_stop_SNV_opportunities =
    nrow(opp$opportunities),
  
  original_caches_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  original_ClinVar_files_unchanged = identical(
    raw_md5,
    unname(tools::md5sum(raw_paths))
  ),
  
  clinical_filtering_performed = FALSE,
  independent_consequence_annotation_performed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$clinvar_candidate_extraction_complete <-
  validation_summary$n_frozen_genes == 360L &
  validation_summary$n_gene_intervals_queried == 360L &
  validation_summary$n_unique_ClinVar_alleles > 0L &
  validation_summary$n_primary_gnomAD_pLoF == 4394L &
  validation_summary$n_primary_assignment_discrepancies == 0L &
  validation_summary$n_stop_SNV_opportunities == 180577L &
  validation_summary$original_caches_unchanged &
  validation_summary$original_ClinVar_files_unchanged

cat("\nCHECK 9: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "13c1_transcript_query_targets.csv" = targets,
  "13c1_gene_extraction_qc.csv" = gene_qc,
  "13c1_group_extraction_qc.csv" = group_qc,
  "13c1_INFO_coverage.csv" = info_coverage,
  "13c1_allele_identity_summary.csv" = identity_summary,
  "13c1_allele_collisions.csv" = allele_collisions,
  "13c1_multi_gene_alleles.csv" = multi_gene_alleles,
  "13c1_classification_vocabulary.csv" = vocabulary,
  "13c1_preliminary_overlap_summary.csv" = overlap_summary,
  "13c1_assignment_discrepancies.csv" = assignment_discrepancies,
  "13c1_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

stopifnot(
  isTRUE(
    validation_summary$clinvar_candidate_extraction_complete
  )
)

# ------------------------------------------------------------
# 10. Save authoritative candidate cache
# ------------------------------------------------------------

OUT <- file.path(
  CACHE, "13_clinvar_transcript_candidates.rds"
)

result <- list(
  release_date = cv$release_date,
  assembly = cv$assembly,
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  raw_resource_provenance = tibble::tibble(
    resource = names(raw_paths),
    path = unname(raw_paths),
    md5 = raw_md5
  ),
  
  targets = targets,
  candidates = candidates,
  gene_assignments = gene_assignments,
  
  gene_qc = gene_qc,
  group_qc = group_qc,
  info_coverage = info_coverage,
  
  allele_qc = allele_qc,
  identity_summary = identity_summary,
  allele_collisions = allele_collisions,
  multi_gene_alleles = multi_gene_alleles,
  
  vocabulary = vocabulary,
  
  preliminary_overlap = preliminary_overlap,
  overlap_summary = overlap_summary,
  assignment_discrepancies =
    assignment_discrepancies,
  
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
cat("CLINVAR CANDIDATE EXTRACTION COMPLETE\n")
cat("============================================\n")

cat("Frozen genes:", nrow(targets), "\n")

cat(
  "Candidate gene-record assignments:",
  nrow(candidates), "\n"
)

cat(
  "Unique ClinVar alleles:",
  nrow(allele_qc), "\n"
)

cat(
  "Allele collisions:",
  nrow(allele_collisions), "\n"
)

cat(
  "Primary gnomAD pLoF SNVs:",
  nrow(preliminary_overlap), "\n"
)

cat(
  "Primary pLoFs with any ClinVar record:",
  sum(preliminary_overlap$ClinVar_any_allele_record),
  "\n"
)

cat(
  "Transcript-span assignment discrepancies:",
  nrow(assignment_discrepancies), "\n"
)

cat("Clinical filtering performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")
cat("Output cache:", OUT, "\n")
