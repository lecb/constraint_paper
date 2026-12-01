
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: VALIDATE ARCHIVED VEP PARSER
#
# Uses cached CHD4 interval only.
# No network requests.
# No final biological filtering.
#
# Explicit package namespaces prevent conflicts with
# Bioconductor and matrixStats functions.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
})

source(
  "scripts/core/06e_parse_archived_vep.R"
)

# ------------------------------------------------------------
# 1. Load preserved raw pilot
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

raw <- readRDS(
  file.path(
    CACHE_DIR,
    "06_archived_vcf_raw_pilot.rds"
  )
)

basic <- raw$basic_variants
records <- raw$raw_records
vep_values <- raw$vep_values
vep_fields <- raw$vep_fields

TARGET_TX <- "ENST00000544040"
TARGET_GENE <- "ENSG00000111642"

stopifnot(
  nrow(basic) == 1938,
  length(records) == 1938,
  length(vep_values) == 1938,
  length(vep_fields) == 46,
  tail(vep_fields, 1) == "LoF_info",
  !any(grepl(",", basic$alt, fixed = TRUE))
)

# ------------------------------------------------------------
# 2. Parser unit tests
# ------------------------------------------------------------

cat("\nCHECK 1: PARSER UNIT TESTS\n")

test_fields <- c(
  "Allele",
  "Feature",
  "LoF_info"
)

# Test 1: Empty trailing field.

test_plain <- parse_vep_value(
  
  "A|ENST000001|",
  
  test_fields,
  
  record_id = "plain_test"
)

stopifnot(
  
  test_plain$n_annotations == 1,
  
  test_plain$n_continuations == 0,
  
  test_plain$annotations[1, "LoF_info"] == "",
  
  test_plain$roundtrip_ok
)

# Test 2: All observed key-value formats.

expected_info <- paste(
  
  c(
    "PERCENTILE:0.99",
    "GERP_DIST:30.977",
    "BP_DIST:23",
    "DIST_FROM_LAST_EXON:-32",
    "50_BP_RULE:FAIL",
    "ANN_ORF:-328.131",
    "MAX_ORF:-152.441"
  ),
  
  collapse = ","
)

test_embedded <- parse_vep_value(
  
  paste0(
    "A|ENST000001|",
    expected_info,
    ",A|ENST000002|"
  ),
  
  test_fields,
  
  record_id = "embedded_comma_test"
)

stopifnot(
  
  test_embedded$n_annotations == 2,
  
  test_embedded$n_continuations == 6,
  
  identical(
    unname(
      test_embedded$annotations[1, "LoF_info"]
    ),
    expected_info
  ),
  
  test_embedded$roundtrip_ok
)

# Test 3: Standalone LOFTEE annotation.

expected_standalone <- paste(
  
  c(
    "PERCENTILE:0.99",
    "GERP_DIST:19.512",
    "BP_DIST:8",
    "DIST_FROM_LAST_EXON:-9",
    "50_BP_RULE:FAIL",
    "PHYLOCSF_TOO_SHORT"
  ),
  
  collapse = ","
)

test_standalone <- parse_vep_value(
  
  paste0(
    "A|ENST000001|",
    expected_standalone,
    ",A|ENST000002|"
  ),
  
  test_fields,
  
  record_id = "standalone_test"
)

stopifnot(
  
  test_standalone$n_annotations == 2,
  
  test_standalone$n_continuations == 5,
  
  identical(
    unname(
      test_standalone$annotations[1, "LoF_info"]
    ),
    expected_standalone
  ),
  
  test_standalone$roundtrip_ok
)

# Test 4: Unknown standalone fragment must fail.

test_bad <- tryCatch(
  
  parse_vep_value(
    
    paste0(
      "A|ENST000001|GERP_DIST:1,",
      "BAD_FRAGMENT"
    ),
    
    test_fields,
    
    record_id = "malformed_test"
  ),
  
  error = function(e) e
)

stopifnot(
  inherits(test_bad, "error")
)

# Test 5: Continuation with empty preceding LoF_info
# must fail.

test_orphan <- tryCatch(
  
  parse_vep_value(
    "A|ENST000001|,BP_DIST:23",
    test_fields,
    record_id = "orphan_test"
  ),
  
  error = function(e) e
)

stopifnot(
  inherits(test_orphan, "error")
)

# Test 6: Standalone continuation without any
# preceding complete annotation must fail.

test_no_previous <- tryCatch(
  
  parse_vep_value(
    "PHYLOCSF_TOO_SHORT",
    test_fields,
    record_id = "no_previous_test"
  ),
  
  error = function(e) e
)

stopifnot(
  inherits(test_no_previous, "error")
)

# Test 7: Missing annotation.

test_missing <- parse_vep_value(
  ".",
  test_fields
)

stopifnot(
  test_missing$n_annotations == 0
)

# Test 8: Named character vector input.

test_named <- parse_vep_value(
  
  value = vep_values[1],
  
  fields = vep_fields,
  
  record_id = "12:6570000:T:A"
)

stopifnot(
  
  test_named$n_annotations == 66,
  
  test_named$n_continuations == 0,
  
  test_named$roundtrip_ok
)

cat("All eight parser unit tests passed.\n")

# ------------------------------------------------------------
# 3. Parse every archived VCF record
# ------------------------------------------------------------

cat("\nCHECK 2: COMPLETE PILOT PARSING\n")

parse_qc <- vector(
  "list",
  length(vep_values)
)

tx_rows <- vector(
  "list",
  length(vep_values)
)

keys <- vector(
  "list",
  length(vep_values)
)

for (i in seq_along(vep_values)) {
  
  variant_id <- paste(
    sub("^chr", "", basic$chrom[i]),
    basic$pos[i],
    basic$ref[i],
    basic$alt[i],
    sep = ":"
  )
  
  result <- parse_vep_value(
    
    value = vep_values[i],
    
    fields = vep_fields,
    
    record_id = variant_id
  )
  
  parse_qc[[i]] <- tibble::tibble(
    
    variant_row = i,
    
    variant_id = variant_id,
    
    n_annotations =
      result$n_annotations,
    
    n_continuations =
      result$n_continuations,
    
    roundtrip_ok =
      result$roundtrip_ok
  )
  
  keys[[i]] <- result$continuation_keys
  
  ann <- result$annotations
  
  if (nrow(ann) == 0) {
    next
  }
  
  # Match the exact representative Ensembl
  # transcript and stable Ensembl gene ID.
  
  feature <- sub(
    "\\.[0-9]+$",
    "",
    ann[, "Feature"]
  )
  
  gene_id <- sub(
    "\\.[0-9]+$",
    "",
    ann[, "Gene"]
  )
  
  keep <-
    
    feature == TARGET_TX &
    
    gene_id == TARGET_GENE &
    
    ann[, "Feature_type"] == "Transcript"
  
  if (!any(keep)) {
    next
  }
  
  target <- tibble::as_tibble(
    ann[keep, , drop = FALSE]
  )
  
  parts <- strsplit(
    records[i],
    "\t",
    fixed = TRUE
  )[[1]]
  
  stopifnot(
    length(parts) >= 8
  )
  
  info <- parts[8]
  
  tx_rows[[i]] <- dplyr::bind_cols(
    
    tibble::tibble(
      
      variant_row = i,
      
      variant_id = variant_id,
      
      chrom = basic$chrom[i],
      
      pos = basic$pos[i],
      
      ref = basic$ref[i],
      
      alt = basic$alt[i],
      
      filter = basic$filter[i],
      
      AC = numeric_info(info, "AC"),
      
      AN = numeric_info(info, "AN"),
      
      AF = numeric_info(info, "AF"),
      
      nhomalt = numeric_info(
        info,
        "nhomalt"
      ),
      
      segdup = has_info_flag(
        info,
        "segdup"
      ),
      
      lcr = has_info_flag(
        info,
        "lcr"
      )
    ),
    
    target
  )
}

parse_qc <- dplyr::bind_rows(parse_qc)

tx <- dplyr::bind_rows(tx_rows)

continuation_keys <- unlist(
  keys,
  use.names = FALSE
)

# ------------------------------------------------------------
# 4. Validate complete reconstruction
# ------------------------------------------------------------

cat("\nParsing summary:\n")

parse_summary <- tibble::tibble(
  
  n_vcf_records =
    nrow(parse_qc),
  
  n_complete_annotations =
    sum(parse_qc$n_annotations),
  
  n_reconstructed_fragments =
    sum(parse_qc$n_continuations),
  
  n_affected_records =
    sum(parse_qc$n_continuations > 0),
  
  n_roundtrip_failures =
    sum(!parse_qc$roundtrip_ok)
)

print(
  parse_summary,
  width = Inf
)

stopifnot(
  
  nrow(parse_qc) == 1938,
  
  sum(parse_qc$n_annotations) == 127935,
  
  sum(parse_qc$n_continuations) == 591,
  
  sum(parse_qc$n_continuations > 0) == 7,
  
  all(parse_qc$roundtrip_ok),
  
  nrow(tx) > 0
)

# ------------------------------------------------------------
# 5. Verify the complete continuation key inventory
# ------------------------------------------------------------

cat("\nCHECK 3: RECOVERED LOFTEE KEYS\n")

expected_keys <- c(
  
  "50_BP_RULE" = 101L,
  
  "BP_DIST" = 101L,
  
  "DIST_FROM_LAST_EXON" = 101L,
  
  "GERP_DIST" = 101L,
  
  "ANN_ORF" = 86L,
  
  "MAX_ORF" = 86L,
  
  "PHYLOCSF_TOO_SHORT" = 15L
)

observed_keys <- table(
  continuation_keys
)

key_qc <- tibble::tibble(
  
  annotation_key =
    names(expected_keys),
  
  expected_n =
    unname(expected_keys),
  
  observed_n =
    as.integer(
      observed_keys[names(expected_keys)]
    )
) %>%
  
  dplyr::mutate(
    
    matches_expected =
      !is.na(observed_n) &
      observed_n == expected_n
  )

print(
  key_qc,
  n = Inf,
  width = Inf
)

stopifnot(
  
  setequal(
    names(observed_keys),
    names(expected_keys)
  ),
  
  all(key_qc$matches_expected),
  
  sum(observed_keys) == 591
)

# ------------------------------------------------------------
# 6. Validate target transcript and allele assignment
# ------------------------------------------------------------

cat("\nCHECK 4: TARGET TRANSCRIPT IDENTITY\n")

identity_qc <- tx %>%
  
  dplyr::summarise(
    
    n_rows = dplyr::n(),
    
    n_unique_variants =
      dplyr::n_distinct(variant_id),
    
    n_duplicate_variant_rows =
      dplyr::n() -
      dplyr::n_distinct(variant_id),
    
    n_wrong_transcripts =
      sum(
        sub("\\.[0-9]+$", "", Feature) !=
          TARGET_TX
      ),
    
    n_wrong_gene_ids =
      sum(
        sub("\\.[0-9]+$", "", Gene) !=
          TARGET_GENE
      ),
    
    n_wrong_gene_symbols =
      sum(SYMBOL != "CHD4"),
    
    n_invalid_allele_numbers =
      sum(
        is.na(ALLELE_NUM) |
          ALLELE_NUM != "1"
      ),
    
    n_invalid_AF =
      sum(
        !is.na(AF) &
          (AF < 0 | AF > 1)
      ),
    
    n_negative_AC =
      sum(
        AC < 0,
        na.rm = TRUE
      ),
    
    n_negative_AN =
      sum(
        AN < 0,
        na.rm = TRUE
      ),
    
    n_AC_gt_AN =
      sum(
        AC > AN,
        na.rm = TRUE
      )
  )

print(
  identity_qc,
  width = Inf
)

stopifnot(
  
  identity_qc$n_wrong_transcripts == 0,
  
  identity_qc$n_wrong_gene_ids == 0,
  
  identity_qc$n_wrong_gene_symbols == 0,
  
  identity_qc$n_invalid_allele_numbers == 0,
  
  identity_qc$n_invalid_AF == 0,
  
  identity_qc$n_negative_AC == 0,
  
  identity_qc$n_negative_AN == 0,
  
  identity_qc$n_AC_gt_AN == 0,
  
  identity_qc$n_duplicate_variant_rows == 0
)

# ------------------------------------------------------------
# 7. Identify pLoF consequence categories
#
# Retain both HC and LC annotations.
# No permanent biological eligibility rules yet.
# ------------------------------------------------------------

PLOF_CSQS <- c(
  "stop_gained",
  "frameshift_variant",
  "splice_acceptor_variant",
  "splice_donor_variant"
)

has_plof_term <- function(x) {
  
  if (is.na(x) || !nzchar(x)) {
    return(FALSE)
  }
  
  terms <- strsplit(
    x,
    "&",
    fixed = TRUE
  )[[1]]
  
  any(terms %in% PLOF_CSQS)
}

tx <- tx %>%
  
  dplyr::mutate(
    
    is_plof_consequence =
      vapply(
        Consequence,
        has_plof_term,
        logical(1),
        USE.NAMES = FALSE
      ),
    
    is_HC =
      !is.na(LoF) &
      LoF == "HC",
    
    is_LC =
      !is.na(LoF) &
      LoF == "LC",
    
    sequencing_pass =
      filter == "PASS",
    
    positive_AC =
      !is.na(AC) &
      AC > 0,
    
    is_SNV =
      nchar(ref) == 1 &
      nchar(alt) == 1 &
      ref %in% c("A", "C", "G", "T") &
      alt %in% c("A", "C", "G", "T") &
      ref != alt,
    
    loftee_flagged =
      !is.na(LoF_flags) &
      nzchar(LoF_flags) &
      LoF_flags != "."
  )

cat("\nCHECK 5: ARCHIVED LOFTEE CLASSIFICATIONS\n")

loftee_qc <- tx %>%
  
  dplyr::filter(
    
    is_plof_consequence |
      is_HC |
      is_LC
  ) %>%
  
  dplyr::count(
    Consequence,
    LoF,
    LoF_filter,
    LoF_flags,
    filter,
    sort = TRUE
  )

print(
  loftee_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Inspect reconstructed target-transcript annotations
# ------------------------------------------------------------

affected_rows <- parse_qc$variant_row[
  parse_qc$n_continuations > 0
]

recovered <- tx %>%
  
  dplyr::filter(
    variant_row %in% affected_rows
  ) %>%
  
  dplyr::select(
    variant_id,
    filter,
    Feature,
    Consequence,
    HGVSc,
    HGVSp,
    CDS_position,
    Protein_position,
    ENSP,
    EXON,
    LoF,
    LoF_filter,
    LoF_flags,
    LoF_info
  )

cat("\nCHECK 6: RECOVERED CHD4 ANNOTATIONS\n")

print(
  recovered,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 9. Provisional variant counts
# ------------------------------------------------------------

cat("\nCHECK 7: PROVISIONAL VARIANT COUNTS\n")

variant_summary <- tx %>%
  
  dplyr::summarise(
    
    n_transcript_rows =
      dplyr::n(),
    
    n_unique_variants =
      dplyr::n_distinct(variant_id),
    
    n_plof_consequences =
      sum(is_plof_consequence),
    
    n_HC =
      sum(
        is_plof_consequence &
          is_HC
      ),
    
    n_LC =
      sum(
        is_plof_consequence &
          is_LC
      ),
    
    n_HC_pass_positive =
      sum(
        is_plof_consequence &
          is_HC &
          sequencing_pass &
          positive_AC
      ),
    
    n_HC_pass_SNV =
      sum(
        is_plof_consequence &
          is_HC &
          sequencing_pass &
          positive_AC &
          is_SNV
      ),
    
    n_LC_pass_positive =
      sum(
        is_plof_consequence &
          is_LC &
          sequencing_pass &
          positive_AC
      )
  )

print(
  variant_summary,
  width = Inf
)

# ------------------------------------------------------------
# 10. Save validated parser outputs
# ------------------------------------------------------------

outputs <- list(
  
  "06_archived_vep_parser_qc.csv" =
    parse_qc,
  
  "06_archived_vep_parser_summary.csv" =
    parse_summary,
  
  "06_archived_vep_continuation_key_qc.csv" =
    key_qc,
  
  "06_archived_vep_identity_qc.csv" =
    identity_qc,
  
  "06_archived_vep_loftee_qc.csv" =
    loftee_qc,
  
  "06_archived_vep_recovered_annotations.csv" =
    recovered,
  
  "06_archived_vcf_transcript_pilot.csv" =
    tx
)

for (nm in names(outputs)) {
  
  readr::write_csv(
    
    outputs[[nm]],
    
    file.path(
      QC_DIR,
      nm
    )
  )
}

saveRDS(
  
  list(
    
    source = raw$source,
    
    region = raw$region,
    
    vep_fields = vep_fields,
    
    transcript_annotations = tx,
    
    parse_qc = parse_qc,
    
    parse_summary = parse_summary,
    
    continuation_keys = continuation_keys,
    
    continuation_key_qc = key_qc,
    
    identity_qc = identity_qc,
    
    loftee_qc = loftee_qc,
    
    variant_summary = variant_summary
  ),
  
  file.path(
    CACHE_DIR,
    "06_archived_vep_validated_pilot.rds"
  )
)

stopifnot(
  
  all(
    file.exists(
      file.path(
        QC_DIR,
        names(outputs)
      )
    )
  ),
  
  file.exists(
    file.path(
      CACHE_DIR,
      "06_archived_vep_validated_pilot.rds"
    )
  )
)

cat("\n============================================\n")
cat("ARCHIVED VEP PARSER VALIDATION COMPLETE\n")
cat("============================================\n")

cat("\nQC outputs:", QC_DIR, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
