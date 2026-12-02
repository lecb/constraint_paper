
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11d2: RECOVER ARCHIVED POPULATION ANNOTATIONS
#
# Recover INFO annotations from original Module 06
# raw candidate VCF records.
#
# No remote retrieval.
# No new variant selection.
# No biological hypothesis tests.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(tidyr)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
QC <- file.path(BASE, "qc")

RAW <- file.path(
  BASE, "raw", "gnomad_v4.1_full_population"
)

INPUTS <- c(
  variants = file.path(
    CACHE, "06_constraint_aligned_variants_final.rds"
  ),
  candidates = file.path(
    CACHE, "06_archived_full_population_candidates.rds"
  ),
  header = file.path(
    RAW, "headers", "chr1_vcf_header.txt"
  )
)

OUT <- file.path(
  CACHE, "11_archived_population_annotations.rds"
)

dir.create(
  QC, recursive = TRUE, showWarnings = FALSE
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

stopifnot(
  input_md5[3] ==
    "d38fb87ae21d49996a1c669d6adcfec7"
)

v <- readRDS(INPUTS[["variants"]])
candidates <- readRDS(INPUTS[["candidates"]])

stopifnot(
  nrow(v$primary_plof) == 4394L,
  nrow(v$primary_synonymous) == 213775L,
  length(candidates$checkpoint_paths) == 360L,
  length(candidates$manifests) == 360L
)

checkpoint_paths <- unname(
  candidates$checkpoint_paths
)

stopifnot(
  all(file.exists(checkpoint_paths)),
  !anyDuplicated(checkpoint_paths)
)

checkpoint_md5_before <- unname(
  tools::md5sum(checkpoint_paths)
)

# ------------------------------------------------------------
# 1. Frozen observed allele inventory
# ------------------------------------------------------------

target_fields <- c(
  "requested_gene",
  "requested_transcript",
  "group",
  "variant_id",
  "chrom", "pos", "ref", "alt",
  "AC", "AN", "AF", "nhomalt",
  "segdup", "lcr",
  "Consequence", "LoF_flags",
  "median_depth"
)

targets <- dplyr::bind_rows(
  
  v$primary_plof %>%
    dplyr::select(dplyr::all_of(target_fields)) %>%
    dplyr::mutate(variant_class = "pLoF"),
  
  v$primary_synonymous %>%
    dplyr::select(dplyr::all_of(target_fields)) %>%
    dplyr::mutate(variant_class = "Synonymous")
  
) %>%
  dplyr::rename(
    gene = requested_gene,
    transcript = requested_transcript,
    frozen_AC = AC,
    frozen_AN = AN,
    frozen_AF = AF,
    frozen_nhomalt = nhomalt
  )

make_key <- function(chrom, pos, ref, alt) {
  
  paste(
    sub("^chr", "", chrom),
    pos, ref, alt,
    sep = ":"
  )
}

targets$allele_key <- with(
  targets,
  make_key(chrom, pos, ref, alt)
)

stopifnot(
  nrow(targets) == 218169L,
  !anyDuplicated(targets$allele_key),
  all(targets$allele_key == targets$variant_id),
  all(targets$chrom %in% paste0("chr", 1:22))
)

targets_by_gene <- split(
  targets, targets$gene
)

cat("\nCHECK 1: FROZEN ALLELE INVENTORY\n")

print(
  targets %>%
    dplyr::count(
      variant_class, group,
      name = "n_alleles"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 2. Parse authoritative header definitions
# ------------------------------------------------------------

header <- readLines(
  INPUTS[["header"]],
  warn = FALSE
)

info_lines <- grep(
  "^##INFO=<ID=",
  header,
  value = TRUE
)

info_schema <- tibble::tibble(
  field = sub(
    "^##INFO=<ID=([^,]+),.*$",
    "\\1", info_lines
  ),
  number = sub(
    "^##INFO=<ID=[^,]+,Number=([^,]+),.*$",
    "\\1", info_lines
  ),
  type = sub(
    "^##INFO=<ID=[^,]+,Number=[^,]+,Type=([^,]+),.*$",
    "\\1", info_lines
  ),
  definition = info_lines
)

stopifnot(
  nrow(info_schema) == 413L,
  !anyDuplicated(info_schema$field)
)

ancestries <- c(
  "afr", "amr", "asj", "eas", "fin",
  "mid", "nfe", "sas", "remaining"
)

metrics <- c("AC", "AN", "AF", "nhomalt")

family_fields <- function(suffixes) {
  
  unlist(
    lapply(
      suffixes,
      function(s) paste0(metrics, "_", s)
    ),
    use.names = FALSE
  )
}

frequency_fields <- unique(c(
  metrics,
  family_fields(ancestries),
  family_fields("raw"),
  family_fields("non_ukb"),
  family_fields("non_ukb_raw"),
  family_fields(paste0("non_ukb_", ancestries)),
  family_fields(c("grpmax", "grpmax_non_ukb")),
  "grpmax",
  "grpmax_non_ukb"
))

quality_fields <- c(
  "ab_hist_alt_bin_freq",
  "dp_hist_all_bin_freq",
  "dp_hist_all_n_larger",
  "dp_hist_alt_bin_freq",
  "dp_hist_alt_n_larger",
  "gq_hist_all_bin_freq",
  "gq_hist_alt_bin_freq",
  "inbreeding_coeff"
)

# Retain available filtering-frequency fields without
# assuming the precise set of names beforehand.

faf_fields <- grep(
  "^faf",
  info_schema$field,
  value = TRUE
)

requested_fields <- unique(c(
  frequency_fields,
  quality_fields,
  faf_fields
))

stopifnot(
  all(requested_fields %in% info_schema$field)
)

selected_schema <- info_schema[
  match(requested_fields, info_schema$field),
  ,
  drop = FALSE
]

stopifnot(
  all(selected_schema$number %in% c("A", "1")),
  all(
    selected_schema$type %in%
      c("Integer", "Float", "String", "Character")
  )
)

numeric_fields <- selected_schema$field[
  selected_schema$type %in% c("Integer", "Float")
]

integer_fields <- selected_schema$field[
  selected_schema$type == "Integer"
]

cat("\nCHECK 2: SELECTED INFO FIELD INVENTORY\n")

print(
  selected_schema %>%
    dplyr::count(type, number),
  width = Inf
)

cat("\nFrequency fields:", length(frequency_fields), "\n")
cat("Quality fields:", length(quality_fields), "\n")
cat("FAF fields:", length(faf_fields), "\n")
cat("Total selected fields:", length(requested_fields), "\n")

# ------------------------------------------------------------
# 3. Strict INFO parser
#
# Split on semicolons, not commas.
# Missing fields and explicit "." remain missing.
# Preserve strings for histogram annotations.
# ------------------------------------------------------------

parse_info <- function(info_string) {
  
  tokens <- strsplit(
    info_string, ";", fixed = TRUE
  )[[1]]
  
  has_value <- grepl(
    "=", tokens, fixed = TRUE
  )
  
  tokens <- tokens[has_value]
  
  keys <- sub("=.*$", "", tokens)
  values <- sub("^[^=]*=", "", tokens)
  
  selected <- keys %in% requested_fields
  
  keys <- keys[selected]
  values <- values[selected]
  
  stopifnot(!anyDuplicated(keys))
  
  out <- rep(
    NA_character_,
    length(requested_fields)
  )
  
  names(out) <- requested_fields
  
  out[match(keys, requested_fields)] <- values
  
  out[out %in% c("", ".")] <- NA_character_
  
  out
}

convert_info <- function(z) {
  
  for (field in numeric_fields) {
    
    old <- z[[field]]
    
    new <- suppressWarnings(
      as.numeric(old)
    )
    
    invalid <- !is.na(old) & !is.finite(new)
    
    if (any(invalid)) {
      stop(
        "Invalid numeric INFO field: ",
        field,
        " | Example: ",
        old[which(invalid)[1]]
      )
    }
    
    z[[field]] <- new
  }
  
  for (field in integer_fields) {
    
    value <- z[[field]]
    valid <- !is.na(value)
    
    stopifnot(
      all(value[valid] >= 0),
      all(value[valid] == floor(value[valid]))
    )
  }
  
  z
}

# ------------------------------------------------------------
# 4. Recover each gene's original raw records
# ------------------------------------------------------------

recover_checkpoint <- function(path) {
  
  cp <- readRDS(path)
  
  stopifnot(
    isTRUE(cp$complete),
    is.character(cp$raw_candidate_records),
    identical(cp$manifest$release, "4.1"),
    identical(cp$manifest$dataset, "exomes"),
    identical(cp$manifest$reference, "GRCh38")
  )
  
  gene <- cp$manifest$gene
  transcript <- cp$manifest$transcript
  
  raw <- cp$raw_candidate_records
  
  target <- targets_by_gene[[gene]]
  
  if (is.null(target)) {
    target <- targets[0, , drop = FALSE]
  }
  
  stopifnot(
    all(target$transcript == transcript)
  )
  
  if (nrow(target) == 0L) {
    
    return(list(
      annotations = NULL,
      qc = tibble::tibble(
        gene = gene,
        transcript = transcript,
        n_raw_records = length(raw),
        n_targets = 0L,
        n_recovered = 0L,
        n_duplicate_records = 0L,
        n_missing_targets = 0L,
        n_filter_disagreements = 0L,
        complete = TRUE
      )
    ))
  }
  
  parts <- strsplit(
    raw, "\t", fixed = TRUE
  )
  
  stopifnot(
    all(lengths(parts) >= 8L)
  )
  
  # Construct exact allele keys without parsing VEP.
  
  keys <- vapply(
    parts,
    function(z) {
      make_key(z[1], z[2], z[4], z[5])
    },
    character(1)
  )
  
  keep <- keys %in% target$allele_key
  
  selected_parts <- parts[keep]
  selected_keys <- keys[keep]
  
  # Duplicate raw records must agree on selected INFO
  # and FILTER values before deduplication.
  
  info <- vapply(
    selected_parts,
    function(z) z[8],
    character(1)
  )
  
  filters <- vapply(
    selected_parts,
    function(z) z[7],
    character(1)
  )
  
  if (length(info) == 0L) {
    stop("No target records recovered for ", gene)
  }
  
  parsed <- t(
    vapply(
      info,
      parse_info,
      FUN.VALUE = setNames(
        rep(
          NA_character_,
          length(requested_fields)
        ),
        requested_fields
      )
    )
  )
  
  annotations <- tibble::as_tibble(parsed)
  
  annotations$allele_key <- selected_keys
  annotations$vcf_filter <- filters
  
  n_before <- nrow(annotations)
  
  annotations <- dplyr::distinct(annotations)
  
  # Non-identical records for the same allele are
  # considered unresolved, rather than choosing one.
  
  stopifnot(
    !anyDuplicated(annotations$allele_key)
  )
  
  n_duplicates <- n_before - nrow(annotations)
  
  missing_targets <- setdiff(
    target$allele_key,
    annotations$allele_key
  )
  
  if (length(missing_targets)) {
    
    print(missing_targets)
    
    stop(
      "Missing frozen alleles in checkpoint: ",
      gene
    )
  }
  
  stopifnot(
    nrow(annotations) == nrow(target)
  )
  
  annotations <- convert_info(annotations)
  
  result <- target %>%
    dplyr::left_join(
      annotations,
      by = "allele_key"
    )
  
  filter_disagreements <- sum(
    result$vcf_filter != "PASS"
  )
  
  stopifnot(filter_disagreements == 0L)
  
  qc <- tibble::tibble(
    gene = gene,
    transcript = transcript,
    n_raw_records = length(raw),
    n_targets = nrow(target),
    n_recovered = nrow(result),
    n_duplicate_records = n_duplicates,
    n_missing_targets = length(missing_targets),
    n_filter_disagreements = filter_disagreements,
    complete = TRUE
  )
  
  list(
    annotations = result,
    qc = qc
  )
}

# ------------------------------------------------------------
# 5. Process all archived checkpoints
# ------------------------------------------------------------

results <- vector(
  "list", length(checkpoint_paths)
)

for (i in seq_along(checkpoint_paths)) {
  
  results[[i]] <- recover_checkpoint(
    checkpoint_paths[i]
  )
  
  if (i %% 25L == 0L ||
      i == length(checkpoint_paths)) {
    
    cat(
      "Checkpoints processed:",
      i, "/", length(checkpoint_paths),
      "\n"
    )
  }
}

population <- dplyr::bind_rows(
  lapply(results, function(z) z$annotations)
)

checkpoint_qc <- dplyr::bind_rows(
  lapply(results, function(z) z$qc)
)

stopifnot(
  nrow(checkpoint_qc) == 360L,
  !anyDuplicated(checkpoint_qc$gene),
  all(checkpoint_qc$complete),
  nrow(population) == 218169L,
  !anyDuplicated(population$allele_key),
  setequal(
    population$allele_key,
    targets$allele_key
  ),
  sum(checkpoint_qc$n_missing_targets) == 0L
)

# Restore the exact original target ordering.

population <- population[
  match(
    targets$allele_key,
    population$allele_key
  ),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    population$allele_key,
    targets$allele_key
  )
)

cat("\nCHECK 3: CHECKPOINT RECOVERY\n")

print(
  tibble::tibble(
    n_checkpoints = nrow(checkpoint_qc),
    n_complete = sum(checkpoint_qc$complete),
    n_raw_records = sum(checkpoint_qc$n_raw_records),
    n_targets = sum(checkpoint_qc$n_targets),
    n_recovered = sum(checkpoint_qc$n_recovered),
    n_missing = sum(checkpoint_qc$n_missing_targets),
    n_duplicates_removed =
      sum(checkpoint_qc$n_duplicate_records)
  ),
  width = Inf
)

rm(results)
invisible(gc())

# ------------------------------------------------------------
# 6. Independently reconcile original overall frequencies
# ------------------------------------------------------------

stopifnot(
  !anyNA(population[metrics])
)

population <- population %>%
  dplyr::mutate(
    AC_exact = AC == frozen_AC,
    AN_exact = AN == frozen_AN,
    AF_exact = AF == frozen_AF,
    nhomalt_exact = nhomalt == frozen_nhomalt
  )

global_reconciliation <- population %>%
  dplyr::group_by(variant_class, group) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    n_AC_exact = sum(AC_exact),
    n_AN_exact = sum(AN_exact),
    n_AF_exact = sum(AF_exact),
    n_nhomalt_exact = sum(nhomalt_exact),
    maximum_AF_difference =
      max(abs(AF - frozen_AF)),
    .groups = "drop"
  )

cat("\nCHECK 4: GLOBAL FREQUENCY RECONCILIATION\n")

print(
  global_reconciliation,
  n = Inf,
  width = Inf
)

stopifnot(
  all(population$AC_exact),
  all(population$AN_exact),
  all(population$AF_exact),
  all(population$nhomalt_exact)
)

# ------------------------------------------------------------
# 7. Missingness inventory
#
# Absence of an INFO field is not interpreted as zero.
# ------------------------------------------------------------

missingness <- dplyr::bind_rows(
  lapply(
    split(population, population$variant_class),
    function(z) {
      
      tibble::tibble(
        variant_class = z$variant_class[1],
        field = requested_fields,
        n_variants = nrow(z),
        n_missing = vapply(
          z[requested_fields],
          function(y) sum(is.na(y)),
          integer(1)
        )
      )
    }
  )
) %>%
  dplyr::mutate(
    proportion_missing = n_missing / n_variants
  )

cat("\nCHECK 5: CORE FREQUENCY FIELD MISSINGNESS\n")

print(
  missingness %>%
    dplyr::filter(
      field %in% c(
        metrics,
        family_fields(ancestries),
        family_fields("raw"),
        family_fields("non_ukb"),
        "grpmax",
        "AF_grpmax"
      ),
      n_missing > 0L
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 8. Validate count and frequency families
#
# AF is rounded in the original VCF.
# Use relative tolerance for AC/AN comparisons.
# ------------------------------------------------------------

family_qc <- function(z, suffix) {
  
  field <- function(metric) {
    
    if (suffix == "") metric
    else paste0(metric, "_", suffix)
  }
  
  ac <- z[[field("AC")]]
  an <- z[[field("AN")]]
  af <- z[[field("AF")]]
  hom <- z[[field("nhomalt")]]
  
  complete_counts <- (
    !is.na(ac) &
      !is.na(an) &
      !is.na(hom)
  )
  
  af_evaluable <- (
    !is.na(ac) &
      !is.na(an) &
      !is.na(af) &
      an > 0
  )
  
  calculated <- ac[af_evaluable] /
    an[af_evaluable]
  
  difference <- abs(
    calculated - af[af_evaluable]
  )
  
  tolerance <- 1e-12 +
    1e-5 * abs(calculated)
  
  tibble::tibble(
    family = ifelse(
      suffix == "", "Overall", suffix
    ),
    n_variants = nrow(z),
    n_complete_counts = sum(complete_counts),
    n_AF_evaluable = sum(af_evaluable),
    n_AC_above_AN = sum(
      ac > an, na.rm = TRUE
    ),
    n_invalid_homozygote_counts = sum(
      2 * hom > ac, na.rm = TRUE
    ),
    n_invalid_AF = sum(
      af < 0 | af > 1, na.rm = TRUE
    ),
    n_AF_disagreements = sum(
      difference > tolerance
    ),
    maximum_AF_difference =
      if (length(difference)) {
        max(difference)
      } else {
        NA_real_
      }
  )
}

family_suffixes <- c(
  "",
  ancestries,
  "raw",
  "non_ukb",
  "non_ukb_raw",
  paste0("non_ukb_", ancestries),
  "grpmax",
  "grpmax_non_ukb"
)

frequency_qc <- dplyr::bind_rows(
  lapply(
    family_suffixes,
    function(s) family_qc(population, s)
  )
)

cat("\nCHECK 6: FREQUENCY FAMILY VALIDATION\n")

print(frequency_qc, n = Inf, width = Inf)

stopifnot(
  all(frequency_qc$n_AC_above_AN == 0L),
  all(
    frequency_qc$n_invalid_homozygote_counts == 0L
  ),
  all(frequency_qc$n_invalid_AF == 0L)
)

# ------------------------------------------------------------
# 9. Reconcile ancestry sums against overall counts
#
# Missing components remain missing.
# Non-zero discrepancies are retained for inspection.
# ------------------------------------------------------------

sum_family <- function(z, metric, prefix = "") {
  
  columns <- paste0(
    metric, "_", prefix, ancestries
  )
  
  mat <- as.matrix(z[columns])
  
  rowSums(mat, na.rm = FALSE)
}

population$ancestry_AC_sum <- sum_family(
  population, "AC"
)

population$ancestry_AN_sum <- sum_family(
  population, "AN"
)

population$ancestry_nhomalt_sum <- sum_family(
  population, "nhomalt"
)

population$non_ukb_ancestry_AC_sum <- sum_family(
  population, "AC", "non_ukb_"
)

population$non_ukb_ancestry_AN_sum <- sum_family(
  population, "AN", "non_ukb_"
)

population$non_ukb_ancestry_nhomalt_sum <- sum_family(
  population, "nhomalt", "non_ukb_"
)

sum_spec <- tibble::tribble(
  ~total, ~ancestry_sum,
  
  "AC", "ancestry_AC_sum",
  "AN", "ancestry_AN_sum",
  "nhomalt", "ancestry_nhomalt_sum",
  
  "AC_non_ukb", "non_ukb_ancestry_AC_sum",
  "AN_non_ukb", "non_ukb_ancestry_AN_sum",
  "nhomalt_non_ukb", "non_ukb_ancestry_nhomalt_sum"
)

ancestry_reconciliation <- dplyr::bind_rows(
  lapply(seq_len(nrow(sum_spec)), function(i) {
    
    total <- population[[sum_spec$total[i]]]
    summed <- population[[sum_spec$ancestry_sum[i]]]
    
    delta <- summed - total
    
    tibble::tibble(
      variant_class = population$variant_class,
      metric = sum_spec$total[i],
      evaluable = !is.na(delta),
      difference = delta
    ) %>%
      dplyr::group_by(variant_class, metric) %>%
      dplyr::summarise(
        n_variants = dplyr::n(),
        n_evaluable = sum(evaluable),
        n_missing = sum(!evaluable),
        n_exact = sum(difference == 0, na.rm = TRUE),
        n_nonzero_difference = sum(
          difference != 0, na.rm = TRUE
        ),
        maximum_absolute_difference =
          if (any(evaluable)) {
            max(abs(difference), na.rm = TRUE)
          } else {
            NA_real_
          },
        .groups = "drop"
      )
  })
)

cat("\nCHECK 7: ANCESTRY SUM RECONCILIATION\n")

print(
  ancestry_reconciliation,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 10. Raw / adjusted and non-UKB count consistency
#
# Report discrepancies rather than silently repairing them.
# ------------------------------------------------------------

count_consistency <- population %>%
  dplyr::group_by(variant_class) %>%
  dplyr::summarise(
    n_variants = dplyr::n(),
    
    n_raw_AC_below_adjusted = sum(
      AC_raw < AC, na.rm = TRUE
    ),
    
    n_raw_AN_below_adjusted = sum(
      AN_raw < AN, na.rm = TRUE
    ),
    
    n_raw_hom_below_adjusted = sum(
      nhomalt_raw < nhomalt, na.rm = TRUE
    ),
    
    n_non_ukb_AC_above_overall = sum(
      AC_non_ukb > AC, na.rm = TRUE
    ),
    
    n_non_ukb_AN_above_overall = sum(
      AN_non_ukb > AN, na.rm = TRUE
    ),
    
    n_non_ukb_hom_above_overall = sum(
      nhomalt_non_ukb > nhomalt, na.rm = TRUE
    ),
    
    .groups = "drop"
  )

cat("\nCHECK 8: RAW AND NON-UKB COUNT CONSISTENCY\n")

print(count_consistency, width = Inf)

# ------------------------------------------------------------
# 11. Validate published grpmax annotations
#
# Compare against the specific reported ancestry family.
# Do not assume all ancestry groups are grpmax-eligible.
# ------------------------------------------------------------

check_grpmax <- function(z, non_ukb = FALSE) {
  
  suffix <- if (non_ukb) "_non_ukb" else ""
  prefix <- if (non_ukb) "non_ukb_" else ""
  
  label <- z[[paste0("grpmax", suffix)]]
  
  present <- !is.na(label)
  recognised <- present & label %in% ancestries
  
  matches <- rep(NA, nrow(z))
  
  for (anc in ancestries) {
    
    idx <- which(
      !is.na(label) & label == anc
    )
    
    if (!length(idx)) next
    
    matches[idx] <-
      z[[paste0("AC_grpmax", suffix)]][idx] ==
      z[[paste0("AC_", prefix, anc)]][idx] &
      z[[paste0("AN_grpmax", suffix)]][idx] ==
      z[[paste0("AN_", prefix, anc)]][idx] &
      z[[paste0("nhomalt_grpmax", suffix)]][idx] ==
      z[[paste0("nhomalt_", prefix, anc)]][idx] &
      abs(
        z[[paste0("AF_grpmax", suffix)]][idx] -
          z[[paste0("AF_", prefix, anc)]][idx]
      ) <= 1e-12
  }
  
  tibble::tibble(
    dataset = if (non_ukb) {
      "Non_UKB"
    } else {
      "Overall"
    },
    
    n_variants = nrow(z),
    n_grpmax_present = sum(present),
    n_grpmax_missing = sum(!present),
    n_recognised_labels = sum(recognised),
    n_unrecognised_labels = sum(
      present & !recognised
    ),
    n_evaluable_matches = sum(!is.na(matches)),
    n_exact_matches = sum(matches, na.rm = TRUE),
    n_disagreements = sum(!matches, na.rm = TRUE)
  )
}

grpmax_qc <- dplyr::bind_rows(
  check_grpmax(population),
  check_grpmax(population, non_ukb = TRUE)
)

cat("\nCHECK 9: PUBLISHED GRPMAX RECONCILIATION\n")

print(grpmax_qc, width = Inf)

cat("\nPublished grpmax labels:\n")

print(
  population %>%
    dplyr::count(
      variant_class,
      grpmax,
      name = "n_variants"
    ),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 12. Recover primary pLoF homozygote annotations
#
# Descriptive inventory only.
# ------------------------------------------------------------

homozygotes <- population %>%
  dplyr::filter(
    variant_class == "pLoF",
    nhomalt > 0
  )

stopifnot(
  nrow(homozygotes) == 3L,
  setequal(
    homozygotes$gene,
    c("JAK1", "VCP", "CDK12")
  ),
  all(homozygotes$group == "Background")
)

cat("\nCHECK 10: PRIMARY HOMOZYGOTE INVENTORY\n")

print(
  homozygotes %>%
    dplyr::select(
      gene, variant_id, Consequence,
      AC, AN, AF, nhomalt,
      AC_raw, AN_raw, nhomalt_raw,
      grpmax, AF_grpmax,
      AC_non_ukb,
      nhomalt_non_ukb
    ),
  n = Inf,
  width = Inf
)

homozygote_ancestry <- dplyr::bind_rows(
  lapply(ancestries, function(anc) {
    
    tibble::tibble(
      gene = homozygotes$gene,
      variant_id = homozygotes$variant_id,
      ancestry = anc,
      AC = homozygotes[[paste0("AC_", anc)]],
      AN = homozygotes[[paste0("AN_", anc)]],
      AF = homozygotes[[paste0("AF_", anc)]],
      nhomalt =
        homozygotes[[paste0("nhomalt_", anc)]]
    )
  })
) %>%
  dplyr::arrange(gene, ancestry)

cat("\nCHECK 11: HOMOZYGOTE ANCESTRY INVENTORY\n")

print(
  homozygote_ancestry,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 13. Verify all original inputs remain unchanged
# ------------------------------------------------------------

checkpoint_md5_after <- unname(
  tools::md5sum(checkpoint_paths)
)

checkpoints_unchanged <- identical(
  checkpoint_md5_before,
  checkpoint_md5_after
)

inputs_unchanged <- identical(
  unname(tools::md5sum(INPUTS)),
  input_md5
)

stopifnot(
  checkpoints_unchanged,
  inputs_unchanged
)

checkpoint_provenance <- tibble::tibble(
  path = checkpoint_paths,
  md5 = checkpoint_md5_before
)

# ------------------------------------------------------------
# 14. Final recovery validation
#
# Recovery completeness is distinct from downstream
# ancestry-analysis eligibility.
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_checkpoints = nrow(checkpoint_qc),
  n_complete_checkpoints =
    sum(checkpoint_qc$complete),
  n_frozen_target_alleles = nrow(targets),
  n_recovered_alleles = nrow(population),
  
  n_primary_plof = sum(
    population$variant_class == "pLoF"
  ),
  
  n_primary_synonymous = sum(
    population$variant_class == "Synonymous"
  ),
  
  n_exact_AC = sum(population$AC_exact),
  n_exact_AN = sum(population$AN_exact),
  n_exact_AF = sum(population$AF_exact),
  n_exact_nhomalt = sum(population$nhomalt_exact),
  
  n_selected_INFO_fields =
    length(requested_fields),
  
  n_ancestry_groups = length(ancestries),
  
  n_primary_homozygous_variants =
    nrow(homozygotes),
  
  n_frequency_families_with_AF_disagreements =
    sum(frequency_qc$n_AF_disagreements > 0L),
  
  n_ancestry_sum_disagreements =
    sum(ancestry_reconciliation$n_nonzero_difference),
  
  n_grpmax_disagreements =
    sum(grpmax_qc$n_disagreements),
  
  original_inputs_unchanged =
    inputs_unchanged,
  
  original_checkpoints_unchanged =
    checkpoints_unchanged,
  
  remote_retrieval_performed = FALSE,
  gene_membership_changed = FALSE,
  hypothesis_tests_performed = FALSE
)

validation_summary$population_annotation_recovery_complete <-
  validation_summary$n_complete_checkpoints == 360L &
  validation_summary$n_recovered_alleles == 218169L &
  validation_summary$n_exact_AC == 218169L &
  validation_summary$n_exact_AN == 218169L &
  validation_summary$n_exact_AF == 218169L &
  validation_summary$n_exact_nhomalt == 218169L &
  validation_summary$n_primary_homozygous_variants == 3L &
  validation_summary$original_inputs_unchanged &
  validation_summary$original_checkpoints_unchanged

stopifnot(
  isTRUE(
    validation_summary$population_annotation_recovery_complete
  )
)

cat("\nCHECK 12: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 15. Save QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "11d2_selected_INFO_schema.csv" = selected_schema,
  "11d2_checkpoint_provenance.csv" = checkpoint_provenance,
  "11d2_checkpoint_recovery.csv" = checkpoint_qc,
  "11d2_global_frequency_reconciliation.csv" =
    global_reconciliation,
  "11d2_frequency_missingness.csv" = missingness,
  "11d2_frequency_family_qc.csv" = frequency_qc,
  "11d2_ancestry_sum_reconciliation.csv" =
    ancestry_reconciliation,
  "11d2_raw_non_ukb_consistency.csv" =
    count_consistency,
  "11d2_grpmax_reconciliation.csv" = grpmax_qc,
  "11d2_homozygote_ancestry_inventory.csv" =
    homozygote_ancestry,
  "11d2_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

# ------------------------------------------------------------
# 16. Save authoritative population annotation cache
# ------------------------------------------------------------

result <- list(
  release = "4.1",
  dataset = "exomes",
  reference = "GRCh38",
  
  analytical_population = paste(
    "4394 frozen primary pLoF SNVs;",
    "213775 frozen synonymous SNVs."
  ),
  
  retrieval_method = paste(
    "Exact allele matching to locally preserved",
    "raw VCF records from Module 06."
  ),
  
  missingness_definition = paste(
    "Absent or explicitly missing INFO values",
    "retained as NA; never assigned zero."
  ),
  
  ancestry_groups = ancestries,
  
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  checkpoint_provenance = checkpoint_provenance,
  info_schema = info_schema,
  selected_schema = selected_schema,
  
  annotations = population,
  
  checkpoint_qc = checkpoint_qc,
  global_reconciliation = global_reconciliation,
  missingness = missingness,
  frequency_qc = frequency_qc,
  ancestry_reconciliation = ancestry_reconciliation,
  count_consistency = count_consistency,
  grpmax_qc = grpmax_qc,
  
  homozygotes = homozygotes,
  homozygote_ancestry = homozygote_ancestry,
  
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("ARCHIVED POPULATION ANNOTATION RECOVERY COMPLETE\n")
cat("============================================\n")

cat("Original checkpoints processed: 360\n")
cat("Frozen observed alleles recovered: 218169\n")
cat("Primary pLoF SNVs: 4394\n")
cat("Primary synonymous SNVs: 213775\n")
cat("Overall AC reconciliation: 218169/218169\n")
cat("Overall AN reconciliation: 218169/218169\n")
cat("Overall AF reconciliation: 218169/218169\n")
cat("Overall homozygote reconciliation: 218169/218169\n")
cat("Original checkpoints unchanged: TRUE\n")
cat("Remote retrieval performed: FALSE\n")
cat("Hypothesis tests performed: FALSE\n")

cat("\nOutput cache:\n")
cat(OUT, "\n")
