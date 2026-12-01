
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: PILOT TRANSCRIPT-SPECIFIC VARIANT EXTRACTION
#
# Pilot genes:
#   CHD4
#   KMT2C
#   HDAC4
#
# Diagnostic extraction only.
# No final variant filtering.
# No historical files overwritten.
# ============================================================

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(dplyr)
  library(tibble)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
QC_DIR <- file.path(BASE_DIR, "qc")

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_pilot"
)

dir.create(
  RAW_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

API <- "https://gnomad.broadinstitute.org/api"

DATASET <- "gnomad_r4"
REFERENCE <- "GRCh38"

PLOF_CSQS <- c(
  "stop_gained",
  "frameshift_variant",
  "splice_donor_variant",
  "splice_acceptor_variant"
)

# ------------------------------------------------------------
# 2. Load authoritative population and API schema
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_gene_features.rds"
  )
)

api_audit <- readRDS(
  file.path(
    CACHE_DIR,
    "06_gnomad_api_schema_audit.rds"
  )
)

schema <- api_audit$schema

pilot <- d %>%
  filter(
    gene %in% c(
      "CHD4",
      "KMT2C",
      "HDAC4"
    )
  ) %>%
  select(
    gene,
    group,
    transcript,
    cds_length,
    loeuf,
    oe_lof,
    plof_obs,
    syn_obs
  )

stopifnot(
  nrow(pilot) == 3,
  !anyDuplicated(pilot$gene),
  !anyDuplicated(pilot$transcript)
)

# ------------------------------------------------------------
# 3. GraphQL caller
#
# Retry transient network and server errors.
# Preserve all final raw responses.
# ------------------------------------------------------------

gql <- function(
    query,
    variables = NULL,
    output_file,
    max_tries = 4
) {
  
  body <- list(query = query)
  
  if (!is.null(variables)) {
    body$variables <- variables
  }
  
  for (attempt in seq_len(max_tries)) {
    
    res <- tryCatch(
      
      httr::POST(
        API,
        
        encode = "json",
        
        body = body,
        
        httr::accept_json(),
        
        httr::user_agent(
          "constraint-paper-research/2.0"
        ),
        
        httr::timeout(180)
      ),
      
      error = function(e) e
    )
    
    if (inherits(res, "error")) {
      
      message(
        "Network error: ",
        conditionMessage(res)
      )
      
      if (attempt == max_tries) {
        stop(conditionMessage(res))
      }
      
      Sys.sleep(2^attempt)
      next
    }
    
    status <- httr::status_code(res)
    
    txt <- httr::content(
      res,
      as = "text",
      encoding = "UTF-8"
    )
    
    writeLines(
      txt,
      output_file,
      useBytes = TRUE
    )
    
    if (
      status %in% c(
        429, 500, 502, 503, 504
      ) &&
      attempt < max_tries
    ) {
      
      message(
        "Transient HTTP error ",
        status,
        "; retrying."
      )
      
      Sys.sleep(2^attempt)
      next
    }
    
    js <- tryCatch(
      
      jsonlite::fromJSON(
        txt,
        simplifyVector = FALSE
      ),
      
      error = function(e) NULL
    )
    
    if (
      status != 200 ||
      is.null(js) ||
      !is.null(js$errors)
    ) {
      
      if (!is.null(js$errors)) {
        print(js$errors)
      }
      
      stop(
        "GraphQL query unsuccessful. ",
        "HTTP status: ", status,
        ". Raw response: ", output_file
      )
    }
    
    return(
      list(
        status = status,
        data = js$data,
        
        retrieved_utc = format(
          Sys.time(),
          tz = "UTC",
          usetz = TRUE
        )
      )
    )
  }
  
  stop("Maximum retry attempts exceeded.")
}

# ------------------------------------------------------------
# 4. Schema helpers
#
# Identify available scalar fields instead of
# guessing undocumented field names.
# ------------------------------------------------------------

get_type <- function(type_name) {
  
  hits <- Filter(
    
    function(x) {
      identical(x$name, type_name)
    },
    
    schema$types
  )
  
  if (length(hits) != 1) {
    return(NULL)
  }
  
  hits[[1]]
}

unwrap_type <- function(x) {
  
  while (
    !is.null(x) &&
    is.null(x$name)
  ) {
    x <- x$ofType
  }
  
  x
}

scalar_fields <- function(type_name) {
  
  obj <- get_type(type_name)
  
  if (
    is.null(obj) ||
    length(obj$fields) == 0
  ) {
    return(character())
  }
  
  fields <- Filter(
    
    function(f) {
      
      underlying <- unwrap_type(
        f$type
      )
      
      if (is.null(underlying)) {
        return(FALSE)
      }
      
      underlying$kind %in%
        c("SCALAR", "ENUM") &&
        length(f$args) == 0
    },
    
    obj$fields
  )
  
  vapply(
    fields,
    function(f) f$name,
    character(1)
  )
}

cat("\nCHECK 1: AVAILABLE METADATA FIELDS\n")

metadata_fields <- scalar_fields(
  "BrowserMetadata"
)

print(metadata_fields)

cat("\nCHECK 2: AVAILABLE CONSTRAINT FIELDS\n")

constraint_fields <- scalar_fields(
  "GnomadConstraint"
)

print(constraint_fields)

cat("\nCHECK 3: STRUCTURED TRANSCRIPT ANNOTATION\n")

tc_fields <- scalar_fields(
  "TranscriptConsequence"
)

print(tc_fields)

# ------------------------------------------------------------
# 5. Browser metadata
# ------------------------------------------------------------

metadata_result <- NULL

if (length(metadata_fields) > 0) {
  
  metadata_query <- paste0(
    
    "query BrowserMetadataAudit { meta { ",
    
    paste(
      metadata_fields,
      collapse = " "
    ),
    
    " } }"
  )
  
  metadata_result <- tryCatch(
    
    gql(
      query = metadata_query,
      
      output_file = file.path(
        RAW_DIR,
        "browser_metadata.json"
      )
    ),
    
    error = function(e) {
      
      message(
        "Metadata query failed: ",
        conditionMessage(e)
      )
      
      NULL
    }
  )
}

cat("\nCHECK 4: BROWSER METADATA RESPONSE\n")

if (!is.null(metadata_result)) {
  
  print(metadata_result$data$meta)
  
} else {
  
  cat(
    "Release metadata not established.\n"
  )
}

# ------------------------------------------------------------
# 6. Construct transcript-specific variant query
#
# Keep legacy flat annotation fields AND structured
# transcript consequence fields where available.
# ------------------------------------------------------------

constraint_selection <- ""

if (length(constraint_fields) > 0) {
  
  constraint_selection <- paste0(
    
    "gnomad_constraint { ",
    
    paste(
      constraint_fields,
      collapse = " "
    ),
    
    " }"
  )
}

tc_selection <- ""

if (length(tc_fields) > 0) {
  
  tc_selection <- paste0(
    
    "transcript_consequence { ",
    
    paste(
      tc_fields,
      collapse = " "
    ),
    
    " }"
  )
}

variant_query <- paste0(
  
  '
query TranscriptPilot(
  $transcript_id: String!,
  $reference_genome: ReferenceGenomeId!,
  $dataset: DatasetId!
) {

  transcript(
    transcript_id: $transcript_id,
    reference_genome: $reference_genome
  ) {

    transcript_id
    transcript_version
    gene_id
    reference_genome
    chrom
    start
    stop
    strand
  ',
  
  constraint_selection,
  
  '
    variants(dataset: $dataset) {

      variant_id
      reference_genome
      chrom
      pos
      ref
      alt

      gene_id
      gene_symbol
      transcript_id
      transcript_version

      consequence
      hgvsc
      hgvsp

      lof
      lof_filter
      lof_flags

      flags
  ',
  
  tc_selection,
  
  '
      exome {
        ac
        an
        af
        homozygote_count
        hemizygote_count
        filters
        flags
      }

      genome {
        ac
        an
        af
        homozygote_count
        hemizygote_count
        filters
        flags
      }

      joint {
        ac
        an
        homozygote_count
        hemizygote_count
        filters
      }
    }
  }
}
'
)

writeLines(
  variant_query,
  file.path(
    RAW_DIR,
    "pilot_graphql_query.txt"
  )
)

# ------------------------------------------------------------
# 7. Safe extraction helpers
#
# Missing values are not silently converted to zero.
# NULL filters remain distinguishable from empty
# filter lists.
# ------------------------------------------------------------

get_chr <- function(x) {
  
  if (
    is.null(x) ||
    length(x) == 0
  ) {
    return(NA_character_)
  }
  
  paste(
    unlist(
      x,
      use.names = FALSE
    ),
    collapse = ";"
  )
}

get_num <- function(x) {
  
  if (
    is.null(x) ||
    length(x) != 1
  ) {
    return(NA_real_)
  }
  
  suppressWarnings(
    as.numeric(x)
  )
}

get_list_text <- function(x) {
  
  if (is.null(x)) {
    return(NA_character_)
  }
  
  if (length(x) == 0) {
    return("")
  }
  
  paste(
    unlist(
      x,
      use.names = FALSE
    ),
    collapse = ";"
  )
}

transcript_base <- function(x) {
  
  sub(
    "\\.[0-9]+$",
    "",
    x
  )
}

# ------------------------------------------------------------
# 8. Fetch and preserve one transcript response
# ------------------------------------------------------------

fetch_transcript <- function(target) {
  
  gene <- target$gene[[1]]
  
  tx <- target$transcript[[1]]
  
  message(
    "[FETCH] ",
    gene,
    " | ",
    tx
  )
  
  response <- gql(
    
    query = variant_query,
    
    variables = list(
      
      transcript_id = tx,
      
      reference_genome =
        REFERENCE,
      
      dataset = DATASET
    ),
    
    output_file = file.path(
      RAW_DIR,
      paste0(
        gene,
        "_",
        tx,
        ".json"
      )
    )
  )
  
  tr <- response$data$transcript
  
  if (is.null(tr)) {
    
    stop(
      "Transcript not found: ",
      tx
    )
  }
  
  stopifnot(
    identical(
      transcript_base(
        get_chr(tr$transcript_id)
      ),
      transcript_base(tx)
    ),
    
    identical(
      get_chr(tr$reference_genome),
      REFERENCE
    )
  )
  
  vv <- tr$variants
  
  if (is.null(vv)) {
    stop("NULL variant response for ", tx)
  }
  
  meta <- tibble(
    
    gene = gene,
    
    requested_transcript = tx,
    
    returned_transcript =
      get_chr(tr$transcript_id),
    
    transcript_version =
      get_chr(tr$transcript_version),
    
    returned_gene_id =
      get_chr(tr$gene_id),
    
    reference_genome =
      get_chr(tr$reference_genome),
    
    chrom = get_chr(tr$chrom),
    
    start = get_num(tr$start),
    
    stop = get_num(tr$stop),
    
    strand = get_chr(tr$strand),
    
    n_variant_rows = length(vv),
    
    dataset = DATASET,
    
    retrieved_utc =
      response$retrieved_utc
  )
  
  dat <- bind_rows(
    
    lapply(vv, function(v) {
      
      tibble(
        
        requested_gene = gene,
        
        requested_transcript = tx,
        
        requested_group =
          target$group[[1]],
        
        variant_id =
          get_chr(v$variant_id),
        
        reference_genome =
          get_chr(v$reference_genome),
        
        chrom = get_chr(v$chrom),
        
        pos = get_num(v$pos),
        
        ref = get_chr(v$ref),
        
        alt = get_chr(v$alt),
        
        gene_symbol =
          get_chr(v$gene_symbol),
        
        gene_id =
          get_chr(v$gene_id),
        
        transcript_id =
          get_chr(v$transcript_id),
        
        transcript_version =
          get_chr(v$transcript_version),
        
        consequence =
          get_chr(v$consequence),
        
        hgvsc = get_chr(v$hgvsc),
        
        hgvsp = get_chr(v$hgvsp),
        
        lof = get_chr(v$lof),
        
        lof_filter =
          get_chr(v$lof_filter),
        
        lof_flags =
          get_chr(v$lof_flags),
        
        flags =
          get_list_text(v$flags),
        
        structured_tc_json =
          if (
            is.null(
              v$transcript_consequence
            )
          ) {
            
            NA_character_
            
          } else {
            
            as.character(
              jsonlite::toJSON(
                v$transcript_consequence,
                auto_unbox = TRUE,
                null = "null"
              )
            )
          },
        
        exome_present =
          !is.null(v$exome),
        
        exome_ac =
          get_num(v$exome$ac),
        
        exome_an =
          get_num(v$exome$an),
        
        exome_af =
          get_num(v$exome$af),
        
        exome_hom =
          get_num(
            v$exome$homozygote_count
          ),
        
        exome_hemi =
          get_num(
            v$exome$hemizygote_count
          ),
        
        exome_filters =
          get_list_text(
            v$exome$filters
          ),
        
        exome_flags =
          get_list_text(
            v$exome$flags
          ),
        
        genome_present =
          !is.null(v$genome),
        
        genome_ac =
          get_num(v$genome$ac),
        
        genome_an =
          get_num(v$genome$an),
        
        genome_af =
          get_num(v$genome$af),
        
        genome_hom =
          get_num(
            v$genome$homozygote_count
          ),
        
        genome_hemi =
          get_num(
            v$genome$hemizygote_count
          ),
        
        genome_filters =
          get_list_text(
            v$genome$filters
          ),
        
        genome_flags =
          get_list_text(
            v$genome$flags
          ),
        
        joint_present =
          !is.null(v$joint),
        
        joint_ac =
          get_num(v$joint$ac),
        
        joint_an =
          get_num(v$joint$an),
        
        joint_hom =
          get_num(
            v$joint$homozygote_count
          ),
        
        joint_hemi =
          get_num(
            v$joint$hemizygote_count
          ),
        
        joint_filters =
          get_list_text(
            v$joint$filters
          )
      )
    })
  )
  
  list(
    metadata = meta,
    variants = dat,
    constraint = tr$gnomad_constraint
  )
}

# ------------------------------------------------------------
# 9. Run the three-transcript pilot
# ------------------------------------------------------------

pilot_results <- vector(
  "list",
  nrow(pilot)
)

names(pilot_results) <- pilot$gene

for (i in seq_len(nrow(pilot))) {
  
  pilot_results[[i]] <-
    fetch_transcript(
      pilot[i, , drop = FALSE]
    )
  
  Sys.sleep(1)
}

pilot_meta <- bind_rows(
  
  lapply(
    pilot_results,
    function(x) x$metadata
  )
)

v <- bind_rows(
  
  lapply(
    pilot_results,
    function(x) x$variants
  )
)

stopifnot(
  nrow(pilot_meta) == 3,
  
  nrow(v) ==
    sum(pilot_meta$n_variant_rows),
  
  nrow(v) > 0
)

# ------------------------------------------------------------
# 10. Provisional annotation QC
#
# These variables describe annotations only.
# They do NOT define the final analytical subset.
# ------------------------------------------------------------

has_plof_consequence <- function(x) {
  
  if (is.na(x)) {
    return(FALSE)
  }
  
  terms <- trimws(
    unlist(
      strsplit(
        tolower(x),
        "[,;&|]"
      )
    )
  )
  
  any(terms %in% PLOF_CSQS)
}

v <- v %>%
  
  mutate(
    
    transcript_match =
      !is.na(transcript_id) &
      
      transcript_base(transcript_id) ==
      transcript_base(
        requested_transcript
      ),
    
    gene_match =
      !is.na(gene_symbol) &
      gene_symbol == requested_gene,
    
    valid_allele =
      
      !is.na(chrom) &
      
      is.finite(pos) &
      pos > 0 &
      
      !is.na(ref) &
      nzchar(ref) &
      
      !is.na(alt) &
      nzchar(alt),
    
    genomic_key = if_else(
      
      valid_allele,
      
      paste(
        sub(
          "^chr",
          "",
          chrom
        ),
        
        pos,
        ref,
        alt,
        sep = ":"
      ),
      
      NA_character_
    ),
    
    is_plof_consequence =
      vapply(
        consequence,
        has_plof_consequence,
        logical(1)
      ),
    
    lof_hc =
      !is.na(lof) &
      toupper(lof) == "HC",
    
    lof_lc =
      !is.na(lof) &
      toupper(lof) == "LC",
    
    provisional_hc_plof =
      
      transcript_match &
      gene_match &
      valid_allele &
      is_plof_consequence &
      lof_hc
  )

# ------------------------------------------------------------
# 11. Transcript and allele identity QC
# ------------------------------------------------------------

identity_qc <- v %>%
  
  group_by(
    requested_gene,
    requested_transcript
  ) %>%
  
  summarise(
    
    n_rows = n(),
    
    n_unique_alleles =
      n_distinct(
        genomic_key,
        na.rm = TRUE
      ),
    
    n_duplicate_allele_rows =
      sum(!is.na(genomic_key)) -
      n_unique_alleles,
    
    n_transcript_matches =
      sum(transcript_match),
    
    n_transcript_missing =
      sum(is.na(transcript_id)),
    
    n_transcript_nonmatching =
      sum(
        !is.na(transcript_id) &
          !transcript_match
      ),
    
    n_gene_matches =
      sum(gene_match),
    
    n_invalid_alleles =
      sum(!valid_allele),
    
    n_wrong_reference =
      sum(
        !is.na(reference_genome) &
          reference_genome != REFERENCE
      ),
    
    n_missing_reference =
      sum(is.na(reference_genome)),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 12. Provisional pLoF classification
# ------------------------------------------------------------

plof_qc <- v %>%
  
  group_by(requested_gene) %>%
  
  summarise(
    
    n_rows = n(),
    
    n_plof_consequence_rows =
      sum(is_plof_consequence),
    
    n_hc_plof_rows =
      sum(
        is_plof_consequence &
          lof_hc
      ),
    
    n_lc_plof_rows =
      sum(
        is_plof_consequence &
          lof_lc
      ),
    
    n_plof_without_confidence =
      sum(
        is_plof_consequence &
          !lof_hc &
          !lof_lc
      ),
    
    n_provisional_hc_unique =
      n_distinct(
        
        genomic_key[
          provisional_hc_plof
        ],
        
        na.rm = TRUE
      ),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 13. Frequency completeness
#
# No manual summation of exome and genome AC.
# Joint values are retained as supplied.
# ------------------------------------------------------------

frequency_qc <- v %>%
  
  filter(provisional_hc_plof) %>%
  
  group_by(requested_gene) %>%
  
  summarise(
    
    n_hc_rows = n(),
    
    n_exome_records =
      sum(exome_present),
    
    n_genome_records =
      sum(genome_present),
    
    n_joint_records =
      sum(joint_present),
    
    n_exome_ac_missing =
      sum(is.na(exome_ac)),
    
    n_genome_ac_missing =
      sum(is.na(genome_ac)),
    
    n_joint_ac_missing =
      sum(is.na(joint_ac)),
    
    n_joint_an_missing =
      sum(is.na(joint_an)),
    
    n_joint_hom_missing =
      sum(is.na(joint_hom)),
    
    n_joint_hemi_missing =
      sum(is.na(joint_hemi)),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 14. Inspect actual QC filter values
#
# Keep missing and empty values separate.
# Do not assume the filter semantics yet.
# ------------------------------------------------------------

filter_qc <- bind_rows(
  
  v %>%
    filter(provisional_hc_plof) %>%
    transmute(
      requested_gene,
      dataset = "Exome",
      present = exome_present,
      filters = exome_filters
    ),
  
  v %>%
    filter(provisional_hc_plof) %>%
    transmute(
      requested_gene,
      dataset = "Genome",
      present = genome_present,
      filters = genome_filters
    ),
  
  v %>%
    filter(provisional_hc_plof) %>%
    transmute(
      requested_gene,
      dataset = "Joint",
      present = joint_present,
      filters = joint_filters
    )
  
) %>%
  
  mutate(
    
    filters = case_when(
      
      is.na(filters) ~
        "[NULL]",
      
      filters == "" ~
        "[EMPTY]",
      
      TRUE ~ filters
    )
  ) %>%
  
  count(
    dataset,
    present,
    filters,
    name = "n_rows"
  ) %>%
  
  arrange(
    dataset,
    desc(n_rows)
  )

# ------------------------------------------------------------
# 15. Provisional comparison with frozen constraint counts
#
# NOT expected to match exactly.
# No final PASS, frequency or constraint-specific
# filtering has been applied.
# ------------------------------------------------------------

reconciliation <- pilot %>%
  
  select(
    gene,
    transcript,
    loeuf,
    oe_lof,
    plof_obs
  ) %>%
  
  left_join(
    
    plof_qc,
    
    by = c(
      "gene" = "requested_gene"
    )
  ) %>%
  
  mutate(
    
    difference_from_constraint =
      
      n_provisional_hc_unique -
      plof_obs
  )

# ------------------------------------------------------------
# 16. Preserve diagnostic outputs
# ------------------------------------------------------------

write_csv(
  pilot_meta,
  file.path(
    QC_DIR,
    "06_pilot_transcript_metadata.csv"
  )
)

write_csv(
  identity_qc,
  file.path(
    QC_DIR,
    "06_pilot_identity_qc.csv"
  )
)

write_csv(
  plof_qc,
  file.path(
    QC_DIR,
    "06_pilot_plof_qc.csv"
  )
)

write_csv(
  frequency_qc,
  file.path(
    QC_DIR,
    "06_pilot_frequency_qc.csv"
  )
)

write_csv(
  filter_qc,
  file.path(
    QC_DIR,
    "06_pilot_filter_qc.csv"
  )
)

write_csv(
  reconciliation,
  file.path(
    QC_DIR,
    "06_pilot_constraint_reconciliation.csv"
  )
)

write_csv(
  v,
  file.path(
    RAW_DIR,
    "pilot_transcript_variants.csv"
  )
)

saveRDS(
  
  list(
    
    source = API,
    
    dataset = DATASET,
    
    reference = REFERENCE,
    
    query = variant_query,
    
    metadata = metadata_result,
    
    pilot = pilot,
    
    transcript_metadata = pilot_meta,
    
    variants = v,
    
    raw_results = pilot_results,
    
    identity_qc = identity_qc,
    
    plof_qc = plof_qc,
    
    frequency_qc = frequency_qc,
    
    filter_qc = filter_qc,
    
    reconciliation = reconciliation
  ),
  
  file.path(
    CACHE_DIR,
    "06_pilot_transcript_variants.rds"
  )
)

# ------------------------------------------------------------
# 17. Console diagnostic outputs
# ------------------------------------------------------------

cat("\nCHECK 5: RETURNED TRANSCRIPT METADATA\n")

print(
  pilot_meta,
  width = Inf
)

cat("\nCHECK 6: LIVE CONSTRAINT METRICS\n")

for (g in names(pilot_results)) {
  
  cat("\nGENE:", g, "\n")
  
  print(
    pilot_results[[g]]$constraint
  )
}

cat("\nCHECK 7: TRANSCRIPT AND VARIANT IDENTITY\n")

print(
  identity_qc,
  width = Inf
)

cat("\nCHECK 8: PROVISIONAL pLoF COUNTS\n")

print(
  plof_qc,
  width = Inf
)

cat("\nCHECK 9: FREQUENCY COMPLETENESS\n")

print(
  frequency_qc,
  width = Inf
)

cat("\nCHECK 10: OBSERVED FILTER VALUES\n")

print(
  filter_qc,
  n = Inf,
  width = Inf
)

cat("\nCHECK 11: CONSTRAINT COUNT RECONCILIATION\n")

print(
  reconciliation %>%
    
    select(
      gene,
      transcript,
      plof_obs,
      n_provisional_hc_unique,
      difference_from_constraint
    ),
  
  width = Inf
)

cat("\nCHECK 12: pLoF CONSEQUENCE AND CONFIDENCE\n")

v %>%
  
  filter(is_plof_consequence) %>%
  
  count(
    requested_gene,
    consequence,
    lof,
    sort = TRUE
  ) %>%
  
  print(
    n = Inf,
    width = Inf
  )

cat("\nCHECK 13: LOFTEE FILTERS AND FLAGS\n")

v %>%
  
  filter(is_plof_consequence) %>%
  
  count(
    lof,
    lof_filter,
    lof_flags,
    sort = TRUE
  ) %>%
  
  print(
    n = 50,
    width = Inf
  )

cat("\nCHECK 14: STRUCTURED ANNOTATION EXAMPLES\n")

v %>%
  
  filter(provisional_hc_plof) %>%
  
  group_by(requested_gene) %>%
  
  slice_head(n = 2) %>%
  
  ungroup() %>%
  
  select(
    requested_gene,
    variant_id,
    transcript_id,
    consequence,
    lof,
    hgvsc,
    hgvsp,
    structured_tc_json
  ) %>%
  
  print(
    n = Inf,
    width = Inf
  )

cat("\n============================================\n")
cat("PILOT TRANSCRIPT EXTRACTION COMPLETE\n")
cat("============================================\n")

cat("\nRaw responses:", RAW_DIR, "\n")
cat("QC outputs:", QC_DIR, "\n")

# END OF SCRIPT
