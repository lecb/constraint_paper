
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: TEST ARCHIVED GNOMAD V4.1 VCF ACCESS
#
# Small targeted extraction only.
# No full chromosome download.
# No additional packages.
# ============================================================

suppressPackageStartupMessages({
  library(Rsamtools)
  library(VariantAnnotation)
  library(GenomicRanges)
  library(IRanges)
  library(httr)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

RAW_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gnomad_v4.1_pilot"
)

CACHE_DIR <- file.path(
  BASE_DIR,
  "cache"
)

QC_DIR <- file.path(
  BASE_DIR,
  "qc"
)

dir.create(
  RAW_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Archived release-specific source
# ------------------------------------------------------------

VCF_URL <- paste0(
  "https://storage.googleapis.com/",
  "gcp-public-data--gnomad/",
  "release/4.1/vcf/exomes/",
  "gnomad.exomes.v4.1.sites.chr12.vcf.bgz"
)

INDEX_URL <- paste0(
  VCF_URL,
  ".tbi"
)

INDEX_LOCAL <- file.path(
  RAW_DIR,
  "gnomad.exomes.v4.1.sites.chr12.vcf.bgz.tbi"
)

# ------------------------------------------------------------
# 3. Package versions
# ------------------------------------------------------------

cat("\nCHECK 1: PACKAGE VERSIONS\n")

pkgs <- c(
  "Rsamtools",
  "VariantAnnotation",
  "GenomicRanges",
  "IRanges"
)

for (p in pkgs) {
  
  cat(
    p,
    as.character(packageVersion(p)),
    "\n"
  )
}

# ------------------------------------------------------------
# 4. Download only the small Tabix index
# ------------------------------------------------------------

cat("\nCHECK 2: DOWNLOAD TABIX INDEX\n")

res <- httr::GET(
  INDEX_URL,
  
  httr::write_disk(
    INDEX_LOCAL,
    overwrite = TRUE
  ),
  
  httr::timeout(60)
)

httr::stop_for_status(res)

stopifnot(
  file.exists(INDEX_LOCAL),
  file.info(INDEX_LOCAL)$size > 0
)

cat(
  "Index size:",
  file.info(INDEX_LOCAL)$size,
  "bytes\n"
)

cat(
  "Index MD5:",
  tools::md5sum(INDEX_LOCAL),
  "\n"
)

# ------------------------------------------------------------
# 5. Open remote VCF
# ------------------------------------------------------------

cat("\nCHECK 3: OPEN REMOTE VCF\n")

tbx <- Rsamtools::TabixFile(
  file = VCF_URL,
  index = INDEX_LOCAL
)

open(tbx)

cat("Remote Tabix file opened successfully.\n")

# ------------------------------------------------------------
# 6. Inspect VCF header
# ------------------------------------------------------------

cat("\nCHECK 4: VCF HEADER\n")

header <- Rsamtools::headerTabix(tbx)

cat("\nHeader structure:\n")

str(
  header,
  max.level = 1
)

cat("\nAvailable chromosome names:\n")

seqs <- Rsamtools::seqnamesTabix(tbx)

print(seqs)

header_lines <- header$header

stopifnot(
  length(header_lines) > 0
)

writeLines(
  header_lines,
  file.path(
    RAW_DIR,
    "chr12_vcf_header.txt"
  )
)

cat("\nSource and reference metadata:\n")

print(
  grep(
    "^##(fileformat|source|reference|VEP|vep|gnomad)",
    header_lines,
    value = TRUE
  )
)

# ------------------------------------------------------------
# 7. Inspect INFO field definitions
# ------------------------------------------------------------

cat("\nCHECK 5: VCF INFO ANNOTATIONS\n")

info_lines <- grep(
  "^##INFO=",
  header_lines,
  value = TRUE
)

info_ids <- sub(
  "^##INFO=<ID=([^,>]+).*$",
  "\\1",
  info_lines
)

cat(
  "Number of INFO fields:",
  length(info_ids),
  "\n"
)

cat("\nRelevant INFO fields:\n")

print(
  info_ids[
    grepl(
      paste(
        "^AC$",
        "^AN$",
        "^AF$",
        "vep",
        "csq",
        "lof",
        "depth",
        "coverage",
        "median",
        "segdup",
        "lcr",
        "hom",
        "hemi",
        sep = "|"
      ),
      
      info_ids,
      
      ignore.case = TRUE
    )
  ]
)

cat("\nVCF FILTER definitions:\n")

print(
  grep(
    "^##FILTER=",
    header_lines,
    value = TRUE
  )
)

# ------------------------------------------------------------
# 8. Inspect VEP consequence schema
# ------------------------------------------------------------

cat("\nCHECK 6: VEP ANNOTATION FORMAT\n")

vep_header <- info_lines[
  grepl(
    "^##INFO=<ID=(vep|CSQ),",
    info_lines,
    ignore.case = TRUE
  )
]

print(vep_header)

if (length(vep_header) != 1) {
  
  close(tbx)
  
  stop(
    "Unable to identify a unique VEP INFO field."
  )
}

vep_id <- sub(
  "^##INFO=<ID=([^,>]+).*$",
  "\\1",
  vep_header
)

if (!grepl("Format:", vep_header, fixed = TRUE)) {
  
  close(tbx)
  
  stop(
    "VEP annotation format not identified."
  )
}

format_string <- sub(
  "^.*Format:\\s*",
  "",
  vep_header,
  perl = TRUE
)

format_string <- sub(
  '">\\s*$',
  "",
  format_string
)

vep_fields <- trimws(
  strsplit(
    format_string,
    "|",
    fixed = TRUE
  )[[1]]
)

print(
  data.frame(
    index = seq_along(vep_fields),
    field = vep_fields
  ),
  row.names = FALSE
)

required_fields <- c(
  "Allele",
  "Consequence",
  "Gene",
  "Feature",
  "LoF",
  "LoF_filter",
  "LoF_flags"
)

cat("\nRequired transcript annotation fields:\n")

print(
  data.frame(
    field = required_fields,
    available =
      required_fields %in% vep_fields
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Define a small genomic interval
#
# CHD4 terminal coding region:
# Includes positions identified in the live pilot.
# ------------------------------------------------------------

cat("\nCHECK 7: TARGETED GENOMIC INTERVAL\n")

chromosome <- if ("chr12" %in% seqs) {
  
  "chr12"
  
} else if ("12" %in% seqs) {
  
  "12"
  
} else {
  
  close(tbx)
  
  stop("Chromosome 12 not found in index.")
}

region <- GRanges(
  seqnames = chromosome,
  
  ranges = IRanges(
    start = 6570000,
    end = 6572000
  )
)

print(region)

# ------------------------------------------------------------
# 10. Extract only the specified interval
# ------------------------------------------------------------

cat("\nCHECK 8: REMOTE INTERVAL EXTRACTION\n")

records <- Rsamtools::scanTabix(
  tbx,
  param = region
)[[1]]

close(tbx)

cat(
  "Number of retrieved VCF rows:",
  length(records),
  "\n"
)

stopifnot(
  length(records) > 0
)

cat(
  "Uncompressed record size:",
  round(
    sum(nchar(records, type = "bytes")) /
      1024^2,
    3
  ),
  "MB\n"
)

# ------------------------------------------------------------
# 11. Parse basic variant fields
# ------------------------------------------------------------

record_parts <- strsplit(
  records,
  "\t",
  fixed = TRUE
)

stopifnot(
  all(lengths(record_parts) >= 8)
)

basic <- data.frame(
  
  chrom = vapply(
    record_parts,
    `[`,
    character(1),
    1
  ),
  
  pos = as.integer(
    vapply(
      record_parts,
      `[`,
      character(1),
      2
    )
  ),
  
  ref = vapply(
    record_parts,
    `[`,
    character(1),
    4
  ),
  
  alt = vapply(
    record_parts,
    `[`,
    character(1),
    5
  ),
  
  filter = vapply(
    record_parts,
    `[`,
    character(1),
    7
  ),
  
  stringsAsFactors = FALSE
)

cat("\nCHECK 9: FIRST TEN VARIANTS\n")

print(
  head(basic, 10),
  row.names = FALSE
)

cat("\nObserved FILTER categories:\n")

print(
  table(
    basic$filter,
    useNA = "ifany"
  )
)

cat("\nMultiallelic records:\n")

print(
  sum(
    grepl(
      ",",
      basic$alt,
      fixed = TRUE
    )
  )
)

# ------------------------------------------------------------
# 12. Inspect transcript-specific VEP entries
# ------------------------------------------------------------

get_info_value <- function(info, field) {
  
  entries <- strsplit(
    info,
    ";",
    fixed = TRUE
  )[[1]]
  
  prefix <- paste0(
    field,
    "="
  )
  
  hit <- entries[
    startsWith(entries, prefix)
  ]
  
  if (length(hit) != 1) {
    
    return(NA_character_)
  }
  
  substring(
    hit,
    nchar(prefix) + 1
  )
}

info_values <- vapply(
  record_parts,
  `[`,
  character(1),
  8
)

vep_values <- vapply(
  
  info_values,
  
  get_info_value,
  
  character(1),
  
  field = vep_id
)

target <- "ENST00000544040"

tx_entries <- list()

for (i in seq_along(vep_values)) {
  
  if (is.na(vep_values[i])) {
    next
  }
  
  annotations <- strsplit(
    vep_values[i],
    ",",
    fixed = TRUE
  )[[1]]
  
  for (a in annotations) {
    
    values <- strsplit(
      
      paste0(a, "|END"),
      
      "|",
      
      fixed = TRUE
      
    )[[1]]
    
    values <- values[
      -length(values)
    ]
    
    if (
      length(values) !=
      length(vep_fields)
    ) {
      stop(
        "VEP field length mismatch at row ",
        i
      )
    }
    
    names(values) <- vep_fields
    
    if (!"Feature" %in% names(values)) {
      next
    }
    
    feature <- sub(
      "\\.[0-9]+$",
      "",
      values[["Feature"]]
    )
    
    if (!identical(feature, target)) {
      next
    }
    
    tx_entries[[length(tx_entries) + 1]] <-
      c(
        list(
          variant_row = i,
          chrom = basic$chrom[i],
          pos = basic$pos[i],
          ref = basic$ref[i],
          alt = basic$alt[i],
          filter = basic$filter[i]
        ),
        
        as.list(values)
      )
  }
}

cat("\nCHECK 10: CHD4 TRANSCRIPT ANNOTATIONS\n")

cat(
  "Matching transcript annotations:",
  length(tx_entries),
  "\n"
)

stopifnot(
  length(tx_entries) > 0
)

tx <- do.call(
  
  rbind,
  
  lapply(
    tx_entries,
    as.data.frame,
    stringsAsFactors = FALSE
  )
)

cat("\nLOFTEE categories:\n")

if ("LoF" %in% names(tx)) {
  
  print(
    table(
      tx$LoF,
      useNA = "ifany"
    )
  )
}

show_fields <- intersect(
  
  c(
    "chrom",
    "pos",
    "ref",
    "alt",
    "filter",
    "Feature",
    "Consequence",
    "HGVSc",
    "HGVSp",
    "CDS_position",
    "Protein_position",
    "LoF",
    "LoF_filter",
    "LoF_flags"
  ),
  
  names(tx)
)

cat("\nExample annotated variants:\n")

if ("LoF" %in% names(tx)) {
  
  print(
    
    head(
      tx[
        tx$LoF %in% c("HC", "LC"),
        show_fields,
        drop = FALSE
      ],
      15
    ),
    
    row.names = FALSE
  )
}

# ------------------------------------------------------------
# 13. Preserve all pilot outputs
# ------------------------------------------------------------

writeLines(
  
  c(
    header_lines,
    records
  ),
  
  file.path(
    RAW_DIR,
    "CHD4_small_interval.vcf"
  )
)

write.csv(
  
  tx,
  
  file.path(
    QC_DIR,
    "06_archived_vcf_transcript_pilot.csv"
  ),
  
  row.names = FALSE
)

saveRDS(
  
  list(
    
    release = "4.1",
    
    source = VCF_URL,
    
    index_url = INDEX_URL,
    
    index_md5 =
      unname(
        tools::md5sum(INDEX_LOCAL)
      ),
    
    retrieval_time_utc = format(
      Sys.time(),
      tz = "UTC",
      usetz = TRUE
    ),
    
    region = region,
    
    header = header_lines,
    
    info_ids = info_ids,
    
    vep_fields = vep_fields,
    
    raw_records = records,
    
    basic_variants = basic,
    
    transcript_annotations = tx
  ),
  
  file.path(
    CACHE_DIR,
    "06_archived_vcf_access_pilot.rds"
  )
)

cat("\n============================================\n")
cat("ARCHIVED V4.1 VCF ACCESS PILOT COMPLETE\n")
cat("============================================\n")

# END OF SCRIPT
