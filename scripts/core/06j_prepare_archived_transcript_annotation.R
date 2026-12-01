
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06j: RELEASE-MATCHED TRANSCRIPT ANNOTATION
#
# gnomAD v4:
#   VEP 105
#   GENCODE v39
#   GRCh38
#
# Retrieve and validate transcript architecture for
# all 360 frozen representative Ensembl transcripts.
#
# No variant extraction at this stage.
# ============================================================

suppressPackageStartupMessages({
  library(httr)
  library(rtracklayer)
  library(GenomicRanges)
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

REFERENCE_DIR <- file.path(
  BASE_DIR,
  "raw",
  "gencode_v39"
)

dir.create(
  REFERENCE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

GTF_URL <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/",
  "gencode/Gencode_human/release_39/",
  "gencode.v39.primary_assembly.annotation.gtf.gz"
)

GTF_PATH <- file.path(
  REFERENCE_DIR,
  "gencode.v39.primary_assembly.annotation.gtf.gz"
)

strip_version <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

# ------------------------------------------------------------
# 2. Load frozen representative transcripts
# ------------------------------------------------------------

targets <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_gene_features.rds"
  )
) %>%
  
  dplyr::select(
    gene,
    gene_id,
    transcript,
    group,
    cds_length,
    plof_obs,
    syn_obs
  ) %>%
  
  dplyr::mutate(
    
    stable_transcript =
      strip_version(transcript),
    
    stable_gene_id =
      strip_version(gene_id)
  )

stopifnot(
  
  nrow(targets) == 360L,
  
  !anyDuplicated(targets$gene),
  
  !anyDuplicated(targets$stable_transcript),
  
  all(
    grepl(
      "^ENST[0-9]+$",
      targets$stable_transcript
    )
  )
)

cat("\nCHECK 1: FROZEN TRANSCRIPT POPULATION\n")

print(
  targets %>%
    dplyr::count(group)
)

# ------------------------------------------------------------
# 3. Verify remote annotation resource
# ------------------------------------------------------------

res <- httr::HEAD(
  GTF_URL,
  httr::timeout(60)
)

httr::stop_for_status(res)

headers <- httr::headers(res)

expected_size <- suppressWarnings(
  as.numeric(headers[["content-length"]])
)

stopifnot(
  length(expected_size) == 1L,
  is.finite(expected_size),
  expected_size > 0
)

cat("\nCHECK 2: REMOTE GENCODE RESOURCE\n")

cat(
  "HTTP status:",
  httr::status_code(res),
  "\n"
)

cat(
  "File size:",
  expected_size,
  "bytes\n"
)

# ------------------------------------------------------------
# 4. Download once, retaining the original compressed GTF
# ------------------------------------------------------------

if (
  !file.exists(GTF_PATH) ||
  file.info(GTF_PATH)$size != expected_size
) {
  
  tmp <- paste0(GTF_PATH, ".partial")
  
  res_download <- httr::GET(
    
    GTF_URL,
    
    httr::write_disk(
      tmp,
      overwrite = TRUE
    ),
    
    httr::timeout(1800),
    
    httr::progress()
  )
  
  httr::stop_for_status(res_download)
  
  stopifnot(
    file.info(tmp)$size == expected_size
  )
  
  if (!file.rename(tmp, GTF_PATH)) {
    
    stop("Unable to save GENCODE GTF.")
  }
  
} else {
  
  cat("\nUsing existing local GTF.\n")
}

GTF_MD5 <- unname(
  tools::md5sum(GTF_PATH)
)

provenance <- tibble::tibble(
  
  resource = "GENCODE v39",
  
  reference_genome = "GRCh38.p13",
  
  source_url = GTF_URL,
  
  local_path = GTF_PATH,
  
  file_size_bytes =
    file.info(GTF_PATH)$size,
  
  local_md5 = GTF_MD5,
  
  annotation_date =
    as.character(Sys.Date())
)

cat("\nCHECK 3: GENCODE PROVENANCE\n")

print(
  provenance,
  width = Inf
)

# ------------------------------------------------------------
# 5. Inspect GTF header
# ------------------------------------------------------------

con <- gzfile(
  GTF_PATH,
  open = "rt"
)

header <- readLines(
  con,
  n = 5L
)

close(con)

cat("\nCHECK 4: GTF HEADER\n")

cat(
  paste(header, collapse = "\n"),
  "\n"
)

stopifnot(
  
  any(
    grepl("version 39", header, ignore.case = TRUE)
  ),
  
  any(
    grepl("GRCh38", header, fixed = TRUE)
  )
)

# ------------------------------------------------------------
# 6. Import release-matched transcript architecture
#
# Keep transcript, exon, CDS and stop_codon records.
# GTF coordinates are 1-based and closed.
# ------------------------------------------------------------

cat("\nImporting GENCODE annotation...\n")

gtf <- rtracklayer::import(
  
  GTF_PATH,
  
  format = "gtf",
  
  feature.type = c(
    "transcript",
    "exon",
    "CDS",
    "stop_codon"
  )
)

stopifnot(
  
  "transcript_id" %in%
    names(S4Vectors::mcols(gtf)),
  
  "gene_id" %in%
    names(S4Vectors::mcols(gtf))
)

gtf_tx_id <- strip_version(
  gtf$transcript_id
)

keep <-
  
  !is.na(gtf_tx_id) &
  
  gtf_tx_id %in%
  targets$stable_transcript

selected_gtf <- gtf[keep]

rm(gtf, gtf_tx_id, keep)

invisible(gc())

stopifnot(
  length(selected_gtf) > 0L
)

annotation <- tibble::as_tibble(
  as.data.frame(selected_gtf)
) %>%
  
  dplyr::mutate(
    
    stable_transcript =
      strip_version(transcript_id),
    
    stable_gene_id =
      strip_version(gene_id),
    
    chromosome =
      as.character(seqnames),
    
    strand =
      as.character(strand),
    
    feature =
      as.character(type)
  )

# ------------------------------------------------------------
# 7. Transcript identity and architecture
# ------------------------------------------------------------

tx <- annotation %>%
  
  dplyr::filter(
    feature == "transcript"
  )

stopifnot(
  
  !anyDuplicated(tx$stable_transcript)
)

architecture <- targets %>%
  
  dplyr::left_join(
    
    tx %>%
      
      dplyr::transmute(
        
        stable_transcript,
        
        archived_transcript_id =
          transcript_id,
        
        archived_gene_id =
          stable_gene_id,
        
        chromosome,
        
        transcript_start =
          start,
        
        transcript_end =
          end,
        
        strand
      ),
    
    by = "stable_transcript"
  )

architecture <- architecture %>%
  
  dplyr::mutate(
    
    transcript_found =
      !is.na(archived_transcript_id),
    
    gene_id_matches =
      
      transcript_found &
      
      stable_gene_id == archived_gene_id,
    
    transcript_span =
      
      transcript_end -
      transcript_start + 1L
  )

cat("\nCHECK 5: TRANSCRIPT IDENTITY\n")

print(
  
  architecture %>%
    
    dplyr::summarise(
      
      n_requested =
        dplyr::n(),
      
      n_found =
        sum(transcript_found),
      
      n_missing =
        sum(!transcript_found),
      
      n_gene_id_matches =
        sum(gene_id_matches),
      
      n_gene_id_mismatches =
        sum(
          transcript_found &
            !gene_id_matches
        )
    ),
  
  width = Inf
)

cat("\nMISSING OR MISMATCHED TRANSCRIPTS\n")

print(
  
  architecture %>%
    
    dplyr::filter(
      
      !transcript_found |
        
        !gene_id_matches
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 8. Coding sequence architecture
#
# Count CDS and stop codon bases separately.
# GTF CDS length may exclude the terminal stop codon.
# Do not force agreement by adding three bases
# without inspecting the actual annotation.
# ------------------------------------------------------------

feature_summary <- annotation %>%
  
  dplyr::group_by(
    stable_transcript
  ) %>%
  
  dplyr::summarise(
    
    n_exons =
      sum(feature == "exon"),
    
    n_CDS_segments =
      sum(feature == "CDS"),
    
    CDS_bases =
      sum(
        width[feature == "CDS"]
      ),
    
    stop_codon_bases =
      sum(
        width[feature == "stop_codon"]
      ),
    
    n_chromosomes =
      dplyr::n_distinct(chromosome),
    
    n_strands =
      dplyr::n_distinct(strand),
    
    .groups = "drop"
  )

architecture <- architecture %>%
  
  dplyr::left_join(
    
    feature_summary,
    
    by = "stable_transcript"
  ) %>%
  
  dplyr::mutate(
    
    CDS_including_stop =
      
      CDS_bases +
      stop_codon_bases,
    
    CDS_difference =
      
      CDS_bases -
      cds_length,
    
    CDS_plus_stop_difference =
      
      CDS_including_stop -
      cds_length
  )

cat("\nCHECK 6: CODING SEQUENCE COMPLETENESS\n")

print(
  
  architecture %>%
    
    dplyr::summarise(
      
      n_with_CDS =
        sum(
          n_CDS_segments > 0,
          na.rm = TRUE
        ),
      
      n_without_CDS =
        sum(
          is.na(n_CDS_segments) |
            n_CDS_segments == 0
        ),
      
      n_multichromosome =
        sum(
          n_chromosomes > 1,
          na.rm = TRUE
        ),
      
      n_multistrand =
        sum(
          n_strands > 1,
          na.rm = TRUE
        )
    ),
  
  width = Inf
)

cat("\nCHECK 7: CDS LENGTH DIFFERENCES\n")

print(
  
  architecture %>%
    
    dplyr::count(
      
      CDS_difference,
      
      CDS_plus_stop_difference,
      
      sort = TRUE
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 9. Compare archived pilot transcript versions
# ------------------------------------------------------------

pilot_expected <- tibble::tribble(
  
  ~gene, ~expected_transcript,
  
  "CHD4", "ENST00000544040.7",
  
  "KMT2C", "ENST00000262189.11",
  
  "HDAC4", "ENST00000543185.6"
)

pilot_qc <- architecture %>%
  
  dplyr::inner_join(
    
    pilot_expected,
    
    by = "gene"
  ) %>%
  
  dplyr::mutate(
    
    version_matches =
      
      archived_transcript_id ==
      expected_transcript
  )

cat("\nCHECK 8: PILOT TRANSCRIPT VERSIONS\n")

print(
  
  pilot_qc %>%
    
    dplyr::select(
      
      gene,
      
      archived_transcript_id,
      
      expected_transcript,
      
      version_matches,
      
      chromosome,
      
      transcript_start,
      
      transcript_end,
      
      strand,
      
      n_exons,
      
      CDS_bases,
      
      stop_codon_bases,
      
      cds_length,
      
      CDS_difference,
      
      CDS_plus_stop_difference
    ),
  
  n = Inf,
  
  width = Inf
)

# ------------------------------------------------------------
# 10. Inspect transcript architecture distributions
# ------------------------------------------------------------

cat("\nCHECK 9: TRANSCRIPT ARCHITECTURE\n")

print(
  
  architecture %>%
    
    dplyr::group_by(group) %>%
    
    dplyr::summarise(
      
      n_genes =
        dplyr::n(),
      
      median_exons =
        median(
          n_exons,
          na.rm = TRUE
        ),
      
      median_transcript_span =
        median(
          transcript_span,
          na.rm = TRUE
        ),
      
      median_CDS_bases =
        median(
          CDS_bases,
          na.rm = TRUE
        ),
      
      max_transcript_span =
        max(
          transcript_span,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    ),
  
  width = Inf
)

# ------------------------------------------------------------
# 11. Save QC outputs
#
# Preserve discrepancies for review.
# Do not silently drop unmatched transcripts.
# ------------------------------------------------------------

outputs <- list(
  
  "06_gencode_v39_provenance.csv" =
    provenance,
  
  "06_gencode_v39_transcript_architecture.csv" =
    architecture,
  
  "06_gencode_v39_pilot_identity_qc.csv" =
    pilot_qc,
  
  "06_gencode_v39_CDS_discrepancies.csv" =
    
    architecture %>%
    
    dplyr::filter(
      
      is.na(CDS_difference) |
        
        (
          CDS_difference != 0 &
            
            CDS_plus_stop_difference != 0
        )
    )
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

# ------------------------------------------------------------
# 12. Final identity assertions
# ------------------------------------------------------------

stopifnot(
  
  nrow(architecture) == 360L,
  
  all(architecture$transcript_found),
  
  all(architecture$gene_id_matches),
  
  all(architecture$n_CDS_segments > 0),
  
  all(architecture$n_chromosomes == 1L),
  
  all(architecture$n_strands == 1L),
  
  nrow(pilot_qc) == 3L,
  
  all(pilot_qc$version_matches)
)

# ------------------------------------------------------------
# 13. Preserve validated annotation cache
# ------------------------------------------------------------

output_cache <- file.path(
  
  CACHE_DIR,
  
  "06_gencode_v39_transcript_annotation.rds"
)

saveRDS(
  
  list(
    
    provenance =
      provenance,
    
    targets =
      targets,
    
    architecture =
      architecture,
    
    annotation =
      annotation,
    
    selected_granges =
      selected_gtf,
    
    pilot_qc =
      pilot_qc
  ),
  
  output_cache
)

stopifnot(
  file.exists(output_cache)
)

cat("\n============================================\n")
cat("GENCODE V39 TRANSCRIPT ANNOTATION COMPLETE\n")
cat("============================================\n")

cat(
  "\nMatched transcripts:",
  nrow(architecture),
  "\n"
)

cat(
  "Retained annotation records:",
  nrow(annotation),
  "\n"
)

cat(
  "Output cache:",
  output_cache,
  "\n"
)

# ============================================================
# END OF SCRIPT
# ============================================================
