
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13a: HISTORICAL CLINVAR ANALYSIS AUDIT
#
# Identify historical scripts, annotation resources
# and surviving caches.
#
# No downloads, analyses or existing file modifications.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

BASE <- "gnomad_lof_discordance_out"
REVISED <- file.path(BASE, "revised")
CACHE <- file.path(REVISED, "cache")

# ------------------------------------------------------------
# CHECK 1: Historical ClinVar scripts
# ------------------------------------------------------------

scripts <- list.files(
  "scripts",
  pattern = "\\.[Rr]$",
  recursive = TRUE,
  full.names = TRUE
)

scripts <- scripts[
  !grepl(
    "/13a_audit_historical_clinvar\\.R$",
    scripts
  )
]

script_inventory <- dplyr::bind_rows(
  lapply(scripts, function(path) {
    
    lines <- readLines(path, warn = FALSE)
    
    hits <- grep(
      "clinvar",
      lines,
      ignore.case = TRUE
    )
    
    if (!length(hits)) return(NULL)
    
    tibble::tibble(
      script = path,
      n_matching_lines = length(hits),
      size_bytes = file.info(path)$size,
      md5 = unname(tools::md5sum(path))
    )
  })
)

cat("\nCHECK 1: CLINVAR SCRIPT INVENTORY\n")

print(
  script_inventory %>%
    dplyr::arrange(desc(n_matching_lines)),
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# CHECK 2: Historical script contents
# ------------------------------------------------------------

cat("\nCHECK 2: CLINVAR SCRIPT REFERENCES\n")

for (path in script_inventory$script) {
  
  lines <- readLines(path, warn = FALSE)
  
  hits <- grep(
    paste(
      c(
        "clinvar",
        "CLNSIG",
        "CLNREVSTAT",
        "CLNVC",
        "CLNDN",
        "CLNVI",
        "CLNDISDB",
        "MC=",
        "review_status"
      ),
      collapse = "|"
    ),
    lines,
    ignore.case = TRUE
  )
  
  cat("\nSCRIPT:", path, "\n")
  
  cat(
    paste(
      sprintf("%4d", hits),
      lines[hits],
      collapse = "\n"
    ),
    "\n"
  )
}

# ------------------------------------------------------------
# CHECK 3: Historical annotation resources
# ------------------------------------------------------------

all_files <- list.files(
  ".",
  recursive = TRUE,
  full.names = TRUE
)

historical_files <- all_files[
  !grepl(
    "/revised/|/renv/|/\\.git/|/\\.Rproj.user/",
    all_files
  )
]

resource_files <- historical_files[
  grepl(
    paste(
      c(
        "clinvar",
        "variant_summary",
        "submission_summary",
        "variation_allele",
        "clinvarset",
        "pathogenic",
        "\\.vcf(\\.gz|\\.bgz)?$"
      ),
      collapse = "|"
    ),
    basename(historical_files),
    ignore.case = TRUE
  ) &
    !grepl("\\.[Rr]$", historical_files)
]

resource_inventory <- tibble::tibble(
  path = resource_files,
  size_bytes = file.info(resource_files)$size
)

cat("\nCHECK 3: HISTORICAL CLINVAR RESOURCES\n")

print(
  resource_inventory,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# CHECK 4: Historical RDS cache inventory
# ------------------------------------------------------------

legacy_rds <- historical_files[
  grepl("\\.rds$", historical_files, ignore.case = TRUE)
]

cat("\nCHECK 4: HISTORICAL RDS CACHE INVENTORY\n")

print(
  tibble::tibble(
    path = legacy_rds,
    size_bytes = file.info(legacy_rds)$size
  ),
  n = Inf,
  width = Inf
)

# Inspect ClinVar-specific caches, if available.

clinvar_rds <- legacy_rds[
  grepl("clinvar", legacy_rds, ignore.case = TRUE)
]

for (path in clinvar_rds) {
  
  cat("\nCLINVAR CACHE:", path, "\n")
  
  z <- readRDS(path)
  
  cat("Class:", class(z), "\n")
  
  if (is.data.frame(z)) {
    
    cat("Rows:", nrow(z), "\n")
    cat("Columns:", ncol(z), "\n")
    
    print(names(z))
    print(utils::head(z, 3))
    
  } else {
    
    str(z, max.level = 1)
  }
}

# ------------------------------------------------------------
# CHECK 5: Frozen revised inputs
# ------------------------------------------------------------

required_inputs <- c(
  "primary_burden_scores.rds",
  "primary_gene_membership.rds",
  "loeuf_matched_membership.rds",
  "06_constraint_aligned_variants_final.rds",
  "06_gencode_v39_transcript_annotation.rds",
  "08_verified_coding_sequences.rds",
  "12_primary_clinical_evidence.rds"
)

paths <- file.path(CACHE, required_inputs)

input_inventory <- tibble::tibble(
  resource = required_inputs,
  path = paths,
  exists = file.exists(paths),
  size_bytes = file.info(paths)$size
)

cat("\nCHECK 5: FROZEN REVISED INPUTS\n")

print(
  input_inventory,
  n = Inf,
  width = Inf
)

stopifnot(all(input_inventory$exists))

# ------------------------------------------------------------
# CHECK 6: Primary variant population
# ------------------------------------------------------------

v <- readRDS(
  file.path(
    CACHE,
    "06_constraint_aligned_variants_final.rds"
  )
)

plof <- v$primary_plof
syn <- v$primary_synonymous

stopifnot(
  nrow(plof) == 4394L,
  nrow(syn) == 213775L,
  !anyDuplicated(plof$variant_id)
)

cat("\nCHECK 6: PRIMARY VARIANT POPULATION\n")

print(
  plof %>%
    dplyr::count(group),
  width = Inf
)

cat("\nPrimary pLoF variant fields:\n")
print(names(plof))

cat("\nPrimary pLoF consequence inventory:\n")

print(
  plof %>%
    dplyr::count(Consequence, sort = TRUE),
  n = Inf,
  width = Inf
)

cat("\nExample allele identifiers:\n")

print(
  plof %>%
    dplyr::select(
      requested_gene,
      requested_transcript,
      variant_id,
      chrom, pos, ref, alt,
      Consequence, AC, AN, AF
    ) %>%
    utils::head(10),
  width = Inf
)

# ------------------------------------------------------------
# CHECK 7: Frozen gene and matching populations
# ------------------------------------------------------------

genes <- readRDS(
  file.path(CACHE, "primary_burden_scores.rds")
)

matched <- readRDS(
  file.path(CACHE, "loeuf_matched_membership.rds")
)

stopifnot(
  nrow(genes) == 360L,
  nrow(matched) == 102L,
  !anyDuplicated(genes$gene)
)

cat("\nCHECK 7: FROZEN ANALYTICAL POPULATIONS\n")

print(
  genes %>%
    dplyr::count(group),
  width = Inf
)

print(
  matched %>%
    dplyr::count(design, group),
  width = Inf
)

# ------------------------------------------------------------
# Completion
# ------------------------------------------------------------

cat("\n============================================\n")
cat("HISTORICAL CLINVAR AUDIT INVENTORY COMPLETE\n")
cat("============================================\n")

cat(
  "Historical ClinVar-related scripts:",
  nrow(script_inventory), "\n"
)

cat(
  "Historical resource files:",
  nrow(resource_inventory), "\n"
)

cat(
  "Required revised inputs verified:",
  sum(input_inventory$exists),
  "/", nrow(input_inventory), "\n"
)

cat("Primary pLoF variants:", nrow(plof), "\n")
cat("Primary synonymous variants:", nrow(syn), "\n")
cat("Primary genes:", nrow(genes), "\n")
cat("Frozen matched pairs:", nrow(matched) / 2, "\n")

cat("Historical analyses rerun: FALSE\n")
cat("New resource retrieval: FALSE\n")
cat("Existing files modified: FALSE\n")
