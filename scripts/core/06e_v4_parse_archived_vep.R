#!/usr/bin/env Rscript

# ============================================================
# ARCHIVED VEP PARSER VERSION 4
#
# Inherit the validated version 3 reconstruction algorithm.
# Expand the recognised LOFTEE filter and flag vocabulary.
#
# No changes to:
#   - Annotation reconstruction algorithm
#   - VEP field positions
#   - HC/LC classification
#   - Candidate variant eligibility
#   - Raw-string round-trip requirements
# ============================================================

PARSER_V3_FILE <-
  "scripts/core/06e_v3_parse_archived_vep.R"

stopifnot(file.exists(PARSER_V3_FILE))

sys.source(
  PARSER_V3_FILE,
  envir = environment()
)

PARSER_VERSION <- "4.0"

KNOWN_LOF_FILTERS <- sort(unique(c(
  
  KNOWN_LOF_FILTERS,
  
  "END_TRUNC",
  "INCOMPLETE_CDS",
  "EXON_INTRON_UNDEF",
  "SMALL_INTRON",
  "ANC_ALLELE",
  "NON_DONOR_DISRUPTING",
  "NON_ACCEPTOR_DISRUPTING",
  "RESCUE_DONOR",
  "RESCUE_ACCEPTOR",
  "GC_TO_GT_DONOR",
  "5UTR_SPLICE",
  "3UTR_SPLICE"
  
)))

KNOWN_LOF_FLAGS <- sort(unique(c(
  
  KNOWN_LOF_FLAGS,
  
  "SINGLE_EXON",
  "NAGNAG_SITE",
  "PHYLOCSF_WEAK",
  "PHYLOCSF_UNLIKELY_ORF",
  "NON_CAN_SPLICE",
  "NO_EXON_NUMBER"
  
)))

stopifnot(
  "3UTR_SPLICE" %in% KNOWN_LOF_FILTERS,
  !anyDuplicated(KNOWN_LOF_FILTERS),
  !anyDuplicated(KNOWN_LOF_FLAGS)
)

# ============================================================
# END OF PARSER VERSION 4
# ============================================================