
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: ARCHIVED GNOMAD VEP ANNOTATION PARSER
#
# Handles embedded commas in the final LoF_info field.
#
# Validated continuation formats from archived pilot:
#
#   GERP_DIST:value
#   BP_DIST:value
#   DIST_FROM_LAST_EXON:value
#   50_BP_RULE:value
#   ANN_ORF:value
#   MAX_ORF:value
#   PHYLOCSF_TOO_SHORT
#
# Preserves all original annotation content.
# Rejects unexpected annotation structures.
# Removes irrelevant R name attributes.
#
# No internet access or package dependencies required.
# ============================================================

# ------------------------------------------------------------
# 1. Split pipe-delimited fields while preserving
#    trailing empty fields.
# ------------------------------------------------------------

split_vep_fields <- function(x) {
  
  fields <- strsplit(
    paste0(x, "|END"),
    "|",
    fixed = TRUE
  )[[1]]
  
  fields[-length(fields)]
}

# ------------------------------------------------------------
# 2. Recognise LOFTEE information continuations.
#
# Permit key-value annotations with uppercase letters,
# digits and underscores in the key.
#
# Explicitly permit the standalone annotation observed
# in the archived pilot.
#
# Do not accept arbitrary standalone strings.
# ------------------------------------------------------------

is_lof_info_fragment <- function(x) {
  
  is_key_value <- grepl(
    "^[A-Z0-9_]+:.+$",
    x,
    perl = TRUE
  )
  
  is_known_standalone <- x %in% c(
    "PHYLOCSF_TOO_SHORT"
  )
  
  is_key_value | is_known_standalone
}

# ------------------------------------------------------------
# 3. Parse one complete VEP INFO value
# ------------------------------------------------------------

parse_vep_value <- function(
    value,
    fields,
    record_id = NA_character_
) {
  
  stopifnot(
    is.character(value),
    length(value) == 1L
  )
  
  # Remove irrelevant names attached by vapply().
  
  value <- unname(value)
  
  expected <- length(fields)
  
  stopifnot(
    expected > 0,
    !anyDuplicated(fields),
    tail(fields, 1) == "LoF_info"
  )
  
  empty_result <- function() {
    
    list(
      annotations = matrix(
        character(),
        nrow = 0,
        ncol = expected,
        dimnames = list(NULL, fields)
      ),
      
      n_annotations = 0L,
      
      n_continuations = 0L,
      
      continuation_keys = character(),
      
      roundtrip_ok = TRUE
    )
  }
  
  # Explicitly missing annotation values.
  
  if (
    is.na(value) ||
    value == "" ||
    value == "."
  ) {
    return(empty_result())
  }
  
  fragments <- strsplit(
    value,
    ",",
    fixed = TRUE
  )[[1]]
  
  parsed <- vector(
    "list",
    length(fragments)
  )
  
  n_annotations <- 0L
  n_continuations <- 0L
  
  continuation_keys <- character()
  
  for (j in seq_along(fragments)) {
    
    fragment <- fragments[j]
    
    values <- split_vep_fields(
      fragment
    )
    
    # --------------------------------------------------------
    # A complete transcript annotation.
    # --------------------------------------------------------
    
    if (length(values) == expected) {
      
      n_annotations <-
        n_annotations + 1L
      
      names(values) <- fields
      
      parsed[[n_annotations]] <- values
      
      next
    }
    
    # --------------------------------------------------------
    # Continuation of the final LoF_info field.
    # --------------------------------------------------------
    
    if (
      length(values) == 1L &&
      is_lof_info_fragment(fragment) &&
      n_annotations > 0L
    ) {
      
      previous <-
        parsed[[n_annotations]]
      
      existing_info <-
        previous[["LoF_info"]]
      
      if (
        is.na(existing_info) ||
        !nzchar(existing_info)
      ) {
        
        stop(
          "Continuation without preceding LoF_info. ",
          "Record: ", record_id,
          "; fragment: ", j,
          "; value: ", fragment
        )
      }
      
      parsed[[n_annotations]][["LoF_info"]] <-
        paste(
          existing_info,
          fragment,
          sep = ","
        )
      
      n_continuations <-
        n_continuations + 1L
      
      continuation_keys <- c(
        
        continuation_keys,
        
        sub(
          ":.*$",
          "",
          fragment
        )
      )
      
      next
    }
    
    # --------------------------------------------------------
    # Reject unexpected annotation structures.
    # --------------------------------------------------------
    
    stop(
      "Unexpected VEP annotation structure. ",
      "Record: ", record_id,
      "; fragment: ", j,
      "; expected fields: ", expected,
      "; observed fields: ", length(values),
      "; raw fragment: ",
      substr(fragment, 1, 250)
    )
  }
  
  parsed <- parsed[
    seq_len(n_annotations)
  ]
  
  # ----------------------------------------------------------
  # Lossless round-trip validation.
  # ----------------------------------------------------------
  
  reconstructed <- paste(
    
    vapply(
      
      parsed,
      
      function(x) {
        paste(
          x,
          collapse = "|"
        )
      },
      
      character(1),
      
      USE.NAMES = FALSE
    ),
    
    collapse = ","
  )
  
  roundtrip_ok <- identical(
    reconstructed,
    value
  )
  
  if (!roundtrip_ok) {
    
    stop(
      "Lossless reconstruction failed. ",
      "Record: ", record_id,
      "; original characters: ", nchar(value),
      "; reconstructed characters: ",
      nchar(reconstructed)
    )
  }
  
  annotations <- do.call(
    rbind,
    parsed
  )
  
  colnames(annotations) <- fields
  
  list(
    
    annotations = annotations,
    
    n_annotations =
      n_annotations,
    
    n_continuations =
      n_continuations,
    
    continuation_keys =
      continuation_keys,
    
    roundtrip_ok =
      roundtrip_ok
  )
}

# ------------------------------------------------------------
# 4. Extract one INFO value from a VCF INFO string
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
  
  hits <- entries[
    startsWith(entries, prefix)
  ]
  
  if (length(hits) == 0L) {
    
    return(NA_character_)
  }
  
  if (length(hits) > 1L) {
    
    stop(
      "Duplicate INFO field: ",
      field
    )
  }
  
  unname(
    substring(
      hits,
      nchar(prefix) + 1L
    )
  )
}

# ------------------------------------------------------------
# 5. Extract a Boolean INFO flag
# ------------------------------------------------------------

has_info_flag <- function(info, flag) {
  
  entries <- strsplit(
    info,
    ";",
    fixed = TRUE
  )[[1]]
  
  flag %in% entries
}

# ------------------------------------------------------------
# 6. Safe conversion of numeric INFO fields
#
# Missing values remain missing.
# Multiallelic values are not silently collapsed.
# ------------------------------------------------------------

numeric_info <- function(info, field) {
  
  x <- get_info_value(
    info,
    field
  )
  
  if (
    is.na(x) ||
    x == "." ||
    x == ""
  ) {
    
    return(NA_real_)
  }
  
  if (grepl(",", x, fixed = TRUE)) {
    
    stop(
      "Multiple values in scalar INFO extraction: ",
      field
    )
  }
  
  out <- suppressWarnings(
    as.numeric(x)
  )
  
  if (!is.finite(out)) {
    
    stop(
      "Invalid numeric INFO value: ",
      field,
      "=",
      x
    )
  }
  
  out
}

# ============================================================
# END OF HELPER SCRIPT
# ============================================================
