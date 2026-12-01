
#!/usr/bin/env Rscript

# ============================================================
# ARCHIVED VEP PARSER VERSION 3
#
# Generalised reconstruction of embedded commas within:
#   LoF_filter
#   LoF_flags
#   LoF_info
#
# Preserve original parser functionality and interface.
# Reject unsupported or ambiguous structures.
# Require exact raw-string round-trip equivalence.
# ============================================================

PARSER_V1_FILE <-
  "scripts/core/06e_parse_archived_vep.R"

stopifnot(file.exists(PARSER_V1_FILE))

sys.source(
  PARSER_V1_FILE,
  envir = environment()
)

parse_vep_value_v1 <- parse_vep_value

PARSER_VERSION <- "3.0"

# ------------------------------------------------------------
# 1. Recognised tokens observed in validated archived data
#
# These are deliberately not claimed to represent an
# exhaustive inventory of every LOFTEE filter or flag.
#
# Extend only following inspection and validation.
# ------------------------------------------------------------

KNOWN_LOF_FILTERS <- c(
  "GC_TO_GT_DONOR",
  "5UTR_SPLICE"
)

KNOWN_LOF_FLAGS <- c(
  "NON_CAN_SPLICE",
  "NAGNAG_SITE"
)

FILTER_SENTINEL <-
  "__GNOMAD_LOF_FILTER_COMMA_V3__"

FLAG_SENTINEL <-
  "__GNOMAD_LOF_FLAG_COMMA_V3__"

# ------------------------------------------------------------
# 2. Validate comma-separated tokens in a protected field
# ------------------------------------------------------------

valid_protected_tokens <- function(
    value,
    sentinel,
    allowed
) {
  
  tokens <- strsplit(
    value,
    sentinel,
    fixed = TRUE
  )[[1]]
  
  length(tokens) > 0L &&
    all(nzchar(tokens)) &&
    all(tokens %in% allowed)
}

# ------------------------------------------------------------
# 3. Validate transcript annotation prefix
#
# Applied specifically to structurally incomplete
# annotations requiring LOFTEE reconstruction.
# ------------------------------------------------------------

valid_annotation_prefix <- function(x) {
  
  if (length(x) < 44L) {
    return(FALSE)
  }
  
  nzchar(x[1]) &&
    nzchar(x[2]) &&
    x[3] %in% c(
      "HIGH",
      "MODERATE",
      "LOW",
      "MODIFIER"
    ) &&
    x[6] == "Transcript" &&
    grepl(
      "^(ENST[0-9]+(\\.[0-9]+)?|[NX][MR]_[0-9]+(\\.[0-9]+)?)$",
      x[7]
    ) &&
    x[18] == "1" &&
    x[43] %in% c("HC", "LC")
}

# ------------------------------------------------------------
# 4. Protect embedded commas in LoF_filter / LoF_flags
#
# Leave existing LoF_info continuations to parser v1.
#
# A partial annotation must already contain the complete
# non-LOFTEE annotation prefix and the LoF classification.
# ------------------------------------------------------------

protect_loftee_commas <- function(
    value,
    fields,
    record_id = NA_character_
) {
  
  value <- unname(value)
  
  stopifnot(
    length(value) == 1L,
    length(fields) == 46L,
    identical(
      fields[43:46],
      c(
        "LoF",
        "LoF_filter",
        "LoF_flags",
        "LoF_info"
      )
    )
  )
  
  empty_result <- list(
    protected_value = value,
    n_filter_repairs = 0L,
    n_flag_repairs = 0L,
    repair_types = character()
  )
  
  if (
    is.na(value) ||
    value == "" ||
    value == "."
  ) {
    return(empty_result)
  }
  
  stopifnot(
    !grepl(
      FILTER_SENTINEL,
      value,
      fixed = TRUE
    ),
    !grepl(
      FLAG_SENTINEL,
      value,
      fixed = TRUE
    )
  )
  
  fragments <- strsplit(
    value,
    ",",
    fixed = TRUE
  )[[1]]
  
  output <- character()
  
  n_filter_repairs <- 0L
  n_flag_repairs <- 0L
  
  repair_types <- character()
  
  i <- 1L
  
  fail <- function(message, fragment) {
    
    stop(
      message,
      "\nRecord: ", record_id,
      "\nFragment: ", fragment,
      "\nRaw: ", fragments[fragment],
      call. = FALSE
    )
  }
  
  while (i <= length(fragments)) {
    
    current <- fragments[i]
    
    x <- split_vep_fields(current)
    
    # Existing complete annotations and ordinary
    # LoF_info continuations are handled by v1.
    
    if (length(x) %in% c(1L, 46L)) {
      
      output <- c(output, current)
      
      i <- i + 1L
      
      next
    }
    
    # Only partial annotations extending into
    # LoF_filter or LoF_flags are supported.
    
    if (
      !length(x) %in% c(44L, 45L) ||
      !valid_annotation_prefix(x)
    ) {
      
      fail(
        "Unsupported partial VEP annotation.",
        i
      )
    }
    
    # Reconstruct until all 46 fields are present.
    #
    # May require multiple continuation fragments.
    
    while (length(x) < 46L) {
      
      if (i >= length(fragments)) {
        
        fail(
          "Incomplete terminal LOFTEE annotation.",
          i
        )
      }
      
      active_field <- length(x)
      
      if (!active_field %in% c(44L, 45L)) {
        
        fail(
          "Unexpected active LOFTEE field.",
          i
        )
      }
      
      right <- split_vep_fields(
        fragments[i + 1L]
      )
      
      # Never consume the beginning of a new
      # complete transcript annotation.
      
      max_right_fields <-
        46L - active_field + 1L
      
      if (
        length(right) < 1L ||
        length(right) > max_right_fields
      ) {
        
        fail(
          "Invalid LOFTEE continuation length.",
          i + 1L
        )
      }
      
      if (active_field == 44L) {
        
        sentinel <- FILTER_SENTINEL
        
        allowed <- KNOWN_LOF_FILTERS
        
        repair_type <- "LoF_filter"
        
      } else {
        
        sentinel <- FLAG_SENTINEL
        
        allowed <- KNOWN_LOF_FLAGS
        
        repair_type <- "LoF_flags"
      }
      
      # Validate both sides of the embedded comma.
      
      if (
        !valid_protected_tokens(
          x[active_field],
          sentinel,
          allowed
        ) ||
        !right[1] %in% allowed
      ) {
        
        fail(
          paste0(
            "Unrecognised continuation in ",
            repair_type,
            "."
          ),
          i + 1L
        )
      }
      
      current <- paste0(
        current,
        sentinel,
        fragments[i + 1L]
      )
      
      if (active_field == 44L) {
        
        n_filter_repairs <-
          n_filter_repairs + 1L
        
      } else {
        
        n_flag_repairs <-
          n_flag_repairs + 1L
      }
      
      repair_types <- c(
        repair_types,
        repair_type
      )
      
      i <- i + 1L
      
      x <- split_vep_fields(current)
      
      if (length(x) > 46L) {
        
        fail(
          "Reconstruction exceeded VEP schema.",
          i
        )
      }
    }
    
    stopifnot(
      length(x) == 46L,
      valid_annotation_prefix(x)
    )
    
    # Validate reconstructed filter and flag fields
    # if they contain a protected embedded comma.
    
    if (
      grepl(
        FILTER_SENTINEL,
        x[44],
        fixed = TRUE
      )
    ) {
      
      stopifnot(
        valid_protected_tokens(
          x[44],
          FILTER_SENTINEL,
          KNOWN_LOF_FILTERS
        )
      )
    }
    
    if (
      grepl(
        FLAG_SENTINEL,
        x[45],
        fixed = TRUE
      )
    ) {
      
      stopifnot(
        valid_protected_tokens(
          x[45],
          FLAG_SENTINEL,
          KNOWN_LOF_FLAGS
        )
      )
    }
    
    # The first LoF_info token must be recognised
    # if it is non-empty.
    
    if (nzchar(x[46])) {
      
      stopifnot(
        is_lof_info_fragment(x[46])
      )
    }
    
    output <- c(
      output,
      current
    )
    
    i <- i + 1L
  }
  
  protected_value <- paste(
    output,
    collapse = ","
  )
  
  restored_value <- gsub(
    FILTER_SENTINEL,
    ",",
    protected_value,
    fixed = TRUE
  )
  
  restored_value <- gsub(
    FLAG_SENTINEL,
    ",",
    restored_value,
    fixed = TRUE
  )
  
  stopifnot(
    identical(restored_value, value)
  )
  
  list(
    protected_value = protected_value,
    n_filter_repairs = n_filter_repairs,
    n_flag_repairs = n_flag_repairs,
    repair_types = repair_types
  )
}

# ------------------------------------------------------------
# 5. Parser v3
#
# Retain original parser interface and output fields.
# ------------------------------------------------------------

parse_vep_value <- function(
    value,
    fields,
    record_id = NA_character_
) {
  
  value <- unname(value)
  
  protected <- protect_loftee_commas(
    value = value,
    fields = fields,
    record_id = record_id
  )
  
  result <- parse_vep_value_v1(
    value = protected$protected_value,
    fields = fields,
    record_id = record_id
  )
  
  result$n_filter_repairs <-
    protected$n_filter_repairs
  
  result$n_flag_repairs <-
    protected$n_flag_repairs
  
  result$n_loftee_repairs <-
    protected$n_filter_repairs +
    protected$n_flag_repairs
  
  result$filter_repair_types <-
    protected$repair_types[
      protected$repair_types == "LoF_filter"
    ]
  
  result$repair_types <-
    protected$repair_types
  
  if (result$n_loftee_repairs == 0L) {
    
    stopifnot(
      isTRUE(result$roundtrip_ok)
    )
    
    return(result)
  }
  
  stopifnot(
    ncol(result$annotations) == 46L
  )
  
  filter_column <- match(
    "LoF_filter",
    colnames(result$annotations)
  )
  
  flag_column <- match(
    "LoF_flags",
    colnames(result$annotations)
  )
  
  stopifnot(
    filter_column == 44L,
    flag_column == 45L
  )
  
  count_sentinel <- function(x, sentinel) {
    
    sum(
      vapply(
        gregexpr(
          sentinel,
          x,
          fixed = TRUE
        ),
        function(z) {
          sum(z > 0L)
        },
        integer(1)
      )
    )
  }
  
  stopifnot(
    
    count_sentinel(
      result$annotations[, filter_column],
      FILTER_SENTINEL
    ) == protected$n_filter_repairs,
    
    count_sentinel(
      result$annotations[, flag_column],
      FLAG_SENTINEL
    ) == protected$n_flag_repairs
  )
  
  result$annotations[, filter_column] <- gsub(
    FILTER_SENTINEL,
    ",",
    result$annotations[, filter_column],
    fixed = TRUE
  )
  
  result$annotations[, flag_column] <- gsub(
    FLAG_SENTINEL,
    ",",
    result$annotations[, flag_column],
    fixed = TRUE
  )
  
  stopifnot(
    !any(
      grepl(
        FILTER_SENTINEL,
        result$annotations,
        fixed = TRUE
      )
    ),
    !any(
      grepl(
        FLAG_SENTINEL,
        result$annotations,
        fixed = TRUE
      )
    )
  )
  
  reconstructed <- paste(
    
    apply(
      result$annotations,
      1L,
      function(x) {
        paste(x, collapse = "|")
      }
    ),
    
    collapse = ","
  )
  
  result$roundtrip_ok <- identical(
    reconstructed,
    value
  )
  
  if (!result$roundtrip_ok) {
    
    stop(
      "Parser v3 raw-string round-trip failed.",
      "\nRecord: ", record_id,
      call. = FALSE
    )
  }
  
  result
}

# ============================================================
# END OF PARSER VERSION 3
# ============================================================
