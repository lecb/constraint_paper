
#!/usr/bin/env Rscript

# ============================================================
# ARCHIVED VEP PARSER VERSION 2
#
# Extends validated version 1:
#   scripts/core/06e_parse_archived_vep.R
#
# Newly supported structure:
# Embedded commas in LoF_filter.
#
# Observed in archived gnomAD v4.1 AHDC1 records:
#
# ...|LC|GC_TO_GT_DONOR,5UTR_SPLICE|
# NON_CAN_SPLICE|INTRON_SIZE:242
#
# Preserve strict validation and lossless reconstruction.
# No arbitrary padding of missing fields.
# ============================================================

PARSER_V1_FILE <-
  "scripts/core/06e_parse_archived_vep.R"

stopifnot(
  file.exists(PARSER_V1_FILE)
)

sys.source(
  PARSER_V1_FILE,
  envir = environment()
)

# Preserve the original validated parser.

parse_vep_value_v1 <- parse_vep_value

PARSER_VERSION <- "2.0"

# ------------------------------------------------------------
# 1. Identify the specific supported LoF_filter split
# ------------------------------------------------------------

is_supported_filter_split <- function(
    left,
    right,
    fields
) {
  
  if (
    
    length(fields) != 46L ||
    
    !identical(
      
      fields[43:46],
      
      c(
        "LoF",
        "LoF_filter",
        "LoF_flags",
        "LoF_info"
      )
    )
    
  ) {
    
    return(FALSE)
  }
  
  if (
    
    length(left) != 44L ||
    
    length(right) != 3L
    
  ) {
    
    return(FALSE)
  }
  
  # Narrowly restrict the newly recognised structure
  # to the documented pattern observed in AHDC1.
  
  identical(left[43], "LC") &&
    
    identical(
      left[44],
      "GC_TO_GT_DONOR"
    ) &&
    
    identical(
      right[1],
      "5UTR_SPLICE"
    ) &&
    
    identical(
      right[2],
      "NON_CAN_SPLICE"
    ) &&
    
    grepl(
      
      "^INTRON_SIZE:[0-9]+$",
      
      right[3]
    )
}

# ------------------------------------------------------------
# 2. Protect recognised embedded filter commas
#
# Temporarily replace only the embedded delimiter
# with a unique sentinel.
#
# The original validated parser then handles all
# existing annotation and LoF_info structures.
# ------------------------------------------------------------

protect_filter_commas <- function(
    value,
    fields,
    record_id = NA_character_
) {
  
  value <- unname(value)
  
  sentinel <-
    "__GNOMAD_LOF_FILTER_COMMA_V2__"
  
  if (
    
    is.na(value) ||
    
    value == "" ||
    
    value == "."
    
  ) {
    
    return(
      
      list(
        
        protected_value = value,
        
        n_filter_repairs = 0L,
        
        repair_types = character(),
        
        sentinel = sentinel
      )
    )
  }
  
  stopifnot(
    
    !grepl(
      sentinel,
      value,
      fixed = TRUE
    )
  )
  
  fragments <- strsplit(
    
    value,
    
    ",",
    
    fixed = TRUE
    
  )[[1]]
  
  # Fast path: no newly recognised pattern.
  
  if (
    
    !grepl(
      
      "GC_TO_GT_DONOR,5UTR_SPLICE|",
      
      value,
      
      fixed = TRUE
    )
    
  ) {
    
    return(
      
      list(
        
        protected_value = value,
        
        n_filter_repairs = 0L,
        
        repair_types = character(),
        
        sentinel = sentinel
      )
    )
  }
  
  output <- character()
  
  n_filter_repairs <- 0L
  
  repair_types <- character()
  
  i <- 1L
  
  while (i <= length(fragments)) {
    
    left <- split_vep_fields(
      fragments[i]
    )
    
    if (
      
      length(left) == 44L &&
      
      i < length(fragments)
      
    ) {
      
      right <- split_vep_fields(
        
        fragments[i + 1L]
      )
      
      if (
        
        is_supported_filter_split(
          
          left,
          
          right,
          
          fields
        )
        
      ) {
        
        merged <- paste0(
          
          fragments[i],
          
          sentinel,
          
          fragments[i + 1L]
        )
        
        merged_fields <-
          split_vep_fields(merged)
        
        stopifnot(
          
          length(merged_fields) ==
            length(fields)
        )
        
        output <- c(
          
          output,
          
          merged
        )
        
        n_filter_repairs <-
          n_filter_repairs + 1L
        
        repair_types <- c(
          
          repair_types,
          
          "GC_TO_GT_DONOR,5UTR_SPLICE"
        )
        
        i <- i + 2L
        
        next
      }
    }
    
    output <- c(
      
      output,
      
      fragments[i]
    )
    
    i <- i + 1L
  }
  
  protected_value <- paste(
    
    output,
    
    collapse = ","
  )
  
  restored_value <- gsub(
    
    sentinel,
    
    ",",
    
    protected_value,
    
    fixed = TRUE
  )
  
  if (!identical(restored_value, value)) {
    
    stop(
      
      "Filter-comma protection failed round-trip. ",
      
      "Record: ",
      
      record_id,
      
      call. = FALSE
    )
  }
  
  list(
    
    protected_value = protected_value,
    
    n_filter_repairs = n_filter_repairs,
    
    repair_types = repair_types,
    
    sentinel = sentinel
  )
}

# ------------------------------------------------------------
# 3. Version 2 parser
#
# Preserve the original parser interface.
# Restore the embedded commas after parsing.
# Perform a second round-trip test against the
# completely unmodified original annotation.
# ------------------------------------------------------------

parse_vep_value <- function(
    
  value,
  
  fields,
  
  record_id = NA_character_
  
) {
  
  value <- unname(value)
  
  protected <- protect_filter_commas(
    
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
  
  result$filter_repair_types <-
    protected$repair_types
  
  if (protected$n_filter_repairs == 0L) {
    
    return(result)
  }
  
  stopifnot(
    
    ncol(result$annotations) ==
      length(fields),
    
    "LoF_filter" %in%
      
      colnames(result$annotations)
  )
  
  filter_column <- match(
    
    "LoF_filter",
    
    colnames(result$annotations)
  )
  
  observed_sentinels <- sum(
    
    grepl(
      
      protected$sentinel,
      
      result$annotations[, filter_column],
      
      fixed = TRUE
    )
  )
  
  stopifnot(
    
    observed_sentinels ==
      protected$n_filter_repairs
  )
  
  result$annotations[, filter_column] <-
    
    gsub(
      
      protected$sentinel,
      
      ",",
      
      result$annotations[, filter_column],
      
      fixed = TRUE
    )
  
  # Ensure the temporary sentinel has been removed
  # from every annotation field.
  
  stopifnot(
    
    !any(
      
      grepl(
        
        protected$sentinel,
        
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
        
        paste(
          
          x,
          
          collapse = "|"
        )
      }
    ),
    
    collapse = ","
  )
  
  result$roundtrip_ok <-
    
    identical(
      
      reconstructed,
      
      value
    )
  
  if (!result$roundtrip_ok) {
    
    stop(
      
      "Version 2 raw annotation round-trip failed. ",
      
      "Record: ",
      
      record_id,
      
      call. = FALSE
    )
  }
  
  result
}

# ============================================================
# END OF PARSER VERSION 2
# ============================================================
