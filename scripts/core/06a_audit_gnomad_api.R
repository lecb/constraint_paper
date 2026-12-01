
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06: GNOMAD API SCHEMA AND PILOT AUDIT
#
# Diagnostic only:
# - No full population extraction
# - No changes to historical datasets
# - No additional packages
# ============================================================

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(dplyr)
  library(tibble)
})

BASE_DIR <- "gnomad_lof_discordance_out/revised"
QC_DIR <- file.path(BASE_DIR, "qc")

dir.create(
  QC_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

API <- "https://gnomad.broadinstitute.org/api"

# ------------------------------------------------------------
# 1. Load pilot transcript identifiers
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    BASE_DIR,
    "cache",
    "primary_gene_features.rds"
  )
)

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
    plof_obs
  )

stopifnot(
  nrow(pilot) == 3,
  sum(pilot$group == "Discordant") == 2,
  sum(pilot$group == "Background") == 1
)

cat("\nCHECK 1: PILOT TRANSCRIPTS\n")

print(
  pilot,
  width = Inf
)

# ------------------------------------------------------------
# 2. GraphQL caller
# ------------------------------------------------------------

gql <- function(
    query,
    variables = list()
) {
  
  res <- httr::POST(
    API,
    
    encode = "json",
    
    body = list(
      query = query,
      
      variables = if (
        length(variables) == 0
      ) {
        structure(list(), names = character())
      } else {
        variables
      }
    ),
    
    httr::accept_json(),
    
    httr::user_agent(
      "constraint-paper-research/2.0"
    ),
    
    httr::timeout(120)
  )
  
  txt <- httr::content(
    res,
    as = "text",
    encoding = "UTF-8"
  )
  
  js <- tryCatch(
    
    jsonlite::fromJSON(
      txt,
      simplifyVector = FALSE
    ),
    
    error = function(e) NULL
  )
  
  list(
    status = httr::status_code(res),
    response = js,
    raw_text = txt
  )
}

# ------------------------------------------------------------
# 3. Retrieve schema
# ------------------------------------------------------------

schema_query <- '
query SchemaAudit {
  __schema {
    queryType {
      name
    }
    types {
      kind
      name
      fields {
        name
        args {
          name
          type {
            kind
            name
            ofType {
              kind
              name
              ofType {
                kind
                name
              }
            }
          }
        }
        type {
          kind
          name
          ofType {
            kind
            name
            ofType {
              kind
              name
              ofType {
                kind
                name
              }
            }
          }
        }
      }
      enumValues {
        name
      }
    }
  }
}
'

cat("\nCHECK 2: API SCHEMA REQUEST\n")

schema_result <- gql(schema_query)

cat(
  "HTTP status:",
  schema_result$status,
  "\n"
)

writeLines(
  schema_result$raw_text,
  file.path(
    QC_DIR,
    "06_gnomad_api_schema_response.json"
  )
)

if (
  schema_result$status != 200 ||
  is.null(schema_result$response) ||
  !is.null(schema_result$response$errors)
) {
  
  print(
    schema_result$response$errors
  )
  
  stop(
    "Schema introspection unsuccessful. ",
    "Raw response saved for review."
  )
}

schema <- schema_result$response$data$`__schema`

stopifnot(
  !is.null(schema),
  length(schema$types) > 0
)

cat(
  "Number of schema types:",
  length(schema$types),
  "\n"
)

# ------------------------------------------------------------
# 4. Schema helpers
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

format_type <- function(x) {
  
  if (is.null(x)) {
    return("")
  }
  
  if (identical(x$kind, "NON_NULL")) {
    
    return(
      paste0(
        format_type(x$ofType),
        "!"
      )
    )
  }
  
  if (identical(x$kind, "LIST")) {
    
    return(
      paste0(
        "[",
        format_type(x$ofType),
        "]"
      )
    )
  }
  
  if (!is.null(x$name)) {
    return(x$name)
  }
  
  format_type(x$ofType)
}

base_type <- function(x) {
  
  if (is.null(x)) {
    return(NA_character_)
  }
  
  if (!is.null(x$name)) {
    return(x$name)
  }
  
  base_type(x$ofType)
}

field_table <- function(type_name) {
  
  obj <- get_type(type_name)
  
  if (is.null(obj)) {
    
    return(tibble())
  }
  
  if (length(obj$fields) == 0) {
    
    return(tibble())
  }
  
  bind_rows(
    
    lapply(obj$fields, function(f) {
      
      arguments <- if (length(f$args) > 0) {
        
        paste(
          
          vapply(
            
            f$args,
            
            function(a) {
              
              paste0(
                a$name,
                ": ",
                format_type(a$type)
              )
            },
            
            character(1)
          ),
          
          collapse = ", "
        )
        
      } else {
        
        ""
      }
      
      tibble(
        parent_type = type_name,
        
        field = f$name,
        
        return_type =
          format_type(f$type),
        
        base_type =
          base_type(f$type),
        
        arguments = arguments
      )
    })
  )
}

# ------------------------------------------------------------
# 5. Inspect root query fields
# ------------------------------------------------------------

root_name <- schema$queryType$name

root_fields <- field_table(
  root_name
)

cat("\nCHECK 3: ROOT QUERY FIELDS\n")

print(
  root_fields,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 6. Discover transcript-specific query
# ------------------------------------------------------------

transcript_query <- root_fields %>%
  filter(
    field == "transcript"
  )

cat("\nCHECK 4: TRANSCRIPT QUERY\n")

print(
  transcript_query,
  width = Inf
)

if (nrow(transcript_query) != 1) {
  
  stop(
    "Could not identify transcript query."
  )
}

transcript_type <-
  transcript_query$base_type[[1]]

transcript_fields <- field_table(
  transcript_type
)

cat("\nCHECK 5: TRANSCRIPT FIELDS\n")

print(
  transcript_fields,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 7. Discover transcript variant fields
# ------------------------------------------------------------

variant_field <- transcript_fields %>%
  filter(field == "variants")

cat("\nCHECK 6: TRANSCRIPT VARIANT QUERY\n")

print(
  variant_field,
  width = Inf
)

variant_fields <- tibble()
frequency_fields <- tibble()

if (nrow(variant_field) == 1) {
  
  variant_type <-
    variant_field$base_type[[1]]
  
  variant_fields <- field_table(
    variant_type
  )
  
  cat("\nCHECK 7: VARIANT ANNOTATION FIELDS\n")
  
  print(
    variant_fields,
    n = Inf,
    width = Inf
  )
  
  freq_types <- variant_fields %>%
    filter(
      field %in% c(
        "exome",
        "genome",
        "joint"
      )
    )
  
  if (nrow(freq_types) > 0) {
    
    frequency_fields <- bind_rows(
      
      lapply(
        
        unique(freq_types$base_type),
        
        field_table
      )
    )
    
    cat("\nCHECK 8: FREQUENCY AND FILTER FIELDS\n")
    
    print(
      frequency_fields,
      n = Inf,
      width = Inf
    )
  }
}

# ------------------------------------------------------------
# 8. Available dataset identifiers
# ------------------------------------------------------------

dataset_type <- get_type(
  "DatasetId"
)

cat("\nCHECK 9: DATASET IDENTIFIERS\n")

if (!is.null(dataset_type)) {
  
  dataset_ids <- vapply(
    
    dataset_type$enumValues,
    
    function(x) x$name,
    
    character(1)
  )
  
  print(dataset_ids)
}

# ------------------------------------------------------------
# 9. Save diagnostic cache
# ------------------------------------------------------------

saveRDS(
  
  list(
    retrieval_time_utc = format(
      Sys.time(),
      tz = "UTC",
      usetz = TRUE
    ),
    
    api = API,
    pilot = pilot,
    schema = schema,
    root_fields = root_fields,
    transcript_fields = transcript_fields,
    variant_fields = variant_fields,
    frequency_fields = frequency_fields
  ),
  
  file.path(
    BASE_DIR,
    "cache",
    "06_gnomad_api_schema_audit.rds"
  )
)

cat("\n============================================\n")
cat("GNOMAD API SCHEMA AUDIT COMPLETE\n")
cat("============================================\n")
