
#!/usr/bin/env Rscript

# ============================================================
# MODULE 08h: FINAL DOMAIN FIGURES AND GENE-LEVEL TABLE
#
# Figure S08:
#   Protein architecture and observed variant localisation
#
# Figure S09:
#   Reference, population and annotation sensitivity
#
# Table S25:
#   Gene-level architecture and observed domain context
#
# Includes final reviewed figure caption corrections.
#
# No new hypothesis tests.
# No additional simulations.
# No modification of authoritative analytical caches.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
FIGURE_DIR <- file.path(BASE_DIR, "figures")
FIGURE_DATA_DIR <- file.path(BASE_DIR, "figure_data")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

for (path in c(
  FIGURE_DIR,
  FIGURE_DATA_DIR,
  TABLE_DIR,
  QC_DIR
)) {
  dir.create(
    path,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

input_paths <- setNames(
  file.path(
    CACHE_DIR,
    c(
      "08_primary_domain_architecture.rds",
      "08_observed_variant_domain_context.rds",
      "08_uniform_residue_architecture_null.rds",
      "08_stop_snv_opportunity_null.rds",
      "08_synonymous_domain_reference.rds",
      "08_matched_domain_sensitivity.rds",
      "08_pfam_domain_sensitivity.rds"
    )
  ),
  c(
    "architecture",
    "observed",
    "uniform",
    "opportunity",
    "synonymous",
    "matched",
    "pfam"
  )
)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(
  tools::md5sum(input_paths)
)

inputs <- lapply(input_paths, readRDS)

architecture <- inputs$architecture
observed <- inputs$observed
uniform <- inputs$uniform
opportunity <- inputs$opportunity
synonymous <- inputs$synonymous
matched <- inputs$matched
pfam <- inputs$pfam

# ------------------------------------------------------------
# 2. Validate all authoritative caches
# ------------------------------------------------------------

stopifnot(
  isTRUE(
    architecture$validation_summary$
      domain_architecture_complete
  ),
  isTRUE(
    observed$validation_summary$
      observed_variant_domain_annotation_complete
  ),
  isTRUE(
    uniform$validation_summary$
      uniform_residue_architecture_null_complete
  ),
  isTRUE(
    opportunity$validation_summary$
      stop_snv_opportunity_null_complete
  ),
  isTRUE(
    synonymous$validation_summary$
      synonymous_domain_reference_complete
  ),
  isTRUE(
    matched$validation_summary$
      matched_domain_sensitivity_complete
  ),
  isTRUE(
    pfam$validation_summary$
      pfam_domain_sensitivity_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Reconcile existing supplementary tables
# ------------------------------------------------------------

table_names <- c(
  "Table_S20_uniform_residue_architecture_comparisons.csv",
  "Table_S21_stop_snv_opportunity_comparisons.csv",
  "Table_S22_synonymous_domain_reference.csv",
  "Table_S23_matched_domain_sensitivity.csv",
  "Table_S24_pfam_domain_sensitivity.csv"
)

table_sources <- list(
  uniform$comparison_results,
  opportunity$comparison_results,
  synonymous$comparison_results,
  matched$comparison_results,
  pfam$comparison_results
)

table_qc <- dplyr::bind_rows(
  lapply(
    seq_along(table_names),
    function(i) {
      
      path <- file.path(
        TABLE_DIR,
        table_names[i]
      )
      
      stopifnot(file.exists(path))
      
      expected <- table_sources[[i]]
      
      actual <- readr::read_csv(
        path,
        show_col_types = FALSE
      )
      
      stopifnot(
        nrow(actual) == nrow(expected),
        identical(names(actual), names(expected))
      )
      
      field_matches <- vapply(
        names(expected),
        function(nm) {
          
          x <- actual[[nm]]
          y <- expected[[nm]]
          
          if (is.numeric(y)) {
            
            return(
              isTRUE(
                all.equal(
                  as.numeric(x),
                  as.numeric(y),
                  tolerance = 1e-10,
                  check.attributes = FALSE
                )
              )
            )
          }
          
          identical(
            as.character(x),
            as.character(y)
          )
        },
        logical(1)
      )
      
      tibble::tibble(
        table = table_names[i],
        n_rows = nrow(actual),
        n_columns = ncol(actual),
        n_matching_columns = sum(field_matches),
        all_fields_match = all(field_matches)
      )
    }
  )
)

stopifnot(
  nrow(table_qc) == 5L,
  all(table_qc$all_fields_match)
)

cat("\nCHECK 2: EXISTING TABLE RECONCILIATION\n")

print(
  table_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 4. Define consistent figure aesthetics
# ------------------------------------------------------------

COL_D <- "#D7191C"
COL_B <- "#9EADB7"
COL_B_OUTLINE <- "#405762"
COL_TEXT <- "#263238"

GROUP_LEVELS <- c(
  "Background",
  "Discordant"
)

GROUP_COLOURS <- c(
  Background = COL_B_OUTLINE,
  Discordant = COL_D
)

GROUP_FILLS <- c(
  Background = COL_B,
  Discordant = COL_D
)

MODEL_LEVELS <- c(
  "Uniform residues",
  "Stop-SNV opportunities",
  "Synonymous variants"
)

MODEL_COLOURS <- c(
  "Uniform residues" = "#84949E",
  "Stop-SNV opportunities" = "#4685AB",
  "Synonymous variants" = "#5A9C85"
)

RESOURCE_COLOURS <- c(
  InterPro = "#4685AB",
  Pfam = "#5A9C85"
)

model_label <- function(x) {
  
  x <- as.character(x)
  
  labels <- c(
    uniform = "Uniform residues",
    opportunity = "Stop-SNV opportunities",
    synonymous = "Synonymous variants"
  )
  
  stopifnot(all(x %in% names(labels)))
  
  factor(
    unname(labels[x]),
    levels = MODEL_LEVELS
  )
}

theme_publication <- function() {
  
  ggplot2::theme_classic(
    base_size = 10
  ) +
    
    ggplot2::theme(
      text = ggplot2::element_text(
        colour = COL_TEXT
      ),
      plot.title = ggplot2::element_text(
        size = 10.5,
        face = "bold"
      ),
      plot.subtitle = ggplot2::element_text(
        size = 8,
        colour = COL_B_OUTLINE
      ),
      axis.title = ggplot2::element_text(
        size = 9
      ),
      axis.text = ggplot2::element_text(
        size = 9
      ),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(
        size = 8
      ),
      plot.tag = ggplot2::element_text(
        size = 16,
        face = "bold"
      ),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = 9,
        face = "bold"
      ),
      panel.spacing = grid::unit(
        0.8,
        "lines"
      ),
      plot.margin = ggplot2::margin(
        7, 10, 7, 7
      )
    )
}

format_p <- function(x) {
  
  paste0(
    "P = ",
    formatC(
      x,
      digits = 3,
      format = "g"
    )
  )
}

# ------------------------------------------------------------
# 5. Prepare gene-level data
#
# Architecture panels use all 330 domain-annotated genes.
# Observed panels use 301 domain-evaluable genes.
# ------------------------------------------------------------

all_genes <- observed$gene_summary

stopifnot(
  nrow(all_genes) == 360L,
  !anyDuplicated(all_genes$gene),
  sum(
    all_genes$has_domain_annotation
  ) == 330L,
  sum(
    all_genes$observed_domain_evaluable
  ) == 301L
)

architecture_genes <- all_genes %>%
  dplyr::filter(
    has_domain_annotation
  ) %>%
  dplyr::mutate(
    group = factor(
      group,
      levels = GROUP_LEVELS
    )
  )

observed_genes <- all_genes %>%
  dplyr::filter(
    observed_domain_evaluable
  ) %>%
  dplyr::mutate(
    group = factor(
      group,
      levels = GROUP_LEVELS
    )
  )

stopifnot(
  nrow(architecture_genes) == 330L,
  nrow(observed_genes) == 301L,
  sum(
    observed_genes$n_domain_evaluable_variants
  ) == 2780L,
  sum(
    architecture_genes$group == "Discordant"
  ) == 31L,
  sum(
    architecture_genes$group == "Background"
  ) == 299L,
  sum(
    observed_genes$group == "Discordant"
  ) == 31L,
  sum(
    observed_genes$group == "Background"
  ) == 270L
)

cat("\nCHECK 3: FIGURE ANALYTICAL POPULATIONS\n")

cat("Architecture panels: 330 proteins\n")
cat("Observed panels: 301 proteins\n")
cat("Observed variants: 2780\n")

# ------------------------------------------------------------
# 6. Figure S08 panels A-D
# ------------------------------------------------------------

make_group_panel <- function(
    data,
    metric,
    title,
    subtitle,
    y_label
) {
  
  panel_data <- data %>%
    dplyr::transmute(
      gene,
      group,
      value = .data[[metric]]
    )
  
  stopifnot(
    all(is.finite(panel_data$value))
  )
  
  p <- ggplot2::ggplot(
    panel_data,
    ggplot2::aes(
      x = group,
      y = value,
      fill = group,
      colour = group
    )
  ) +
    
    ggplot2::geom_boxplot(
      width = 0.5,
      outlier.shape = NA,
      alpha = 0.25,
      linewidth = 0.5
    ) +
    
    ggplot2::geom_point(
      position = ggplot2::position_jitter(
        width = 0.13,
        height = 0,
        seed = 42
      ),
      size = 1.15,
      alpha = 0.5
    ) +
    
    ggplot2::scale_colour_manual(
      values = GROUP_COLOURS
    ) +
    
    ggplot2::scale_fill_manual(
      values = GROUP_FILLS
    ) +
    
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = y_label
    ) +
    
    theme_publication() +
    
    ggplot2::theme(
      legend.position = "none"
    )
  
  list(
    plot = p,
    data = panel_data
  )
}

# Panel A: annotated domain coverage.

s8a <- make_group_panel(
  architecture_genes %>%
    dplyr::mutate(
      coverage_percent =
        100 * domain_coverage_fraction
    ),
  "coverage_percent",
  "Annotated domain coverage",
  "330 domain-annotated proteins",
  "Covered protein sequence (%)"
)

# Panel B: domain-boundary density.

s8b <- make_group_panel(
  architecture_genes,
  "consolidated_boundaries_per_1000aa",
  "Domain-boundary density",
  "330 domain-annotated proteins",
  "Boundaries per 1,000 amino acids"
)

# Panel C: absolute boundary distance.

s8c <- make_group_panel(
  observed_genes,
  "median_boundary_distance_aa",
  "Observed absolute boundary distance",
  "301 domain-evaluable genes",
  "Median distance (amino acids)"
)

# Panel D: relative boundary distance.

s8d <- make_group_panel(
  observed_genes %>%
    dplyr::mutate(
      relative_distance_percent =
        100 * median_relative_boundary_distance
    ),
  "relative_distance_percent",
  "Observed relative boundary distance",
  "301 domain-evaluable genes",
  "Median distance (% protein length)"
)

# ------------------------------------------------------------
# 7. Figure S08e
#
# Compare observed gene-level distance against
# uniform-residue architecture reference.
#
# The diagonal represents observed = reference.
# No regression or hypothesis test is added.
# ------------------------------------------------------------

s8e_data <- observed_genes %>%
  dplyr::transmute(
    gene,
    group,
    observed_distance =
      median_boundary_distance_aa,
    reference_distance =
      uniform_residue_median_boundary_distance
  )

stopifnot(
  nrow(s8e_data) == 301L,
  all(is.finite(s8e_data$observed_distance)),
  all(is.finite(s8e_data$reference_distance))
)

# Use log1p-transformed coordinates to retain zeros.
# Display the axis tick labels in amino acids.

axis_breaks <- c(
  0, 10, 30, 100, 300, 1000, 3000
)

maximum_distance <- max(
  s8e_data$observed_distance,
  s8e_data$reference_distance
)

axis_breaks <- axis_breaks[
  axis_breaks <= maximum_distance * 1.2
]

s8e <- ggplot2::ggplot(
  s8e_data,
  ggplot2::aes(
    x = log1p(reference_distance),
    y = log1p(observed_distance),
    colour = group
  )
) +
  
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey55"
  ) +
  
  ggplot2::geom_point(
    size = 1.7,
    alpha = 0.65
  ) +
  
  ggplot2::scale_x_continuous(
    breaks = log1p(axis_breaks),
    labels = axis_breaks
  ) +
  
  ggplot2::scale_y_continuous(
    breaks = log1p(axis_breaks),
    labels = axis_breaks
  ) +
  
  ggplot2::scale_colour_manual(
    values = GROUP_COLOURS
  ) +
  
  ggplot2::coord_equal(
    xlim = c(0, log1p(maximum_distance)),
    ylim = c(0, log1p(maximum_distance))
  ) +
  
  ggplot2::labs(
    title = "Observed versus reference distance",
    subtitle = "Uniform-residue reference; log1p axes",
    x = "Reference distance (amino acids)",
    y = "Observed distance (amino acids)"
  ) +
  
  theme_publication() +
  
  ggplot2::theme(
    legend.position = "bottom"
  )

# ------------------------------------------------------------
# 8. Figure S08f
#
# Observed centred contrasts and central
# 95% simulated null intervals.
#
# Intervals are NOT confidence intervals.
# ------------------------------------------------------------

models <- list(
  uniform = uniform,
  opportunity = opportunity,
  synonymous = synonymous
)

s8f_data <- dplyr::bind_rows(
  lapply(
    names(models),
    function(nm) {
      
      models[[nm]]$comparison_results %>%
        dplyr::filter(
          endpoint == "boundary_distance"
        ) %>%
        dplyr::transmute(
          reference_model = nm,
          observed_raw_contrast,
          observed_centred_contrast,
          null_q025 = centred_null_q025,
          null_median = centred_null_median,
          null_q975 = centred_null_q975,
          empirical_p
        )
    }
  )
) %>%
  dplyr::mutate(
    model = model_label(reference_model),
    model = factor(
      model,
      levels = rev(MODEL_LEVELS)
    ),
    p_label = format_p(empirical_p)
  )

stopifnot(
  nrow(s8f_data) == 3L,
  all(
    s8f_data$observed_raw_contrast == 37
  ),
  all(
    s8f_data$observed_centred_contrast < 0
  )
)

s8f <- ggplot2::ggplot(
  s8f_data,
  ggplot2::aes(y = model)
) +
  
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey60"
  ) +
  
  ggplot2::geom_segment(
    ggplot2::aes(
      x = null_q025,
      xend = null_q975,
      yend = model
    ),
    colour = "grey65",
    linewidth = 1
  ) +
  
  ggplot2::geom_point(
    ggplot2::aes(
      x = observed_centred_contrast,
      colour = model
    ),
    size = 3
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      x = pmax(
        null_q975,
        observed_centred_contrast
      ),
      label = p_label
    ),
    hjust = -0.1,
    size = 2.7
  ) +
  
  ggplot2::scale_colour_manual(
    values = MODEL_COLOURS
  ) +
  
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(
      mult = c(0.08, 0.4)
    )
  ) +
  
  ggplot2::labs(
    title = "Reference-centred boundary distance",
    subtitle = "Raw contrast: +37 amino acids",
    x = "Discordant - Background (amino acids)",
    y = NULL
  ) +
  
  theme_publication() +
  
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 9. Assemble Figure S08
#
# Final caption clarification:
# Panels A-E contain gene-level observations.
# Panel F contains between-group contrasts.
# ------------------------------------------------------------

figure_s08 <-
  
  (s8a$plot | s8b$plot) /
  
  (s8c$plot | s8d$plot) /
  
  (s8e | s8f) +
  
  patchwork::plot_annotation(
    tag_levels = "A",
    caption = paste(
      "Panels A-E: each point represents one gene.",
      "\nPanel F: points represent observed between-group contrasts;",
      "grey segments denote central 95% simulated null intervals,",
      "not confidence intervals."
    ),
    theme = ggplot2::theme(
      plot.caption =
        ggplot2::element_text(
          size = 8,
          colour = COL_B_OUTLINE
        )
    )
  )

# ------------------------------------------------------------
# 10. Figure S09 panels A-B
#
# Population sensitivity analyses.
#
# Retain distinction between matched
# and unmatched contrast definitions.
# ------------------------------------------------------------

DESIGN_LEVELS <- c(
  "Minimum_1_variants",
  "Minimum_5_variants",
  "Minimum_10_variants",
  "Matched_A",
  "Matched_B"
)

DESIGN_LABELS <- c(
  "Full population",
  "At least 5 variants",
  "At least 10 variants",
  "LOEUF matched",
  "LOEUF + CDS matched"
)

sensitivity_data <- matched$comparison_results %>%
  dplyr::mutate(
    model = model_label(reference_model),
    population = factor(
      design,
      levels = DESIGN_LEVELS,
      labels = DESIGN_LABELS
    ),
    population = factor(
      population,
      levels = rev(DESIGN_LABELS)
    ),
    p_label = format_p(empirical_p)
  )

stopifnot(
  nrow(sensitivity_data) == 30L,
  !anyNA(sensitivity_data$population),
  !anyNA(sensitivity_data$model)
)

make_population_panel <- function(
    endpoint_name,
    multiplier,
    title,
    x_label
) {
  
  d <- sensitivity_data %>%
    dplyr::filter(
      endpoint == endpoint_name
    ) %>%
    dplyr::mutate(
      plotted_contrast =
        observed_centred_contrast * multiplier,
      plotted_lower =
        null_q025 * multiplier,
      plotted_upper =
        null_q975 * multiplier
    )
  
  stopifnot(
    nrow(d) == 15L
  )
  
  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(
      y = population
    )
  ) +
    
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey65"
    ) +
    
    ggplot2::geom_segment(
      ggplot2::aes(
        x = plotted_lower,
        xend = plotted_upper,
        yend = population
      ),
      colour = "grey65",
      linewidth = 0.8
    ) +
    
    ggplot2::geom_point(
      ggplot2::aes(
        x = plotted_contrast,
        colour = model,
        shape = paired
      ),
      size = 2.5
    ) +
    
    ggplot2::facet_wrap(
      ~ model,
      ncol = 1
    ) +
    
    ggplot2::scale_colour_manual(
      values = MODEL_COLOURS
    ) +
    
    ggplot2::scale_shape_manual(
      values = c(
        "FALSE" = 16,
        "TRUE" = 17
      ),
      labels = c(
        "FALSE" = "Unmatched",
        "TRUE" = "Matched"
      )
    ) +
    
    ggplot2::labs(
      title = title,
      x = x_label,
      y = NULL
    ) +
    
    theme_publication() +
    
    ggplot2::theme(
      legend.position = "none"
    )
  
  list(
    plot = p,
    data = d
  )
}

# Panel A: boundary-distance population sensitivity.

s9a <- make_population_panel(
  endpoint_name = "boundary_distance",
  multiplier = 1,
  title = "Boundary-distance sensitivity",
  x_label = "Centred contrast (amino acids)"
)

# Panel B: terminal-position population sensitivity.

s9b <- make_population_panel(
  endpoint_name = "after_last_domain",
  multiplier = 100,
  title = "Terminal-position sensitivity",
  x_label = "Centred contrast (percentage points)"
)

# ------------------------------------------------------------
# 11. Figure S09 panels C-D
#
# Common population:
#   30 Discordant / 262 Background genes.
#
# Identical reference draws across resources.
# ------------------------------------------------------------

resource_data <- pfam$comparison_results %>%
  dplyr::mutate(
    model = model_label(reference_model),
    model = factor(
      model,
      levels = rev(MODEL_LEVELS)
    ),
    resource = factor(
      resource,
      levels = c("InterPro", "Pfam")
    ),
    p_label = format_p(empirical_p)
  )

stopifnot(
  nrow(resource_data) == 12L,
  all(resource_data$n_discordant == 30L),
  all(resource_data$n_background == 262L),
  all(
    resource_data$n_discordant_variants == 677L
  ),
  all(
    resource_data$n_background_variants == 2037L
  )
)

make_resource_panel <- function(
    endpoint_name,
    multiplier,
    title,
    x_label
) {
  
  d <- resource_data %>%
    dplyr::filter(
      endpoint == endpoint_name
    ) %>%
    dplyr::mutate(
      plotted_contrast =
        observed_centred_contrast * multiplier,
      plotted_lower =
        null_q025 * multiplier,
      plotted_upper =
        null_q975 * multiplier
    )
  
  stopifnot(nrow(d) == 6L)
  
  dodge <- ggplot2::position_dodge(
    width = 0.55
  )
  
  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = plotted_contrast,
      y = model,
      colour = resource,
      group = resource
    )
  ) +
    
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey65"
    ) +
    
    ggplot2::geom_errorbar(
      ggplot2::aes(
        xmin = plotted_lower,
        xmax = plotted_upper
      ),
      orientation = "y",
      width = 0.15,
      linewidth = 0.6,
      position = dodge
    ) +
    
    ggplot2::geom_point(
      size = 2.7,
      position = dodge
    ) +
    
    ggplot2::scale_colour_manual(
      values = RESOURCE_COLOURS
    ) +
    
    ggplot2::labs(
      title = title,
      subtitle = "Common population: 292 genes",
      x = x_label,
      y = NULL
    ) +
    
    theme_publication() +
    
    ggplot2::theme(
      legend.position = "bottom"
    )
  
  list(
    plot = p,
    data = d
  )
}

# Panel C: boundary-distance annotation sensitivity.

s9c <- make_resource_panel(
  endpoint_name = "boundary_distance",
  multiplier = 1,
  title = "Boundary distance by annotation resource",
  x_label = "Centred contrast (amino acids)"
)

# Panel D: terminal-position annotation sensitivity.

s9d <- make_resource_panel(
  endpoint_name = "after_last_domain",
  multiplier = 100,
  title = "Terminal position by annotation resource",
  x_label = "Centred contrast (percentage points)"
)

# ------------------------------------------------------------
# 12. Assemble Figure S09
#
# Final caption clarification:
# Matched/unmatched symbols apply to panels A-B.
# Panels C-D use differences between group medians.
# ------------------------------------------------------------

figure_s09 <-
  
  (
    (s9a$plot | s9b$plot) /
      
      (s9c$plot | s9d$plot)
  ) +
  
  patchwork::plot_layout(
    heights = c(2.5, 1)
  ) +
  
  patchwork::plot_annotation(
    tag_levels = "A",
    caption = paste(
      "Intervals denote central 95% simulated",
      "null intervals, not confidence intervals.",
      "\nPanels A-B: circles denote differences between group medians;",
      "triangles denote median within-pair differences.",
      "\nPanels C-D: differences between group medians.",
      "All sensitivity analyses are exploratory."
    ),
    theme = ggplot2::theme(
      plot.caption =
        ggplot2::element_text(
          size = 8,
          colour = COL_B_OUTLINE
        )
    )
  )

# ------------------------------------------------------------
# 13. Export panel-specific source data
# ------------------------------------------------------------

figure_data <- list(
  "Figure_S08a_data.csv" = s8a$data,
  "Figure_S08b_data.csv" = s8b$data,
  "Figure_S08c_data.csv" = s8c$data,
  "Figure_S08d_data.csv" = s8d$data,
  "Figure_S08e_data.csv" = s8e_data,
  "Figure_S08f_data.csv" = s8f_data,
  "Figure_S09a_data.csv" = s9a$data,
  "Figure_S09b_data.csv" = s9b$data,
  "Figure_S09c_data.csv" = s9c$data,
  "Figure_S09d_data.csv" = s9d$data
)

for (nm in names(figure_data)) {
  
  readr::write_csv(
    figure_data[[nm]],
    file.path(
      FIGURE_DATA_DIR,
      nm
    )
  )
}

figure_data_qc <- tibble::tibble(
  file = names(figure_data),
  n_rows = vapply(
    figure_data,
    nrow,
    integer(1)
  ),
  exists = file.exists(
    file.path(
      FIGURE_DATA_DIR,
      names(figure_data)
    )
  )
)

stopifnot(
  nrow(figure_data_qc) == 10L,
  all(figure_data_qc$exists),
  identical(
    unname(figure_data_qc$n_rows),
    c(
      330L, 330L,
      301L, 301L, 301L,
      3L,
      15L, 15L,
      6L, 6L
    )
  )
)

cat("\nCHECK 4: PANEL SOURCE DATA\n")

print(
  figure_data_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 14. Table S25: gene-level domain architecture
#
# Preserve all original 360 representative genes.
#
# For genes without domain annotations,
# literal annotated coverage can be zero.
#
# This is not evidence of biological domain absence.
# Undefined observed context remains NA.
# ------------------------------------------------------------

table_s25 <- all_genes %>%
  dplyr::select(
    gene,
    group,
    transcript,
    versioned_protein_id,
    protein_length_aa,
    has_domain_annotation,
    n_original_domain_intervals,
    n_unique_domain_intervals,
    n_consolidated_domain_intervals,
    n_distinct_domain_accessions,
    n_union_regions,
    n_domain_covered_residues,
    domain_coverage_fraction,
    n_consolidated_boundaries,
    consolidated_boundaries_per_1000aa,
    first_domain_start,
    last_domain_end,
    terminal_uncovered_fraction,
    uniform_residue_median_boundary_distance,
    n_primary_stop_gained,
    n_domain_evaluable_variants,
    observed_domain_evaluable,
    observed_domain_status,
    proportion_within_domain,
    median_boundary_distance_aa,
    median_relative_boundary_distance,
    proportion_after_last_domain,
    median_downstream_domain_fraction,
    mean_downstream_domain_fraction,
    median_original_boundary_distance_aa,
    median_union_boundary_distance_aa
  ) %>%
  dplyr::arrange(
    group,
    gene
  )

stopifnot(
  nrow(table_s25) == 360L,
  !anyDuplicated(table_s25$gene),
  sum(table_s25$has_domain_annotation) ==
    330L,
  sum(table_s25$observed_domain_evaluable) ==
    301L,
  sum(table_s25$n_primary_stop_gained) ==
    2912L,
  sum(
    table_s25$n_domain_evaluable_variants
  ) == 2780L,
  all(
    is.na(
      table_s25$median_boundary_distance_aa[
        !table_s25$observed_domain_evaluable
      ]
    )
  )
)

table_s25_path <- file.path(
  TABLE_DIR,
  "Table_S25_gene_level_domain_architecture.csv"
)

readr::write_csv(
  table_s25,
  table_s25_path
)

cat("\nCHECK 5: TABLE S25 VALIDATION\n")

print(
  table_s25 %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_domain_annotated =
        sum(has_domain_annotation),
      n_domain_evaluable =
        sum(observed_domain_evaluable),
      n_stop_gained =
        sum(n_primary_stop_gained),
      n_evaluable_variants =
        sum(n_domain_evaluable_variants),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 15. Save figures
#
# Standard PDF device avoids previous
# Cairo/X11 problems.
#
# PNG exports at 600 dpi.
# ------------------------------------------------------------

figure_paths <- c(
  S08_pdf = file.path(
    FIGURE_DIR,
    "Figure_S08_domain_architecture.pdf"
  ),
  S08_png = file.path(
    FIGURE_DIR,
    "Figure_S08_domain_architecture.png"
  ),
  S09_pdf = file.path(
    FIGURE_DIR,
    "Figure_S09_domain_sensitivity.pdf"
  ),
  S09_png = file.path(
    FIGURE_DIR,
    "Figure_S09_domain_sensitivity.png"
  )
)

ggplot2::ggsave(
  filename = figure_paths[["S08_pdf"]],
  plot = figure_s08,
  width = 12,
  height = 13,
  units = "in",
  device = grDevices::pdf
)

ggplot2::ggsave(
  filename = figure_paths[["S08_png"]],
  plot = figure_s08,
  width = 12,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_paths[["S09_pdf"]],
  plot = figure_s09,
  width = 13,
  height = 15,
  units = "in",
  device = grDevices::pdf
)

ggplot2::ggsave(
  filename = figure_paths[["S09_png"]],
  plot = figure_s09,
  width = 13,
  height = 15,
  units = "in",
  dpi = 600,
  bg = "white"
)

figure_file_qc <- tibble::tibble(
  figure = names(figure_paths),
  path = unname(figure_paths),
  exists = file.exists(figure_paths),
  size_bytes = file.info(figure_paths)$size
)

stopifnot(
  all(figure_file_qc$exists),
  all(figure_file_qc$size_bytes > 0)
)

cat("\nCHECK 6: FIGURE EXPORTS\n")

print(
  figure_file_qc,
  width = Inf
)

# ------------------------------------------------------------
# 16. Save reusable plot objects
# ------------------------------------------------------------

plot_s08_path <- file.path(
  CACHE_DIR,
  "Figure_S08_plot.rds"
)

plot_s09_path <- file.path(
  CACHE_DIR,
  "Figure_S09_plot.rds"
)

saveRDS(
  figure_s08,
  plot_s08_path
)

saveRDS(
  figure_s09,
  plot_s09_path
)

# ------------------------------------------------------------
# 17. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_existing_tables_reconciled =
    sum(table_qc$all_fields_match),
  n_architecture_genes =
    nrow(architecture_genes),
  n_observed_genes =
    nrow(observed_genes),
  n_common_resource_genes = 292L,
  n_figures = 2L,
  n_figure_panels = length(figure_data),
  n_figure_files =
    sum(figure_file_qc$exists),
  n_figure_source_files =
    sum(figure_data_qc$exists),
  n_table_s25_genes =
    nrow(table_s25),
  n_table_s25_domain_evaluable =
    sum(table_s25$observed_domain_evaluable),
  n_table_s25_observed_variants =
    sum(table_s25$n_primary_stop_gained),
  n_table_s25_evaluable_variants =
    sum(table_s25$n_domain_evaluable_variants),
  new_hypothesis_tests_performed = FALSE,
  new_simulations_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(tools::md5sum(input_paths)),
      input_md5
    )
)

validation_summary$
  domain_figure_generation_complete <-
  validation_summary$
  n_existing_tables_reconciled == 5L &
  validation_summary$n_architecture_genes == 330L &
  validation_summary$n_observed_genes == 301L &
  validation_summary$n_figures == 2L &
  validation_summary$n_figure_panels == 10L &
  validation_summary$n_figure_files == 4L &
  validation_summary$n_figure_source_files == 10L &
  validation_summary$n_table_s25_genes == 360L &
  validation_summary$
  n_table_s25_domain_evaluable == 301L &
  validation_summary$
  n_table_s25_observed_variants == 2912L &
  validation_summary$
  n_table_s25_evaluable_variants == 2780L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      domain_figure_generation_complete
  )
)

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 18. Export final QC evidence
# ------------------------------------------------------------

qc_outputs <- list(
  "08h_table_reconciliation.csv" =
    table_qc,
  "08h_figure_source_data_qc.csv" =
    figure_data_qc,
  "08h_figure_file_qc.csv" =
    figure_file_qc,
  "08h_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(
      QC_DIR,
      nm
    )
  )
}

# ------------------------------------------------------------
# 19. Save final figure generation cache
# ------------------------------------------------------------

result <- list(
  input_provenance = tibble::tibble(
    input_file = unname(input_paths),
    md5 = input_md5
  ),
  table_qc = table_qc,
  figure_data_qc = figure_data_qc,
  figure_file_qc = figure_file_qc,
  figure_paths = figure_paths,
  table_s25_path = table_s25_path,
  plot_s08_path = plot_s08_path,
  plot_s09_path = plot_s09_path,
  validation_summary = validation_summary
)

saveRDS(
  result,
  file.path(
    CACHE_DIR,
    "08_domain_figure_generation.rds"
  )
)

# ------------------------------------------------------------
# 20. Completion message
# ------------------------------------------------------------

cat("\n============================================\n")
cat("DOMAIN FIGURE GENERATION COMPLETE\n")
cat("============================================\n")

cat("\nExisting supplementary tables verified: 5/5\n")
cat("Supplementary figures generated: 2\n")
cat("Figure panels generated: 10\n")
cat("Panel source-data files: 10\n")
cat("Table S25 genes: 360\n")
cat("New hypothesis tests performed: FALSE\n")
cat("New simulations performed: FALSE\n")
cat("Original analytical inputs unchanged: TRUE\n")

cat("\nFigure S08 caption revised: TRUE\n")
cat("Figure S09 caption revised: TRUE\n")

cat("\nFigure files:\n")

print(figure_paths)

cat("\nGene-level supplementary table:\n")

cat(table_s25_path, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
