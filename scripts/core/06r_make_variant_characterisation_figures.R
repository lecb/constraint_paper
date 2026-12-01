
#!/usr/bin/env Rscript

# ============================================================
# MODULE 06r: VARIANT CHARACTERISATION FIGURES
#
# Figure S4:
#   Archived variant reconstruction and reconciliation
#
# Figure S5:
#   Baseline variant characteristics
#
# Validate supplementary Tables S10-S12.
# Preserve existing analytical populations and statistics.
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
TABLE_DIR <- file.path(BASE_DIR, "tables")
FIGURE_DIR <- file.path(BASE_DIR, "figures")
FIGURE_DATA_DIR <- file.path(BASE_DIR, "figure_data")
QC_DIR <- file.path(BASE_DIR, "qc")

FINAL_PATH <- file.path(
  CACHE_DIR,
  "06_constraint_aligned_variants_final.rds"
)

CHAR_PATH <- file.path(
  CACHE_DIR,
  "06_primary_variant_characterisation.rds"
)

CANDIDATE_PATH <- file.path(
  CACHE_DIR,
  "06_archived_full_population_candidates.rds"
)

COVERAGE_PATH <- file.path(
  CACHE_DIR,
  "06_archived_full_population_coverage.rds"
)

input_paths <- c(
  FINAL_PATH,
  CHAR_PATH,
  CANDIDATE_PATH,
  COVERAGE_PATH
)

stopifnot(all(file.exists(input_paths)))

input_md5 <- unname(
  tools::md5sum(input_paths)
)

dir.create(
  FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  FIGURE_DATA_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load authoritative analytical resources
# ------------------------------------------------------------

final <- readRDS(FINAL_PATH)

x <- readRDS(CHAR_PATH)

coverage <- readRDS(COVERAGE_PATH)

candidate <- readRDS(CANDIDATE_PATH)

stopifnot(
  isTRUE(
    final$validation_summary$
      full_constraint_reconciliation_signed_off
  ),
  
  isTRUE(
    x$validation_summary$
      baseline_characterisation_complete
  ),
  
  isTRUE(
    candidate$validation_summary$
      complete_extraction_verified
  ),
  
  nrow(final$gene_reconciliation) == 360L,
  
  nrow(final$primary_plof) == 4394L,
  
  nrow(final$primary_synonymous) == 213775L,
  
  nrow(candidate$variants) == 305960L,
  
  nrow(x$gene_summary) == 360L,
  
  sum(x$gene_summary$proportion_evaluable) ==
    341L,
  
  sum(!x$gene_summary$proportion_evaluable) ==
    19L,
  
  all(
    final$gene_reconciliation$
      both_counts_exact
  )
)

n_candidates <- nrow(candidate$variants)

rm(candidate)

invisible(gc())

cat("\nCHECK 1: ANALYTICAL INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 3. Validate supplementary Tables S10-S12
#
# CSV metadata and integer/double storage differences
# are not treated as discrepancies.
#
# Require identical column order, row order,
# missingness and underlying values.
# ------------------------------------------------------------

validate_csv <- function(
    filename,
    expected
) {
  
  path <- file.path(
    TABLE_DIR,
    filename
  )
  
  stopifnot(file.exists(path))
  
  observed <- readr::read_csv(
    path,
    show_col_types = FALSE
  )
  
  stopifnot(
    nrow(readr::problems(observed)) == 0L,
    
    identical(
      names(observed),
      names(expected)
    ),
    
    nrow(observed) == nrow(expected)
  )
  
  field_qc <- vapply(
    names(expected),
    
    function(nm) {
      
      a <- observed[[nm]]
      
      b <- expected[[nm]]
      
      if (!identical(is.na(a), is.na(b))) {
        return(FALSE)
      }
      
      if (is.numeric(b)) {
        
        if (!is.numeric(a) &&
            !all(is.na(b))) {
          return(FALSE)
        }
        
        return(
          isTRUE(
            all.equal(
              as.numeric(a),
              as.numeric(b),
              tolerance = 1e-12,
              check.attributes = FALSE
            )
          )
        )
      }
      
      identical(
        as.character(a),
        as.character(b)
      )
    },
    
    logical(1)
  )
  
  stopifnot(all(field_qc))
  
  tibble::tibble(
    table = filename,
    n_rows = nrow(observed),
    n_columns = ncol(observed),
    n_fields_verified = sum(field_qc),
    values_verified = TRUE
  )
}

table_qc <- dplyr::bind_rows(
  
  validate_csv(
    "Table_S10_constraint_count_reconciliation.csv",
    final$gene_reconciliation
  ),
  
  validate_csv(
    "Table_S11_primary_variant_characteristics.csv",
    x$pooled_long
  ),
  
  validate_csv(
    "Table_S12_gene_level_variant_comparisons.csv",
    x$comparisons
  )
)

cat("\nCHECK 2: SUPPLEMENTARY TABLE VALIDATION\n")

print(
  table_qc,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 4. Shared publication styling
# ------------------------------------------------------------

GROUP_LEVELS <- c(
  "Background",
  "Discordant"
)

GROUP_COLOURS <- c(
  Background = "#9EADB7",
  Discordant = "#D7191C"
)

GROUP_OUTLINES <- c(
  Background = "#405762",
  Discordant = "#D7191C"
)

TEXT_COLOUR <- "#263238"

publication_theme <- function(
    base_size = 10
) {
  
  ggplot2::theme_classic(
    base_size = base_size
  ) +
    
    ggplot2::theme(
      
      text = element_text(
        colour = TEXT_COLOUR
      ),
      
      plot.title = element_text(
        size = 10.5,
        face = "bold"
      ),
      
      plot.subtitle = element_text(
        size = 8,
        colour = TEXT_COLOUR
      ),
      
      axis.title = element_text(
        size = 9
      ),
      
      axis.text = element_text(
        size = 9,
        colour = TEXT_COLOUR
      ),
      
      plot.tag = element_text(
        size = 16,
        face = "bold"
      ),
      
      legend.title = element_blank(),
      
      legend.text = element_text(
        size = 9
      ),
      
      legend.position = "bottom",
      
      plot.margin = margin(
        8, 10, 8, 10
      )
    )
}

# ------------------------------------------------------------
# 5. Figure S4a: eligibility flow
#
# Construct all counts from validated caches.
# Candidate records are not all positive-AC variants.
# ------------------------------------------------------------

flow <- final$population_flow

plof_flow <- flow %>%
  dplyr::filter(
    variant_class == "HC pLoF"
  )

syn_flow <- flow %>%
  dplyr::filter(
    variant_class == "Synonymous"
  )

stopifnot(
  nrow(plof_flow) == 1L,
  nrow(syn_flow) == 1L
)

fmt <- function(n) {
  format(
    n,
    big.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}

n_provisional <- sum(
  flow$provisional_SNVs
)

n_initial_excluded <-
  n_candidates - n_provisional

stopifnot(
  n_provisional == 236559L,
  n_initial_excluded == 69401L
)

# Save the underlying workflow values.

flow_data <- tibble::tibble(
  stage = c(
    "Archived candidate records",
    "Provisional rare PASS positive-AC SNVs",
    "Excluded before coverage annotation",
    "Provisional HC pLoF SNVs",
    "Provisional synonymous SNVs",
    "HC pLoF excluded below 30x",
    "Synonymous excluded below 30x",
    "Synonymous mixed consequences excluded",
    "Final HC pLoF SNVs",
    "Final synonymous SNVs"
  ),
  
  n_records = c(
    n_candidates,
    n_provisional,
    n_initial_excluded,
    plof_flow$provisional_SNVs,
    syn_flow$provisional_SNVs,
    plof_flow$below_30x,
    syn_flow$below_30x,
    syn_flow$mixed_consequence_excluded,
    plof_flow$final_primary_variants,
    syn_flow$final_primary_variants
  )
)

flow_boxes <- tibble::tibble(
  
  x = c(5, 2.5, 7.5, 2.5, 7.5),
  
  y = c(8.5, 5.4, 5.4, 1.2, 1.2),
  
  width = c(5.2, 4.2, 4.2, 4.2, 4.2),
  
  height = c(1.1, 1.1, 1.1, 1.3, 1.3),
  
  label = c(
    
    paste0(
      fmt(n_candidates),
      "\nArchived candidate records"
    ),
    
    paste0(
      fmt(plof_flow$provisional_SNVs),
      "\nProvisional HC pLoF SNVs"
    ),
    
    paste0(
      fmt(syn_flow$provisional_SNVs),
      "\nProvisional synonymous SNVs"
    ),
    
    paste0(
      fmt(plof_flow$final_primary_variants),
      "\nPrimary HC pLoF SNVs"
    ),
    
    paste0(
      fmt(syn_flow$final_primary_variants),
      "\nPrimary synonymous SNVs"
    )
  )
)

flow_arrows <- tibble::tibble(
  x = c(5, 5, 2.5, 7.5),
  y = c(7.95, 7.95, 4.85, 4.85),
  xend = c(2.5, 7.5, 2.5, 7.5),
  yend = c(5.95, 5.95, 1.85, 1.85)
)

flow_labels <- tibble::tibble(
  x = c(5, 2.5, 7.5),
  
  y = c(7.0, 3.4, 3.4),
  
  label = c(
    
    paste0(
      "PASS, AC > 0, SNV, AF <= 0.001,\n",
      "relevant consequence\n",
      fmt(n_provisional), " retained; ",
      fmt(n_initial_excluded), " excluded"
    ),
    
    paste0(
      fmt(plof_flow$below_30x),
      " excluded: depth < 30x\n",
      "0 missing coverage"
    ),
    
    paste0(
      fmt(syn_flow$below_30x),
      " excluded: depth < 30x\n",
      fmt(
        syn_flow$mixed_consequence_excluded
      ),
      " mixed consequences excluded\n",
      "0 missing coverage"
    )
  )
)

p4a <- ggplot() +
  
  geom_segment(
    data = flow_arrows,
    
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    
    colour = "#647783",
    
    linewidth = 0.5,
    
    arrow = grid::arrow(
      length = grid::unit(0.10, "inches"),
      type = "closed"
    )
  ) +
  
  geom_rect(
    data = flow_boxes,
    
    aes(
      xmin = x - width / 2,
      xmax = x + width / 2,
      ymin = y - height / 2,
      ymax = y + height / 2
    ),
    
    fill = "#F0F3F5",
    colour = "#647783",
    linewidth = 0.5
  ) +
  
  geom_text(
    data = flow_boxes,
    
    aes(
      x = x,
      y = y,
      label = label
    ),
    
    size = 3.3,
    
    fontface = "bold",
    
    colour = TEXT_COLOUR,
    
    lineheight = 1.05
  ) +
  
  geom_label(
    data = flow_labels,
    
    aes(
      x = x,
      y = y,
      label = label
    ),
    
    size = 3,
    
    colour = TEXT_COLOUR,
    
    fill = "white",
    
    linewidth = 0,
    
    lineheight = 1.05
  ) +
  
  coord_cartesian(
    xlim = c(0, 10),
    ylim = c(0.35, 9.3),
    expand = FALSE
  ) +
  
  labs(
    title = "Variant reconstruction and eligibility",
    subtitle = "Archived gnomAD v4.1 exomes; 360 representative transcripts"
  ) +
  
  theme_void(
    base_size = 10
  ) +
  
  theme(
    plot.title = element_text(
      size = 10.5,
      face = "bold"
    ),
    
    plot.subtitle = element_text(
      size = 8
    ),
    
    plot.margin = margin(
      8, 10, 8, 10
    ),
    
    plot.tag = element_text(
      size = 16,
      face = "bold"
    )
  )

# ------------------------------------------------------------
# 6. Figure S4b-c: exact count reconciliation
#
# log10(1 + count) retains zero-count genes.
#
# Points remain on the identity line.
# Do not jitter exact matches.
# ------------------------------------------------------------

reconciliation_data <- final$gene_reconciliation %>%
  
  dplyr::mutate(
    group = factor(
      group,
      levels = GROUP_LEVELS
    )
  ) %>%
  
  dplyr::arrange(group)

stopifnot(
  all(
    reconciliation_data$frozen_plof ==
      reconciliation_data$reconstructed_plof
  ),
  
  all(
    reconciliation_data$frozen_synonymous ==
      reconciliation_data$
      reconstructed_synonymous
  ),
  
  sum(
    reconciliation_data$frozen_plof == 0
  ) == 19L
)

make_reconciliation_panel <- function(
    frozen_col,
    reconstructed_col,
    title,
    count_breaks
) {
  
  d <- reconciliation_data %>%
    
    dplyr::mutate(
      
      x_plot = log10(
        1 + .data[[frozen_col]]
      ),
      
      y_plot = log10(
        1 + .data[[reconstructed_col]]
      )
    )
  
  total_count <- sum(
    d[[frozen_col]]
  )
  
  upper_limit <- max(
    c(d$x_plot, d$y_plot)
  ) * 1.05
  
  ggplot(
    d,
    
    aes(
      x = x_plot,
      y = y_plot,
      colour = group
    )
  ) +
    
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      colour = "#647783",
      linewidth = 0.6
    ) +
    
    geom_point(
      size = 2.1,
      alpha = 0.65
    ) +
    
    scale_colour_manual(
      values = GROUP_OUTLINES
    ) +
    
    scale_x_continuous(
      breaks = log10(
        1 + count_breaks
      ),
      
      labels = fmt(count_breaks)
    ) +
    
    scale_y_continuous(
      breaks = log10(
        1 + count_breaks
      ),
      
      labels = fmt(count_breaks)
    ) +
    
    coord_equal(
      xlim = c(0, upper_limit),
      ylim = c(0, upper_limit)
    ) +
    
    labs(
      
      title = title,
      
      subtitle = paste0(
        "360/360 exact matches; ",
        fmt(total_count),
        " variants"
      ),
      
      x = "Frozen gnomAD count (log10[count + 1] scale)",
      
      y = "Reconstructed count (log10[count + 1] scale)"
    ) +
    
    publication_theme()
}

p4b <- make_reconciliation_panel(
  
  frozen_col = "frozen_plof",
  
  reconstructed_col =
    "reconstructed_plof",
  
  title = "HC pLoF count reconciliation",
  
  count_breaks = c(
    0, 1, 5, 10, 25, 50, 100
  )
)

p4c <- make_reconciliation_panel(
  
  frozen_col = "frozen_synonymous",
  
  reconstructed_col =
    "reconstructed_synonymous",
  
  title = "Synonymous count reconciliation",
  
  count_breaks = c(
    0, 10, 100, 1000, 2500
  )
)

fig_S4 <-
  
  (p4a / (p4b | p4c)) +
  
  plot_layout(
    heights = c(1.05, 1),
    guides = "collect"
  ) +
  
  plot_annotation(
    tag_levels = "a"
  )

fig_S4 <- fig_S4 &
  theme(
    legend.position = "bottom"
  )

# ------------------------------------------------------------
# 7. Figure S5: gene-level characteristics
#
# 19 zero-pLoF genes remain in analytical gene
# summaries, but their variant proportions and
# frequency summaries are undefined.
#
# Display 309 background and 32 discordant genes.
# ------------------------------------------------------------

gene_plot_data <- x$gene_summary %>%
  
  dplyr::filter(
    proportion_evaluable
  ) %>%
  
  dplyr::mutate(
    group = factor(
      group,
      levels = GROUP_LEVELS
    )
  )

stopifnot(
  
  nrow(gene_plot_data) == 341L,
  
  sum(
    gene_plot_data$group == "Background"
  ) == 309L,
  
  sum(
    gene_plot_data$group == "Discordant"
  ) == 32L
)

# Plotting units do not alter the original statistics.

gene_panel_spec <- tibble::tribble(
  
  ~metric, ~title, ~y_label, ~multiplier,
  
  "proportion_stop_gained",
  "Stop-gained variants",
  "Stop gained (%)",
  100,
  
  "proportion_singleton",
  "Singleton variants",
  "Singletons (%)",
  100,
  
  "proportion_flagged",
  "LOFTEE-flagged variants",
  "LOFTEE flagged (%)",
  100,
  
  "mean_AC",
  "Mean allele count",
  "Mean AC per variant",
  1,
  
  "median_AF",
  "Median allele frequency",
  "Median AF (per million)",
  1e6
)

make_gene_panel <- function(
    metric,
    title,
    y_label,
    multiplier
) {
  
  stats_row <- x$comparisons %>%
    
    dplyr::filter(
      .data$metric == .env$metric
    )
  
  stopifnot(
    
    nrow(stats_row) == 1L,
    
    is.finite(stats_row$p_BH),
    
    stats_row$n_discordant == 32L,
    
    stats_row$n_background == 309L
  )
  
  d <- gene_plot_data %>%
    
    dplyr::mutate(
      
      plot_value =
        .data[[metric]] * multiplier
    )
  
  stopifnot(
    all(is.finite(d$plot_value))
  )
  
  p_label <- paste0(
    
    "BH-adjusted P = ",
    
    format.pval(
      stats_row$p_BH,
      digits = 3,
      eps = 0.0001
    )
  )
  
  p <- ggplot(
    d,
    
    aes(
      x = group,
      y = plot_value
    )
  ) +
    
    geom_boxplot(
      aes(
        fill = group,
        colour = group
      ),
      
      width = 0.45,
      
      alpha = 0.25,
      
      outlier.shape = NA,
      
      linewidth = 0.5
    ) +
    
    geom_point(
      aes(
        colour = group
      ),
      
      position = position_jitter(
        width = 0.15,
        height = 0,
        seed = 42
      ),
      
      size = 1.4,
      
      alpha = 0.45
    ) +
    
    scale_fill_manual(
      values = GROUP_COLOURS
    ) +
    
    scale_colour_manual(
      values = GROUP_OUTLINES
    ) +
    
    scale_x_discrete(
      labels = c(
        Background = "Background\n(n = 309)",
        Discordant = "Discordant\n(n = 32)"
      )
    ) +
    
    labs(
      title = title,
      subtitle = p_label,
      x = NULL,
      y = y_label
    ) +
    
    publication_theme() +
    
    theme(
      legend.position = "none"
    )
  # Improve visual resolution of skewed distributions.
  # Transform display coordinates after statistical
  # calculation, preserving the original boxplot summaries.
  
  if (metric == "proportion_flagged") {
    
    p <- p +
      
      coord_transform(y = "sqrt") +
      
      scale_y_continuous(
        breaks = c(0, 1, 5, 10, 25, 50, 100)
      ) +
      
      labs(
        y = "LOFTEE flagged (%)",
        caption = "Square-root scale"
      )
  }
  
  if (metric == "mean_AC") {
    
    p <- p +
      
      coord_transform(y = "log10") +
      
      scale_y_continuous(
        breaks = c(1, 2, 5, 10, 25, 50),
        expand = expansion(mult = 0)
      ) +
      
      labs(
        y = "Mean AC per variant",
        caption = "Log10 scale"
      )
  }
  
  if (metric == "median_AF") {
    
    p <- p +
      
      coord_transform(y = "log10") +
      
      scale_y_continuous(
        breaks = c(0.5, 1, 2, 5, 10),
        expand = expansion(mult = 0)
      ) +
      
      labs(
        y = "Median AF (per million)",
        caption = "Log10 scale"
      )
  }
  
  p <- p +
    
    theme(
      plot.caption = element_text(
        size = 7,
        colour = TEXT_COLOUR
      )
    )
  p <- p +
    
    guides(
      fill = "none",
      colour = "none"
    )
  return(p)
}

gene_panels <- lapply(
  
  seq_len(nrow(gene_panel_spec)),
  
  function(i) {
    
    do.call(
      
      make_gene_panel,
      
      as.list(
        gene_panel_spec[i, ]
      )
    )
  }
)

# ------------------------------------------------------------
# 8. Figure S5f: descriptive allele-count distribution
#
# Pooled variants are not independent observations.
#
# Display the proportions without inferential P values.
# Use a square-root axis to retain the rare categories.
# ------------------------------------------------------------

ac_plot_data <- x$AC_distribution %>%
  
  dplyr::mutate(
    
    group = factor(
      group,
      levels = GROUP_LEVELS
    ),
    
    AC_category = factor(
      AC_category,
      
      levels = c(
        "1",
        "2",
        "3-5",
        "6-10",
        "11-50",
        "51+"
      )
    ),
    
    percent = 100 * proportion
  )

stopifnot(
  
  nrow(ac_plot_data) == 12L,
  
  sum(ac_plot_data$n_variants) ==
    4394L
)

ac_totals <- ac_plot_data %>%
  
  dplyr::group_by(group) %>%
  
  dplyr::summarise(
    
    n_variants =
      sum(n_variants),
    
    total_proportion =
      sum(proportion),
    
    .groups = "drop"
  )

stopifnot(
  all(
    abs(
      ac_totals$total_proportion - 1
    ) < 1e-12
  )
)

p5f <- ggplot(
  
  ac_plot_data,
  
  aes(
    x = AC_category,
    y = percent,
    fill = group
  )
) +
  
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    
    width = 0.75
  ) +
  
  scale_fill_manual(
    values = GROUP_COLOURS
  ) +
  
  scale_y_continuous(
    trans = "sqrt",
    
    breaks = c(
      0, 1, 5, 10, 25, 50, 80
    ),
    
    expand = expansion(
      mult = c(0, 0.06)
    )
  ) +
  
  labs(
    
    title = "Allele-count distribution",
    
    subtitle =
      "Pooled variants; descriptive only",
    
    x = "Allele count",
    
    y = "Variants (%)",
    caption = "Square-root scale"
  ) +
  
  publication_theme() +
  
  theme(
    
    axis.text.x = element_text(
      size = 8
    )
  )

fig_S5 <- wrap_plots(
  
  c(
    gene_panels,
    list(p5f)
  ),
  
  ncol = 3,
  
  guides = "collect"
) +
  
  plot_annotation(
    tag_levels = "a"
  )

fig_S5 <- fig_S5 &
  theme(
    legend.position = "bottom"
  )

# ------------------------------------------------------------
# 9. Export exact figure source data
# ------------------------------------------------------------

figure_data_outputs <- list(
  
  "Figure_S04a_eligibility_flow.csv" =
    flow_data,
  
  "Figure_S04b_plof_reconciliation.csv" =
    
    reconciliation_data %>%
    
    dplyr::select(
      gene,
      group,
      transcript,
      frozen_plof,
      reconstructed_plof,
      plof_exact_match
    ),
  
  "Figure_S04c_synonymous_reconciliation.csv" =
    
    reconciliation_data %>%
    
    dplyr::select(
      gene,
      group,
      transcript,
      frozen_synonymous,
      reconstructed_synonymous,
      synonymous_exact_match
    ),
  
  "Figure_S05a_e_gene_characteristics.csv" =
    
    gene_plot_data %>%
    
    dplyr::select(
      gene,
      group,
      transcript,
      n_plof,
      proportion_stop_gained,
      proportion_singleton,
      proportion_flagged,
      mean_AC,
      median_AF
    ),
  
  "Figure_S05a_e_comparison_statistics.csv" =
    
    x$comparisons %>%
    
    dplyr::filter(
      metric %in% gene_panel_spec$metric
    ),
  
  "Figure_S05f_allele_count_distribution.csv" =
    ac_plot_data
)

for (nm in names(figure_data_outputs)) {
  
  readr::write_csv(
    
    figure_data_outputs[[nm]],
    
    file.path(
      FIGURE_DATA_DIR,
      nm
    )
  )
}

# ------------------------------------------------------------
# 10. Save publication-resolution figures
#
# Use standard PDF device, consistent with earlier
# modules and avoiding Cairo/X11 dependencies.
# ------------------------------------------------------------

save_figure <- function(
    plot,
    stem,
    width,
    height
) {
  
  pdf_path <- file.path(
    FIGURE_DIR,
    paste0(stem, ".pdf")
  )
  
  png_path <- file.path(
    FIGURE_DIR,
    paste0(stem, ".png")
  )
  
  ggplot2::ggsave(
    filename = pdf_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::pdf,
    bg = "white",
    useDingbats = FALSE
  )
  
  ggplot2::ggsave(
    filename = png_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
  
  stopifnot(
    all(
      file.exists(
        c(pdf_path, png_path)
      )
    ),
    
    all(
      file.info(
        c(pdf_path, png_path)
      )$size > 0
    )
  )
  
  tibble::tibble(
    figure = stem,
    
    output_file = c(
      pdf_path,
      png_path
    ),
    
    format = c(
      "PDF",
      "PNG"
    ),
    
    width_inches = width,
    
    height_inches = height,
    
    file_size_bytes =
      as.numeric(
        file.info(
          c(pdf_path, png_path)
        )$size
      )
  )
}

figure_outputs <- dplyr::bind_rows(
  
  save_figure(
    fig_S4,
    "Figure_S04_variant_reconstruction",
    width = 12,
    height = 10
  ),
  
  save_figure(
    fig_S5,
    "Figure_S05_variant_characteristics",
    width = 12,
    height = 8.5
  )
)

cat("\nCHECK 3: FIGURE OUTPUTS\n")

print(
  figure_outputs,
  n = Inf,
  width = Inf
)

# ------------------------------------------------------------
# 11. Save reproducible plot objects
# ------------------------------------------------------------

saveRDS(
  
  fig_S4,
  
  file.path(
    CACHE_DIR,
    "Figure_S04_plot.rds"
  )
)

saveRDS(
  
  fig_S5,
  
  file.path(
    CACHE_DIR,
    "Figure_S05_plot.rds"
  )
)

# ------------------------------------------------------------
# 12. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  
  n_supplementary_tables_validated =
    nrow(table_qc),
  
  n_reconstruction_genes =
    nrow(reconciliation_data),
  
  n_exact_plof_count_matches =
    
    sum(
      reconciliation_data$plof_exact_match
    ),
  
  n_exact_synonymous_count_matches =
    
    sum(
      reconciliation_data$synonymous_exact_match
    ),
  
  n_variant_characterisation_genes =
    nrow(gene_plot_data),
  
  n_evaluable_discordant =
    sum(
      gene_plot_data$group == "Discordant"
    ),
  
  n_evaluable_background =
    sum(
      gene_plot_data$group == "Background"
    ),
  
  n_zero_plof_genes_not_plotted =
    sum(
      !x$gene_summary$proportion_evaluable
    ),
  
  n_primary_plof_variants =
    nrow(final$primary_plof),
  
  n_gene_level_panels =
    length(gene_panels),
  
  n_figure_files =
    nrow(figure_outputs),
  
  n_figure_source_data_files =
    length(figure_data_outputs),
  
  new_statistical_tests_performed =
    FALSE,
  
  new_eligibility_filters_applied =
    FALSE,
  
  analytical_inputs_unchanged =
    
    identical(
      
      unname(
        tools::md5sum(input_paths)
      ),
      
      input_md5
    ),
  
  figure_generation_complete =
    TRUE
)

stopifnot(
  
  validation_summary$
    n_supplementary_tables_validated == 3L,
  
  validation_summary$
    n_exact_plof_count_matches == 360L,
  
  validation_summary$
    n_exact_synonymous_count_matches == 360L,
  
  validation_summary$
    n_variant_characterisation_genes == 341L,
  
  validation_summary$
    n_zero_plof_genes_not_plotted == 19L,
  
  validation_summary$
    n_gene_level_panels == 5L,
  
  validation_summary$
    n_figure_files == 4L,
  
  validation_summary$
    analytical_inputs_unchanged,
  
  all(
    file.exists(
      file.path(
        FIGURE_DATA_DIR,
        names(figure_data_outputs)
      )
    )
  )
)

readr::write_csv(
  
  table_qc,
  
  file.path(
    QC_DIR,
    "06r_supplementary_table_validation.csv"
  )
)

readr::write_csv(
  
  figure_outputs,
  
  file.path(
    QC_DIR,
    "06r_figure_outputs.csv"
  )
)

readr::write_csv(
  
  validation_summary,
  
  file.path(
    QC_DIR,
    "06r_validation_summary.csv"
  )
)

cat("\nCHECK 4: FINAL FIGURE VALIDATION\n")

print(
  validation_summary,
  width = Inf
)

cat("\n============================================\n")

cat("MODULE 06 FIGURE GENERATION COMPLETE\n")

cat("============================================\n")

cat("\nSupplementary tables validated: 3 / 3\n")

cat("Figure S4 panels: 3\n")

cat("Figure S5 panels: 6\n")

cat("Exact count comparisons: 720 / 720\n")

cat("Primary pLoF variants: 4394\n")

cat("Gene-level comparison population: 341\n")

cat("Analytical input caches unchanged: TRUE\n")

cat("\nFigure files:\n")

print(
  figure_outputs$output_file
)

# ============================================================
# END OF SCRIPT
# ============================================================
