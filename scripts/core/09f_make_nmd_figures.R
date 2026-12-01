
#!/usr/bin/env Rscript

# ============================================================
# MODULE 09f: NMD ESCAPE FIGURES
#
# Figure S10:
#   Observed and opportunity-centred NMD escape
#
# Figure S11:
#   Classification and population sensitivities
#
# Reuse validated Module 09c-09e outputs.
# Reconcile supplementary tables S26-S29.
# Export publication-ready PDF and PNG figures.
# Export panel-level source data.
#
# No additional hypothesis tests.
# No additional simulations.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
FIGURE_DIR <- file.path(BASE_DIR, "figures")
DATA_DIR <- file.path(BASE_DIR, "figure_data")
QC_DIR <- file.path(BASE_DIR, "qc")

for (p in c(FIGURE_DIR, DATA_DIR, QC_DIR)) {
  dir.create(
    p,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

INPUT_PATHS <- c(
  observed = file.path(
    CACHE_DIR,
    "09_observed_nmd_escape.rds"
  ),
  comparisons = file.path(
    CACHE_DIR,
    "09_gene_level_nmd_comparisons.rds"
  ),
  opportunity = file.path(
    CACHE_DIR,
    "09_opportunity_adjusted_nmd_escape.rds"
  )
)

TABLE_PATHS <- c(
  S26 = file.path(
    TABLE_DIR,
    "Table_S26_gene_level_nmd_escape.csv"
  ),
  S27 = file.path(
    TABLE_DIR,
    "Table_S27_gene_level_nmd_comparisons.csv"
  ),
  S28 = file.path(
    TABLE_DIR,
    "Table_S28_nmd_opportunity_reference.csv"
  ),
  S29 = file.path(
    TABLE_DIR,
    "Table_S29_nmd_opportunity_comparisons.csv"
  )
)

all_input_paths <- c(
  INPUT_PATHS,
  TABLE_PATHS
)

stopifnot(
  all(file.exists(all_input_paths))
)

input_md5 <- unname(
  tools::md5sum(all_input_paths)
)

inputs <- lapply(INPUT_PATHS, readRDS)

observed <- inputs$observed
comparisons <- inputs$comparisons
opportunity <- inputs$opportunity

stopifnot(
  isTRUE(
    observed$validation_summary$
      observed_nmd_annotation_complete
  ),
  isTRUE(
    comparisons$validation_summary$
      gene_level_nmd_comparison_complete
  ),
  isTRUE(
    opportunity$validation_summary$
      opportunity_adjusted_nmd_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 2. Reconcile supplementary tables
# ------------------------------------------------------------

expected_tables <- list(
  S26 = comparisons$table_s26,
  S27 = comparisons$primary_comparison,
  S28 = opportunity$table_s28,
  S29 = opportunity$comparison_results
)

compare_csv <- function(path, expected) {
  
  actual <- readr::read_csv(
    path,
    show_col_types = FALSE,
    col_types = readr::cols(
      .default = readr::col_character()
    )
  )
  
  stopifnot(
    identical(names(actual), names(expected)),
    nrow(actual) == nrow(expected)
  )
  
  matches <- vapply(
    names(expected),
    function(nm) {
      
      a <- actual[[nm]]
      e <- expected[[nm]]
      
      if (!identical(is.na(a), is.na(e))) {
        return(FALSE)
      }
      
      keep <- !is.na(e)
      
      if (is.numeric(e)) {
        
        z <- suppressWarnings(
          as.numeric(a[keep])
        )
        
        return(
          !anyNA(z) &&
            all(
              abs(z - e[keep]) <=
                1e-12 * pmax(1, abs(e[keep]))
            )
        )
      }
      
      if (is.logical(e)) {
        return(
          identical(
            as.logical(a[keep]),
            e[keep]
          )
        )
      }
      
      identical(
        as.character(a[keep]),
        as.character(e[keep])
      )
    },
    logical(1)
  )
  
  if (!all(matches)) {
    stop(
      "Table reconciliation failed: ",
      path,
      "; columns: ",
      paste(
        names(matches)[!matches],
        collapse = ", "
      )
    )
  }
  
  tibble::tibble(
    path = path,
    n_rows = nrow(actual),
    n_columns = ncol(actual),
    all_columns_match = all(matches)
  )
}

table_qc <- dplyr::bind_rows(
  lapply(
    names(expected_tables),
    function(nm) {
      
      compare_csv(
        TABLE_PATHS[[nm]],
        expected_tables[[nm]]
      ) %>%
        dplyr::mutate(table = nm)
    }
  )
)

stopifnot(
  nrow(table_qc) == 4L,
  all(table_qc$all_columns_match),
  identical(
    as.integer(table_qc$n_rows),
    c(360L, 1L, 360L, 6L)
  )
)

cat("\nCHECK 2: SUPPLEMENTARY TABLE RECONCILIATION\n")

print(
  table_qc,
  width = Inf
)

# ------------------------------------------------------------
# 3. Frozen plotting population
# ------------------------------------------------------------

genes <- opportunity$genes %>%
  dplyr::arrange(gene)

all_genes <- opportunity$all_genes

results <- opportunity$comparison_results

primary <- comparisons$primary_comparison

stopifnot(
  nrow(genes) == 324L,
  nrow(all_genes) == 360L,
  sum(genes$group == "Discordant") == 32L,
  sum(genes$group == "Background") == 292L,
  sum(genes$n_observed_stop_gained) == 2912L,
  nrow(results) == 6L,
  all(
    is.finite(
      genes$opportunity_centred_escape_proportion
    )
  )
)

full <- results %>%
  dplyr::filter(
    design == "Minimum_1_variants"
  )

stopifnot(
  nrow(full) == 1L,
  abs(
    full$observed_raw_contrast -
      primary$mean_difference
  ) < 1e-12,
  abs(
    full$observed_raw_contrast -
      full$expected_opportunity_contrast -
      full$observed_centred_contrast
  ) < 1e-12
)

cat("\nCHECK 3: PLOTTING POPULATION VERIFIED\n")

print(
  genes %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_genes = dplyr::n(),
      n_variants = sum(n_observed_stop_gained),
      n_opportunities = sum(n_stop_snv_opportunities),
      .groups = "drop"
    ),
  width = Inf
)

# ------------------------------------------------------------
# 4. Plotting conventions
# ------------------------------------------------------------

GROUP_LEVELS <- c(
  "Background",
  "Discordant"
)

GROUP_FILL <- c(
  Background = "#9EADB7",
  Discordant = "#D7191C"
)

GROUP_COLOUR <- c(
  Background = "#405762",
  Discordant = "#D7191C"
)

TEXT_COLOUR <- "#263238"

SEED <- 42L

group_factor <- function(x) {
  factor(x, levels = GROUP_LEVELS)
}

group_x_labels <- c(
  Background = "Background\n(n = 292)",
  Discordant = "Discordant\n(n = 32)"
)

theme_paper <- function() {
  
  ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(
        colour = TEXT_COLOUR
      ),
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 10.5,
        margin = ggplot2::margin(b = 5)
      ),
      plot.subtitle = ggplot2::element_text(
        size = 8,
        colour = "#455A64",
        margin = ggplot2::margin(b = 7)
      ),
      axis.title = ggplot2::element_text(
        size = 9
      ),
      axis.text = ggplot2::element_text(
        size = 9,
        colour = TEXT_COLOUR
      ),
      plot.tag = ggplot2::element_text(
        face = "bold",
        size = 16
      ),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(
        size = 8
      ),
      legend.position = "bottom",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 9
      ),
      plot.margin = ggplot2::margin(
        7, 10, 7, 7
      )
    )
}

format_p <- function(p) {
  format.pval(
    p,
    digits = 3,
    eps = 0.0001
  )
}

pp_labels <- function(x) {
  paste0(
    format(
      round(100 * x, 1),
      trim = TRUE
    ),
    " pp"
  )
}

# ------------------------------------------------------------
# 5. Figure S10A: Observed escape proportions
# ------------------------------------------------------------

s10a <- genes %>%
  dplyr::transmute(
    gene,
    group = group_factor(group),
    n_observed_stop_gained,
    proportion_escape_50
  )

p10a <- ggplot2::ggplot(
  s10a,
  ggplot2::aes(
    x = group,
    y = proportion_escape_50,
    fill = group,
    colour = group
  )
) +
  ggplot2::geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    alpha = 0.35,
    linewidth = 0.5
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitter(
      width = 0.15,
      height = 0,
      seed = SEED
    ),
    size = 1.4,
    alpha = 0.65
  ) +
  ggplot2::scale_fill_manual(
    values = GROUP_FILL
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_x_discrete(
    labels = group_x_labels
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  ggplot2::labs(
    title = "Observed predicted NMD escape",
    subtitle = paste0(
      "Gene-level Wilcoxon P = ",
      format_p(primary$p_value)
    ),
    x = NULL,
    y = "Observed escape proportion"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 6. Figure S10B: Gene-weighted ECDF
# ------------------------------------------------------------

s10b <- comparisons$ecdf_data %>%
  tidyr::pivot_longer(
    cols = c(
      discordant_ecdf,
      background_ecdf
    ),
    names_to = "group",
    values_to = "cumulative_fraction"
  ) %>%
  dplyr::mutate(
    group = dplyr::case_when(
      group == "discordant_ecdf" ~ "Discordant",
      TRUE ~ "Background"
    ),
    group = group_factor(group)
  ) %>%
  dplyr::arrange(
    group,
    proportion_escape
  )

p10b <- ggplot2::ggplot(
  s10b,
  ggplot2::aes(
    x = proportion_escape,
    y = cumulative_fraction,
    colour = group
  )
) +
  ggplot2::geom_step(
    direction = "hv",
    linewidth = 0.85
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_x_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  ggplot2::labs(
    title = "Gene-weighted escape distributions",
    subtitle = "Each gene contributes equally",
    x = "Observed escape proportion",
    y = "Cumulative fraction of genes"
  ) +
  theme_paper()

# ------------------------------------------------------------
# 7. Figure S10C: Expected escape proportions
#
# Use the same 324 genes as the observed panels.
# All 360 reference fractions remain in Table S28.
# ------------------------------------------------------------

s10c <- genes %>%
  dplyr::transmute(
    gene,
    group = group_factor(group),
    n_stop_snv_opportunities,
    n_escape_opportunities,
    expected_escape_proportion
  )

p10c <- ggplot2::ggplot(
  s10c,
  ggplot2::aes(
    x = group,
    y = expected_escape_proportion,
    fill = group,
    colour = group
  )
) +
  ggplot2::geom_boxplot(
    width = 0.52,
    alpha = 0.35,
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitter(
      width = 0.15,
      height = 0,
      seed = SEED
    ),
    size = 1.4,
    alpha = 0.65
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_fill_manual(
    values = GROUP_FILL
  ) +
  ggplot2::scale_x_discrete(
    labels = group_x_labels
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  ggplot2::labs(
    title = "Expected escape opportunities",
    subtitle = "Equal-weight theoretical stop-generating SNVs",
    x = NULL,
    y = "Expected escape proportion"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 8. Figure S10D: Observed versus expected
# ------------------------------------------------------------

s10d <- genes %>%
  dplyr::transmute(
    gene,
    group = group_factor(group),
    n_observed_stop_gained,
    expected_escape_proportion,
    proportion_escape_50
  )

p10d <- ggplot2::ggplot(
  s10d,
  ggplot2::aes(
    x = expected_escape_proportion,
    y = proportion_escape_50,
    colour = group
  )
) +
  ggplot2::geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "#607D8B",
    linewidth = 0.5
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      size = n_observed_stop_gained
    ),
    alpha = 0.65
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_size_continuous(
    range = c(1.1, 4),
    name = "Observed SNVs"
  ) +
  ggplot2::scale_x_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_percent(),
    limits = c(0, 1)
  ) +
  ggplot2::coord_cartesian() +
  ggplot2::labs(
    title = "Observed versus expected escape",
    subtitle = "Dashed line indicates observed = expected",
    x = "Expected escape proportion",
    y = "Observed escape proportion"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.title = ggplot2::element_text(
      size = 8,
      face = "plain"
    )
  ) +
  ggplot2::guides(
    colour = "none",
    size = ggplot2::guide_legend(
      title = "Observed SNVs"
    )
  )

# ------------------------------------------------------------
# 9. Figure S10E: Opportunity-centred escape
# ------------------------------------------------------------

s10e <- genes %>%
  dplyr::transmute(
    gene,
    group = group_factor(group),
    n_observed_stop_gained,
    opportunity_centred_escape_proportion
  )

p10e <- ggplot2::ggplot(
  s10e,
  ggplot2::aes(
    x = group,
    y = opportunity_centred_escape_proportion,
    colour = group,
    fill = group
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    colour = "#607D8B",
    linetype = "dashed",
    linewidth = 0.45
  ) +
  ggplot2::geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    alpha = 0.35,
    linewidth = 0.5
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitter(
      width = 0.15,
      height = 0,
      seed = SEED
    ),
    size = 1.4,
    alpha = 0.65
  ) +
  ggplot2::stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3.1,
    fill = "white",
    colour = TEXT_COLOUR,
    stroke = 0.8
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_fill_manual(
    values = GROUP_FILL
  ) +
  ggplot2::scale_x_discrete(
    labels = group_x_labels
  ) +
  ggplot2::scale_y_continuous(
    labels = pp_labels
  ) +
  ggplot2::labs(
    title = "Opportunity-centred escape",
    subtitle = "White diamonds indicate group means",
    x = NULL,
    y = "Observed minus expected"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 10. Figure S10F: Contrast decomposition
# ------------------------------------------------------------

s10f <- tibble::tibble(
  component = c(
    "Observed",
    "Expected",
    "Opportunity-centred"
  ),
  contrast = c(
    full$observed_raw_contrast,
    full$expected_opportunity_contrast,
    full$observed_centred_contrast
  ),
  component_label = c(
    "Observed mean difference",
    "Expected opportunity difference",
    "Observed minus expected difference"
  )
) %>%
  dplyr::mutate(
    component = factor(
      component,
      levels = rev(
        c(
          "Observed",
          "Expected",
          "Opportunity-centred"
        )
      )
    ),
    value_label = sprintf(
      "%.2f pp",
      100 * contrast
    )
  )

p10f <- ggplot2::ggplot(
  s10f,
  ggplot2::aes(
    x = contrast,
    y = component,
    fill = component
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    linewidth = 0.5,
    colour = "#607D8B"
  ) +
  ggplot2::geom_col(
    width = 0.6
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = value_label
    ),
    hjust = 1.08,
    size = 3
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      Observed = "#405762",
      Expected = "#9EADB7",
      `Opportunity-centred` = "#D7191C"
    )
  ) +
  ggplot2::scale_x_continuous(
    labels = pp_labels,
    limits = c(-0.13, 0.01)
  ) +
  ggplot2::labs(
    title = "Decomposition of mean contrast",
    subtitle = paste0(
      "Centred empirical P = ",
      format_p(full$empirical_p)
    ),
    x = "Discordant minus background",
    y = NULL
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 11. Assemble Figure S10
# ------------------------------------------------------------

figure_s10 <- (
  (p10a | p10b) /
    (p10c | p10d) /
    (p10e | p10f)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

# ------------------------------------------------------------
# 12. Figure S11A: Classification sensitivity
# ------------------------------------------------------------

definition_labels <- c(
  proportion_escape_50 =
    "Complete transcript, 50 nt",
  proportion_escape_55 =
    "Complete transcript, 55 nt",
  proportion_escape_coding_50 =
    "Final coding junction, 50 nt",
  proportion_escape_translation_50 =
    "Final translation junction, 50 nt",
  proportion_escape_stop_start_50 =
    "First PTC nucleotide, 50 nt"
)

s11a <- comparisons$definition_sensitivity %>%
  dplyr::select(
    endpoint,
    definition,
    median_difference,
    mean_difference
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      median_difference,
      mean_difference
    ),
    names_to = "statistic",
    values_to = "contrast"
  ) %>%
  dplyr::mutate(
    definition = unname(
      definition_labels[endpoint]
    ),
    definition = factor(
      definition,
      levels = rev(
        unname(definition_labels)
      )
    ),
    statistic = dplyr::case_when(
      statistic == "mean_difference" ~ "Mean",
      TRUE ~ "Median"
    ),
    statistic = factor(
      statistic,
      levels = c("Mean", "Median")
    )
  )

p11a <- ggplot2::ggplot(
  s11a,
  ggplot2::aes(
    x = contrast,
    y = definition,
    colour = statistic,
    shape = statistic
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "#607D8B",
    linewidth = 0.5
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.45
    ),
    size = 2.8
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      Mean = "#405762",
      Median = "#D7191C"
    )
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      Mean = 16,
      Median = 17
    )
  ) +
  ggplot2::scale_x_continuous(
    labels = pp_labels
  ) +
  ggplot2::labs(
    title = "Sensitivity to NMD rule definition",
    subtitle = "Descriptive contrasts across the same 324 genes",
    x = "Discordant minus background",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# 13. Shared population labels
# ------------------------------------------------------------

design_labels <- c(
  Minimum_1_variants = "Full (32 / 292)",
  Minimum_3_variants = ">=3 SNVs (32 / 225)",
  Minimum_5_variants = ">=5 SNVs (31 / 173)",
  Minimum_10_variants = ">=10 SNVs (28 / 71)",
  Matched_A = "Matched A (31 pairs)",
  Matched_B = "Matched B (20 pairs)"
)

# Validate labels against actual cached membership.

stopifnot(
  all(
    results$n_discordant[
      match(
        names(design_labels),
        results$design
      )
    ] == c(32L, 32L, 31L, 28L, 31L, 20L)
  ),
  all(
    results$n_background[
      match(
        names(design_labels),
        results$design
      )
    ] == c(292L, 225L, 173L, 71L, 31L, 20L)
  )
)

# ------------------------------------------------------------
# 14. Figure S11B: Population contrast decomposition
# ------------------------------------------------------------

s11b <- results %>%
  dplyr::select(
    design,
    paired,
    n_discordant,
    n_background,
    n_pairs,
    observed_raw_contrast,
    expected_opportunity_contrast,
    observed_centred_contrast
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      observed_raw_contrast,
      expected_opportunity_contrast,
      observed_centred_contrast
    ),
    names_to = "component",
    values_to = "contrast"
  ) %>%
  dplyr::mutate(
    population = factor(
      unname(design_labels[design]),
      levels = rev(
        unname(design_labels)
      )
    ),
    component = dplyr::case_when(
      component == "observed_raw_contrast" ~
        "Observed",
      component == "expected_opportunity_contrast" ~
        "Expected",
      TRUE ~ "Opportunity-centred"
    ),
    component = factor(
      component,
      levels = c(
        "Observed",
        "Expected",
        "Opportunity-centred"
      )
    )
  )

p11b <- ggplot2::ggplot(
  s11b,
  ggplot2::aes(
    x = contrast,
    y = population,
    colour = component,
    shape = component
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "#607D8B",
    linewidth = 0.5,
    linetype = "dashed"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_dodge(
      width = 0.6
    ),
    size = 2.7
  ) +
  ggplot2::scale_colour_manual(
    values = c(
      Observed = "#405762",
      Expected = "#9EADB7",
      `Opportunity-centred` = "#D7191C"
    )
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      Observed = 16,
      Expected = 15,
      `Opportunity-centred` = 17
    )
  ) +
  ggplot2::scale_x_continuous(
    labels = pp_labels
  ) +
  ggplot2::labs(
    title = "Population-specific contrast decomposition",
    subtitle = "Mean contrasts under each analytical design",
    x = "Discordant minus background",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# 15. Figure S11C: Observed versus simulated contrasts
#
# Horizontal intervals are central 95% null intervals,
# not confidence intervals.
# ------------------------------------------------------------

s11c <- results %>%
  dplyr::mutate(
    population = factor(
      unname(design_labels[design]),
      levels = rev(
        unname(design_labels)
      )
    ),
    population_type = ifelse(
      paired,
      "Matched",
      "Unmatched"
    ),
    p_label = paste0(
      "P = ",
      vapply(
        empirical_p,
        format_p,
        character(1)
      )
    )
  )

interval_limits <- range(
  c(
    s11c$observed_centred_contrast,
    s11c$null_q025,
    s11c$null_q975
  )
)

p11c <- ggplot2::ggplot(
  s11c,
  ggplot2::aes(
    y = population
  )
) +
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "#607D8B",
    linewidth = 0.5,
    linetype = "dashed"
  ) +
  ggplot2::geom_segment(
    ggplot2::aes(
      x = null_q025,
      xend = null_q975,
      yend = population
    ),
    colour = "#9EADB7",
    linewidth = 3.5,
    alpha = 0.75
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      x = null_median
    ),
    colour = "#405762",
    shape = 124,
    size = 3
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      x = observed_centred_contrast,
      shape = population_type
    ),
    colour = "#D7191C",
    size = 3
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = p_label
    ),
    x = interval_limits[2] + 0.007,
    hjust = 0,
    size = 2.8
  ) +
  ggplot2::scale_shape_manual(
    values = c(
      Unmatched = 16,
      Matched = 17
    )
  ) +
  ggplot2::scale_x_continuous(
    labels = pp_labels,
    limits = c(
      interval_limits[1] - 0.012,
      interval_limits[2] + 0.055
    )
  ) +
  ggplot2::labs(
    title = "Opportunity-centred reference comparisons",
    subtitle = paste(
      "Grey intervals: central 95% simulated null;",
      "P-values nominal"
    ),
    x = "Discordant minus background",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# 16. Figure S11D: Matched gene-level proportions
#
# Retain original pair identity and connect partners.
# No rematching and no additional paired tests.
# ------------------------------------------------------------

pairs <- opportunity$pair_membership %>%
  dplyr::filter(
    complete_pair_evaluable
  )

stopifnot(
  nrow(pairs) == 51L,
  sum(pairs$design == "A") == 31L,
  sum(pairs$design == "B") == 20L
)

s11d <- pairs %>%
  dplyr::select(
    design,
    pair_id,
    discordant_gene,
    background_gene
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      discordant_gene,
      background_gene
    ),
    names_to = "group",
    values_to = "gene"
  ) %>%
  dplyr::mutate(
    group = dplyr::case_when(
      group == "discordant_gene" ~
        "Discordant",
      TRUE ~ "Background"
    )
  ) %>%
  dplyr::left_join(
    genes %>%
      dplyr::select(
        gene,
        group,
        n_observed_stop_gained,
        proportion_escape_50,
        expected_escape_proportion,
        opportunity_centred_escape_proportion
      ),
    by = c("gene", "group")
  ) %>%
  dplyr::mutate(
    group = group_factor(group),
    pair_key = paste(
      design,
      pair_id,
      sep = ":"
    ),
    matching_design = ifelse(
      design == "A",
      "A: LOEUF matched",
      "B: LOEUF + CDS matched"
    )
  )

stopifnot(
  nrow(s11d) == 102L,
  !anyNA(
    s11d$opportunity_centred_escape_proportion
  )
)

matched_panel_qc <- s11d %>%
  dplyr::group_by(
    design,
    pair_id
  ) %>%
  dplyr::summarise(
    pair_difference =
      opportunity_centred_escape_proportion[
        group == "Discordant"
      ] -
      opportunity_centred_escape_proportion[
        group == "Background"
      ],
    .groups = "drop"
  ) %>%
  dplyr::group_by(design) %>%
  dplyr::summarise(
    n_pairs = dplyr::n(),
    reconstructed_mean_difference =
      mean(pair_difference),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    results %>%
      dplyr::filter(paired) %>%
      dplyr::transmute(
        design = sub("^Matched_", "", design),
        expected_mean_difference =
          observed_centred_contrast
      ),
    by = "design"
  ) %>%
  dplyr::mutate(
    contrast_matches =
      abs(
        reconstructed_mean_difference -
          expected_mean_difference
      ) < 1e-12
  )

stopifnot(
  nrow(matched_panel_qc) == 2L,
  all(matched_panel_qc$contrast_matches)
)

p11d <- ggplot2::ggplot(
  s11d,
  ggplot2::aes(
    x = group,
    y = opportunity_centred_escape_proportion
  )
) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "#607D8B",
    linewidth = 0.45
  ) +
  ggplot2::geom_line(
    ggplot2::aes(
      group = pair_key
    ),
    colour = "#9EADB7",
    alpha = 0.55,
    linewidth = 0.4
  ) +
  ggplot2::geom_point(
    ggplot2::aes(
      colour = group
    ),
    size = 1.7,
    alpha = 0.8
  ) +
  ggplot2::stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "white",
    colour = TEXT_COLOUR
  ) +
  ggplot2::facet_wrap(
    ~ matching_design,
    nrow = 1
  ) +
  ggplot2::scale_colour_manual(
    values = GROUP_COLOUR
  ) +
  ggplot2::scale_y_continuous(
    labels = pp_labels
  ) +
  ggplot2::labs(
    title = "Matched opportunity-centred proportions",
    subtitle = "Lines connect frozen matched partners",
    x = NULL,
    y = "Observed minus expected"
  ) +
  theme_paper() +
  ggplot2::theme(
    legend.position = "none",
    axis.text.x = ggplot2::element_text(
      size = 8
    )
  )

# ------------------------------------------------------------
# 17. Assemble Figure S11
#
# Full-width panels retain adequate room for
# population labels and simulated reference intervals.
# ------------------------------------------------------------

figure_s11 <- (
  p11a /
    p11b /
    p11c /
    p11d
) +
  patchwork::plot_layout(
    heights = c(1, 1.1, 1.1, 1.25)
  ) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

# ------------------------------------------------------------
# 18. Export panel-level source data
# ------------------------------------------------------------

panel_data <- list(
  Figure_S10a_data = s10a,
  Figure_S10b_data = s10b,
  Figure_S10c_data = s10c,
  Figure_S10d_data = s10d,
  Figure_S10e_data = s10e,
  Figure_S10f_data = s10f,
  Figure_S11a_data = s11a,
  Figure_S11b_data = s11b,
  Figure_S11c_data = s11c,
  Figure_S11d_data = s11d
)

data_paths <- vapply(
  names(panel_data),
  function(nm) {
    file.path(
      DATA_DIR,
      paste0(nm, ".csv")
    )
  },
  character(1)
)

for (nm in names(panel_data)) {
  
  readr::write_csv(
    panel_data[[nm]],
    data_paths[[nm]]
  )
}

stopifnot(
  length(panel_data) == 10L,
  all(file.exists(data_paths)),
  all(file.info(data_paths)$size > 0)
)

panel_qc <- tibble::tibble(
  panel = names(panel_data),
  n_rows = vapply(
    panel_data,
    nrow,
    integer(1)
  ),
  output_file = unname(data_paths)
)

cat("\nCHECK 4: PANEL DATA VALIDATION\n")

print(
  panel_qc,
  n = Inf,
  width = Inf
)

cat("\nCHECK 5: MATCHED PANEL RECONCILIATION\n")

print(
  matched_panel_qc,
  width = Inf
)

# ------------------------------------------------------------
# 19. Export publication-ready figures
#
# Use base PDF device for reproducibility on macOS.
# Avoid unsupported Unicode glyphs in plot labels.
# ------------------------------------------------------------

figure_paths <- c(
  S10_pdf = file.path(
    FIGURE_DIR,
    "Figure_S10_nmd_escape.pdf"
  ),
  S10_png = file.path(
    FIGURE_DIR,
    "Figure_S10_nmd_escape.png"
  ),
  S11_pdf = file.path(
    FIGURE_DIR,
    "Figure_S11_nmd_sensitivity.pdf"
  ),
  S11_png = file.path(
    FIGURE_DIR,
    "Figure_S11_nmd_sensitivity.png"
  )
)

ggplot2::ggsave(
  filename = figure_paths[["S10_pdf"]],
  plot = figure_s10,
  device = grDevices::pdf,
  width = 12,
  height = 13,
  units = "in",
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_paths[["S10_png"]],
  plot = figure_s10,
  width = 12,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_paths[["S11_pdf"]],
  plot = figure_s11,
  device = grDevices::pdf,
  width = 10,
  height = 15,
  units = "in",
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_paths[["S11_png"]],
  plot = figure_s11,
  width = 10,
  height = 15,
  units = "in",
  dpi = 600,
  bg = "white"
)

stopifnot(
  all(file.exists(figure_paths)),
  all(
    file.info(figure_paths)$size > 0
  )
)

figure_qc <- tibble::tibble(
  figure = names(figure_paths),
  path = unname(figure_paths),
  size_bytes = as.numeric(
    file.info(figure_paths)$size
  )
)

cat("\nCHECK 6: FIGURE EXPORT VALIDATION\n")

print(
  figure_qc,
  width = Inf
)

# ------------------------------------------------------------
# 20. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_representative_genes =
    nrow(all_genes),
  n_observed_evaluable_genes =
    nrow(genes),
  n_observed_variants =
    sum(genes$n_observed_stop_gained),
  n_theoretical_opportunities =
    sum(all_genes$n_stop_snv_opportunities),
  n_reconciled_supplementary_tables =
    sum(table_qc$all_columns_match),
  n_population_comparisons =
    nrow(results),
  n_matched_pairs =
    nrow(pairs),
  n_matched_contrasts_reconciled =
    sum(matched_panel_qc$contrast_matches),
  n_source_data_files =
    length(data_paths),
  n_figures = 2L,
  n_figure_files =
    length(figure_paths),
  new_hypothesis_tests_performed = FALSE,
  new_simulations_performed = FALSE,
  original_inputs_unchanged =
    identical(
      unname(
        tools::md5sum(all_input_paths)
      ),
      input_md5
    )
)

validation_summary$nmd_figure_generation_complete <-
  validation_summary$n_representative_genes == 360L &
  validation_summary$n_observed_evaluable_genes == 324L &
  validation_summary$n_observed_variants == 2912L &
  validation_summary$n_theoretical_opportunities == 180577L &
  validation_summary$n_reconciled_supplementary_tables == 4L &
  validation_summary$n_population_comparisons == 6L &
  validation_summary$n_matched_pairs == 51L &
  validation_summary$n_matched_contrasts_reconciled == 2L &
  validation_summary$n_source_data_files == 10L &
  validation_summary$n_figure_files == 4L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$
      nmd_figure_generation_complete
  )
)

cat("\nCHECK 7: FINAL VALIDATION SUMMARY\n")

print(
  validation_summary,
  width = Inf
)

# ------------------------------------------------------------
# 21. Save QC evidence and figure-generation cache
# ------------------------------------------------------------

qc_outputs <- list(
  "09f_table_reconciliation.csv" =
    table_qc,
  "09f_panel_data_inventory.csv" =
    panel_qc,
  "09f_matched_panel_reconciliation.csv" =
    matched_panel_qc,
  "09f_figure_inventory.csv" =
    figure_qc,
  "09f_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC_DIR, nm)
  )
}

result <- list(
  analytical_population =
    opportunity$analytical_population,
  input_provenance = tibble::tibble(
    input = names(all_input_paths),
    path = unname(all_input_paths),
    md5 = input_md5
  ),
  table_qc = table_qc,
  panel_qc = panel_qc,
  matched_panel_qc = matched_panel_qc,
  panel_data = panel_data,
  data_paths = data_paths,
  figure_paths = figure_paths,
  figure_qc = figure_qc,
  validation_summary = validation_summary
)

OUTPUT_PATH <- file.path(
  CACHE_DIR,
  "09_nmd_figure_generation.rds"
)

tmp <- tempfile(
  tmpdir = CACHE_DIR,
  fileext = ".rds"
)

saveRDS(
  result,
  tmp
)

stopifnot(
  file.rename(tmp, OUTPUT_PATH),
  file.exists(OUTPUT_PATH)
)

cat("\n============================================\n")
cat("NMD FIGURE GENERATION COMPLETE\n")
cat("============================================\n")

cat("Supplementary tables reconciled: 4/4\n")
cat("Observed genes: 324\n")
cat("Observed variants: 2912\n")
cat("Theoretical opportunities: 180577\n")
cat("Matched pairs: 51\n")
cat("Panel source-data files: 10\n")
cat("Publication figures: 2\n")
cat("Figure files: 4\n")
cat("New hypothesis tests performed: FALSE\n")
cat("New simulations performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nFigure paths:\n")

print(figure_paths)

cat("\nOutput cache:\n")
cat(OUTPUT_PATH, "\n")

# ============================================================
# END OF SCRIPT
# ============================================================
