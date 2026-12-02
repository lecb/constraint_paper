
#!/usr/bin/env Rscript

# ============================================================
# MODULE 10f: PUBLICATION FIGURES FOR PEXT
#
# Figure S12: observed and opportunity-adjusted pext
# Figure S13: sensitivity and matched analyses
#
# Validated caches only.
# No new statistical tests or simulations.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
TABLES <- file.path(BASE, "tables")
FIGURES <- file.path(BASE, "figures")
DATA <- file.path(BASE, "figure_data")
QC <- file.path(BASE, "qc")

for (p in c(FIGURES, DATA, QC)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

INPUTS <- c(
  gene = file.path(
    CACHE, "10_gene_level_pext_comparisons.rds"
  ),
  opportunity = file.path(
    CACHE, "10_opportunity_adjusted_pext.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))
input_md5 <- unname(tools::md5sum(INPUTS))

g <- readRDS(INPUTS[["gene"]])
o <- readRDS(INPUTS[["opportunity"]])

stopifnot(
  isTRUE(
    g$validation_summary$gene_level_pext_comparison_complete
  ),
  isTRUE(
    o$validation_summary$opportunity_adjusted_pext_complete
  ),
  nrow(g$genes) == 324L,
  nrow(o$references) == 720L,
  nrow(o$comparison_results) == 12L
)

# ------------------------------------------------------------
# 1. Reconcile authoritative supplementary tables
# ------------------------------------------------------------

s30 <- readr::read_csv(
  g$table_paths[["S30"]],
  show_col_types = FALSE
)

s31 <- readr::read_csv(
  g$table_paths[["S31"]],
  show_col_types = FALSE
)

s32 <- readr::read_csv(
  o$table_paths[["S32"]],
  show_col_types = FALSE
)

s33 <- readr::read_csv(
  o$table_paths[["S33"]],
  show_col_types = FALSE
)

expected_s30 <- g$all_genes %>%
  dplyr::select(dplyr::all_of(names(s30))) %>%
  dplyr::arrange(group, gene)

same_table <- function(x, y) {
  isTRUE(all.equal(
    as.data.frame(x),
    as.data.frame(y),
    tolerance = 1e-10,
    check.attributes = FALSE
  ))
}

table_qc <- tibble::tibble(
  table = c("S30", "S31", "S32", "S33"),
  n_rows = c(
    nrow(s30), nrow(s31),
    nrow(s32), nrow(s33)
  ),
  reconciled = c(
    same_table(s30, expected_s30),
    same_table(s31, g$comparisons),
    same_table(s32, o$references),
    same_table(s33, o$comparison_results)
  )
)

stopifnot(all(table_qc$reconciled))

cat("\nCHECK 1: SUPPLEMENTARY TABLE RECONCILIATION\n")
print(table_qc, width = Inf)

# ------------------------------------------------------------
# 2. Consistent plot styling
# ------------------------------------------------------------

COL_D <- "#D7191C"
COL_B <- "#9EADB7"
COL_OUTLINE <- "#405762"
COL_TEXT <- "#263238"

GROUP_COLOURS <- c(
  Discordant = COL_D,
  Background = COL_B
)

GROUP_ORDER <- c("Discordant", "Background")

p_format <- function(x) {
  formatC(x, format = "g", digits = 3)
}

theme_pub <- function() {
  theme_classic(base_size = 10) +
    theme(
      text = element_text(colour = COL_TEXT),
      plot.title = element_text(
        size = 10.5, face = "bold"
      ),
      plot.subtitle = element_text(size = 8),
      axis.title = element_text(size = 9),
      axis.text = element_text(
        size = 9, colour = COL_TEXT
      ),
      plot.tag = element_text(
        size = 16, face = "bold"
      ),
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      plot.margin = margin(8, 9, 8, 9)
    )
}

group_factor <- function(x) {
  factor(x, levels = GROUP_ORDER)
}

gene_box <- function(
    data, field, y_label, plot_title,
    subtitle = NULL,
    show_mean = FALSE,
    zero_line = FALSE,
    bounded = FALSE
) {
  
  data$group <- group_factor(data$group)
  
  p <- ggplot(
    data,
    aes(x = group, y = .data[[field]])
  )
  
  if (zero_line) {
    p <- p + geom_hline(
      yintercept = 0,
      linetype = "dashed",
      colour = COL_OUTLINE,
      linewidth = 0.4
    )
  }
  
  p <- p +
    geom_boxplot(
      aes(fill = group),
      width = 0.45,
      alpha = 0.25,
      outlier.shape = NA,
      colour = COL_OUTLINE,
      linewidth = 0.55
    ) +
    geom_point(
      aes(colour = group),
      position = position_jitter(
        width = 0.15,
        height = 0,
        seed = 42
      ),
      size = 1.35,
      alpha = 0.55
    ) +
    scale_colour_manual(values = GROUP_COLOURS) +
    scale_fill_manual(values = GROUP_COLOURS) +
    labs(
      x = NULL, y = y_label,
      title = plot_title,
      subtitle = subtitle
    ) +
    theme_pub() +
    theme(legend.position = "none")
  
  if (show_mean) {
    p <- p + stat_summary(
      fun = mean,
      geom = "point",
      shape = 23,
      size = 3,
      fill = "white",
      colour = COL_OUTLINE
    )
  }
  
  if (bounded) {
    p <- p + coord_cartesian(ylim = c(0, 1))
  }
  
  p
}

# ------------------------------------------------------------
# 3. Figure S12 panel data
# ------------------------------------------------------------

ref <- o$references %>%
  dplyr::filter(
    definition == "All-stop",
    analysis_evaluable
  )

stopifnot(nrow(ref) == 324L)

primary <- o$primary_comparison

s12a <- g$ecdf_data

# Add ECDF starting point for each group.
s12a <- dplyr::bind_rows(
  tibble::tibble(
    group = GROUP_ORDER,
    all_stop_pext = 0,
    weight = 0,
    n_variants = 0L,
    cumulative_weight = 0,
    ecdf = 0
  ),
  s12a
) %>%
  dplyr::arrange(group, all_stop_pext, ecdf)

s12b <- g$genes %>%
  dplyr::select(
    gene, group, n_observed_stop_snvs,
    proportion_low_all_stop
  )

s12c <- ref %>%
  dplyr::select(
    gene, group, N, K, expected_proportion
  )

s12d <- ref %>%
  dplyr::select(
    gene, group, n, N,
    observed_proportion,
    expected_proportion
  )

s12e <- ref %>%
  dplyr::select(
    gene, group, n,
    observed_proportion,
    expected_proportion,
    centred_proportion
  )

contrast_levels <- c(
  "Observed", "Expected", "Centred"
)

s12f <- tibble::tibble(
  contrast = contrast_levels,
  difference = c(
    primary$observed_raw_contrast,
    primary$expected_opportunity_contrast,
    primary$observed_centred_contrast
  )
) %>%
  dplyr::mutate(
    difference_pp = 100 * difference
  )

stopifnot(
  all(vapply(
    list(s12b, s12c, s12d, s12e),
    nrow, integer(1)
  ) == 324L),
  abs(
    s12f$difference[1] -
      s12f$difference[2] -
      s12f$difference[3]
  ) < 1e-12
)

# ------------------------------------------------------------
# 4. Figure S12 plots
# ------------------------------------------------------------

p12a <- ggplot(
  s12a,
  aes(
    x = all_stop_pext,
    y = ecdf,
    colour = group
  )
) +
  geom_step(linewidth = 0.9) +
  geom_vline(
    xintercept = 0.2,
    linetype = "dashed",
    colour = COL_OUTLINE
  ) +
  scale_colour_manual(
    values = GROUP_COLOURS,
    breaks = GROUP_ORDER
  ) +
  coord_cartesian(
    xlim = c(0, 1), ylim = c(0, 1)
  ) +
  labs(
    x = "All-stop pext",
    y = "Equal-gene-weighted ECDF",
    title = "Observed pext distributions",
    subtitle = "2,912 stop-gained SNVs across 324 genes"
  ) +
  theme_pub() +
  theme(legend.position = "bottom")

p12b <- gene_box(
  s12b,
  "proportion_low_all_stop",
  "Proportion with pext < 0.2",
  "Observed low-pext proportion",
  paste0(
    "Gene-level Wilcoxon P = ",
    p_format(g$primary_comparison$nominal_p)
  ),
  show_mean = TRUE,
  bounded = TRUE
)

p12c <- gene_box(
  s12c,
  "expected_proportion",
  "Proportion with pext < 0.2",
  "Expected low-pext proportion",
  "Theoretical opportunities in the same 324 genes",
  show_mean = TRUE,
  bounded = TRUE
)

p12d <- ggplot(
  s12d,
  aes(
    x = expected_proportion,
    y = observed_proportion
  )
) +
  geom_abline(
    intercept = 0, slope = 1,
    linetype = "dashed",
    colour = COL_OUTLINE
  ) +
  geom_point(
    aes(colour = group, size = n),
    alpha = 0.6
  ) +
  scale_colour_manual(
    values = GROUP_COLOURS,
    breaks = GROUP_ORDER
  ) +
  scale_size_continuous(
    range = c(1.4, 4.5),
    name = "Observed SNVs"
  ) +
  coord_cartesian(
    xlim = c(0, 1), ylim = c(0, 1)
  ) +
  labs(
    title = "Observed versus expected",
    subtitle = "Each point represents one gene",
    x = "Expected low-pext proportion",
    y = "Observed low-pext proportion"
  ) +
  theme_pub() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 8)
  ) +
  guides(colour = "none")

p12e <- gene_box(
  s12e,
  "centred_proportion",
  "Observed minus expected proportion",
  "Opportunity-centred low-pext proportion",
  "White diamonds indicate gene-weighted means",
  show_mean = TRUE,
  zero_line = TRUE
)

p12f <- ggplot(
  s12f,
  aes(
    x = difference_pp,
    y = factor(
      contrast,
      levels = rev(contrast_levels)
    ),
    fill = contrast
  )
) +
  geom_vline(
    xintercept = 0,
    colour = COL_OUTLINE,
    linewidth = 0.5
  ) +
  geom_col(width = 0.6) +
  geom_text(
    aes(
      label = sprintf("%+.2f", difference_pp),
      hjust = ifelse(difference_pp >= 0, -0.15, 1.15)
    ),
    size = 3
  ) +
  scale_fill_manual(values = c(
    Observed = COL_D,
    Expected = COL_B,
    Centred = COL_OUTLINE
  )) +
  scale_x_continuous(
    expand = expansion(mult = c(0.18, 0.20))
  ) +
  labs(
    x = "Discordant - background (percentage points)",
    y = NULL,
    title = "Decomposition of the mean contrast",
    subtitle = paste0(
      "Conditional empirical P = ",
      p_format(primary$empirical_p)
    )
  ) +
  theme_pub() +
  theme(legend.position = "none")

figure_s12 <- (
  (p12a | p12b) /
    (p12c | p12d) /
    (p12e | p12f)
) + plot_annotation(tag_levels = "A")

# ------------------------------------------------------------
# 5. Figure S13 panel data
# ------------------------------------------------------------

DESIGNS <- c(
  "Minimum_1_variants",
  "Minimum_3_variants",
  "Minimum_5_variants",
  "Minimum_10_variants",
  "Matched_A",
  "Matched_B"
)

DESIGN_LABELS <- c(
  "Full population",
  "Minimum 3 SNVs",
  "Minimum 5 SNVs",
  "Minimum 10 SNVs",
  "Matched A",
  "Matched B"
)

design_factor <- function(x) {
  factor(
    x,
    levels = rev(DESIGNS),
    labels = rev(DESIGN_LABELS)
  )
}

s13a <- g$genes %>%
  dplyr::select(
    gene, group,
    median_all_stop, mean_all_stop
  ) %>%
  tidyr::pivot_longer(
    cols = c(median_all_stop, mean_all_stop),
    names_to = "endpoint",
    values_to = "pext"
  ) %>%
  dplyr::mutate(
    endpoint = factor(
      endpoint,
      levels = c(
        "median_all_stop", "mean_all_stop"
      ),
      labels = c(
        "Per-gene median pext",
        "Per-gene mean pext"
      )
    )
  )

s13b <- o$comparison_results %>%
  dplyr::filter(definition == "All-stop") %>%
  dplyr::select(
    design,
    observed_raw_contrast,
    expected_opportunity_contrast,
    observed_centred_contrast
  ) %>%
  tidyr::pivot_longer(
    cols = -design,
    names_to = "contrast",
    values_to = "difference"
  ) %>%
  dplyr::mutate(
    difference_pp = 100 * difference,
    contrast = factor(
      contrast,
      levels = c(
        "observed_raw_contrast",
        "expected_opportunity_contrast",
        "observed_centred_contrast"
      ),
      labels = contrast_levels
    )
  )

s13c <- o$comparison_results %>%
  dplyr::transmute(
    definition,
    design,
    n_discordant,
    n_background,
    centred_pp = 100 * observed_centred_contrast,
    null_lower_pp = 100 * null_q025,
    null_median_pp = 100 * null_median,
    null_upper_pp = 100 * null_q975,
    empirical_p
  )

# Recover original pair identifiers from Module 05.
# Do not reconstruct or rematch pairs.

s13d <- o$pair_membership %>%
  dplyr::select(
    design, pair_id, gene, group
  ) %>%
  dplyr::left_join(
    ref %>%
      dplyr::select(
        gene, group,
        observed_proportion,
        expected_proportion,
        centred_proportion
      ),
    by = c("gene", "group")
  )

stopifnot(
  nrow(s13a) == 648L,
  nrow(s13b) == 18L,
  nrow(s13c) == 12L,
  nrow(s13d) == 102L,
  all(is.finite(s13d$centred_proportion))
)

# ------------------------------------------------------------
# 6. Reconcile matched panel against cached comparisons
# ------------------------------------------------------------

matched_qc <- s13d %>%
  dplyr::group_by(design, group) %>%
  dplyr::summarise(
    n_genes = dplyr::n(),
    mean_centred = mean(centred_proportion),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = c(n_genes, mean_centred)
  ) %>%
  dplyr::mutate(
    design = paste0("Matched_", design),
    panel_contrast =
      mean_centred_Discordant -
      mean_centred_Background
  ) %>%
  dplyr::left_join(
    o$comparison_results %>%
      dplyr::filter(
        definition == "All-stop",
        paired
      ) %>%
      dplyr::select(
        design,
        observed_centred_contrast
      ),
    by = "design"
  ) %>%
  dplyr::mutate(
    reconciled =
      abs(
        panel_contrast -
          observed_centred_contrast
      ) < 1e-12
  )

stopifnot(
  nrow(matched_qc) == 2L,
  all(matched_qc$reconciled)
)

cat("\nCHECK 2: MATCHED PANEL RECONCILIATION\n")
print(matched_qc, width = Inf)

# ------------------------------------------------------------
# 7. Figure S13 plots
# ------------------------------------------------------------

p13a <- gene_box(
  s13a,
  "pext",
  "All-stop pext",
  "Continuous gene-level expression endpoints",
  "Secondary comparisons; white diamonds indicate means",
  show_mean = TRUE,
  bounded = TRUE
) +
  facet_wrap(~ endpoint, nrow = 1)

p13b <- ggplot(
  s13b,
  aes(
    x = difference_pp,
    y = design_factor(design),
    fill = contrast
  )
) +
  geom_vline(
    xintercept = 0,
    colour = COL_OUTLINE,
    linewidth = 0.4
  ) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.68
  ) +
  scale_fill_manual(values = c(
    Observed = COL_D,
    Expected = COL_B,
    Centred = COL_OUTLINE
  )) +
  labs(
    title = "Contrast decomposition across designs",
    subtitle = "All-stop pext definition",
    x = "Discordant - background (percentage points)",
    y = NULL
  ) +
  theme_pub() +
  theme(legend.position = "bottom")

p13c <- ggplot(
  s13c,
  aes(y = design_factor(design))
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = COL_OUTLINE
  ) +
  geom_segment(
    aes(
      x = null_lower_pp,
      xend = null_upper_pp,
      yend = design_factor(design)
    ),
    colour = COL_B,
    linewidth = 2.3
  ) +
  geom_point(
    aes(x = null_median_pp),
    shape = 124,
    size = 3,
    colour = COL_OUTLINE
  ) +
  geom_point(
    aes(x = centred_pp),
    colour = COL_D,
    size = 2.5
  ) +
  geom_text(
    aes(
      x = 5.2,
      label = paste0(
        "P = ",
        formatC(
          empirical_p,
          format = "g",
          digits = 3
        )
      )
    ),
    hjust = 1,
    size = 2.5
  ) +
  facet_wrap(~ definition, nrow = 1) +
  coord_cartesian(xlim = c(-8.5, 5.5)) +
  labs(
    x = "Opportunity-centred contrast (percentage points)",
    y = NULL,
    title = "Opportunity-adjusted sensitivity analyses",
    subtitle = paste(
      "Red points: observed contrast;",
      "grey ranges: central 95% simulated null"
    )
  ) +
  theme_pub()

s13d_plot <- s13d %>%
  dplyr::mutate(
    group = group_factor(group),
    design = factor(
      design,
      levels = c("A", "B"),
      labels = c(
        "Matched A: LOEUF",
        "Matched B: LOEUF + CDS length"
      )
    )
  )

p13d <- ggplot(
  s13d_plot,
  aes(x = group, y = centred_proportion)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = COL_OUTLINE
  ) +
  geom_line(
    aes(group = pair_id),
    colour = COL_B,
    alpha = 0.55,
    linewidth = 0.4
  ) +
  geom_point(
    aes(colour = group),
    size = 1.6,
    alpha = 0.65
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    fill = "white",
    colour = COL_OUTLINE,
    size = 3.2
  ) +
  scale_colour_manual(values = GROUP_COLOURS) +
  facet_wrap(~ design, nrow = 1) +
  labs(
    title = "Frozen matched gene pairs",
    subtitle = "Lines connect pairs; diamonds indicate means",
    x = NULL,
    y = "Observed minus expected proportion"
  ) +
  theme_pub() +
  theme(legend.position = "none")

figure_s13 <- (
  p13a / p13b / p13c / p13d
) + plot_annotation(tag_levels = "A")

# ------------------------------------------------------------
# 8. Export exact panel source data
# ------------------------------------------------------------

panel_data <- list(
  S12a = s12a,
  S12b = s12b,
  S12c = s12c,
  S12d = s12d,
  S12e = s12e,
  S12f = s12f,
  S13a = s13a,
  S13b = s13b,
  S13c = s13c,
  S13d = s13d
)

data_paths <- setNames(
  file.path(
    DATA,
    paste0(
      "Figure_", names(panel_data), "_data.csv"
    )
  ),
  names(panel_data)
)

for (nm in names(panel_data)) {
  
  readr::write_csv(
    panel_data[[nm]],
    data_paths[[nm]]
  )
}

panel_inventory <- tibble::tibble(
  panel = names(panel_data),
  path = unname(data_paths),
  n_rows = vapply(
    panel_data, nrow, integer(1)
  ),
  exists = file.exists(data_paths),
  size_bytes = file.info(data_paths)$size
)

stopifnot(
  nrow(panel_inventory) == 10L,
  all(panel_inventory$exists),
  all(panel_inventory$size_bytes > 0)
)

cat("\nCHECK 3: PANEL SOURCE DATA INVENTORY\n")
print(panel_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Export publication figures
# ------------------------------------------------------------

figure_paths <- c(
  S12_pdf = file.path(
    FIGURES, "Figure_S12_pext_opportunity.pdf"
  ),
  S12_png = file.path(
    FIGURES, "Figure_S12_pext_opportunity.png"
  ),
  S13_pdf = file.path(
    FIGURES, "Figure_S13_pext_sensitivity.pdf"
  ),
  S13_png = file.path(
    FIGURES, "Figure_S13_pext_sensitivity.png"
  )
)

ggsave(
  figure_paths[["S12_pdf"]],
  figure_s12,
  width = 12,
  height = 13,
  units = "in",
  device = grDevices::pdf
)

ggsave(
  figure_paths[["S12_png"]],
  figure_s12,
  width = 12,
  height = 13,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  figure_paths[["S13_pdf"]],
  figure_s13,
  width = 12,
  height = 15,
  units = "in",
  device = grDevices::pdf
)

ggsave(
  figure_paths[["S13_png"]],
  figure_s13,
  width = 12,
  height = 15,
  units = "in",
  dpi = 600,
  bg = "white"
)

figure_inventory <- tibble::tibble(
  figure = names(figure_paths),
  path = unname(figure_paths),
  exists = file.exists(figure_paths),
  size_bytes = file.info(figure_paths)$size,
  md5 = unname(tools::md5sum(figure_paths))
)

stopifnot(
  nrow(figure_inventory) == 4L,
  all(figure_inventory$exists),
  all(figure_inventory$size_bytes > 0)
)

cat("\nCHECK 4: FIGURE EXPORT INVENTORY\n")
print(figure_inventory, width = Inf)

# ------------------------------------------------------------
# 10. Final validation and reproducibility records
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_reconciled_supplementary_tables =
    sum(table_qc$reconciled),
  n_source_data_files = nrow(panel_inventory),
  n_figures = 2L,
  n_figure_files = nrow(figure_inventory),
  n_matched_pairs = 51L,
  n_observed_variants = 2912L,
  n_observed_evaluable_genes = 324L,
  n_theoretical_opportunities = 180577L,
  n_usable_all_stop_opportunities = 180393L,
  matched_contrasts_reconciled =
    all(matched_qc$reconciled),
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  new_hypothesis_tests_performed = FALSE,
  new_simulations_performed = FALSE
)

validation_summary$pext_figure_generation_complete <-
  validation_summary$n_reconciled_supplementary_tables == 4L &
  validation_summary$n_source_data_files == 10L &
  validation_summary$n_figure_files == 4L &
  validation_summary$matched_contrasts_reconciled &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$pext_figure_generation_complete
  )
)

cat("\nCHECK 5: FINAL VALIDATION SUMMARY\n")
print(validation_summary, width = Inf)

qc_outputs <- list(
  "10f_table_reconciliation.csv" = table_qc,
  "10f_matched_panel_reconciliation.csv" = matched_qc,
  "10f_panel_data_inventory.csv" = panel_inventory,
  "10f_figure_inventory.csv" = figure_inventory,
  "10f_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

OUT <- file.path(
  CACHE,
  "10_pext_figure_generation.rds"
)

result <- list(
  figure_paths = figure_paths,
  data_paths = data_paths,
  table_paths = c(
    g$table_paths, o$table_paths
  ),
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  panel_data = panel_data,
  table_qc = table_qc,
  matched_qc = matched_qc,
  panel_inventory = panel_inventory,
  figure_inventory = figure_inventory,
  validation_summary = validation_summary
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT)
)

cat("\n============================================\n")
cat("PEXT FIGURE GENERATION COMPLETE\n")
cat("============================================\n")

cat("Supplementary tables reconciled: 4/4\n")
cat("Supplementary figures generated: 2\n")
cat("Figure exports: 4/4\n")
cat("Panel source-data files: 10/10\n")
cat("Matched pair contrasts reconciled: 2/2\n")
cat("New hypothesis tests performed: FALSE\n")
cat("New simulations performed: FALSE\n")
cat("Original inputs unchanged: TRUE\n")

cat("\nFigure paths:\n")
print(figure_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
