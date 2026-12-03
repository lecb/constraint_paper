
#!/usr/bin/env Rscript

# ============================================================
# MODULE 13g: CLINVAR FIGURE GENERATION
#
# Figure S18 and reproducible panel-level source data.
# No new statistical analyses.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

BASE <- "gnomad_lof_discordance_out/revised"
CACHE <- file.path(BASE, "cache")
FIG <- file.path(BASE, "figures")
FD <- file.path(BASE, "figure_data")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  denominators = file.path(
    CACHE, "13_clinvar_overlap_denominators.rds"
  ),
  statistics = file.path(
    CACHE, "13_clinvar_statistical_comparisons.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["denominators"]])
s <- readRDS(INPUTS[["statistics"]])

stopifnot(
  isTRUE(
    x$validation_summary$clinvar_denominators_complete
  ),
  isTRUE(
    s$validation_summary$clinvar_statistical_comparisons_complete
  ),
  all(x$table_qc$reconciled),
  all(s$table_qc$reconciled),
  nrow(s$gene_comparisons) == 8L,
  nrow(s$bootstrap_summary) == 8L,
  nrow(s$influence) == 476L,
  nrow(s$matched_comparisons) == 16L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Shared figure styling
# ------------------------------------------------------------

COL_D <- "#D7191C"
COL_B <- "#9EADB7"
COL_B_OUT <- "#405762"
COL_TEXT <- "#263238"

GROUP_COLOURS <- c(
  Discordant = COL_D,
  Background = COL_B
)

GROUP_OUTLINES <- c(
  Discordant = COL_D,
  Background = COL_B_OUT
)

GROUP_LEVELS <- c(
  "Discordant",
  "Background"
)

DIRECTION_LEVELS <- c(
  "Population-to-ClinVar",
  "ClinVar-to-population"
)

theme_clinvar <- function() {
  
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
        colour = COL_B_OUT
      ),
      
      axis.title = ggplot2::element_text(
        size = 9
      ),
      
      axis.text = ggplot2::element_text(
        size = 8.5,
        colour = COL_TEXT
      ),
      
      legend.title = ggplot2::element_blank(),
      
      legend.text = ggplot2::element_text(
        size = 8.5
      ),
      
      strip.background = ggplot2::element_blank(),
      
      strip.text = ggplot2::element_text(
        size = 9,
        face = "bold"
      ),
      
      plot.tag = ggplot2::element_text(
        size = 16,
        face = "bold"
      ),
      
      plot.margin = ggplot2::margin(
        8, 10, 8, 8
      )
    )
}

# ------------------------------------------------------------
# 2. Panel A: primary pooled overlap proportions
# ------------------------------------------------------------

panel_a <- x$gene_denominators %>%
  dplyr::filter(field == "eligible_ge2") %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    population_denominator =
      sum(n_primary_gnomAD),
    
    ClinVar_denominator =
      sum(n_eligible_ClinVar),
    
    numerator = sum(n_overlap),
    
    .groups = "drop"
  )

panel_a <- dplyr::bind_rows(
  panel_a %>%
    dplyr::transmute(
      group,
      direction = "Population-to-ClinVar",
      numerator,
      denominator = population_denominator
    ),
  
  panel_a %>%
    dplyr::transmute(
      group,
      direction = "ClinVar-to-population",
      numerator,
      denominator = ClinVar_denominator
    )
) %>%
  dplyr::mutate(
    proportion = numerator / denominator,
    percentage = 100 * proportion,
    
    count_label = paste0(
      numerator, "/", denominator
    ),
    
    group = factor(
      group,
      levels = GROUP_LEVELS
    ),
    
    direction = factor(
      direction,
      levels = DIRECTION_LEVELS
    )
  )

stopifnot(
  nrow(panel_a) == 4L,
  sum(panel_a$numerator) == 298L
)

dodge <- ggplot2::position_dodge(
  width = 0.75
)

p_a <- ggplot2::ggplot(
  panel_a,
  ggplot2::aes(
    x = group,
    y = percentage,
    fill = group,
    colour = group
  )
) +
  
  ggplot2::geom_col(
    width = 0.63,
    linewidth = 0.4
  ) +
  
  ggplot2::geom_text(
    ggplot2::aes(
      label = count_label
    ),
    colour = COL_TEXT,
    vjust = -0.6,
    size = 2.8
  ) +
  
  ggplot2::facet_wrap(
    ~ direction,
    nrow = 1
  ) +
  
  ggplot2::scale_fill_manual(
    values = GROUP_COLOURS
  ) +
  
  ggplot2::scale_colour_manual(
    values = GROUP_OUTLINES
  ) +
  
  ggplot2::scale_x_discrete(
    labels = c(
      Discordant = "D",
      Background = "B"
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(0, 8),
    expand = ggplot2::expansion(
      mult = c(0, 0.05)
    )
  ) +
  
  ggplot2::labs(
    title = "Pooled allele overlap",
    subtitle = "Primary P/LP definition",
    x = NULL,
    y = "Overlapping alleles (%)"
  ) +
  
  theme_clinvar() +
  
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 3. Panel B: primary gene-level distributions
# ------------------------------------------------------------

panel_b <- s$analysis_data %>%
  dplyr::filter(
    field == "eligible_ge2",
    denominator > 0L
  ) %>%
  dplyr::mutate(
    percentage = 100 * proportion,
    
    group = factor(
      group,
      levels = GROUP_LEVELS
    ),
    
    direction = factor(
      direction,
      levels = DIRECTION_LEVELS
    )
  )

stopifnot(
  nrow(panel_b) == 476L,
  !anyNA(panel_b$percentage)
)

panel_b_labels <- s$gene_comparisons %>%
  dplyr::filter(priority == "Primary") %>%
  dplyr::transmute(
    direction = factor(
      direction,
      levels = DIRECTION_LEVELS
    ),
    
    BH_p,
    
    label = paste0(
      "BH P = ",
      format.pval(
        BH_p,
        digits = 3,
        eps = 0.0001
      )
    )
  )

panel_b_n <- panel_b %>%
  dplyr::count(
    direction,
    group,
    name = "n_genes"
  ) %>%
  dplyr::mutate(
    label = paste0("n = ", n_genes)
  )

p_b <- ggplot2::ggplot(
  panel_b,
  ggplot2::aes(
    x = group,
    y = percentage,
    colour = group,
    fill = group
  )
) +
  
  ggplot2::geom_boxplot(
    width = 0.44,
    alpha = 0.22,
    outlier.shape = NA,
    linewidth = 0.55
  ) +
  
  ggplot2::geom_point(
    position = ggplot2::position_jitter(
      width = 0.12,
      height = 0,
      seed = 42
    ),
    
    size = 1.35,
    alpha = 0.50
  ) +
  
  ggplot2::stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    fill = "white",
    colour = COL_TEXT,
    size = 2.6
  ) +
  
  ggplot2::geom_text(
    data = panel_b_labels,
    
    ggplot2::aes(
      x = 1.5,
      y = 108,
      label = label
    ),
    
    inherit.aes = FALSE,
    size = 2.9,
    colour = COL_TEXT
  ) +
  
  ggplot2::geom_text(
    data = panel_b_n,
    
    ggplot2::aes(
      x = group,
      y = -10,
      label = label
    ),
    
    inherit.aes = FALSE,
    size = 2.7,
    colour = COL_TEXT
  ) +
  
  ggplot2::facet_wrap(
    ~ direction,
    nrow = 1
  ) +
  
  ggplot2::scale_fill_manual(
    values = GROUP_COLOURS
  ) +
  
  ggplot2::scale_colour_manual(
    values = GROUP_OUTLINES
  ) +
  
  ggplot2::scale_x_discrete(
    labels = c(
      Discordant = "D",
      Background = "B"
    )
  ) +
  
  ggplot2::scale_y_continuous(
    limits = c(-13, 113),
    breaks = seq(0, 100, 25)
  ) +
  
  ggplot2::labs(
    title = "Gene-level overlap",
    subtitle = "Diamonds indicate means",
    x = NULL,
    y = "Gene overlap proportion (%)"
  ) +
  
  theme_clinvar() +
  
  ggplot2::theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 4. Panel C: review-status sensitivity
#
# Show both pooled and equal-gene-weighted estimates.
# Omit the redundant Entrez-corroborated definition
# from the figure, but retain it in supplementary tables.
# ------------------------------------------------------------

review_labels <- c(
  eligible_ge2 = "2+ stars",
  eligible_ge1 = "1+ stars",
  eligible_any_stars = "Any review status"
)

review_levels <- rev(
  unname(review_labels)
)

boot <- s$bootstrap_summary %>%
  dplyr::filter(
    field %in% names(review_labels)
  )

panel_c <- dplyr::bind_rows(
  boot %>%
    dplyr::transmute(
      field,
      direction,
      
      estimand = "Pooled alleles",
      
      estimate = pooled_difference_pp,
      lower = pooled_CI_lower,
      upper = pooled_CI_upper
    ),
  
  boot %>%
    dplyr::transmute(
      field,
      direction,
      
      estimand = "Gene mean",
      
      estimate = gene_mean_difference_pp,
      lower = gene_mean_CI_lower,
      upper = gene_mean_CI_upper
    )
) %>%
  dplyr::mutate(
    review_definition = factor(
      unname(review_labels[field]),
      levels = review_levels
    ),
    
    direction = factor(
      direction,
      levels = DIRECTION_LEVELS
    ),
    
    estimand = factor(
      estimand,
      levels = c(
        "Pooled alleles",
        "Gene mean"
      )
    )
  )

stopifnot(
  nrow(panel_c) == 12L,
  !anyNA(panel_c$review_definition)
)

EST_COLOURS <- c(
  "Pooled alleles" = COL_B_OUT,
  "Gene mean" = COL_D
)

forest_dodge <- ggplot2::position_dodge(
  width = 0.48
)

p_c <- ggplot2::ggplot(
  panel_c,
  ggplot2::aes(
    x = estimate,
    y = review_definition,
    colour = estimand,
    group = estimand
  )
) +
  
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "grey55",
    linewidth = 0.4
  ) +
  
  ggplot2::geom_errorbar(
    ggplot2::aes(
      xmin = lower,
      xmax = upper
    ),
    
    orientation = "y",
    width = 0.15,
    linewidth = 0.65,
    position = forest_dodge
  ) +
  
  ggplot2::geom_point(
    size = 2.2,
    position = forest_dodge
  ) +
  
  ggplot2::facet_wrap(
    ~ direction,
    ncol = 1,
    scales = "free_x"
  ) +
  
  ggplot2::scale_colour_manual(
    values = EST_COLOURS
  ) +
  
  ggplot2::labs(
    title = "Review-status sensitivity",
    subtitle = "95% gene-cluster bootstrap CIs",
    x = "D - B (percentage points)",
    y = NULL
  ) +
  
  theme_clinvar() +
  
  ggplot2::theme(
    legend.position = "bottom",
    panel.spacing = grid::unit(
      0.9, "lines"
    )
  )

# ------------------------------------------------------------
# 5. Panel D: exhaustive single-gene omission ranges
#
# These are influence ranges, not confidence intervals.
# ------------------------------------------------------------

inf <- s$influence_summary

panel_d <- dplyr::bind_rows(
  inf %>%
    dplyr::transmute(
      direction,
      estimand = "Pooled alleles",
      
      estimate =
        full_pooled_difference_pp,
      
      lower =
        minimum_pooled_difference_pp,
      
      upper =
        maximum_pooled_difference_pp,
      
      n_omissions,
      
      n_direction_reversals =
        n_pooled_direction_reversals
    ),
  
  inf %>%
    dplyr::transmute(
      direction,
      estimand = "Gene mean",
      
      estimate =
        full_gene_mean_difference_pp,
      
      lower =
        minimum_gene_mean_difference_pp,
      
      upper =
        maximum_gene_mean_difference_pp,
      
      n_omissions,
      
      n_direction_reversals =
        n_gene_mean_direction_reversals
    )
) %>%
  dplyr::mutate(
    direction = factor(
      direction,
      levels = DIRECTION_LEVELS
    ),
    
    estimand = factor(
      estimand,
      levels = c(
        "Gene mean",
        "Pooled alleles"
      )
    )
  )

stopifnot(nrow(panel_d) == 4L)

p_d <- ggplot2::ggplot(
  panel_d,
  ggplot2::aes(
    x = estimate,
    y = estimand,
    colour = estimand
  )
) +
  
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = 2,
    colour = "grey55",
    linewidth = 0.4
  ) +
  
  ggplot2::geom_errorbar(
    ggplot2::aes(
      xmin = lower,
      xmax = upper
    ),
    
    orientation = "y",
    width = 0.13,
    linewidth = 0.85
  ) +
  
  ggplot2::geom_point(
    size = 2.8
  ) +
  
  ggplot2::facet_wrap(
    ~ direction,
    ncol = 1,
    scales = "free_x"
  ) +
  
  ggplot2::scale_colour_manual(
    values = EST_COLOURS
  ) +
  
  ggplot2::labs(
    title = "Single-gene influence",
    subtitle = "Ranges after individual gene omissions",
    x = "D - B (percentage points)",
    y = NULL
  ) +
  
  theme_clinvar() +
  
  ggplot2::theme(
    legend.position = "none",
    panel.spacing = grid::unit(
      0.9, "lines"
    )
  )

# ------------------------------------------------------------
# 6. Assemble Figure S18
# ------------------------------------------------------------

figure_s18 <- (
  (p_a | p_b) /
    (p_c | p_d)
) +
  
  patchwork::plot_layout(
    widths = c(1, 1),
    heights = c(1, 1.25)
  ) +
  
  patchwork::plot_annotation(
    tag_levels = "A",
    
    theme = ggplot2::theme(
      plot.tag = ggplot2::element_text(
        size = 16,
        face = "bold"
      )
    )
  )

figure_png <- file.path(
  FIG, "Figure_S18_ClinVar_overlap.png"
)

figure_pdf <- file.path(
  FIG, "Figure_S18_ClinVar_overlap.pdf"
)

ggplot2::ggsave(
  filename = figure_png,
  plot = figure_s18,
  width = 11,
  height = 9.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_pdf,
  plot = figure_s18,
  width = 11,
  height = 9.5,
  units = "in",
  device = grDevices::pdf,
  bg = "white"
)

cat("\nCHECK 2: FIGURE GENERATION COMPLETE\n")

figure_paths <- c(
  PNG = figure_png,
  PDF = figure_pdf
)

figure_qc <- tibble::tibble(
  format = names(figure_paths),
  path = unname(figure_paths),
  
  exists = file.exists(
    figure_paths
  ),
  
  bytes = unname(
    file.info(figure_paths)$size
  ),
  
  md5 = unname(
    tools::md5sum(figure_paths)
  )
)

stopifnot(
  all(figure_qc$exists),
  all(figure_qc$bytes > 0)
)

print(figure_qc, width = Inf)

# ------------------------------------------------------------
# 7. Export panel-level source data
# ------------------------------------------------------------

panel_data <- list(
  A_pooled_overlap = panel_a,
  B_gene_proportions = panel_b,
  B_annotations = panel_b_labels,
  B_sample_sizes = panel_b_n,
  C_review_sensitivity = panel_c,
  D_gene_influence = panel_d
)

panel_paths <- setNames(
  file.path(
    FD,
    paste0(
      "Figure_S18_",
      names(panel_data),
      ".csv"
    )
  ),
  names(panel_data)
)

panel_qc <- dplyr::bind_rows(
  lapply(names(panel_data), function(nm) {
    
    original <- panel_data[[nm]] %>%
      dplyr::mutate(
        dplyr::across(
          where(is.factor),
          as.character
        )
      )
    
    readr::write_csv(
      original,
      panel_paths[[nm]],
      na = "NA"
    )
    
    types <- lapply(original, function(z) {
      
      if (is.logical(z)) {
        readr::col_logical()
      } else if (is.numeric(z)) {
        readr::col_double()
      } else {
        readr::col_character()
      }
    })
    
    recovered <- readr::read_csv(
      panel_paths[[nm]],
      col_types = do.call(readr::cols, types),
      na = "NA",
      show_col_types = FALSE
    )
    
    reconciled <- isTRUE(
      all.equal(
        as.data.frame(original),
        as.data.frame(recovered),
        check.attributes = FALSE,
        tolerance = 1e-12
      )
    )
    
    tibble::tibble(
      panel = nm,
      path = panel_paths[[nm]],
      n_rows = nrow(recovered),
      
      parse_problems =
        nrow(readr::problems(recovered)),
      
      reconciled = reconciled
    )
  })
)

stopifnot(
  nrow(panel_qc) == 6L,
  all(panel_qc$reconciled),
  all(panel_qc$parse_problems == 0L)
)

cat("\nCHECK 3: PANEL SOURCE DATA RECONCILIATION\n")

print(panel_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Verify all seven supplementary tables
# ------------------------------------------------------------

table_paths <- c(
  x$table_paths,
  s$table_paths
)

stopifnot(
  length(table_paths) == 7L,
  
  setequal(
    names(table_paths),
    paste0("S", 56:62)
  ),
  
  all(file.exists(table_paths))
)

table_inventory <- dplyr::bind_rows(
  x$table_qc,
  s$table_qc
) %>%
  dplyr::mutate(
    exists = file.exists(path),
    
    md5 = unname(
      tools::md5sum(path)
    )
  )

expected_rows <- c(
  S56 = 2605L,
  S57 = 1440L,
  S58 = 8L,
  S59 = 8L,
  S60 = 8L,
  S61 = 476L,
  S62 = 16L
)

stopifnot(
  nrow(table_inventory) == 7L,
  all(table_inventory$exists),
  all(table_inventory$reconciled),
  
  all(
    table_inventory$n_rows ==
      unname(
        expected_rows[table_inventory$table]
      )
  )
)

cat("\nCHECK 4: SUPPLEMENTARY TABLE INVENTORY\n")

print(
  table_inventory %>%
    dplyr::select(
      table, n_rows, exists, reconciled
    ),
  n = Inf, width = Inf
)

# ------------------------------------------------------------
# 9. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_figure_panels = 4L,
  
  n_figure_files =
    sum(figure_qc$exists),
  
  n_panel_source_files =
    nrow(panel_qc),
  
  n_reconciled_panel_sources =
    sum(panel_qc$reconciled),
  
  n_supplementary_tables =
    nrow(table_inventory),
  
  n_reconciled_supplementary_tables =
    sum(table_inventory$reconciled),
  
  original_inputs_unchanged = identical(
    input_md5,
    unname(tools::md5sum(INPUTS))
  ),
  
  new_hypothesis_tests = FALSE,
  new_regression_models = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinvar_figure_generation_complete <-
  validation_summary$n_figure_panels == 4L &
  validation_summary$n_figure_files == 2L &
  validation_summary$n_reconciled_panel_sources == 6L &
  validation_summary$n_reconciled_supplementary_tables == 7L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$clinvar_figure_generation_complete
  )
)

cat("\nCHECK 5: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "13g_figure_inventory.csv" =
    figure_qc,
  
  "13g_panel_source_reconciliation.csv" =
    panel_qc,
  
  "13g_supplementary_table_inventory.csv" =
    table_inventory,
  
  "13g_validation_summary.csv" =
    validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm),
    na = "NA"
  )
}

OUT <- file.path(
  CACHE,
  "13_clinvar_figure_generation.rds"
)

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  panel_data = panel_data,
  panel_paths = panel_paths,
  panel_qc = panel_qc,
  
  figure_paths = figure_paths,
  figure_qc = figure_qc,
  
  table_paths = table_paths,
  table_inventory = table_inventory,
  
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
cat("CLINVAR FIGURE GENERATION COMPLETE\n")
cat("============================================\n")

cat("Figure panels: 4\n")
cat("Figure files: 2\n")
cat("Panel source files reconciled: 6/6\n")
cat("Supplementary tables reconciled: 7/7\n")
cat("Original inputs unchanged: TRUE\n")
cat("New hypothesis tests: FALSE\n")
cat("New regression models: FALSE\n")
cat("New resource retrieval: FALSE\n")
cat("Output cache:", OUT, "\n")

print(figure_s18)
