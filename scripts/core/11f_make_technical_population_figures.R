
#!/usr/bin/env Rscript

# ============================================================
# MODULE 11f: TECHNICAL AND POPULATION SENSITIVITY FIGURES
#
# Figures S14-S16
# Supplementary tables S34-S48
# 14 panel source datasets
#
# Presentation and reconciliation only.
# No new models, hypothesis tests or variant retrieval.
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
FIGURES <- file.path(BASE, "figures")
DATA <- file.path(BASE, "figure_data")
QC <- file.path(BASE, "qc")

for (p in c(FIGURES, DATA, QC)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

INPUTS <- c(
  technical = file.path(
    CACHE, "11_validated_technical_annotations.rds"
  ),
  technical_burden = file.path(
    CACHE, "11_technical_burden_sensitivity.rds"
  ),
  matched_influence = file.path(
    CACHE, "11_matched_model_influence_sensitivity.rds"
  ),
  ancestry = file.path(
    CACHE, "11_ancestry_representation.rds"
  ),
  population_burden = file.path(
    CACHE, "11_population_burden_sensitivity.rds"
  ),
  summary_tables = file.path(
    CACHE, "11_population_summary_tables.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

t <- readRDS(INPUTS[["technical"]])
b <- readRDS(INPUTS[["technical_burden"]])
m <- readRDS(INPUTS[["matched_influence"]])
a <- readRDS(INPUTS[["ancestry"]])
p <- readRDS(INPUTS[["population_burden"]])
s <- readRDS(INPUTS[["summary_tables"]])

stopifnot(
  isTRUE(
    t$validation_summary$technical_annotation_validation_complete
  ),
  isTRUE(
    b$validation_summary$technical_burden_sensitivity_complete
  ),
  isTRUE(
    m$validation_summary$matched_model_influence_complete
  ),
  isTRUE(
    a$validation_summary$ancestry_representation_complete
  ),
  isTRUE(
    p$validation_summary$population_burden_sensitivity_complete
  ),
  isTRUE(
    s$validation_summary$population_summary_tables_complete
  )
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Reconcile all supplementary tables
# ------------------------------------------------------------

table_paths <- c(
  b$table_paths,
  S37 = m$table_path,
  a$table_paths,
  p$table_paths,
  s$table_paths
)

expected_tables <- list(
  S34 = b$gene_scores,
  S35 = b$comparisons,
  S36 = b$matched_comparisons,
  S37 = m$comparisons,
  S38 = a$singleton_reference,
  S39 = a$singleton_comparisons,
  S40 = a$breadth_gene,
  S41 = a$breadth_comparisons,
  S42 = p$gene_scores,
  S43 = p$comparisons,
  S44 = p$matched_comparisons,
  S45 = s$table_s45,
  S46 = s$table_s46,
  S47 = s$table_s47,
  S48 = s$table_s48
)

stopifnot(
  length(table_paths) == 15L,
  !anyDuplicated(names(table_paths)),
  setequal(names(table_paths), paste0("S", 34:48)),
  all(file.exists(table_paths))
)

reconcile_table <- function(nm) {
  
  path <- table_paths[[nm]]
  original <- expected_tables[[nm]]
  
  header <- names(
    readr::read_csv(
      path,
      n_max = 0,
      show_col_types = FALSE
    )
  )
  
  stopifnot(
    all(header %in% names(original)),
    !anyDuplicated(header)
  )
  
  # S34 and S42 contain selected gene-score fields.
  # Every other table must preserve the complete schema.
  
  if (!nm %in% c("S34", "S42")) {
    stopifnot(identical(header, names(original)))
  }
  
  original <- original[, header, drop = FALSE]
  
  column_types <- lapply(original, function(x) {
    if (is.character(x)) {
      readr::col_character()
    } else if (is.logical(x)) {
      readr::col_logical()
    } else {
      readr::col_double()
    }
  })
  
  recovered <- readr::read_csv(
    path,
    col_types = do.call(readr::cols, column_types),
    na = "NA",
    trim_ws = FALSE,
    show_col_types = FALSE
  )
  
  stopifnot(
    nrow(readr::problems(recovered)) == 0L
  )
  
  matches <- isTRUE(
    all.equal(
      as.data.frame(original),
      as.data.frame(recovered),
      check.attributes = FALSE,
      tolerance = 1e-12
    )
  )
  
  tibble::tibble(
    table = nm,
    path = unname(path),
    n_rows = nrow(recovered),
    reconciled = matches
  )
}

table_qc <- dplyr::bind_rows(
  lapply(paste0("S", 34:48), reconcile_table)
)

cat("\nCHECK 2: SUPPLEMENTARY TABLE RECONCILIATION\n")
print(table_qc, n = Inf, width = Inf)

stopifnot(
  nrow(table_qc) == 15L,
  all(table_qc$reconciled)
)

# ------------------------------------------------------------
# 2. Shared styling
# ------------------------------------------------------------

COL_D <- "#D7191C"
COL_B <- "#9EADB7"
COL_DARK <- "#405762"
COL_TEXT <- "#263238"

GROUP_COLOURS <- c(
  Discordant = COL_D,
  Background = COL_B
)

MODEL_COLOURS <- c(
  "Full 360 genes" = COL_B,
  "Common 354 genes" = COL_DARK
)

technical_labels <- c(
  Baseline = "Baseline",
  No_segdup = "No segdup",
  No_lcr = "No LCR",
  No_technical_regions = "No technical regions",
  No_LOFTEE_flags = "No LOFTEE flags",
  Combined_conservative = "Combined conservative"
)

population_labels <- c(
  Baseline = "Baseline",
  Nine_category_rare = "Nine-category rarity",
  Minimum_AN_rare = "Minimum-AN rarity",
  Non_UKB_observed = "Non-UKB observed",
  Non_UKB_rare_observed = "Non-UKB rare observed"
)

ancestry_labels <- c(
  afr = "African / African-American",
  amr = "Admixed American",
  asj = "Ashkenazi Jewish",
  eas = "East Asian",
  fin = "Finnish",
  mid = "Middle Eastern",
  nfe = "Non-Finnish European",
  sas = "South Asian",
  remaining = "Remaining"
)

technical_factor <- function(x) {
  factor(
    unname(technical_labels[x]),
    levels = rev(unname(technical_labels))
  )
}

population_factor <- function(x) {
  factor(
    unname(population_labels[x]),
    levels = rev(unname(population_labels))
  )
}

ancestry_factor <- function(x) {
  factor(
    unname(ancestry_labels[x]),
    levels = rev(unname(ancestry_labels))
  )
}

model_label <- function(x) {
  ifelse(
    x == "Full_360",
    "Full 360 genes",
    "Common 354 genes"
  )
}

theme_paper <- function() {
  theme_classic(base_size = 10) +
    theme(
      text = element_text(colour = COL_TEXT),
      plot.title = element_text(
        size = 10.5, face = "bold"
      ),
      plot.subtitle = element_text(
        size = 8, colour = COL_TEXT
      ),
      axis.title = element_text(size = 9),
      axis.text = element_text(
        size = 8.5, colour = COL_TEXT
      ),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      strip.background = element_blank(),
      strip.text = element_text(
        size = 9, face = "bold"
      ),
      plot.tag = element_text(
        size = 16, face = "bold"
      ),
      plot.margin = margin(8, 12, 8, 8)
    )
}

format_p <- function(x) {
  formatC(x, digits = 2, format = "g")
}

# ============================================================
# FIGURE S14: TECHNICAL SENSITIVITY
# ============================================================

# ------------------------------------------------------------
# S14A. Technical-region prevalence
# ------------------------------------------------------------

S14a <- t$flag_inventory %>%
  dplyr::select(
    variant_class, group, n_variants,
    proportion_segdup,
    proportion_lcr,
    proportion_either_region
  ) %>%
  tidyr::pivot_longer(
    cols = starts_with("proportion_"),
    names_to = "annotation",
    values_to = "proportion"
  ) %>%
  dplyr::mutate(
    percent = 100 * proportion,
    annotation_label = factor(
      annotation,
      levels = c(
        "proportion_either_region",
        "proportion_lcr",
        "proportion_segdup"
      ),
      labels = c(
        "Either region",
        "Low complexity",
        "Segmental duplication"
      )
    )
  )

p14a <- ggplot(
  S14a,
  aes(
    x = percent,
    y = annotation_label,
    fill = group
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  facet_wrap(~variant_class, ncol = 1) +
  scale_fill_manual(values = GROUP_COLOURS) +
  labs(
    title = "Technical-region annotations",
    x = "Observed variants (%)",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S14B. Variant retention
# ------------------------------------------------------------

S14b <- t$retention_summary %>%
  dplyr::mutate(
    design_label = technical_factor(design),
    retained_percent = 100 * proportion_retained
  )

p14b <- ggplot(
  S14b,
  aes(
    x = retained_percent,
    y = design_label,
    colour = group
  )
) +
  geom_vline(
    xintercept = 100,
    linetype = "dashed",
    colour = "grey65"
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.4
  ) +
  facet_wrap(~variant_class, ncol = 1) +
  scale_colour_manual(
    values = c(
      Discordant = COL_D,
      Background = COL_DARK
    )
  ) +
  coord_cartesian(xlim = c(88, 101)) +
  labs(
    title = "Retention after exclusions",
    x = "Original variants retained (%)",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S14C. Regression slopes
# ------------------------------------------------------------

S14c <- b$model_summary %>%
  dplyr::mutate(
    design_label = technical_factor(design),
    population_label = model_label(model_population)
  )

p14c <- ggplot(
  S14c,
  aes(
    x = slope,
    y = design_label,
    colour = population_label
  )
) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.7
  ) +
  scale_colour_manual(values = MODEL_COLOURS) +
  labs(
    title = "Regression slope sensitivity",
    subtitle = "Models refitted after each exclusion",
    x = "Synonymous-count regression slope",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S14D. Unpaired residual burden contrasts
# ------------------------------------------------------------

S14d <- b$comparisons %>%
  dplyr::filter(field == "retained_residual") %>%
  dplyr::mutate(
    design_label = technical_factor(design),
    population_label = model_label(model_population)
  )

p14d <- ggplot(
  S14d,
  aes(
    x = median_difference,
    y = design_label,
    fill = population_label
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_vline(xintercept = 0, colour = "grey50") +
  scale_fill_manual(values = MODEL_COLOURS) +
  labs(
    title = "Relative residual burden",
    subtitle = "Full and common regression populations",
    x = "Difference between group medians",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S14E-F. Matched regression influence
# ------------------------------------------------------------

make_matched_influence <- function(matched_name) {
  
  m$comparisons %>%
    dplyr::filter(
      field == "retained_residual",
      matched_design == matched_name
    ) %>%
    dplyr::mutate(
      design_label = technical_factor(design),
      population_label = model_label(model_population)
    )
}

S14e <- make_matched_influence("A")
S14f <- make_matched_influence("B")

plot_matched_influence <- function(z, title, subtitle) {
  
  ggplot(
    z,
    aes(
      x = median_paired_difference,
      y = design_label,
      fill = population_label
    )
  ) +
    geom_col(
      position = position_dodge(width = 0.75),
      width = 0.65
    ) +
    geom_vline(xintercept = 0, colour = "grey50") +
    scale_fill_manual(values = MODEL_COLOURS) +
    coord_cartesian(xlim = c(0, 0.50)) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Median within-pair residual difference",
      y = NULL
    ) +
    theme_paper()
}

p14e <- plot_matched_influence(
  S14e,
  "Matched regression sensitivity: A",
  "LOEUF matching; 31 frozen pairs"
)

p14f <- plot_matched_influence(
  S14f,
  "Matched regression sensitivity: B",
  "LOEUF and CDS length; 20 frozen pairs"
)

fig14 <- (
  (p14a | p14b) /
    (p14c | p14d) /
    (p14e | p14f)
) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 16, face = "bold"
    )
  )

# ============================================================
# FIGURE S15: ANCESTRY REPRESENTATION
# ============================================================

# ------------------------------------------------------------
# S15A. Singleton representation relative to AN
# ------------------------------------------------------------

S15a <- a$singleton_pooled %>%
  dplyr::mutate(
    ancestry_label = ancestry_factor(ancestry),
    centred_pp = 100 * AN_centred_proportion
  )

p15a <- ggplot(
  S15a,
  aes(
    x = centred_pp,
    y = ancestry_label,
    fill = group
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_vline(xintercept = 0, colour = "grey45") +
  facet_wrap(~variant_class, ncol = 1) +
  scale_fill_manual(values = GROUP_COLOURS) +
  labs(
    title = "Singleton representation",
    subtitle = "Observed minus site-specific AN expectation",
    x = "Difference (percentage points)",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S15B. Gene-level singleton ancestry comparisons
# ------------------------------------------------------------

S15b <- a$singleton_comparisons %>%
  dplyr::mutate(
    ancestry_label = ancestry_factor(ancestry),
    reference_label = dplyr::if_else(
      endpoint == "observed_plof_minus_syn",
      "Observed minus synonymous",
      "AN-centred minus synonymous"
    ),
    BH_significant = BH_p < 0.05
  )

p15b <- ggplot(
  S15b,
  aes(
    x = rank_biserial,
    y = ancestry_label,
    colour = BH_significant,
    shape = reference_label
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.6
  ) +
  scale_colour_manual(
    values = c(
      "FALSE" = COL_DARK,
      "TRUE" = COL_D
    ),
    labels = c(
      "FALSE" = "BH P >= 0.05",
      "TRUE" = "BH P < 0.05"
    )
  ) +
  scale_shape_manual(values = c(16, 17)) +
  coord_cartesian(xlim = c(-0.05, 0.40)) +
  labs(
    title = "Singleton ancestry comparisons",
    subtitle = "Within-gene synonymous reference",
    x = "Rank-biserial correlation",
    y = NULL
  ) +
  theme_paper() +
  theme(
    legend.box = "vertical"
  )

# ------------------------------------------------------------
# S15C. Exact-AC synonymous reference coverage
# ------------------------------------------------------------

S15c <- a$breadth_reference_qc %>%
  dplyr::select(
    group,
    n_variants,
    n_with_reference,
    n_with_at_least_5_reference
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      n_with_reference,
      n_with_at_least_5_reference
    ),
    names_to = "reference",
    values_to = "n_evaluable"
  ) %>%
  dplyr::mutate(
    percent_evaluable =
      100 * n_evaluable / n_variants,
    reference_label = factor(
      reference,
      levels = c(
        "n_with_at_least_5_reference",
        "n_with_reference"
      ),
      labels = c(
        "At least five reference variants",
        "At least one reference variant"
      )
    ),
    count_label = paste0(
      n_evaluable, "/", n_variants
    )
  )

p15c <- ggplot(
  S15c,
  aes(
    x = percent_evaluable,
    y = reference_label,
    fill = group
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_text(
    aes(
      x = 3,
      label = count_label,
      group = group
    ),
    position = position_dodge(width = 0.75),
    hjust = 0,
    size = 3,
    colour = COL_TEXT
  ) +
  scale_fill_manual(values = GROUP_COLOURS) +
  coord_cartesian(xlim = c(0, 103)) +
  labs(
    title = "Exact-AC reference coverage",
    subtitle = "Non-singleton pLoF SNVs",
    x = "Variants with synonymous reference (%)",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S15D. Gene-level ancestry breadth comparisons
# ------------------------------------------------------------

breadth_labels <- c(
  mean_AN_AC_centred_breadth =
    "AN- and AC-centred",
  mean_observed_minus_syn_breadth =
    "Observed minus synonymous",
  mean_centred_minus_syn_breadth =
    "Centred minus synonymous",
  mean_centred_minus_syn_breadth_min5 =
    "Centred; minimum 5 references"
)

S15d <- a$breadth_comparisons %>%
  dplyr::mutate(
    endpoint_label = factor(
      unname(breadth_labels[endpoint]),
      levels = rev(unname(breadth_labels))
    ),
    p_label = paste0(
      "P = ", format_p(nominal_p)
    )
  )

p15d <- ggplot(
  S15d,
  aes(
    x = rank_biserial,
    y = endpoint_label
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_point(
    size = 2.8,
    colour = COL_DARK
  ) +
  geom_text(
    aes(x = 0.22, label = p_label),
    hjust = 1,
    size = 2.9
  ) +
  coord_cartesian(xlim = c(-0.02, 0.23)) +
  labs(
    title = "Ancestry breadth comparisons",
    subtitle = "Gene-level, exact allele-count references",
    x = "Rank-biserial correlation",
    y = NULL
  ) +
  theme_paper()

fig15 <- (
  (p15a | p15b) /
    (p15c | p15d)
) +
  plot_layout(heights = c(1.7, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 16, face = "bold"
    )
  )

# ============================================================
# FIGURE S16: POPULATION BURDEN SENSITIVITY
# ============================================================

# ------------------------------------------------------------
# S16A. Population-related variant retention
# ------------------------------------------------------------

S16a <- p$retention_summary %>%
  dplyr::mutate(
    design_label = population_factor(design),
    retained_percent = 100 * proportion_retained
  )

p16a <- ggplot(
  S16a,
  aes(
    x = retained_percent,
    y = design_label,
    colour = group
  )
) +
  geom_vline(
    xintercept = 100,
    linetype = "dashed",
    colour = "grey65"
  ) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 2.5
  ) +
  facet_wrap(~variant_class, ncol = 1) +
  scale_colour_manual(
    values = c(
      Discordant = COL_D,
      Background = COL_DARK
    )
  ) +
  coord_cartesian(xlim = c(60, 102)) +
  labs(
    title = "Population-related variant retention",
    x = "Original variants retained (%)",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S16B. Full-population residual burden
# ------------------------------------------------------------

S16b <- p$comparisons %>%
  dplyr::filter(field == "retained_residual") %>%
  dplyr::mutate(
    design_label = population_factor(design),
    p_label = paste0(
      "P = ", format_p(nominal_p)
    )
  )

p16b <- ggplot(
  S16b,
  aes(
    x = median_difference,
    y = design_label
  )
) +
  geom_col(
    fill = COL_DARK,
    width = 0.6
  ) +
  geom_text(
    aes(
      x = median_difference + 0.015,
      label = p_label
    ),
    hjust = 0,
    size = 2.9
  ) +
  coord_cartesian(xlim = c(0, 0.78)) +
  labs(
    title = "Full-population residual burden",
    subtitle = "32 discordant and 328 background genes",
    x = "Difference between group medians",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S16C. Matched population burden
# ------------------------------------------------------------

S16c <- p$matched_comparisons %>%
  dplyr::filter(field == "retained_residual") %>%
  dplyr::mutate(
    design_label = population_factor(design),
    matched_label = dplyr::if_else(
      matched_design == "A",
      "Design A: 31 pairs",
      "Design B: 20 pairs"
    )
  )

p16c <- ggplot(
  S16c,
  aes(
    x = median_paired_difference,
    y = design_label,
    fill = matched_label
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_vline(xintercept = 0, colour = "grey50") +
  scale_fill_manual(
    values = c(
      "Design A: 31 pairs" = COL_B,
      "Design B: 20 pairs" = COL_DARK
    )
  ) +
  labs(
    title = "Frozen matched comparisons",
    subtitle = "All nominal P-values exceed 0.05",
    x = "Median within-pair residual difference",
    y = NULL
  ) +
  theme_paper()

# ------------------------------------------------------------
# S16D. Four ancestry-frequency-excluded pLoF SNVs
# ------------------------------------------------------------

S16d <- p$rarity_exclusions %>%
  dplyr::select(
    gene, variant_id,
    AF, AF_grpmax,
    max_nine_AF,
    max_min_AN_AF
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      AF, AF_grpmax,
      max_nine_AF, max_min_AN_AF
    ),
    names_to = "frequency_definition",
    values_to = "frequency"
  ) %>%
  dplyr::mutate(
    frequency_label = factor(
      frequency_definition,
      levels = c(
        "AF",
        "AF_grpmax",
        "max_nine_AF",
        "max_min_AN_AF"
      ),
      labels = c(
        "Global",
        "Published grpmax",
        "Nine-category maximum",
        "Minimum-AN maximum"
      )
    )
  )

stopifnot(
  nrow(S16d) == 16L,
  all(is.finite(S16d$frequency)),
  all(S16d$frequency > 0)
)

p16d <- ggplot(
  S16d,
  aes(
    x = frequency,
    y = gene,
    colour = frequency_label,
    shape = frequency_label
  )
) +
  geom_vline(
    xintercept = 0.001,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_point(
    position = position_dodge(width = 0.6),
    size = 2.7
  ) +
  scale_x_log10(
    breaks = c(
      0.000001,
      0.00001,
      0.0001,
      0.001,
      0.01
    ),
    labels = c(
      "1e-6", "1e-5", "1e-4",
      "1e-3", "1e-2"
    )
  ) +
  scale_colour_manual(
    values = c(
      "Global" = "grey55",
      "Published grpmax" = COL_B,
      "Nine-category maximum" = COL_D,
      "Minimum-AN maximum" = COL_DARK
    )
  ) +
  scale_shape_manual(values = c(16, 17, 15, 18)) +
  labs(
    title = "Ancestry-frequency exclusions",
    subtitle = "Four pLoF SNVs; all in background genes",
    x = "Allele frequency (log scale)",
    y = NULL
  ) +
  theme_paper() +
  theme(
    legend.text = element_text(size = 7.5)
  ) +
  guides(
    colour = guide_legend(nrow = 2),
    shape = guide_legend(nrow = 2)
  )

fig16 <- (
  (p16a | p16b) /
    (p16c | p16d)
) +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 16, face = "bold"
    )
  )

# ------------------------------------------------------------
# 3. Reconcile panel data and analytical denominators
# ------------------------------------------------------------

panel_data <- list(
  S14a = S14a,
  S14b = S14b,
  S14c = S14c,
  S14d = S14d,
  S14e = S14e,
  S14f = S14f,
  S15a = S15a,
  S15b = S15b,
  S15c = S15c,
  S15d = S15d,
  S16a = S16a,
  S16b = S16b,
  S16c = S16c,
  S16d = S16d
)

expected_rows <- c(
  S14a = 12L,
  S14b = 24L,
  S14c = 12L,
  S14d = 12L,
  S14e = 12L,
  S14f = 12L,
  S15a = 36L,
  S15b = 18L,
  S15c = 4L,
  S15d = 4L,
  S16a = 20L,
  S16b = 5L,
  S16c = 10L,
  S16d = 16L
)

actual_rows <- vapply(
  panel_data,
  nrow,
  integer(1)
)

stopifnot(
  identical(actual_rows, expected_rows),
  all(S14e$n_pairs == 31L),
  all(S14f$n_pairs == 20L),
  all(S16b$n_discordant == 32L),
  all(S16b$n_background == 328L),
  all(S16c$nominal_p > 0.05),
  sum(S15b$BH_significant) == 2L,
  all(
    S15b$ancestry[S15b$BH_significant] ==
      "eas"
  )
)

# Confirm that plotted retention values lie within
# the explicitly displayed coordinate ranges.

stopifnot(
  all(S14b$retained_percent >= 88),
  all(S16a$retained_percent >= 60),
  all(S14e$median_paired_difference >= 0),
  all(S14e$median_paired_difference <= 0.50),
  all(S14f$median_paired_difference >= 0),
  all(S14f$median_paired_difference <= 0.50)
)

panel_qc <- tibble::tibble(
  panel = names(panel_data),
  expected_rows = unname(expected_rows),
  actual_rows = unname(actual_rows),
  reconciled =
    unname(expected_rows == actual_rows)
)

cat("\nCHECK 3: PANEL DATA RECONCILIATION\n")
print(panel_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 4. Export all panel source data
# ------------------------------------------------------------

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
  n_rows = unname(actual_rows),
  exists = file.exists(data_paths),
  size_bytes = file.info(data_paths)$size
)

stopifnot(
  nrow(panel_inventory) == 14L,
  all(panel_inventory$exists),
  all(panel_inventory$size_bytes > 0)
)

cat("\nCHECK 4: PANEL SOURCE DATA INVENTORY\n")
print(panel_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Export PDF and PNG figures
# ------------------------------------------------------------

figure_paths <- c(
  S14_pdf = file.path(
    FIGURES, "Figure_S14_technical_sensitivity.pdf"
  ),
  S14_png = file.path(
    FIGURES, "Figure_S14_technical_sensitivity.png"
  ),
  S15_pdf = file.path(
    FIGURES, "Figure_S15_ancestry_representation.pdf"
  ),
  S15_png = file.path(
    FIGURES, "Figure_S15_ancestry_representation.png"
  ),
  S16_pdf = file.path(
    FIGURES, "Figure_S16_population_sensitivity.pdf"
  ),
  S16_png = file.path(
    FIGURES, "Figure_S16_population_sensitivity.png"
  )
)

export_figure <- function(plot, id, width, height) {
  
  ggplot2::ggsave(
    filename = figure_paths[[paste0(id, "_pdf")]],
    plot = plot,
    device = grDevices::pdf,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  
  ggplot2::ggsave(
    filename = figure_paths[[paste0(id, "_png")]],
    plot = plot,
    device = "png",
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

export_figure(fig14, "S14", 12, 15)
export_figure(fig15, "S15", 13, 13)
export_figure(fig16, "S16", 12, 11)

figure_inventory <- tibble::tibble(
  figure = names(figure_paths),
  path = unname(figure_paths),
  exists = file.exists(figure_paths),
  size_bytes = file.info(figure_paths)$size,
  md5 = unname(tools::md5sum(figure_paths))
)

stopifnot(
  nrow(figure_inventory) == 6L,
  all(figure_inventory$exists),
  all(figure_inventory$size_bytes > 0),
  !anyNA(figure_inventory$md5)
)

cat("\nCHECK 5: FIGURE EXPORT INVENTORY\n")
print(figure_inventory, n = Inf, width = Inf)

# ------------------------------------------------------------
# 6. Final validation
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_reconciled_supplementary_tables =
    sum(table_qc$reconciled),
  
  n_panels_reconciled =
    sum(panel_qc$reconciled),
  
  n_source_data_files =
    sum(panel_inventory$exists),
  
  n_figures = 3L,
  
  n_figure_files =
    sum(figure_inventory$exists),
  
  n_frozen_genes = 360L,
  n_common_technical_subset_genes = 354L,
  n_frozen_matched_pairs = 51L,
  
  n_primary_plof = 4394L,
  n_primary_synonymous = 213775L,
  
  original_inputs_unchanged = identical(
    unname(tools::md5sum(INPUTS)),
    input_md5
  ),
  
  new_regression_models_fitted = FALSE,
  new_hypothesis_tests_performed = FALSE,
  new_variant_retrieval_performed = FALSE
)

validation_summary$technical_population_figures_complete <-
  validation_summary$n_reconciled_supplementary_tables == 15L &
  validation_summary$n_panels_reconciled == 14L &
  validation_summary$n_source_data_files == 14L &
  validation_summary$n_figure_files == 6L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$technical_population_figures_complete
  )
)

cat("\nCHECK 6: FINAL VALIDATION SUMMARY\n")
print(validation_summary, width = Inf)

# ------------------------------------------------------------
# 7. Save validation evidence and presentation cache
# ------------------------------------------------------------

qc_outputs <- list(
  "11f_table_reconciliation.csv" = table_qc,
  "11f_panel_reconciliation.csv" = panel_qc,
  "11f_panel_data_inventory.csv" = panel_inventory,
  "11f_figure_inventory.csv" = figure_inventory,
  "11f_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

result <- list(
  input_provenance = tibble::tibble(
    input = names(INPUTS),
    path = unname(INPUTS),
    md5 = input_md5
  ),
  
  figure_paths = figure_paths,
  data_paths = data_paths,
  table_paths = table_paths,
  
  panel_data = panel_data,
  table_qc = table_qc,
  panel_qc = panel_qc,
  panel_inventory = panel_inventory,
  figure_inventory = figure_inventory,
  
  validation_summary = validation_summary
)

OUT <- file.path(
  CACHE, "11_technical_population_figure_generation.rds"
)

tmp <- tempfile(
  tmpdir = CACHE,
  fileext = ".rds"
)

saveRDS(result, tmp)

stopifnot(
  file.rename(tmp, OUT),
  file.exists(OUT),
  file.info(OUT)$size > 0
)

cat("\n============================================\n")
cat("TECHNICAL AND POPULATION FIGURES COMPLETE\n")
cat("============================================\n")

cat("Supplementary tables reconciled: 15/15\n")
cat("Panels reconciled: 14/14\n")
cat("Panel source-data files: 14/14\n")
cat("Supplementary figures: 3\n")
cat("Figure exports: 6/6\n")
cat("Original inputs unchanged: TRUE\n")
cat("New regression models fitted: FALSE\n")
cat("New hypothesis tests performed: FALSE\n")
cat("New variant retrieval performed: FALSE\n")

cat("\nFigure paths:\n")
print(figure_paths)

cat("\nOutput cache:\n")
cat(OUT, "\n")
