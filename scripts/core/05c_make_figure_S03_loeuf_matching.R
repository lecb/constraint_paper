
#!/usr/bin/env Rscript

# ============================================================
# MODULE 05: SUPPLEMENTARY FIGURE S3
#
# a: LOEUF distributions
# b: Absolute pairwise LOEUF matching distances
# c: Covariate balance
# d: Paired pLoF-excess score differences
#
# No rematching or statistical model refitting.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
FIG_DIR <- file.path(BASE_DIR, "figures")
DATA_DIR <- file.path(BASE_DIR, "figure_data")

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load authoritative results
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_gene_features.rds"
  )
)

matching <- readRDS(
  file.path(
    CACHE_DIR,
    "05_loeuf_matching_results.rds"
  )
)

burden <- readRDS(
  file.path(
    CACHE_DIR,
    "05_matched_burden_results.rds"
  )
)

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  
  sum(d$is_discordant) == 32,
  sum(!d$is_discordant) == 328,
  
  nrow(matching$pairs) == 51,
  nrow(matching$membership) == 102,
  
  sum(matching$pairs$design == "A") == 31,
  sum(matching$pairs$design == "B") == 20,
  
  nrow(burden$comparisons) == 14
)

# ------------------------------------------------------------
# 3. Colours and publication theme
# ------------------------------------------------------------

COL_DISC <- "#D7191C"
COL_OTHER <- "#9EADB7"
COL_DARK <- "#405762"
COL_GREY <- "#B8BEC4"
COL_TEXT <- "#263238"

design_levels <- c(
  "Unmatched",
  "Design A",
  "Design B"
)

design_colours <- c(
  "Unmatched" = COL_GREY,
  "Design A" = COL_DISC,
  "Design B" = COL_DARK
)

theme_paper <- theme_classic(
  base_size = 10,
  base_family = "sans"
) +
  theme(
    text = element_text(
      colour = COL_TEXT
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 10.5,
      margin = margin(b = 5)
    ),
    
    plot.subtitle = element_text(
      size = 8,
      colour = "grey40",
      margin = margin(b = 8)
    ),
    
    axis.title = element_text(size = 9),
    
    axis.text = element_text(
      size = 9,
      colour = COL_TEXT
    ),
    
    axis.line = element_line(
      linewidth = 0.4
    ),
    
    axis.ticks = element_line(
      linewidth = 0.4
    ),
    
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey75",
      linewidth = 0.4
    ),
    
    strip.text = element_text(
      size = 9,
      face = "bold"
    ),
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 8
    ),
    
    plot.tag = element_text(
      size = 16,
      face = "bold"
    ),
    
    plot.margin = margin(
      10, 12, 10, 12
    )
  )

# ------------------------------------------------------------
# 4. PANEL A
# LOEUF distributions before and after matching
# ------------------------------------------------------------

panel_a_data <- bind_rows(
  
  d %>%
    transmute(
      gene,
      group = as.character(group),
      loeuf,
      design = "Unmatched"
    ),
  
  matching$membership %>%
    left_join(
      d %>%
        select(gene, loeuf),
      by = "gene"
    ) %>%
    transmute(
      gene,
      group = as.character(group),
      loeuf,
      design = paste("Design", design)
    )
  
) %>%
  
  mutate(
    design = factor(
      design,
      levels = design_levels
    ),
    
    group = factor(
      group,
      levels = c(
        "Background",
        "Discordant"
      )
    )
  )

stopifnot(
  nrow(panel_a_data) == 462,
  all(is.finite(panel_a_data$loeuf)),
  !anyNA(panel_a_data$group),
  !anyNA(panel_a_data$design)
)

p_a <- ggplot(
  panel_a_data,
  aes(
    x = group,
    y = loeuf,
    colour = group,
    fill = group
  )
) +
  
  geom_point(
    position = position_jitter(
      width = 0.14,
      height = 0,
      seed = 42
    ),
    size = 1.15,
    alpha = 0.30
  ) +
  
  geom_boxplot(
    width = 0.40,
    alpha = 0.30,
    outlier.shape = NA,
    linewidth = 0.65
  ) +
  
  facet_wrap(
    ~ design,
    nrow = 1,
    
    labeller = as_labeller(
      c(
        "Unmatched" =
          "Unmatched\n32 vs 328",
        
        "Design A" =
          "Design A\n31 pairs",
        
        "Design B" =
          "Design B\n20 pairs"
      )
    )
  ) +
  
  scale_colour_manual(
    values = c(
      "Background" = COL_DARK,
      "Discordant" = COL_DISC
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Background" = COL_OTHER,
      "Discordant" = COL_DISC
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "Background" = "BG",
      "Discordant" = "DG"
    )
  ) +
  
  labs(
    title = "Representative-transcript LOEUF",
    subtitle = "Before and after matching",
    x = NULL,
    y = "LOEUF"
  ) +
  
  theme_paper +
  
  theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 5. PANEL B
# Absolute matching distances
#
# Multiply by 1000 for a readable axis.
# No values are excluded.
# ------------------------------------------------------------

panel_b_data <- matching$pairs %>%
  mutate(
    design = factor(
      paste("Design", design),
      levels = c(
        "Design A",
        "Design B"
      )
    ),
    
    loeuf_distance_scaled =
      abs_loeuf_difference * 1000
  )

stopifnot(
  all(
    panel_b_data$abs_loeuf_difference <=
      0.005 + 1e-10
  )
)

p_b <- ggplot(
  panel_b_data,
  aes(
    x = design,
    y = loeuf_distance_scaled,
    colour = design,
    fill = design
  )
) +
  
  geom_hline(
    yintercept = 5,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_point(
    position = position_jitter(
      width = 0.16,
      height = 0,
      seed = 42
    ),
    size = 1.9,
    alpha = 0.55
  ) +
  
  geom_boxplot(
    width = 0.20,
    fill = "white",
    outlier.shape = NA,
    linewidth = 0.65
  ) +
  
  scale_colour_manual(
    values = design_colours
  ) +
  
  scale_fill_manual(
    values = design_colours
  ) +
  
  scale_y_continuous(
    breaks = 0:5,
    expand = expansion(
      mult = c(0.06, 0.10)
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "Design A" = "LOEUF\n(n = 31)",
      "Design B" = "LOEUF + CDS\n(n = 20)"
    )
  ) +
  
  labs(
    title = "Pairwise matching distances",
    subtitle = "Dashed line: LOEUF caliper",
    x = NULL,
    y = expression(
      "Absolute LOEUF difference (" *
        10^{-3} * ")"
    )
  ) +
  
  theme_paper +
  
  theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 6. PANEL C
# Covariate balance (Love plot)
#
# Display original primary population
# and both matched populations.
#
# Fixed original pooled SD denominator.
# ------------------------------------------------------------

covariate_labels <- c(
  "loeuf" = "LOEUF",
  "log_cds" = "Log CDS length",
  "log_syn" = "Log synonymous count",
  "ci_width" = "CI width",
  "log_n_tx" = "Log transcript count"
)

panel_c_data <- matching$balance %>%
  filter(
    stage %in% c(
      "Unmatched primary population",
      "After matching"
    )
  ) %>%
  
  mutate(
    design = if_else(
      design == "Unmatched",
      "Unmatched",
      paste("Design", design)
    ),
    
    design = factor(
      design,
      levels = design_levels
    ),
    
    covariate_label = factor(
      unname(
        covariate_labels[covariate]
      ),
      
      levels = rev(
        unname(covariate_labels)
      )
    )
  )

stopifnot(
  nrow(panel_c_data) == 15,
  !anyNA(panel_c_data$covariate_label),
  all(is.finite(panel_c_data$absolute_SMD))
)

p_c <- ggplot(
  panel_c_data,
  
  aes(
    x = absolute_SMD,
    y = covariate_label,
    colour = design,
    shape = design
  )
) +
  
  geom_vline(
    xintercept = 0.1,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_point(
    size = 2.8,
    
    position = position_dodge(
      width = 0.50
    )
  ) +
  
  scale_colour_manual(
    values = design_colours
  ) +
  
  scale_shape_manual(
    values = c(
      "Unmatched" = 15,
      "Design A" = 16,
      "Design B" = 17
    )
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 1.6, 0.4)
  ) +
  
  expand_limits(x = 0) +
  
  labs(
    title = "Covariate balance",
    subtitle = "Common pre-matching SD denominator",
    x = "Absolute standardised mean difference",
    y = NULL
  ) +
  
  theme_paper +
  
  theme(
    legend.position = "bottom"
  ) +
  
  guides(
    colour = guide_legend(nrow = 1),
    shape = guide_legend(nrow = 1)
  )

# ------------------------------------------------------------
# 7. PANEL D
# Individual paired pLoF-excess score differences
# ------------------------------------------------------------

panel_d_data <- burden$paired_data %>%
  filter(
    metric == "plof_excess_score"
  ) %>%
  
  mutate(
    design = factor(
      paste("Design", design),
      
      levels = c(
        "Design A",
        "Design B"
      )
    )
  )

panel_d_stats <- burden$comparisons %>%
  filter(
    metric == "plof_excess_score"
  )

stopifnot(
  nrow(panel_d_data) == 51,
  
  sum(
    panel_d_data$design == "Design A"
  ) == 31,
  
  sum(
    panel_d_data$design == "Design B"
  ) == 20,
  
  all(
    is.finite(
      panel_d_data$paired_difference
    )
  ),
  
  nrow(panel_d_stats) == 2
)

p_a_value <- panel_d_stats %>%
  filter(design == "A") %>%
  pull(p_signed_rank)

p_b_value <- panel_d_stats %>%
  filter(design == "B") %>%
  pull(p_signed_rank)

label_a <- paste0(
  "LOEUF (31 pairs)\nP = ",
  formatC(
    p_a_value,
    digits = 3,
    format = "f"
  )
)

label_b <- paste0(
  "LOEUF + CDS (20 pairs)\nP = ",
  formatC(
    p_b_value,
    digits = 3,
    format = "f"
  )
)

p_d <- ggplot(
  panel_d_data,
  
  aes(
    x = design,
    y = paired_difference,
    colour = design,
    fill = design
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_point(
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 42
    ),
    size = 1.9,
    alpha = 0.65
  ) +
  
  geom_boxplot(
    width = 0.22,
    fill = "white",
    outlier.shape = NA,
    linewidth = 0.65
  ) +
  
  scale_colour_manual(
    values = design_colours
  ) +
  
  scale_fill_manual(
    values = design_colours
  ) +
  
  scale_x_discrete(
    labels = c(
      "Design A" = label_a,
      "Design B" = label_b
    )
  ) +
  
  labs(
    title = "Matched pLoF-excess scores",
    subtitle = "Nominal paired Wilcoxon P values",
    x = NULL,
    y = "Paired score difference (DG - BG)"
  ) +
  
  theme_paper +
  
  theme(
    legend.position = "none"
  )

# ------------------------------------------------------------
# 8. Assemble figure
#
# Independent row alignment prevents
# compression of unrelated plotting areas.
# ------------------------------------------------------------

row_ab <- wrap_elements(
  full = (
    (p_a + labs(tag = "a")) |
      (p_b + labs(tag = "b"))
  ) +
    plot_layout(
      widths = c(1.3, 1)
    )
)

row_cd <- wrap_elements(
  full = (
    (p_c + labs(tag = "c")) |
      (p_d + labs(tag = "d"))
  ) +
    plot_layout(
      widths = c(1.3, 1)
    )
)

figure_s3 <- (
  row_ab /
    row_cd
) +
  
  plot_layout(
    heights = c(1, 1.05)
  )

# ------------------------------------------------------------
# 9. Export individual panels
#
# Standard PDF device, not Cairo.
# ------------------------------------------------------------

panels <- list(
  Figure_S03a_loeuf_distributions = p_a,
  Figure_S03b_matching_distances = p_b,
  Figure_S03c_covariate_balance = p_c,
  Figure_S03d_matched_excess_scores = p_d
)

panel_widths <- c(7, 5.5, 7, 5.5)

for (i in seq_along(panels)) {
  
  nm <- names(panels)[i]
  
  ggsave(
    filename = file.path(
      FIG_DIR,
      paste0(nm, ".pdf")
    ),
    
    plot = panels[[i]],
    device = grDevices::pdf,
    
    width = panel_widths[i],
    height = 5,
    units = "in",
    bg = "white"
  )
}

# ------------------------------------------------------------
# 10. Export complete figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S03_loeuf_matched.pdf"
  ),
  
  plot = figure_s3,
  device = grDevices::pdf,
  
  width = 13,
  height = 11,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S03_loeuf_matched.png"
  ),
  
  plot = figure_s3,
  
  width = 13,
  height = 11,
  units = "in",
  
  dpi = 600,
  bg = "white"
)

# ------------------------------------------------------------
# 11. Export source data
# ------------------------------------------------------------

write_csv(
  panel_a_data,
  file.path(
    DATA_DIR,
    "Figure_S03a_data.csv"
  )
)

write_csv(
  panel_b_data,
  file.path(
    DATA_DIR,
    "Figure_S03b_data.csv"
  )
)

write_csv(
  panel_c_data,
  file.path(
    DATA_DIR,
    "Figure_S03c_data.csv"
  )
)

write_csv(
  panel_d_data,
  file.path(
    DATA_DIR,
    "Figure_S03d_data.csv"
  )
)

write_csv(
  panel_d_stats,
  file.path(
    DATA_DIR,
    "Figure_S03d_statistics.csv"
  )
)

saveRDS(
  list(
    a = p_a,
    b = p_b,
    c = p_c,
    d = p_d
  ),
  
  file.path(
    CACHE_DIR,
    "Figure_S03_panels.rds"
  )
)

# ------------------------------------------------------------
# 12. Final validation
# ------------------------------------------------------------

cat("\nPANEL A: ANALYTICAL POPULATIONS\n")

panel_a_data %>%
  count(design, group) %>%
  print(n = Inf, width = Inf)

cat("\nPANEL B: MATCHING DISTANCES\n")

panel_b_data %>%
  group_by(design) %>%
  summarise(
    n = n(),
    
    median_distance =
      median(abs_loeuf_difference),
    
    max_distance =
      max(abs_loeuf_difference),
    
    n_exact = sum(
      abs_loeuf_difference < 1e-10
    ),
    
    .groups = "drop"
  ) %>%
  print(width = Inf)

cat("\nPANEL C: COVARIATE BALANCE\n")

panel_c_data %>%
  select(
    design,
    covariate,
    SMD,
    absolute_SMD
  ) %>%
  print(n = Inf, width = Inf)

cat("\nPANEL D: PAIRED SCORE DIFFERENCES\n")

panel_d_stats %>%
  select(
    design,
    n_pairs,
    median_paired_difference,
    Q1_paired_difference,
    Q3_paired_difference,
    n_positive,
    n_negative,
    p_signed_rank,
    p_sign_test
  ) %>%
  print(width = Inf)

cat("\nSUPPLEMENTARY FIGURE S3 GENERATED\n")

cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

if (interactive()) {
  print(figure_s3)
}

# END OF SCRIPT
