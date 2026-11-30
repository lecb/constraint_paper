
#!/usr/bin/env Rscript

# ============================================================
# MODULE 04: SUPPLEMENTARY FIGURE S1
#
# a: Threshold sensitivity
# b: Primary studentised pLoF-excess scores
# c: Regression models with HC3 confidence intervals
# d: Genome-wide context
#
# Requires completed Modules 03 and 04a.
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
# 2. Load authoritative analytical outputs
# ------------------------------------------------------------

d <- readRDS(
  file.path(CACHE_DIR, "primary_burden_scores.rds")
)

gw <- readRDS(
  file.path(CACHE_DIR, "genomewide_burden_scores.rds")
)

results <- readRDS(
  file.path(CACHE_DIR, "04_burden_analysis_results.rds")
)

p_s1a <- readRDS(
  file.path(CACHE_DIR, "Figure_S01a_plot.rds")
)

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  sum(d$is_discordant) == 32,
  sum(!d$is_discordant) == 328,
  
  nrow(gw) == 17874,
  !anyDuplicated(gw$gene),
  
  all(is.finite(d$plof_excess_score)),
  all(is.finite(gw$genomewide_excess_score)),
  
  sum(gw$primary_group == "Discordant") == 32,
  sum(gw$primary_group == "Background") == 328,
  
  nrow(results$regression_results) == 7
)

# ------------------------------------------------------------
# 3. Publication theme
# ------------------------------------------------------------

COL_OTHER <- "#9EADB7"
COL_DARK <- "#405762"
COL_DISC <- "#D7191C"
COL_GW <- "#B8BEC4"
COL_TEXT <- "#263238"

theme_paper <- theme_classic(
  base_size = 10,
  base_family = "sans"
) +
  theme(
    text = element_text(colour = COL_TEXT),
    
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
    
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4),
    
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    
    legend.position = "none",
    
    plot.tag = element_text(
      face = "bold",
      size = 16
    ),
    
    plot.margin = margin(10, 12, 10, 12)
  )

# ------------------------------------------------------------
# 4. Format statistical annotations
# ------------------------------------------------------------

format_p <- function(p) {
  
  parts <- strsplit(
    sprintf("%.2e", p),
    "e"
  )[[1]]
  
  mantissa <- as.numeric(parts[1])
  exponent <- as.integer(parts[2])
  
  bquote(
    "Nominal " * italic(P) ==
      .(mantissa) %*% 10^.(exponent)
  )
}

# ------------------------------------------------------------
# 5. PANEL B
# Primary-population pLoF-excess scores
# ------------------------------------------------------------

panel_b_data <- d %>%
  transmute(
    gene,
    transcript,
    is_discordant,
    
    group = factor(
      group,
      levels = c("Background", "Discordant")
    ),
    
    plof_obs,
    syn_obs,
    fitted_log_plof,
    plof_residual,
    plof_excess_score
  )

p_score <- results$group_comparisons %>%
  filter(metric == "plof_excess_score") %>%
  pull(p_value)

stopifnot(
  length(p_score) == 1,
  is.finite(p_score)
)

p_s1b <- ggplot(
  panel_b_data,
  aes(
    x = group,
    y = plof_excess_score,
    colour = group,
    fill = group
  )
) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_violin(
    trim = TRUE,
    scale = "width",
    width = 0.85,
    alpha = 0.22,
    linewidth = 0.5
  ) +
  
  geom_point(
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 42
    ),
    size = 1.2,
    alpha = 0.35
  ) +
  
  geom_boxplot(
    width = 0.20,
    fill = "white",
    outlier.shape = NA,
    linewidth = 0.65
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
      "Background" = "Background\n(n = 328)",
      "Discordant" = "Discordant\n(n = 32)"
    )
  ) +
  
  labs(
    title = "Primary pLoF-excess scores",
    subtitle = format_p(p_score),
    x = NULL,
    y = "Externally studentised residual"
  ) +
  
  theme_paper

# ------------------------------------------------------------
# 6. PANEL C
# Multivariable regression coefficients
# ------------------------------------------------------------

model_labels <- c(
  "B_CDS" = "CDS length",
  "C1_Syn" = "Synonymous",
  "C2_Syn_LOEUF" = "Syn + LOEUF",
  "C3_Syn_Transcript" = "Syn + nTx",
  "C4_Syn_LOEUF_Transcript" = "Syn + LOEUF + nTx",
  "C5_Syn_CDS" = "Syn + CDS",
  "C6_Full" = "Fully adjusted"
)

panel_c_data <- results$regression_results %>%
  mutate(
    model_label = factor(
      unname(model_labels[model]),
      levels = rev(unname(model_labels))
    ),
    
    highlight = if_else(
      model == "C1_Syn",
      "Primary",
      "Sensitivity"
    )
  )

stopifnot(
  nrow(panel_c_data) == 7,
  !anyNA(panel_c_data$model_label),
  all(panel_c_data$n == 360),
  all(is.finite(panel_c_data$beta)),
  all(is.finite(panel_c_data$CI_lower_HC3)),
  all(is.finite(panel_c_data$CI_upper_HC3)),
  sum(panel_c_data$highlight == "Primary") == 1
)

p_s1c <- ggplot(
  panel_c_data,
  aes(
    x = beta,
    y = model_label,
    colour = highlight
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  geom_errorbar(
    aes(
      xmin = CI_lower_HC3,
      xmax = CI_upper_HC3
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.75
  ) +
  
  geom_point(
    size = 2.8
  ) +
  
  scale_colour_manual(
    values = c(
      "Primary" = COL_DISC,
      "Sensitivity" = COL_DARK
    )
  ) +
  
  expand_limits(x = 0) +
  
  scale_x_continuous(
    breaks = seq(0, 0.8, 0.2)
  ) +
  
  labs(
    title = "Adjusted pLoF burden",
    subtitle = "HC3 robust 95% confidence intervals",
    x = "Discordant-status coefficient",
    y = NULL
  ) +
  
  theme_paper +
  
  theme(
    axis.text.y = element_text(size = 8)
  )

# ------------------------------------------------------------
# 7. PANEL D
# Genome-wide reference distributions
#
# All scores are derived from the SAME genome-wide
# regression. The genome-wide distribution includes
# both primary analytical groups.
# ------------------------------------------------------------

panel_d_data <- bind_rows(
  
  gw %>%
    transmute(
      gene,
      transcript,
      genomewide_excess_score,
      group = "Genome-wide"
    ),
  
  gw %>%
    filter(primary_group == "Background") %>%
    transmute(
      gene,
      transcript,
      genomewide_excess_score,
      group = "Background"
    ),
  
  gw %>%
    filter(primary_group == "Discordant") %>%
    transmute(
      gene,
      transcript,
      genomewide_excess_score,
      group = "Discordant"
    )
  
) %>%
  
  mutate(
    group = factor(
      group,
      levels = c(
        "Genome-wide",
        "Background",
        "Discordant"
      )
    )
  )

stopifnot(
  sum(panel_d_data$group == "Genome-wide") == 17874,
  sum(panel_d_data$group == "Background") == 328,
  sum(panel_d_data$group == "Discordant") == 32
)

p_s1d <- ggplot(
  panel_d_data,
  aes(
    x = genomewide_excess_score,
    colour = group
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.5
  ) +
  
  stat_ecdf(
    geom = "step",
    linewidth = 0.85,
    pad = FALSE
  ) +
  
  scale_colour_manual(
    values = c(
      "Genome-wide" = COL_GW,
      "Background" = COL_DARK,
      "Discordant" = COL_DISC
    ),
    
    labels = c(
      "Genome-wide" = "Genome-wide (17,874)",
      "Background" = "Background (328)",
      "Discordant" = "Discordant (32)"
    )
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent()
  ) +
  
  labs(
    title = "Genome-wide context",
    subtitle = "Common genome-wide reference model",
    x = "Genome-wide pLoF-excess score",
    y = "Cumulative proportion"
  ) +
  
  theme_paper +
  
  theme(
    legend.position = "bottom"
  ) +
  
  guides(
    colour = guide_legend(ncol = 1)
  )

# ------------------------------------------------------------
# 8. Save individual supplementary panels
# ------------------------------------------------------------

panels <- list(
  Figure_S01b_plof_excess = p_s1b,
  Figure_S01c_regression_models = p_s1c,
  Figure_S01d_genomewide_context = p_s1d
)

panel_widths <- c(4.5, 6, 5)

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
    height = 4.5,
    units = "in",
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      FIG_DIR,
      paste0(nm, ".png")
    ),
    plot = panels[[i]],
    width = panel_widths[i],
    height = 4.5,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}


# ------------------------------------------------------------
# 9. Assemble complete Supplementary Figure S1
# ------------------------------------------------------------

# Shorten labels for the combined figure

p_s1b <- p_s1b +
  labs(
    title = "Primary pLoF-excess scores",
    y = "Studentised residual"
  )

p_s1c <- p_s1c +
  labs(
    x = "Discordant-status coefficient"
  )

p_s1d <- p_s1d +
  labs(
    subtitle = "Common genome-wide reference",
    x = "Genome-wide pLoF-excess score"
  ) +
  guides(
    colour = guide_legend(nrow = 1)
  )

# Assemble each row independently.
# wrap_elements prevents alignment across
# unrelated plotting areas.

row_a <- wrap_elements(
  full = p_s1a + labs(tag = "a")
)

row_bc <- wrap_elements(
  full = (
    (p_s1b + labs(tag = "b")) |
      (p_s1c + labs(tag = "c"))
  ) +
    plot_layout(widths = c(1, 1.4))
)

row_d <- wrap_elements(
  full = p_s1d + labs(tag = "d")
)

figure_s1 <- (
  row_a /
    row_bc /
    row_d
) +
  plot_layout(
    heights = c(7, 4.5, 4)
  )


# ------------------------------------------------------------
# 10. Save complete supplementary figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S01_robustness.pdf"
  ),
  plot = figure_s1,
  device = grDevices::pdf,
  width = 12,
  height = 16,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S01_robustness.png"
  ),
  plot = figure_s1,
  width = 15,
  height = 12,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ------------------------------------------------------------
# 11. Export panel-specific source data
# ------------------------------------------------------------

write_csv(
  panel_b_data,
  file.path(
    DATA_DIR,
    "Figure_S01b_data.csv"
  )
)

write_csv(
  panel_c_data,
  file.path(
    DATA_DIR,
    "Figure_S01c_data.csv"
  )
)

write_csv(
  panel_d_data,
  file.path(
    DATA_DIR,
    "Figure_S01d_data.csv"
  )
)

write_csv(
  results$genomewide_summary,
  file.path(
    DATA_DIR,
    "Figure_S01d_summary.csv"
  )
)

saveRDS(
  list(
    a = p_s1a,
    b = p_s1b,
    c = p_s1c,
    d = p_s1d
  ),
  file.path(
    CACHE_DIR,
    "Figure_S01_panels.rds"
  )
)

# ------------------------------------------------------------
# 12. Final validation output
# ------------------------------------------------------------

cat("\nFIGURE S1b: PRIMARY SCORE DISTRIBUTIONS\n")

panel_b_data %>%
  group_by(group) %>%
  summarise(
    n = n(),
    median_score = median(plof_excess_score),
    Q1 = quantile(plof_excess_score, 0.25),
    Q3 = quantile(plof_excess_score, 0.75),
    .groups = "drop"
  ) %>%
  print(width = Inf)

cat("\nFIGURE S1c: REGRESSION COEFFICIENTS\n")

panel_c_data %>%
  select(
    model,
    n,
    beta,
    CI_lower_HC3,
    CI_upper_HC3,
    p_HC3
  ) %>%
  print(n = Inf, width = Inf)

cat("\nFIGURE S1d: GENOME-WIDE DISTRIBUTIONS\n")

print(
  results$genomewide_summary,
  width = Inf
)

cat("\nSUPPLEMENTARY FIGURE S1 GENERATED\n")

cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

# Display after all exports have finished.

if (interactive()) {
  print(figure_s1)
}

# END OF SCRIPT
