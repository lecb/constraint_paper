
#!/usr/bin/env Rscript

# ============================================================
# MODULE 03: SUPPLEMENTARY FIGURE S1a
# Robustness to alternative selection thresholds
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
FIG_DIR <- file.path(BASE_DIR, "figures")
DATA_DIR <- file.path(BASE_DIR, "figure_data")

dir.create(
  FIG_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  DATA_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 2. Load validated sensitivity results
# ------------------------------------------------------------

sens <- readRDS(
  file.path(
    CACHE_DIR,
    "threshold_sensitivity_results.rds"
  )
)

stopifnot(
  nrow(sens) == 72,
  sum(sens$status == "ok") == 58,
  sum(sens$status != "ok") == 14
)

# ------------------------------------------------------------
# 3. Prepare plotting data
# ------------------------------------------------------------

plot_data <- sens %>%
  mutate(
    strategy = factor(
      strategy,
      levels = c(
        "Transcript-first",
        "Representative transcript"
      )
    ),
    
    loeuf_label = factor(
      sprintf("LOEUF < %.2f", loeuf_cut),
      levels = sprintf(
        "LOEUF < %.2f",
        c(0.10, 0.15, 0.20, 0.25)
      )
    ),
    
    threshold_label = paste0(
      "CI ",
      format(
        100 * drop_ci_frac,
        trim = TRUE
      ),
      "% | o/e ",
      format(
        100 * top_oe_frac,
        trim = TRUE
      ),
      "%"
    ),
    
    is_primary =
      strategy == "Transcript-first" &
      loeuf_cut == 0.20 &
      drop_ci_frac == 0.25 &
      top_oe_frac == 0.05,
    
    significance = case_when(
      status != "ok" ~ "Not evaluable",
      p_residual < 0.05 ~ "Nominal P < 0.05",
      TRUE ~ "Nominal P >= 0.05"
    ),
    
    highlight = if_else(
      is_primary,
      "Primary regime",
      "Alternative regime"
    )
  )

# Arrange parameter labels in a consistent order.

label_levels <- plot_data %>%
  distinct(
    drop_ci_frac,
    top_oe_frac,
    threshold_label
  ) %>%
  arrange(
    drop_ci_frac,
    top_oe_frac
  ) %>%
  pull(threshold_label)

plot_data <- plot_data %>%
  mutate(
    threshold_label = factor(
      threshold_label,
      levels = rev(label_levels)
    )
  )

valid <- plot_data %>%
  filter(status == "ok")

excluded <- plot_data %>%
  filter(status != "ok")

stopifnot(
  nrow(valid) == 58,
  nrow(excluded) == 14,
  sum(valid$is_primary) == 1,
  all(valid$median_resid_difference > 0)
)

# ------------------------------------------------------------
# 4. Publication theme
# ------------------------------------------------------------

COL_OTHER <- "#9EADB7"
COL_DARK <- "#405762"
COL_DISC <- "#D7191C"
COL_TEXT <- "#263238"

theme_paper <- theme_classic(
  base_size = 11,
  base_family = "sans"
) +
  theme(
    text = element_text(
      colour = COL_TEXT
    ),
    
    axis.text = element_text(
      colour = COL_TEXT,
      size = 9
    ),
    
    axis.title = element_text(
      size = 11
    ),
    
    strip.background = element_rect(
      fill = "#F0F2F4",
      colour = NA
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    
    panel.spacing = grid::unit(
      1.2, "lines"
    ),
    
    legend.position = "bottom",
    
    legend.title = element_blank(),
    
    legend.text = element_text(
      size = 9
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    
    plot.subtitle = element_text(
      size = 10,
      colour = "grey40"
    ),
    
    plot.margin = margin(
      10, 15, 10, 15
    )
  )

# ------------------------------------------------------------
# 5. Plot effect sizes
# ------------------------------------------------------------

# Define mutually exclusive plotting categories

plot_data <- plot_data %>%
  mutate(
    point_type = case_when(
      status != "ok" ~ "Not evaluable",
      is_primary ~ "Primary regime",
      p_residual < 0.05 ~ "Nominal P < 0.05",
      TRUE ~ "Nominal P >= 0.05"
    ),
    
    point_type = factor(
      point_type,
      levels = c(
        "Primary regime",
        "Nominal P < 0.05",
        "Nominal P >= 0.05",
        "Not evaluable"
      )
    )
  )

valid <- plot_data %>%
  filter(status == "ok")

excluded <- plot_data %>%
  filter(status != "ok")

p_s1a <- ggplot(
  plot_data,
  aes(y = threshold_label)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.5
  ) +
  
  geom_point(
    data = valid,
    aes(
      x = median_resid_difference,
      colour = point_type,
      fill = point_type,
      shape = point_type,
      size = point_type
    ),
    stroke = 0.7
  ) +
  
  geom_text(
    data = excluded,
    aes(
      x = 0.40,
      label = "NE"
    ),
    colour = "grey55",
    size = 2.8
  ) +
  
  facet_grid(
    strategy ~ loeuf_label,
    labeller = labeller(
      strategy = c(
        "Transcript-first" =
          "Transcript-first",
        "Representative transcript" =
          "Representative\ntranscript"
      )
    )
  ) +
  
  scale_shape_manual(
    name = NULL,
    values = c(
      "Primary regime" = 21,
      "Nominal P < 0.05" = 21,
      "Nominal P >= 0.05" = 1
    )
  ) +
  
  scale_colour_manual(
    name = NULL,
    values = c(
      "Primary regime" = COL_DISC,
      "Nominal P < 0.05" = COL_DARK,
      "Nominal P >= 0.05" = COL_DARK
    )
  ) +
  
  scale_fill_manual(
    name = NULL,
    values = c(
      "Primary regime" = COL_DISC,
      "Nominal P < 0.05" = COL_OTHER,
      "Nominal P >= 0.05" = "white"
    )
  ) +
  
  scale_size_manual(
    name = NULL,
    values = c(
      "Primary regime" = 3.5,
      "Nominal P < 0.05" = 2.7,
      "Nominal P >= 0.05" = 2.7
    )
  ) +
  
  scale_x_continuous(
    breaks = seq(0, 0.8, 0.2),
    limits = c(-0.035, 0.82),
    labels = function(x) {
      sprintf("%.1f", x)
    }
  ) +
  
  labs(
    title =
      "Robustness to alternative selection thresholds",
    
    subtitle = paste0(
      "58 of 72 parameter combinations evaluable; ",
      "NE = not evaluable"
    ),
    
    x = paste0(
      "Median pLoF residual difference ",
      "(discordant \u2212 background)"
    ),
    
    y = "CI exclusion | Upper o/e fraction"
  ) +
  
  theme_paper +
  
  theme(
    strip.text.y = element_text(
      size = 9,
      face = "bold"
    ),
    
    legend.position = "bottom"
  )

print(p_s1a)

# ------------------------------------------------------------
# 6. Save figure and underlying data
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S01a_threshold_robustness.pdf"
  ),
  plot = p_s1a,
  width = 11,
  height = 7,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_S01a_threshold_robustness.png"
  ),
  plot = p_s1a,
  width = 11,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white"
)

write_csv(
  plot_data,
  file.path(
    DATA_DIR,
    "Figure_S01a_data.csv"
  ),
  na = ""
)

# Save ggplot object for assembly in Module 04.

saveRDS(
  p_s1a,
  file.path(
    CACHE_DIR,
    "Figure_S01a_plot.rds"
  )
)

# ------------------------------------------------------------
# 7. Validation summary
# ------------------------------------------------------------

cat("\nFIGURE S1a VALIDATION\n")

plot_data %>%
  group_by(strategy) %>%
  summarise(
    n_combinations = n(),
    n_evaluable = sum(status == "ok"),
    n_excluded = sum(status != "ok"),
    .groups = "drop"
  ) %>%
  print(width = Inf)

cat("\nPRIMARY PARAMETER COMBINATION\n")

valid %>%
  filter(is_primary) %>%
  select(
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac,
    median_resid_difference,
    p_residual
  ) %>%
  print(width = Inf)

cat("\nFIGURE S1a SUCCESSFULLY GENERATED\n")
cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

# END OF SCRIPT
