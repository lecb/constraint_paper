
#!/usr/bin/env Rscript

# ============================================================
# MODULE 04: FIGURE 3
# Representative-transcript constraint metrics
#
# Manuscript location: Results
#
# Requires:
# 04a_plof_burden_and_mutability.R
#
# Fixed primary analytical population:
# 32 discordant and 328 background genes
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
# 2. Load validated analytical data
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_burden_scores.rds"
  )
)

results <- readRDS(
  file.path(
    CACHE_DIR,
    "04_burden_analysis_results.rds"
  )
)

comparisons <- results$group_comparisons

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  sum(d$is_discordant) == 32,
  sum(!d$is_discordant) == 328,
  
  all(is.finite(d$loeuf)),
  all(is.finite(d$oe_lof)),
  all(is.finite(d$ci_width)),
  
  all(d$ci_width >= 0),
  
  all(d$loeuf == d$oe_lof_upper),
  
  isTRUE(all.equal(
    d$ci_width,
    d$oe_lof_upper - d$oe_lof_lower
  ))
)

d <- d %>%
  mutate(
    group = factor(
      group,
      levels = c("Background", "Discordant")
    )
  ) %>%
  arrange(is_discordant)

# ------------------------------------------------------------
# 3. Publication theme
# ------------------------------------------------------------

COL_OTHER <- "#9EADB7"
COL_DARK <- "#405762"
COL_DISC <- "#D7191C"
COL_TEXT <- "#263238"

group_colours <- c(
  "Background" = COL_DARK,
  "Discordant" = COL_DISC
)

group_fills <- c(
  "Background" = COL_OTHER,
  "Discordant" = COL_DISC
)

group_labels <- c(
  "Background" = "Background\n(n = 328)",
  "Discordant" = "Discordant\n(n = 32)"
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
    
    axis.title = element_text(
      size = 9
    ),
    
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
    
    legend.position = "none",
    
    plot.tag = element_text(
      face = "bold",
      size = 16
    ),
    
    plot.margin = margin(
      10, 12, 10, 12
    )
  )

# ------------------------------------------------------------
# 4. Retrieve validated P values
# ------------------------------------------------------------

get_p <- function(metric_name) {
  
  value <- comparisons %>%
    filter(metric == metric_name) %>%
    pull(p_value)
  
  stopifnot(
    length(value) == 1,
    is.finite(value)
  )
  
  value
}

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
# 5. Shared distribution plotting function
# ------------------------------------------------------------

constraint_plot <- function(
    variable,
    title,
    y_label,
    reference_line = NULL
) {
  
  p <- ggplot(
    d,
    aes(
      x = group,
      y = .data[[variable]],
      colour = group,
      fill = group
    )
  )
  
  if (!is.null(reference_line)) {
    
    p <- p +
      geom_hline(
        yintercept = reference_line,
        linetype = "dashed",
        colour = "grey55",
        linewidth = 0.5
      )
  }
  
  p +
    geom_violin(
      trim = TRUE,
      scale = "width",
      alpha = 0.22,
      linewidth = 0.5,
      width = 0.85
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
      linewidth = 0.65,
      outlier.shape = NA
    ) +
    
    scale_colour_manual(
      values = group_colours
    ) +
    
    scale_fill_manual(
      values = group_fills
    ) +
    
    scale_x_discrete(
      labels = group_labels
    ) +
    
    labs(
      title = title,
      
      subtitle = format_p(
        get_p(variable)
      ),
      
      x = NULL,
      y = y_label
    ) +
    
    theme_paper
}

# ------------------------------------------------------------
# 6. PANEL A: LoF observed/expected ratio
# ------------------------------------------------------------

p3a <- constraint_plot(
  variable = "oe_lof",
  title = "LoF observed/expected",
  y_label = "LoF o/e ratio"
)

# ------------------------------------------------------------
# 7. PANEL B: LOEUF
# ------------------------------------------------------------

p3b <- constraint_plot(
  variable = "loeuf",
  title = "Constraint upper bound",
  y_label = "LOEUF",
  reference_line = 0.2
)

# ------------------------------------------------------------
# 8. PANEL C: Confidence interval width
# ------------------------------------------------------------

p3c <- constraint_plot(
  variable = "ci_width",
  title = "Estimation precision",
  y_label = "Width of 90% confidence interval"
)

# ------------------------------------------------------------
# 9. Assemble Figure 3
# ------------------------------------------------------------

figure3 <- (
  p3a | p3b | p3c
) +
  plot_annotation(
    tag_levels = "a"
  )

figure3 <- figure3 &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

print(figure3)

# ------------------------------------------------------------
# 10. Save complete figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_03_constraint_metrics.pdf"
  ),
  plot = figure3,
  width = 11,
  height = 4.5,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_03_constraint_metrics.pdf"
  ),
  plot = figure3,
  device = grDevices::pdf,
  width = 11,
  height = 4.5,
  units = "in",
  bg = "white"
)

# ------------------------------------------------------------
# 11. Save individual panels
# ------------------------------------------------------------

panels <- list(
  Figure_03a_lof_oe = p3a,
  Figure_03b_loeuf = p3b,
  Figure_03c_ci_width = p3c
)

for (nm in names(panels)) {
  
  ggsave(
    filename = file.path(
      FIG_DIR,
      paste0(nm, ".pdf")
    ),
    plot = panels[[nm]],
    device = grDevices::pdf,
    width = 4,
    height = 4.5,
    units = "in",
    bg = "white"
  )
}

# ------------------------------------------------------------
# 12. Export panel-specific source data
# ------------------------------------------------------------

panel_data <- list(
  
  Figure_03a_data = d %>%
    select(
      gene,
      transcript,
      group,
      is_discordant,
      oe_lof
    ),
  
  Figure_03b_data = d %>%
    select(
      gene,
      transcript,
      group,
      is_discordant,
      loeuf
    ),
  
  Figure_03c_data = d %>%
    select(
      gene,
      transcript,
      group,
      is_discordant,
      oe_lof_lower,
      oe_lof_upper,
      ci_width
    )
)

for (nm in names(panel_data)) {
  
  stopifnot(
    nrow(panel_data[[nm]]) == 360,
    
    !anyDuplicated(
      panel_data[[nm]]$gene
    ),
    
    sum(
      panel_data[[nm]]$is_discordant
    ) == 32
  )
  
  write_csv(
    panel_data[[nm]],
    file.path(
      DATA_DIR,
      paste0(nm, ".csv")
    )
  )
}

# ------------------------------------------------------------
# 13. Export associated statistics
# ------------------------------------------------------------

figure3_statistics <- comparisons %>%
  filter(
    metric %in% c(
      "oe_lof",
      "loeuf",
      "ci_width"
    )
  )

stopifnot(
  nrow(figure3_statistics) == 3,
  all(figure3_statistics$n_discordant == 32),
  all(figure3_statistics$n_background == 328)
)

write_csv(
  figure3_statistics,
  file.path(
    DATA_DIR,
    "Figure_03_statistics.csv"
  )
)

saveRDS(
  panels,
  file.path(
    CACHE_DIR,
    "Figure_03_panels.rds"
  )
)

# ------------------------------------------------------------
# 14. Final validation
# ------------------------------------------------------------

cat("\nFIGURE 3: ANALYTICAL POPULATION\n")

print(d %>% count(group))

cat("\nREPRESENTATIVE CONSTRAINT COMPARISONS\n")

print(
  figure3_statistics %>%
    select(
      metric,
      n_discordant,
      n_background,
      median_discordant,
      median_background,
      Q1_discordant,
      Q3_discordant,
      Q1_background,
      Q3_background,
      p_value
    ),
  n = Inf,
  width = Inf
)

cat("\nREPRESENTATIVE TRANSCRIPT LOEUF RANGE\n")

d %>%
  group_by(group) %>%
  summarise(
    min_loeuf = min(loeuf),
    max_loeuf = max(loeuf),
    n_loeuf_ge_02 = sum(loeuf >= 0.2),
    .groups = "drop"
  ) %>%
  print(width = Inf)

cat("\nFIGURE 3 SUCCESSFULLY GENERATED\n")

cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

# Display the completed figure in RStudio
if (interactive()) {
  print(figure3)
}

# END OF SCRIPT
