
#!/usr/bin/env Rscript

# ============================================================
# MODULE 04: FIGURE 2
# Observed and adjusted pLoF burden
#
# Manuscript location: Results
#
# Requires:
# 04a_plof_burden_and_mutability.R
#
# All panels use the fixed primary population.
# No gene reclassification or additional filtering.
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
# 2. Load authoritative analysis outputs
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
  
  all(is.finite(d$plof_obs)),
  all(is.finite(d$plof_residual)),
  all(is.finite(d$plof_per_kb)),
  all(is.finite(d$loeuf)),
  all(is.finite(d$cds_length)),
  
  all(d$plof_obs >= 0),
  all(d$cds_length > 0),
  
  sum(d$plof_obs == 0) == 19
)

d <- d %>%
  mutate(
    group = factor(
      group,
      levels = c("Background", "Discordant")
    )
  ) %>%
  arrange(is_discordant)

bg <- d %>% filter(!is_discordant)
disc <- d %>% filter(is_discordant)

# ------------------------------------------------------------
# 3. Colour palette and publication theme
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
    
    legend.title = element_blank(),
    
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
# 4. Helper functions
# ------------------------------------------------------------

# Extract P values from the validated analysis.
# No statistical tests are repeated in this script.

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

group_labels <- c(
  "Background" = "Background\n(n = 328)",
  "Discordant" = "Discordant\n(n = 32)"
)

# Shared violin, boxplot and point design.

distribution_plot <- function(
    data,
    variable,
    title,
    y_label,
    subtitle,
    zero_reference = FALSE
) {
  
  p <- ggplot(
    data,
    aes(
      x = group,
      y = .data[[variable]],
      fill = group,
      colour = group
    )
  )
  
  if (zero_reference) {
    
    p <- p +
      geom_hline(
        yintercept = 0,
        colour = "grey55",
        linetype = "dashed",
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
      subtitle = subtitle,
      x = NULL,
      y = y_label
    ) +
    
    theme_paper
}

# ------------------------------------------------------------
# 5. PANEL A
# Representative-transcript LOEUF versus pLoF burden
# ------------------------------------------------------------

p2a <- ggplot(
  d,
  aes(
    x = loeuf,
    y = log1p(plof_obs)
  )
) +
  
  geom_vline(
    xintercept = 0.2,
    colour = "grey55",
    linetype = "dashed",
    linewidth = 0.5
  ) +
  
  geom_point(
    data = bg,
    colour = COL_OTHER,
    size = 1.6,
    alpha = 0.55
  ) +
  
  geom_point(
    data = disc,
    colour = COL_DISC,
    size = 2.2,
    alpha = 0.90
  ) +
  
  labs(
    title = "Constraint and burden",
    subtitle = "Representative transcripts",
    x = "Representative LOEUF",
    y = "log(1 + pLoF count)"
  ) +
  
  theme_paper

# ------------------------------------------------------------
# 6. PANEL B
# Observed pLoF variant counts
# ------------------------------------------------------------

p2b <- distribution_plot(
  data = d,
  
  variable = "plof_obs",
  
  title = "Observed pLoF burden",
  
  y_label = "Observed pLoF variants",
  
  subtitle = format_p(
    get_p("plof_obs")
  )
) +
  coord_transform(
    y = scales::log1p_trans()
  ) +
  scale_y_continuous(
    breaks = c(0, 1, 5, 10, 20, 50, 100, 200)
  )

# ------------------------------------------------------------
# 7. PANEL C
# Synonymous-adjusted raw residuals
# ------------------------------------------------------------

p2c <- distribution_plot(
  data = d,
  
  variable = "plof_residual",
  
  title = "Adjusted pLoF burden",
  
  y_label = "pLoF regression residual",
  
  subtitle = format_p(
    get_p("plof_residual")
  ),
  
  zero_reference = TRUE
)

# ------------------------------------------------------------
# 8. PANEL D
# Coding sequence length versus observed pLoF counts
# ------------------------------------------------------------

p2d <- ggplot(
  d,
  aes(
    x = log(cds_length / 1000),
    y = log1p(plof_obs)
  )
) +
  
  geom_point(
    data = bg,
    colour = COL_OTHER,
    size = 1.6,
    alpha = 0.55
  ) +
  
  geom_point(
    data = disc,
    colour = COL_DISC,
    size = 2.2,
    alpha = 0.90
  ) +
  
  labs(
    title = "Coding length and pLoF burden",
    subtitle = "All 360 genes; zero variant counts retained",
    x = "log(CDS length in kb)",
    y = "log(1 + observed pLoF count)"
  ) +
  
  theme_paper

# ------------------------------------------------------------
# 9. PANEL E
# Coding-length-normalised burden
# ------------------------------------------------------------

p2e <- distribution_plot(
  data = d,
  
  variable = "plof_per_kb",
  
  title = "Length-normalised pLoF",
  
  y_label = "Observed pLoF variants per kb",
  
  subtitle = format_p(
    get_p("plof_per_kb")
  )
)

# ------------------------------------------------------------
# 10. Assemble complete Figure 2
# ------------------------------------------------------------

layout <- "
ABC
DDE
"

figure2 <- (
  p2a + p2b + p2c + p2d + p2e
) +
  
  plot_layout(
    design = layout,
    heights = c(1, 1)
  ) +
  
  plot_annotation(
    tag_levels = "a"
  )

figure2 <- figure2 &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

print(figure2)

# ------------------------------------------------------------
# 11. Save complete figure
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_02_plof_burden.pdf"
  ),
  plot = figure2,
  width = 12,
  height = 8,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_02_plof_burden.png"
  ),
  plot = figure2,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ------------------------------------------------------------
# 12. Save individual panels
# ------------------------------------------------------------

panels <- list(
  Figure_02a_constraint_burden = p2a,
  Figure_02b_observed_plof = p2b,
  Figure_02c_adjusted_burden = p2c,
  Figure_02d_cds_burden = p2d,
  Figure_02e_length_normalised = p2e
)

for (nm in names(panels)) {
  
  ggsave(
    filename = file.path(
      FIG_DIR,
      paste0(nm, ".pdf")
    ),
    plot = panels[[nm]],
    width = 5,
    height = 4,
    units = "in",
    bg = "white"
  )
}

# ------------------------------------------------------------
# 13. Export panel-specific source data
# ------------------------------------------------------------

panel_a_data <- d %>%
  select(
    gene,
    transcript,
    group,
    is_discordant,
    loeuf,
    plof_obs,
    log_plof
  )

panel_b_data <- d %>%
  select(
    gene,
    transcript,
    group,
    is_discordant,
    plof_obs
  )

panel_c_data <- d %>%
  select(
    gene,
    transcript,
    group,
    is_discordant,
    syn_obs,
    plof_obs,
    fitted_log_plof,
    plof_residual
  )

panel_d_data <- d %>%
  select(
    gene,
    transcript,
    group,
    is_discordant,
    cds_length,
    cds_kb,
    log_cds,
    plof_obs,
    log_plof
  ) %>%
  mutate(
    log_cds_kb = log(cds_kb)
  )

panel_e_data <- d %>%
  select(
    gene,
    transcript,
    group,
    is_discordant,
    cds_length,
    cds_kb,
    plof_obs,
    plof_per_kb
  )

panel_data <- list(
  Figure_02a_data = panel_a_data,
  Figure_02b_data = panel_b_data,
  Figure_02c_data = panel_c_data,
  Figure_02d_data = panel_d_data,
  Figure_02e_data = panel_e_data
)

for (nm in names(panel_data)) {
  
  stopifnot(
    nrow(panel_data[[nm]]) == 360,
    !anyDuplicated(panel_data[[nm]]$gene),
    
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
# 14. Export statistics associated with Figure 2
# ------------------------------------------------------------

figure2_statistics <- comparisons %>%
  filter(
    metric %in% c(
      "plof_obs",
      "plof_residual",
      "plof_per_kb",
      "cds_length",
      "syn_obs"
    )
  )

write_csv(
  figure2_statistics,
  file.path(
    DATA_DIR,
    "Figure_02_statistics.csv"
  )
)

# Save plotting objects for reproducibility.

saveRDS(
  panels,
  file.path(
    CACHE_DIR,
    "Figure_02_panels.rds"
  )
)

# ------------------------------------------------------------
# 15. Final validation
# ------------------------------------------------------------

cat("\nFIGURE 2: ANALYTICAL POPULATION\n")

print(
  d %>% count(group)
)

cat("\nZERO pLoF COUNTS RETAINED\n")

print(
  d %>%
    group_by(group) %>%
    summarise(
      zero_plof = sum(plof_obs == 0),
      .groups = "drop"
    )
)

cat("\nFIGURE 2: STATISTICAL COMPARISONS\n")

print(
  figure2_statistics %>%
    select(
      metric,
      n_discordant,
      n_background,
      median_discordant,
      median_background,
      median_difference,
      p_value
    ),
  n = Inf,
  width = Inf
)

cat("\nREPRESENTATIVE LOEUF RANGE\n")

print(
  d %>%
    group_by(group) %>%
    summarise(
      min_loeuf = min(loeuf),
      max_loeuf = max(loeuf),
      
      n_loeuf_ge_02 =
        sum(loeuf >= 0.2),
      
      .groups = "drop"
    )
)

cat("\nFIGURE 2 SUCCESSFULLY GENERATED\n")

cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

# END OF SCRIPT
