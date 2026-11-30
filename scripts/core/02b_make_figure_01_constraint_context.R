
#!/usr/bin/env Rscript

# ============================================================
# MODULE 02: FIGURE 1 — CONSTRAINT CONTEXT
#
# Manuscript location: Introduction
#
# A: Identical LOEUF, heterogeneous o/e estimates
# B: Filtering by estimation precision
# C: Selection of discordant transcripts
#
# Requires:
# 01a_prepare_constraint_data.R
# 02a_select_discordant_genes.R
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(patchwork)
  library(ggrepel)
})

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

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

COL_OTHER <- "#9EADB7"
COL_DARK  <- "#405762"
COL_DISC  <- "#D7191C"
COL_LIGHT <- "#E5E7EB"
COL_TEXT  <- "#263238"

# ============================================================
# 2. LOAD AUTHORITATIVE SELECTION DATA
# ============================================================

primary <- readRDS(
  file.path(
    CACHE_DIR,
    "selection_primary_ensembl.rds"
  )
)

constraint_ensembl <- readRDS(
  file.path(
    CACHE_DIR,
    "constraint_transcripts_ensembl.rds"
  )
)

uc <- primary$initial
precision_filtered <- primary$retained
discordant_transcripts <- primary$qualifying
selected <- primary$selected

ci_cut <- primary$ci_cutoff
oe_cut <- primary$oe_cutoff

disc_genes <- selected$gene

# Validate selection denominators

stopifnot(
  nrow(uc) == 2122,
  n_distinct(uc$gene) == 510,
  nrow(precision_filtered) == 1591,
  n_distinct(precision_filtered$gene) == 360,
  nrow(discordant_transcripts) == 80,
  nrow(selected) == 32,
  sum(!primary$membership$is_discordant) == 328,
  !anyDuplicated(selected$gene),
  abs(ci_cut - 0.13775) < 1e-10,
  abs(oe_cut - 0.128965) < 1e-10
)

# ============================================================
# 3. PUBLICATION THEME
# ============================================================

theme_paper <- theme_classic(
  base_size = 11,
  base_family = "sans"
) +
  theme(
    text = element_text(
      colour = COL_TEXT
    ),
    plot.title = element_text(
      face = "bold",
      size = 12,
      margin = margin(b = 5)
    ),
    plot.subtitle = element_text(
      size = 9,
      colour = "grey40",
      margin = margin(b = 10)
    ),
    axis.title = element_text(size = 11),
    axis.text = element_text(
      size = 10,
      colour = COL_TEXT
    ),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.4),
    axis.ticks.length = grid::unit(2, "mm"),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    plot.tag = element_text(
      face = "bold",
      size = 17
    ),
    plot.margin = margin(10, 15, 10, 15),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# ============================================================
# 4. PANEL A
# Identical LOEUF, heterogeneous o/e estimates
# ============================================================

example_ids <- c(
  "ENST00000318066",  # UBE2N
  "ENST00000262291",  # VMP1
  "ENST00000396551",  # TRIM39
  "ENST00000543185",  # HDAC4
  "ENST00000544040"   # CHD4
)

examples <- constraint_ensembl %>%
  filter(transcript %in% example_ids) %>%
  arrange(oe_lof) %>%
  mutate(
    is_discordant_gene = gene %in% disc_genes,
    
    is_qualifying_transcript =
      loeuf < 0.2 &
      ci_width <= ci_cut &
      oe_lof >= oe_cut,
    
    is_driving_transcript =
      transcript %in% selected$transcript,
    
    group = if_else(
      is_discordant_gene,
      "Discordant gene",
      "Other gene"
    ),
    
    gene = factor(
      gene,
      levels = rev(gene)
    ),
    
    oe_label = sprintf("%.3f", oe_lof)
  )

stopifnot(
  nrow(examples) == 5,
  setequal(examples$transcript, example_ids),
  all(examples$loeuf == 0.192),
  sum(examples$is_discordant_gene) == 1,
  sum(examples$is_qualifying_transcript) == 1
)

p1a <- ggplot(
  examples,
  aes(
    x = oe_lof,
    y = gene,
    colour = group
  )
) +
  geom_vline(
    xintercept = 0.192,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.55
  ) +
  geom_errorbar(
    aes(
      xmin = oe_lof_lower,
      xmax = oe_lof_upper
    ),
    orientation = "y",
    width = 0.12,
    linewidth = 0.85
  ) +
  geom_point(size = 3.5) +
  geom_text(
    aes(label = oe_label),
    nudge_y = 0.34,
    size = 3.0,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(
      "Other gene" = COL_DARK,
      "Discordant gene" = COL_DISC
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.20, 0.05),
    limits = c(-0.005, 0.205),
    labels = function(x) sprintf("%.2f", x)
  ) +
  scale_y_discrete(
    expand = expansion(
      add = c(0.45, 0.60)
    )
  ) +
  labs(
    title = "Identical LOEUF, heterogeneous o/e estimates",
    subtitle = paste0(
      "Five illustrative transcripts with reported ",
      "LOEUF = 0.192"
    ),
    x = "LoF observed/expected ratio",
    y = NULL
  ) +
  theme_paper +
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = 11
    ),
    axis.ticks.y = element_blank(),
    legend.position = "none"
  )

# ============================================================
# 5. PANEL B
# Filtering by estimation precision
# ============================================================

plot_b <- uc %>%
  mutate(
    precision_group = if_else(
      transcript %in% precision_filtered$transcript,
      "Retained",
      "Excluded"
    )
  )

n_excluded <- sum(
  plot_b$precision_group == "Excluded"
)

pct_excluded <- 100 * n_excluded / nrow(uc)

stopifnot(
  n_excluded == 531,
  sum(plot_b$precision_group == "Retained") == 1591
)

p1b <- ggplot(
  plot_b,
  aes(x = ci_width)
) +
  geom_histogram(
    data = filter(
      plot_b,
      precision_group == "Retained"
    ),
    binwidth = 0.005,
    boundary = ci_cut,
    closed = "right",
    fill = COL_OTHER,
    colour = "white",
    linewidth = 0.25
  ) +
  geom_histogram(
    data = filter(
      plot_b,
      precision_group == "Excluded"
    ),
    binwidth = 0.005,
    boundary = ci_cut,
    closed = "right",
    fill = COL_LIGHT,
    colour = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    xintercept = ci_cut,
    linetype = "dashed",
    colour = COL_DARK,
    linewidth = 0.65
  ) +
  annotate(
    "text",
    x = ci_cut + 0.004,
    y = Inf,
    label = paste0(
      "Excluded\n",
      "CI width >\n",
      sprintf("%.3f", ci_cut)
    ),
    hjust = 0,
    vjust = 1.4,
    size = 3.2,
    colour = "grey40",
    lineheight = 1.05
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.20, 0.05),
    labels = function(x) sprintf("%.2f", x)
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0, 0.20)
    )
  ) +
  labs(
    title = "Filtering by estimation precision",
    subtitle = paste0(
      format(nrow(uc), big.mark = ","),
      " transcripts; ",
      format(
        nrow(precision_filtered),
        big.mark = ","
      ),
      " retained"
    ),
    x = "Width of 90% confidence interval",
    y = "Number of transcripts"
  ) +
  theme_paper

# ============================================================
# 6. PANEL C
# Selection of discordant transcripts
# ============================================================

plot_c <- precision_filtered %>%
  mutate(
    is_qualifying_transcript =
      transcript %in% discordant_transcripts$transcript,
    
    is_discordant_gene =
      gene %in% disc_genes,
    
    is_driving_transcript =
      transcript %in% selected$transcript,
    
    group = if_else(
      is_qualifying_transcript,
      "Qualifying transcript",
      "Below o/e threshold"
    )
  )

background_transcripts <- plot_c %>%
  filter(!is_qualifying_transcript)

qualifying_transcripts <- plot_c %>%
  filter(is_qualifying_transcript)

chd4_selected <- selected %>%
  filter(gene == "CHD4")

stopifnot(
  nrow(plot_c) == 1591,
  sum(plot_c$is_qualifying_transcript) == 80,
  sum(plot_c$is_driving_transcript) == 32,
  nrow(chd4_selected) == 1
)

p1c <- ggplot(
  plot_c,
  aes(
    x = loeuf,
    y = oe_lof
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey75",
    linewidth = 0.45
  ) +
  geom_point(
    data = background_transcripts,
    colour = COL_OTHER,
    alpha = 0.30,
    size = 1.25
  ) +
  geom_hline(
    yintercept = oe_cut,
    colour = COL_DISC,
    linetype = "dashed",
    linewidth = 0.65
  ) +
  geom_point(
    data = qualifying_transcripts,
    colour = COL_DISC,
    alpha = 0.20,
    size = 1.7
  ) +
  geom_point(
    data = selected,
    shape = 21,
    fill = COL_DISC,
    colour = "white",
    stroke = 0.3,
    size = 2.8,
    alpha = 1
  ) +
  geom_text_repel(
    data = chd4_selected,
    aes(label = gene),
    colour = COL_DISC,
    fontface = "italic",
    size = 3.6,
    seed = 42,
    nudge_x = -0.035,
    nudge_y = 0.025,
    box.padding = 0.5,
    point.padding = 0.4,
    min.segment.length = 0,
    segment.colour = COL_DISC,
    segment.size = 0.35,
    max.overlaps = Inf
  ) +
  annotate(
    "text",
    x = 0.008,
    y = oe_cut + 0.006,
    label = paste0(
      "Upper 5% o/e threshold\n",
      "o/e = ",
      sprintf("%.3f", oe_cut)
    ),
    hjust = 0,
    vjust = 0,
    colour = COL_DISC,
    size = 3.1,
    lineheight = 1.05
  ) +
  scale_x_continuous(
    breaks = seq(0, 0.20, 0.05),
    labels = function(x) sprintf("%.2f", x)
  ) +
  scale_y_continuous(
    breaks = seq(0, 0.20, 0.05),
    labels = function(x) sprintf("%.2f", x)
  ) +
  coord_cartesian(
    xlim = c(0, 0.205),
    ylim = c(0, 0.205)
  ) +
  labs(
    title = "Selection of discordant transcripts",
    subtitle = paste0(
      nrow(selected),
      " discordant genes after transcript collapsing"
    ),
    x = "LOEUF",
    y = "LoF observed/expected ratio"
  ) +
  theme_paper

# ============================================================
# 7. ASSEMBLE COMPLETE FIGURE
# ============================================================

figure1 <- (
  p1a /
    (p1b | p1c)
) +
  plot_layout(
    heights = c(0.75, 1)
  ) +
  plot_annotation(
    tag_levels = "a"
  )

figure1 <- figure1 &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 17
    )
  )

print(figure1)

# ============================================================
# 8. SAVE COMPLETE FIGURE
# ============================================================

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_01_constraint_context.pdf"
  ),
  plot = figure1,
  width = 10,
  height = 7.5,
  units = "in",
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_01_constraint_context.png"
  ),
  plot = figure1,
  width = 10,
  height = 7.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ============================================================
# 9. SAVE INDIVIDUAL PANELS
# ============================================================

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_01a_identical_LOEUF.pdf"
  ),
  plot = p1a,
  width = 7,
  height = 3,
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_01b_precision_filter.pdf"
  ),
  plot = p1b,
  width = 5,
  height = 4,
  bg = "white"
)

ggsave(
  filename = file.path(
    FIG_DIR,
    "Figure_01c_discordance_selection.pdf"
  ),
  plot = p1c,
  width = 5,
  height = 4,
  bg = "white"
)

# ============================================================
# 10. EXPORT UNDERLYING FIGURE DATA
# ============================================================

write_csv(
  examples,
  file.path(
    DATA_DIR,
    "Figure_01a_data.csv"
  )
)

write_csv(
  plot_b,
  file.path(
    DATA_DIR,
    "Figure_01b_data.csv"
  )
)

write_csv(
  plot_c,
  file.path(
    DATA_DIR,
    "Figure_01c_data.csv"
  )
)

write_csv(
  selected,
  file.path(
    DATA_DIR,
    "Figure_01c_driving_transcripts.csv"
  )
)

# ============================================================
# 11. EXPORT SELECTION SUMMARY
# ============================================================

selection_summary <- tibble(
  metric = c(
    "LOEUF cutoff",
    "Initial ultra-constrained transcripts",
    "Initial ultra-constrained genes",
    "CI width threshold",
    "Excluded transcripts",
    "Percentage excluded",
    "Precision-filtered transcripts",
    "Precision-filtered genes",
    "LoF o/e threshold",
    "Qualifying transcripts",
    "Discordant genes",
    "Background genes"
  ),
  
  value = c(
    0.2,
    nrow(uc),
    n_distinct(uc$gene),
    ci_cut,
    n_excluded,
    pct_excluded,
    nrow(precision_filtered),
    n_distinct(precision_filtered$gene),
    oe_cut,
    nrow(discordant_transcripts),
    nrow(selected),
    sum(!primary$membership$is_discordant)
  )
)

write_csv(
  selection_summary,
  file.path(
    DATA_DIR,
    "Figure_01_selection_summary.csv"
  )
)

# ============================================================
# 12. FINAL VALIDATION OUTPUT
# ============================================================

cat("\nFIGURE 1 SELECTION SUMMARY\n")

print(
  selection_summary,
  n = Inf
)

cat("\nPANEL A EXAMPLE TRANSCRIPTS\n")

print(
  examples %>%
    select(
      gene,
      transcript,
      loeuf,
      oe_lof,
      plof_obs,
      is_qualifying_transcript,
      is_driving_transcript
    ),
  n = Inf,
  width = Inf
)

cat("\nCHD4 DISCORDANCE-DRIVING TRANSCRIPT\n")

print(
  chd4_selected %>%
    select(
      gene,
      transcript,
      loeuf,
      oe_lof
    ),
  width = Inf
)

cat("\nFIGURE 1 SUCCESSFULLY GENERATED\n")
cat("Figures saved to:", FIG_DIR, "\n")
cat("Source data saved to:", DATA_DIR, "\n")

# END OF SCRIPT
