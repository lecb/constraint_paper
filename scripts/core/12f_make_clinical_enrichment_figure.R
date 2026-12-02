
#!/usr/bin/env Rscript

# ============================================================
# MODULE 12f: CLINICAL ENRICHMENT FIGURE
#
# Figure S17, panels A-D.
# Reuse validated Module 12 results.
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
TABLES <- file.path(BASE, "tables")
FIGURES <- file.path(BASE, "figures")
DATA <- file.path(BASE, "figure_data")
QC <- file.path(BASE, "qc")

INPUTS <- c(
  clinical = file.path(
    CACHE, "12_primary_clinical_evidence.rds"
  ),
  unpaired = file.path(
    CACHE, "12_disease_dosage_enrichment.rds"
  ),
  matched = file.path(
    CACHE, "12_matched_clinical_enrichment.rds"
  )
)

stopifnot(all(file.exists(INPUTS)))

input_md5 <- unname(tools::md5sum(INPUTS))

x <- readRDS(INPUTS[["clinical"]])
u <- readRDS(INPUTS[["unpaired"]])
m <- readRDS(INPUTS[["matched"]])

stopifnot(
  isTRUE(
    x$validation_summary$clinical_evidence_dataset_complete
  ),
  isTRUE(
    u$validation_summary$disease_dosage_enrichment_complete
  ),
  isTRUE(
    m$validation_summary$matched_clinical_enrichment_complete
  ),
  nrow(x$clinical_genes) == 360L,
  nrow(u$comparisons) == 9L,
  nrow(m$comparisons) == 18L
)

cat("\nCHECK 1: AUTHORITATIVE INPUTS VERIFIED\n")

# ------------------------------------------------------------
# 1. Reconcile supplementary tables S49-S55
# ------------------------------------------------------------

table_paths <- c(
  S49 = x$table_path,
  u$table_paths,
  S55 = m$table_path
)

stopifnot(
  length(table_paths) == 7L,
  all(file.exists(table_paths))
)

expected_tables <- list(
  S49 = x$clinical_genes,
  S50 = u$comparisons,
  S51 = u$conditional_comparisons,
  S52 = u$coverage_by_group,
  S53 = u$score_categories,
  S54 = u$overlap_by_group,
  S55 = m$comparisons
)

table_qc <- dplyr::bind_rows(
  lapply(names(expected_tables), function(nm) {
    
    original <- expected_tables[[nm]]
    
    recovered <- readr::read_csv(
      table_paths[[nm]],
      col_types = readr::cols(
        .default = readr::col_character()
      ),
      show_col_types = FALSE
    )
    
    # S49 is a selected subset of the complete
    # clinical gene dataset.
    
    stopifnot(
      all(names(recovered) %in% names(original))
    )
    
    original <- original[
      , names(recovered), drop = FALSE
    ]
    
    column_qc <- vapply(
      names(recovered),
      function(field) {
        
        a <- original[[field]]
        b <- recovered[[field]]
        
        if (is.logical(a)) {
          b <- as.logical(b)
        } else if (is.numeric(a)) {
          b <- as.numeric(b)
        }
        
        isTRUE(
          all.equal(
            a, b,
            check.attributes = FALSE,
            tolerance = 1e-12
          )
        )
      },
      logical(1)
    )
    
    tibble::tibble(
      table = nm,
      path = unname(table_paths[nm]),
      n_rows = nrow(recovered),
      reconciled =
        nrow(original) == nrow(recovered) &&
        all(column_qc)
    )
  })
)

stopifnot(all(table_qc$reconciled))

cat("\nCHECK 2: SUPPLEMENTARY TABLE RECONCILIATION\n")

print(table_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 2. Figure labels and theme
# ------------------------------------------------------------

D_COLOUR <- "#D7191C"
B_COLOUR <- "#9EADB7"
B_DARK <- "#405762"
TEXT_COLOUR <- "#263238"

endpoint_labels <- c(
  G2P_established = "Established G2P",
  HI3 = "ClinGen HI = 3",
  G2P_monoallelic = "Monoallelic disease",
  G2P_biallelic = "Biallelic disease",
  G2P_monoallelic_LoF = "Monoallelic LoF",
  G2P_monoallelic_GOF_DN = "Monoallelic GOF/DN",
  PanelApp_green = "PanelApp green"
)

fields <- names(endpoint_labels)

endpoint_factor <- function(v) {
  
  factor(
    unname(endpoint_labels[v]),
    levels = rev(unname(endpoint_labels))
  )
}

theme_publication <- function() {
  
  theme_classic(base_size = 10) +
    theme(
      text = element_text(colour = TEXT_COLOUR),
      plot.title = element_text(
        face = "bold", size = 10.5
      ),
      plot.subtitle = element_text(size = 8),
      axis.text = element_text(
        size = 9, colour = TEXT_COLOUR
      ),
      axis.title = element_text(size = 9),
      legend.title = element_blank(),
      legend.text = element_text(size = 8),
      legend.position = "bottom",
      plot.tag = element_text(
        face = "bold", size = 16
      ),
      plot.margin = margin(8, 12, 8, 8)
    )
}

# ------------------------------------------------------------
# 3. Panel A: clinical evidence prevalence
# ------------------------------------------------------------

full <- u$comparisons %>%
  dplyr::filter(field %in% fields)

data_A <- dplyr::bind_rows(
  full %>%
    dplyr::transmute(
      field, priority,
      group = "Discordant",
      n_positive = discordant_positive,
      n_genes = n_discordant,
      proportion = discordant_proportion
    ),
  
  full %>%
    dplyr::transmute(
      field, priority,
      group = "Background",
      n_positive = background_positive,
      n_genes = n_background,
      proportion = background_proportion
    )
) %>%
  dplyr::mutate(
    endpoint_label = endpoint_factor(field),
    percent = 100 * proportion,
    group = factor(
      group,
      levels = c("Discordant", "Background")
    ),
    count_label = paste0(n_positive, "/", n_genes)
  )

pd <- position_dodge(width = 0.72)

pA <- ggplot(
  data_A,
  aes(
    x = percent,
    y = endpoint_label,
    fill = group
  )
) +
  geom_col(
    position = pd,
    width = 0.64
  ) +
  geom_text(
    aes(label = count_label),
    position = pd,
    hjust = -0.15,
    size = 2.7
  ) +
  scale_fill_manual(
    values = c(
      Discordant = D_COLOUR,
      Background = B_COLOUR
    )
  ) +
  scale_x_continuous(
    limits = c(0, 80),
    breaks = seq(0, 80, 20),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Clinical evidence prevalence",
    subtitle = "Full population: 32 discordant, 328 background",
    x = "Genes with qualifying evidence (%)",
    y = NULL
  ) +
  theme_publication()

# ------------------------------------------------------------
# 4. Panel B: unpaired odds ratios
# ------------------------------------------------------------

data_B <- full %>%
  dplyr::mutate(
    endpoint_label = endpoint_factor(field),
    
    adjusted_p_label = paste0(
      "BH P = ",
      formatC(BH_p, digits = 3, format = "f")
    ),
    
    p_label_x = 110
  )

stopifnot(
  all(is.finite(data_B$odds_ratio)),
  all(is.finite(data_B$CI_lower)),
  all(is.finite(data_B$CI_upper)),
  all(data_B$CI_lower > 0)
)

pB <- ggplot(
  data_B,
  aes(
    x = odds_ratio,
    y = endpoint_label
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "grey55"
  ) +
  geom_segment(
    aes(
      x = CI_lower,
      xend = CI_upper,
      yend = endpoint_label
    ),
    colour = B_DARK,
    linewidth = 0.65
  ) +
  geom_point(
    aes(shape = priority),
    size = 2.8,
    colour = B_DARK
  ) +
  geom_text(
    aes(
      x = p_label_x,
      label = adjusted_p_label
    ),
    hjust = 0,
    size = 2.7
  ) +
  scale_shape_manual(
    values = c(
      Primary = 18,
      Secondary = 16
    )
  ) +
  scale_x_log10(
    breaks = c(0.1, 1, 10, 100),
    limits = c(0.1, 850)
  ) +
  labs(
    title = "Unpaired enrichment estimates",
    subtitle = "Fisher's exact tests; exact 95% confidence intervals",
    x = "Odds ratio",
    y = NULL
  ) +
  theme_publication()

# ------------------------------------------------------------
# 5. Panel C: full and matched prevalence contrasts
# ------------------------------------------------------------

data_C <- dplyr::bind_rows(
  full %>%
    dplyr::transmute(
      field, priority,
      population = "Full population",
      n_discordant,
      n_background,
      difference_pp,
      nominal_p
    ),
  
  m$comparisons %>%
    dplyr::filter(field %in% fields) %>%
    dplyr::transmute(
      field, priority,
      population = paste0("Design ", design),
      n_discordant = n_pairs,
      n_background = n_pairs,
      difference_pp,
      nominal_p
    )
) %>%
  dplyr::mutate(
    endpoint_label = endpoint_factor(field),
    population = factor(
      population,
      levels = c(
        "Full population",
        "Design A",
        "Design B"
      )
    )
  )

pC <- ggplot(
  data_C,
  aes(
    x = difference_pp,
    y = endpoint_label,
    fill = population
  )
) +
  geom_vline(
    xintercept = 0,
    colour = "grey55",
    linetype = "dashed"
  ) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.72
  ) +
  scale_fill_manual(
    values = c(
      "Full population" = B_DARK,
      "Design A" = "#829BAA",
      "Design B" = "#B6C5CF"
    )
  ) +
  scale_x_continuous(
    limits = c(-18, 18),
    breaks = c(-15, -10, -5, 0, 5, 10, 15)
  ) +
  labs(
    title = "Sensitivity to gene matching",
    subtitle = "Design A: 31 pairs; design B: 20 pairs",
    x = "Discordant minus background (percentage points)",
    y = NULL
  ) +
  theme_publication()

# ------------------------------------------------------------
# 6. Panel D: clinical annotation availability
# ------------------------------------------------------------

coverage_labels <- c(
  clingen_record_available = "ClinGen record",
  HI_evaluated = "Evaluated HI classification",
  G2P_record_available = "G2P record",
  PanelApp_record_available = "PanelApp record"
)

data_D <- u$coverage_by_group %>%
  dplyr::filter(
    field %in% names(coverage_labels)
  ) %>%
  dplyr::mutate(
    coverage_label = factor(
      unname(coverage_labels[field]),
      levels = rev(unname(coverage_labels))
    ),
    group = factor(
      group,
      levels = c("Discordant", "Background")
    ),
    percent = 100 * proportion_positive,
    count_label = paste0(n_positive, "/", n_genes)
  )

pD <- ggplot(
  data_D,
  aes(
    x = percent,
    y = coverage_label,
    fill = group
  )
) +
  geom_col(
    position = pd,
    width = 0.64
  ) +
  geom_text(
    aes(label = count_label),
    position = pd,
    hjust = -0.15,
    size = 2.7
  ) +
  scale_fill_manual(
    values = c(
      Discordant = D_COLOUR,
      Background = B_COLOUR
    )
  ) +
  scale_x_continuous(
    limits = c(0, 90),
    breaks = seq(0, 80, 20),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Clinical annotation availability",
    subtitle = "Descriptive coverage of the frozen population",
    x = "Genes with available annotation (%)",
    y = NULL
  ) +
  theme_publication()

# ------------------------------------------------------------
# 7. Validate panel data
# ------------------------------------------------------------

panel_data <- list(
  S17a = data_A,
  S17b = data_B,
  S17c = data_C,
  S17d = data_D
)

expected_rows <- c(
  S17a = 14L,
  S17b = 7L,
  S17c = 21L,
  S17d = 8L
)

panel_qc <- tibble::tibble(
  panel = names(panel_data),
  expected_rows = unname(expected_rows),
  actual_rows = vapply(
    panel_data, nrow, integer(1)
  )
) %>%
  dplyr::mutate(
    reconciled = expected_rows == actual_rows
  )

stopifnot(
  all(panel_qc$reconciled),
  all(data_A$percent >= 0),
  all(data_A$percent <= 100),
  all(data_D$percent >= 0),
  all(data_D$percent <= 100)
)

cat("\nCHECK 3: PANEL DATA RECONCILIATION\n")

print(panel_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 8. Save panel source datasets
# ------------------------------------------------------------

data_paths <- setNames(
  file.path(
    DATA,
    paste0(
      "Figure_",
      names(panel_data),
      "_data.csv"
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

source_data_qc <- tibble::tibble(
  panel = names(data_paths),
  path = unname(data_paths),
  exists = file.exists(data_paths),
  size_bytes = file.info(data_paths)$size
)

stopifnot(
  all(source_data_qc$exists),
  all(source_data_qc$size_bytes > 0)
)

cat("\nCHECK 4: PANEL SOURCE DATA INVENTORY\n")

print(source_data_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 9. Assemble and export Figure S17
# ------------------------------------------------------------

figure <- (
  (pA | pB) /
    (pC | pD)
) +
  patchwork::plot_annotation(
    tag_levels = "A"
  )

figure_paths <- c(
  S17_pdf = file.path(
    FIGURES,
    "Figure_S17_clinical_enrichment.pdf"
  ),
  
  S17_png = file.path(
    FIGURES,
    "Figure_S17_clinical_enrichment.png"
  )
)

ggplot2::ggsave(
  filename = figure_paths[["S17_pdf"]],
  plot = figure,
  device = grDevices::pdf,
  width = 13,
  height = 9,
  units = "in",
  useDingbats = FALSE,
  bg = "white"
)

ggplot2::ggsave(
  filename = figure_paths[["S17_png"]],
  plot = figure,
  width = 13,
  height = 9,
  units = "in",
  dpi = 300,
  bg = "white"
)

figure_qc <- tibble::tibble(
  figure = names(figure_paths),
  path = unname(figure_paths),
  exists = file.exists(figure_paths),
  size_bytes = file.info(figure_paths)$size,
  md5 = unname(tools::md5sum(figure_paths))
)

stopifnot(
  all(figure_qc$exists),
  all(figure_qc$size_bytes > 0),
  !anyNA(figure_qc$md5)
)

cat("\nCHECK 5: FIGURE EXPORT INVENTORY\n")

print(figure_qc, n = Inf, width = Inf)

# ------------------------------------------------------------
# 10. Final validation and cache
# ------------------------------------------------------------

validation_summary <- tibble::tibble(
  n_reconciled_supplementary_tables =
    sum(table_qc$reconciled),
  
  n_panels_reconciled =
    sum(panel_qc$reconciled),
  
  n_source_data_files =
    sum(source_data_qc$exists),
  
  n_figure_files =
    sum(figure_qc$exists),
  
  n_frozen_genes =
    nrow(x$clinical_genes),
  
  n_frozen_pairs =
    nrow(m$pairs),
  
  original_inputs_unchanged =
    identical(
      input_md5,
      unname(tools::md5sum(INPUTS))
    ),
  
  new_hypothesis_tests_performed = FALSE,
  new_regression_models_fitted = FALSE,
  new_resource_retrieval = FALSE
)

validation_summary$clinical_enrichment_figure_complete <-
  validation_summary$n_reconciled_supplementary_tables == 7L &
  validation_summary$n_panels_reconciled == 4L &
  validation_summary$n_source_data_files == 4L &
  validation_summary$n_figure_files == 2L &
  validation_summary$n_frozen_genes == 360L &
  validation_summary$n_frozen_pairs == 51L &
  validation_summary$original_inputs_unchanged

stopifnot(
  isTRUE(
    validation_summary$clinical_enrichment_figure_complete
  )
)

cat("\nCHECK 6: FINAL VALIDATION SUMMARY\n")

print(validation_summary, width = Inf)

qc_outputs <- list(
  "12f_table_reconciliation.csv" = table_qc,
  "12f_panel_reconciliation.csv" = panel_qc,
  "12f_source_data_inventory.csv" = source_data_qc,
  "12f_figure_inventory.csv" = figure_qc,
  "12f_validation_summary.csv" = validation_summary
)

for (nm in names(qc_outputs)) {
  
  readr::write_csv(
    qc_outputs[[nm]],
    file.path(QC, nm)
  )
}

OUT <- file.path(
  CACHE,
  "12_clinical_enrichment_figure_generation.rds"
)

saveRDS(
  list(
    table_paths = table_paths,
    table_qc = table_qc,
    panel_data = panel_data,
    panel_qc = panel_qc,
    data_paths = data_paths,
    source_data_qc = source_data_qc,
    figure_paths = figure_paths,
    figure_qc = figure_qc,
    validation_summary = validation_summary
  ),
  OUT
)

stopifnot(file.exists(OUT))

cat("\n============================================\n")
cat("CLINICAL ENRICHMENT FIGURE COMPLETE\n")
cat("============================================\n")

cat("Supplementary tables reconciled: 7/7\n")
cat("Panels reconciled: 4/4\n")
cat("Source-data files: 4/4\n")
cat("Figure exports: 2/2\n")
cat("Original inputs unchanged: TRUE\n")
cat("New hypothesis tests performed: FALSE\n")

cat("\nFigure paths:\n")
print(figure_paths)

cat("\nOutput cache:", OUT, "\n")

print(figure)
