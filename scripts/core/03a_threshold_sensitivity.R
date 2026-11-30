
#!/usr/bin/env Rscript

# ============================================================
# MODULE 03: THRESHOLD SENSITIVITY
#
# Primary:
#   Ensembl transcript-first selection
#
# Additional sensitivity:
#   Ensembl representative-transcript selection
#
# All 36 combinations evaluated for each strategy.
# All exclusions and analytical denominators recorded.
#
# Requires Modules 01 and 02.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and validated input data
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

tx <- readRDS(
  file.path(
    CACHE_DIR,
    "constraint_transcripts_ensembl.rds"
  )
)

gf <- readRDS(
  file.path(
    CACHE_DIR,
    "gene_features_ensembl.rds"
  )
)

primary <- readRDS(
  file.path(
    CACHE_DIR,
    "selection_primary_ensembl.rds"
  )
)

stopifnot(
  nrow(tx) == 81307,
  nrow(gf) == 17877,
  !anyDuplicated(tx$transcript),
  !anyDuplicated(gf$gene),
  nrow(primary$membership) == 360,
  sum(primary$membership$is_discordant) == 32
)

# ------------------------------------------------------------
# 2. Threshold grid
# ------------------------------------------------------------

threshold_grid <- expand.grid(
  loeuf_cut = c(0.10, 0.15, 0.20, 0.25),
  drop_ci_frac = c(0.10, 0.25, 0.40),
  top_oe_frac = c(0.025, 0.05, 0.10),
  KEEP.OUT.ATTRS = FALSE
) %>%
  as_tibble() %>%
  arrange(
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac
  ) %>%
  mutate(run_id = row_number())

stopifnot(nrow(threshold_grid) == 36)

# Historical minimum sample sizes.
# Retained to avoid changing multiple analytical
# decisions simultaneously.

MIN_INITIAL_GENES <- 50L
MIN_RETAINED_GENES <- 30L
MIN_DISCORDANT <- 5L
MIN_BACKGROUND <- 10L

# ------------------------------------------------------------
# 3. Selection function
# ------------------------------------------------------------

classify_thresholds <- function(
    dat,
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac
) {
  
  initial <- dat %>%
    filter(
      is.finite(loeuf),
      is.finite(oe_lof),
      is.finite(ci_width),
      ci_width >= 0,
      loeuf < loeuf_cut
    )
  
  ci_cut <- if (nrow(initial) > 0) {
    quantile(
      initial$ci_width,
      probs = 1 - drop_ci_frac,
      type = 7,
      names = FALSE
    )
  } else {
    NA_real_
  }
  
  retained <- initial %>%
    filter(ci_width <= ci_cut)
  
  oe_cut <- if (nrow(retained) > 0) {
    quantile(
      retained$oe_lof,
      probs = 1 - top_oe_frac,
      type = 7,
      names = FALSE
    )
  } else {
    NA_real_
  }
  
  qualifying <- retained %>%
    filter(oe_lof >= oe_cut)
  
  selected <- qualifying %>%
    arrange(
      gene,
      desc(oe_lof),
      transcript
    ) %>%
    group_by(gene) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  membership <- retained %>%
    distinct(gene) %>%
    mutate(
      is_discordant = gene %in% selected$gene
    )
  
  stopifnot(
    !anyDuplicated(membership$gene),
    !anyDuplicated(selected$gene),
    all(selected$gene %in% membership$gene)
  )
  
  list(
    initial = initial,
    retained = retained,
    qualifying = qualifying,
    selected = selected,
    membership = membership,
    ci_cut = ci_cut,
    oe_cut = oe_cut
  )
}

# ------------------------------------------------------------
# 4. Validate primary threshold combination
# ------------------------------------------------------------

anchor <- classify_thresholds(
  tx,
  loeuf_cut = 0.20,
  drop_ci_frac = 0.25,
  top_oe_frac = 0.05
)

stopifnot(
  nrow(anchor$initial) == 2122,
  nrow(anchor$retained) == 1591,
  nrow(anchor$qualifying) == 80,
  nrow(anchor$membership) == 360,
  nrow(anchor$selected) == 32,
  
  setequal(
    anchor$membership$gene,
    primary$membership$gene
  ),
  
  setequal(
    anchor$selected$gene,
    primary$selected$gene
  ),
  
  setequal(
    anchor$selected$transcript,
    primary$selected$transcript
  ),
  
  abs(anchor$ci_cut - primary$ci_cutoff) < 1e-12,
  abs(anchor$oe_cut - primary$oe_cutoff) < 1e-12
)

cat("\nPASS: Primary threshold combination reproduced\n")

# ------------------------------------------------------------
# 5. Analyse one threshold combination
# ------------------------------------------------------------

analyse_thresholds <- function(
    dat,
    strategy,
    run_id,
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac
) {
  
  s <- classify_thresholds(
    dat,
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac
  )
  
  # Use representative transcript counts regardless
  # of the transcript that drove classification.
  
  burden <- s$membership %>%
    left_join(
      gf %>%
        select(
          gene,
          transcript,
          syn_obs,
          plof_obs
        ),
      by = "gene"
    )
  
  # Exclude missing, non-finite or invalid counts.
  
  usable <- burden %>%
    filter(
      is.finite(syn_obs),
      is.finite(plof_obs),
      syn_obs >= 0,
      plof_obs >= 0
    )
  
  n_initial <- n_distinct(s$initial$gene)
  n_retained <- nrow(s$membership)
  
  n_disc <- sum(usable$is_discordant)
  n_bg <- sum(!usable$is_discordant)
  
  # Determine exclusion status.
  
  status <- case_when(
    n_initial < MIN_INITIAL_GENES ~
      "too_few_initial_genes",
    
    n_retained < MIN_RETAINED_GENES ~
      "too_few_precision_filtered_genes",
    
    n_disc < MIN_DISCORDANT ~
      "too_few_discordant_genes",
    
    n_bg < MIN_BACKGROUND ~
      "too_few_background_genes",
    
    n_distinct(usable$syn_obs) < 2 ~
      "insufficient_synonymous_variation",
    
    TRUE ~ "ok"
  )
  
  # Initialise a complete result row even if excluded.
  
  result <- tibble(
    strategy = strategy,
    run_id = run_id,
    
    loeuf_cut = loeuf_cut,
    drop_ci_frac = drop_ci_frac,
    top_oe_frac = top_oe_frac,
    
    initial_transcripts = nrow(s$initial),
    initial_genes = n_initial,
    
    ci_cutoff = s$ci_cut,
    
    retained_transcripts = nrow(s$retained),
    retained_genes = n_retained,
    
    oe_cutoff = s$oe_cut,
    
    qualifying_transcripts = nrow(s$qualifying),
    
    classified_discordant = sum(
      s$membership$is_discordant
    ),
    
    classified_background = sum(
      !s$membership$is_discordant
    ),
    
    analysed_discordant = n_disc,
    analysed_background = n_bg,
    
    missing_burden_data =
      nrow(burden) - nrow(usable),
    
    status = status,
    
    median_plof_disc = NA_real_,
    median_plof_bg = NA_real_,
    median_plof_difference = NA_real_,
    
    median_resid_disc = NA_real_,
    median_resid_bg = NA_real_,
    median_resid_difference = NA_real_,
    
    p_raw = NA_real_,
    p_residual = NA_real_
  )
  
  membership <- s$membership %>%
    mutate(
      strategy = strategy,
      run_id = run_id,
      
      loeuf_cut = loeuf_cut,
      drop_ci_frac = drop_ci_frac,
      top_oe_frac = top_oe_frac,
      
      included_in_burden_model =
        gene %in% usable$gene & status == "ok"
    )
  
  if (status != "ok") {
    return(
      list(
        summary = result,
        membership = membership,
        residuals = NULL
      )
    )
  }
  
  # Refit the burden model within each analytical
  # population.
  
  fit <- lm(
    log1p(plof_obs) ~ log1p(syn_obs),
    data = usable,
    na.action = na.fail
  )
  
  stopifnot(
    nobs(fit) == nrow(usable),
    fit$rank == 2
  )
  
  usable <- usable %>%
    mutate(
      plof_residual = residuals(fit)
    )
  
  disc <- usable %>%
    filter(is_discordant)
  
  bg <- usable %>%
    filter(!is_discordant)
  
  result$median_plof_disc <- median(
    disc$plof_obs
  )
  
  result$median_plof_bg <- median(
    bg$plof_obs
  )
  
  result$median_plof_difference <-
    result$median_plof_disc -
    result$median_plof_bg
  
  result$median_resid_disc <- median(
    disc$plof_residual
  )
  
  result$median_resid_bg <- median(
    bg$plof_residual
  )
  
  result$median_resid_difference <-
    result$median_resid_disc -
    result$median_resid_bg
  
  result$p_raw <- wilcox.test(
    disc$plof_obs,
    bg$plof_obs,
    exact = FALSE
  )$p.value
  
  result$p_residual <- wilcox.test(
    disc$plof_residual,
    bg$plof_residual,
    exact = FALSE
  )$p.value
  
  residual_data <- usable %>%
    mutate(
      strategy = strategy,
      run_id = run_id,
      
      loeuf_cut = loeuf_cut,
      drop_ci_frac = drop_ci_frac,
      top_oe_frac = top_oe_frac
    )
  
  list(
    summary = result,
    membership = membership,
    residuals = residual_data
  )
}

# ------------------------------------------------------------
# 6. Run complete grid for one strategy
# ------------------------------------------------------------

run_grid <- function(dat, strategy) {
  
  lapply(
    seq_len(nrow(threshold_grid)),
    function(i) {
      
      g <- threshold_grid[i, ]
      
      analyse_thresholds(
        dat = dat,
        strategy = strategy,
        run_id = g$run_id,
        loeuf_cut = g$loeuf_cut,
        drop_ci_frac = g$drop_ci_frac,
        top_oe_frac = g$top_oe_frac
      )
    }
  )
}

# ------------------------------------------------------------
# 7. Run both selection strategies
# ------------------------------------------------------------

runs_tx <- run_grid(
  tx,
  "Transcript-first"
)

runs_rep <- run_grid(
  gf,
  "Representative transcript"
)

all_runs <- c(runs_tx, runs_rep)

sensitivity_results <- bind_rows(
  lapply(all_runs, function(x) x$summary)
)

sensitivity_membership <- bind_rows(
  lapply(all_runs, function(x) x$membership)
)

sensitivity_residuals <- bind_rows(
  lapply(all_runs, function(x) x$residuals)
)

# ------------------------------------------------------------
# 8. Validate complete results
# ------------------------------------------------------------

stopifnot(
  nrow(sensitivity_results) == 72,
  
  nrow(
    sensitivity_results %>%
      filter(strategy == "Transcript-first")
  ) == 36,
  
  nrow(
    sensitivity_results %>%
      filter(strategy == "Representative transcript")
  ) == 36,
  
  !anyDuplicated(
    sensitivity_results[
      c("strategy", "run_id")
    ]
  )
)

valid_results <- sensitivity_results %>%
  filter(status == "ok")

stopifnot(
  all(
    valid_results$analysed_discordant >=
      MIN_DISCORDANT
  ),
  
  all(
    valid_results$analysed_background >=
      MIN_BACKGROUND
  ),
  
  all(
    is.finite(
      valid_results$median_resid_difference
    )
  ),
  
  all(
    is.finite(
      valid_results$p_residual
    )
  )
)

anchor_result <- sensitivity_results %>%
  filter(
    strategy == "Transcript-first",
    loeuf_cut == 0.20,
    drop_ci_frac == 0.25,
    top_oe_frac == 0.05
  )

stopifnot(
  nrow(anchor_result) == 1,
  anchor_result$status == "ok",
  anchor_result$analysed_discordant == 32,
  anchor_result$analysed_background == 328,
  anchor_result$missing_burden_data == 0
)

# ------------------------------------------------------------
# 9. Export supplementary tables
# ------------------------------------------------------------

write_csv(
  sensitivity_results %>%
    filter(strategy == "Transcript-first"),
  
  file.path(
    TABLE_DIR,
    "Table_S02_threshold_sensitivity.csv"
  ),
  na = ""
)

write_csv(
  sensitivity_results %>%
    filter(strategy == "Representative transcript"),
  
  file.path(
    TABLE_DIR,
    "Table_S03_representative_transcript_sensitivity.csv"
  ),
  na = ""
)

# ------------------------------------------------------------
# 10. Export complete analysis resources
# ------------------------------------------------------------

saveRDS(
  sensitivity_results,
  file.path(
    CACHE_DIR,
    "threshold_sensitivity_results.rds"
  )
)

saveRDS(
  sensitivity_membership,
  file.path(
    CACHE_DIR,
    "threshold_sensitivity_membership.rds"
  )
)

saveRDS(
  sensitivity_residuals,
  file.path(
    CACHE_DIR,
    "threshold_sensitivity_residuals.rds"
  )
)

write_csv(
  sensitivity_results %>%
    select(
      strategy,
      run_id,
      loeuf_cut,
      drop_ci_frac,
      top_oe_frac,
      initial_genes,
      retained_genes,
      classified_discordant,
      classified_background,
      analysed_discordant,
      analysed_background,
      missing_burden_data,
      status
    ),
  
  file.path(
    QC_DIR,
    "03_threshold_sensitivity_status.csv"
  )
)

# ------------------------------------------------------------
# 11. Validation summaries
# ------------------------------------------------------------

cat("\nPARAMETER COMBINATION STATUS\n")

sensitivity_results %>%
  count(strategy, status) %>%
  print(n = Inf, width = Inf)

cat("\nPRIMARY TRANSCRIPT-FIRST RESULTS\n")

sensitivity_results %>%
  filter(strategy == "Transcript-first") %>%
  select(
    loeuf_cut,
    drop_ci_frac,
    top_oe_frac,
    initial_genes,
    retained_genes,
    analysed_discordant,
    analysed_background,
    median_resid_difference,
    p_residual,
    status
  ) %>%
  print(n = Inf, width = Inf)

cat("\nROBUSTNESS SUMMARY\n")

valid_results %>%
  group_by(strategy) %>%
  summarise(
    n_evaluable = n(),
    
    n_positive_effects = sum(
      median_resid_difference > 0
    ),
    
    n_negative_effects = sum(
      median_resid_difference < 0
    ),
    
    n_zero_effects = sum(
      median_resid_difference == 0
    ),
    
    n_nominal_p_lt_05 = sum(
      p_residual < 0.05
    ),
    
    min_effect = min(
      median_resid_difference
    ),
    
    max_effect = max(
      median_resid_difference
    ),
    
    .groups = "drop"
  ) %>%
  print(width = Inf)

cat("\nPRIMARY THRESHOLD COMBINATION\n")
print(anchor_result, width = Inf)

cat("\nMODULE 03: THRESHOLD GRID VALIDATION PASSED\n")
cat("Tables saved to:", TABLE_DIR, "\n")
cat("Caches saved to:", CACHE_DIR, "\n")
cat("QC outputs saved to:", QC_DIR, "\n")

# END OF SCRIPT
