
#!/usr/bin/env Rscript

# ============================================================
# MODULE 04: pLoF BURDEN AND MUTABILITY ADJUSTMENT
#
# Primary population: 32 discordant, 328 background genes
# Annotation source: Ensembl
#
# Requires completed Modules 01–03.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# ------------------------------------------------------------
# 1. Paths and authoritative input data
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

d <- readRDS(
  file.path(CACHE_DIR, "primary_gene_features.rds")
)

gf <- readRDS(
  file.path(CACHE_DIR, "gene_features_ensembl.rds")
)

membership <- readRDS(
  file.path(CACHE_DIR, "primary_gene_membership.rds")
)

sens <- readRDS(
  file.path(CACHE_DIR, "threshold_sensitivity_results.rds")
)

# ------------------------------------------------------------
# 2. Validate primary analytical population
# ------------------------------------------------------------

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  sum(d$is_discordant) == 32,
  sum(!d$is_discordant) == 328,
  setequal(d$gene, membership$gene),
  
  setequal(
    d$gene[d$is_discordant],
    membership$gene[membership$is_discordant]
  ),
  
  all(is.finite(d$plof_obs)),
  all(is.finite(d$syn_obs)),
  all(is.finite(d$cds_length)),
  all(is.finite(d$loeuf)),
  all(is.finite(d$n_precision_tx)),
  
  all(d$plof_obs >= 0),
  all(d$syn_obs >= 0),
  all(d$cds_length > 0),
  all(d$n_precision_tx >= 1),
  
  nrow(gf) == 17877,
  !anyDuplicated(gf$gene)
)

# Verify that primary features match the representative
# transcript resource.

reference <- gf[match(d$gene, gf$gene), ]

stopifnot(
  all(d$transcript == reference$transcript),
  all(d$plof_obs == reference$plof_obs),
  all(d$syn_obs == reference$syn_obs),
  all(d$cds_length == reference$cds_length),
  all(d$loeuf == reference$loeuf)
)

d <- d %>%
  mutate(
    log_plof = log1p(plof_obs),
    log_syn = log1p(syn_obs),
    log_cds = log(cds_length),
    log_n_tx = log1p(n_precision_tx),
    
    cds_kb = cds_length / 1000,
    plof_per_kb = plof_obs / cds_kb
  )

# ------------------------------------------------------------
# 3. Primary synonymous-adjusted residual model
# ------------------------------------------------------------

fit_primary <- lm(
  log_plof ~ log_syn,
  data = d,
  na.action = na.fail
)

d <- d %>%
  mutate(
    fitted_log_plof = fitted(fit_primary),
    plof_residual = residuals(fit_primary),
    plof_excess_score = rstudent(fit_primary)
  )

stopifnot(
  all(is.finite(d$plof_residual)),
  all(is.finite(d$plof_excess_score))
)

# ------------------------------------------------------------
# 4. Reproduce Module 03 primary threshold result
# ------------------------------------------------------------

anchor <- sens %>%
  filter(
    strategy == "Transcript-first",
    loeuf_cut == 0.20,
    drop_ci_frac == 0.25,
    top_oe_frac == 0.05
  )

raw_difference <-
  median(d$plof_residual[d$is_discordant]) -
  median(d$plof_residual[!d$is_discordant])

raw_p <- wilcox.test(
  plof_residual ~ group,
  data = d,
  exact = FALSE
)$p.value

stopifnot(
  nrow(anchor) == 1,
  anchor$analysed_discordant == 32,
  anchor$analysed_background == 328,
  
  isTRUE(all.equal(
    raw_difference,
    anchor$median_resid_difference
  )),
  
  isTRUE(all.equal(
    raw_p,
    anchor$p_residual
  ))
)

cat("\nPASS: Module 03 results reproduced exactly\n")

# ------------------------------------------------------------
# 5. Descriptive group comparisons
# ------------------------------------------------------------

metrics <- c(
  "plof_obs",
  "syn_obs",
  "cds_length",
  "plof_per_kb",
  "loeuf",
  "oe_lof",
  "ci_width",
  "n_precision_tx",
  "plof_residual",
  "plof_excess_score"
)

group_comparisons <- bind_rows(
  lapply(metrics, function(v) {
    
    disc <- d[[v]][d$is_discordant]
    bg <- d[[v]][!d$is_discordant]
    
    stopifnot(
      all(is.finite(disc)),
      all(is.finite(bg))
    )
    
    test <- wilcox.test(
      disc,
      bg,
      exact = FALSE
    )
    
    tibble(
      metric = v,
      
      n_discordant = length(disc),
      n_background = length(bg),
      
      median_discordant = median(disc),
      median_background = median(bg),
      
      median_difference =
        median(disc) - median(bg),
      
      Q1_discordant =
        unname(quantile(disc, 0.25)),
      
      Q3_discordant =
        unname(quantile(disc, 0.75)),
      
      Q1_background =
        unname(quantile(bg, 0.25)),
      
      Q3_background =
        unname(quantile(bg, 0.75)),
      
      IQR_discordant = IQR(disc),
      IQR_background = IQR(bg),
      
      W = unname(test$statistic),
      p_value = test$p.value
    )
  })
)

# ------------------------------------------------------------
# 6. Linear regression models
# ------------------------------------------------------------

model_formulas <- list(
  
  B_CDS =
    log_plof ~ log_cds + is_discordant,
  
  C1_Syn =
    log_plof ~ log_syn + is_discordant,
  
  C2_Syn_LOEUF =
    log_plof ~ log_syn + loeuf + is_discordant,
  
  C3_Syn_Transcript =
    log_plof ~ log_syn + log_n_tx + is_discordant,
  
  C4_Syn_LOEUF_Transcript =
    log_plof ~ log_syn + loeuf +
    log_n_tx + is_discordant,
  
  C5_Syn_CDS =
    log_plof ~ log_syn + log_cds + is_discordant,
  
  C6_Full =
    log_plof ~ log_syn + log_cds + loeuf +
    log_n_tx + is_discordant
)

models <- lapply(
  model_formulas,
  function(f) {
    lm(f, data = d, na.action = na.fail)
  }
)

stopifnot(
  all(vapply(models, nobs, numeric(1)) == 360)
)

# ------------------------------------------------------------
# 7. Conventional and HC3 regression estimates
# ------------------------------------------------------------

extract_regression <- function(fit, model_name) {
  
  term <- "is_discordantTRUE"
  
  X <- model.matrix(fit)
  e <- residuals(fit)
  h <- hatvalues(fit)
  
  stopifnot(
    fit$rank == ncol(X),
    all(h < 1)
  )
  
  bread <- solve(crossprod(X))
  
  weights <- (e / (1 - h))^2
  
  meat <- crossprod(X, X * weights)
  
  vcov_hc3 <- bread %*% meat %*% bread
  
  beta <- unname(coef(fit)[term])
  
  se_hc3 <- unname(
    sqrt(diag(vcov_hc3))[term]
  )
  
  conventional <- coef(summary(fit))
  ci <- confint(fit)[term, ]
  
  critical <- qt(
    0.975,
    df = df.residual(fit)
  )
  
  tibble(
    model = model_name,
    n = nobs(fit),
    
    beta = beta,
    
    SE = conventional[term, "Std. Error"],
    
    CI_lower = unname(ci[1]),
    CI_upper = unname(ci[2]),
    
    p_value =
      conventional[term, "Pr(>|t|)"],
    
    SE_HC3 = se_hc3,
    
    CI_lower_HC3 =
      beta - critical * se_hc3,
    
    CI_upper_HC3 =
      beta + critical * se_hc3,
    
    p_HC3 = 2 * pt(
      -abs(beta / se_hc3),
      df = df.residual(fit)
    ),
    
    adjusted_R2 =
      summary(fit)$adj.r.squared,
    
    residual_SD =
      summary(fit)$sigma
  )
}

regression_results <- bind_rows(
  lapply(names(models), function(nm) {
    extract_regression(models[[nm]], nm)
  })
)

# ------------------------------------------------------------
# 8. Predictor correlations and VIFs
# ------------------------------------------------------------

predictors <- d %>%
  select(log_syn, log_cds, loeuf, log_n_tx)

pearson_matrix <- cor(
  predictors,
  method = "pearson"
)

spearman_matrix <- cor(
  predictors,
  method = "spearman"
)

calculate_vif <- function(fit) {
  
  X <- model.matrix(fit)
  
  X <- X[
    ,
    colnames(X) != "(Intercept)",
    drop = FALSE
  ]
  
  values <- vapply(
    seq_len(ncol(X)),
    function(j) {
      
      response <- X[, j]
      others <- X[, -j, drop = FALSE]
      
      1 / (
        1 - summary(
          lm(response ~ others)
        )$r.squared
      )
    },
    numeric(1)
  )
  
  tibble(
    predictor = colnames(X),
    VIF = values
  )
}

vif_results <- bind_rows(
  lapply(names(models), function(nm) {
    calculate_vif(models[[nm]]) %>%
      mutate(model = nm, .before = 1)
  })
)

# ------------------------------------------------------------
# 9. Influence diagnostics
# ------------------------------------------------------------

influence_results <- bind_rows(
  lapply(names(models), function(nm) {
    
    fit <- models[[nm]]
    
    tibble(
      model = nm,
      gene = d$gene,
      group = d$group,
      cooks_distance = cooks.distance(fit),
      leverage = hatvalues(fit)
    )
  })
)

influence_summary <- influence_results %>%
  group_by(model) %>%
  summarise(
    max_cooks_distance = max(cooks_distance),
    
    n_cooks_above_4_over_n =
      sum(cooks_distance > 4 / n()),
    
    max_influence_gene =
      gene[which.max(cooks_distance)],
    
    .groups = "drop"
  )

influential_gene_sensitivity <- bind_rows(
  lapply(names(models), function(nm) {
    
    bind_rows(
      lapply(c("VEGFA", "TRIM64B"), function(g) {
        
        fit <- lm(
          model_formulas[[nm]],
          data = filter(d, gene != g),
          na.action = na.fail
        )
        
        original_beta <- unname(
          coef(models[[nm]])["is_discordantTRUE"]
        )
        
        extract_regression(fit, nm) %>%
          mutate(
            excluded_gene = g,
            original_beta = original_beta,
            beta_change = beta - original_beta,
            
            percentage_change =
              100 * beta_change / abs(original_beta),
            
            .before = 2
          )
      })
    )
  })
)

# ------------------------------------------------------------
# 10. Leave-one-gene-out sensitivity
# ------------------------------------------------------------

loo_results <- bind_rows(
  lapply(names(models), function(nm) {
    
    original_beta <- unname(
      coef(models[[nm]])["is_discordantTRUE"]
    )
    
    loo_betas <- vapply(
      seq_len(nrow(d)),
      function(i) {
        
        fit <- lm(
          model_formulas[[nm]],
          data = d[-i, ],
          na.action = na.fail
        )
        
        unname(coef(fit)["is_discordantTRUE"])
      },
      numeric(1)
    )
    
    tibble(
      model = nm,
      excluded_gene = d$gene,
      original_beta = original_beta,
      beta = loo_betas,
      beta_change = loo_betas - original_beta
    )
  })
)

stopifnot(
  nrow(loo_results) == 2520,
  all(is.finite(loo_results$beta))
)

loo_summary <- loo_results %>%
  group_by(model) %>%
  summarise(
    original_beta = first(original_beta),
    min_loo_beta = min(beta),
    max_loo_beta = max(beta),
    
    n_positive = sum(beta > 0),
    n_negative = sum(beta < 0),
    
    max_change_gene =
      excluded_gene[which.max(abs(beta_change))],
    
    max_absolute_change =
      max(abs(beta_change)),
    
    .groups = "drop"
  )

# ------------------------------------------------------------
# 11. Quasi-Poisson model-form sensitivity
# ------------------------------------------------------------

count_formulas <- list(
  
  CDS =
    plof_obs ~ log_cds + is_discordant,
  
  Syn =
    plof_obs ~ log_syn + is_discordant,
  
  Syn_LOEUF_Transcript =
    plof_obs ~ log_syn + loeuf +
    log_n_tx + is_discordant,
  
  Full =
    plof_obs ~ log_syn + log_cds + loeuf +
    log_n_tx + is_discordant
)

count_models <- lapply(
  count_formulas,
  function(f) {
    
    glm(
      f,
      family = quasipoisson(link = "log"),
      data = d,
      na.action = na.fail
    )
  }
)

count_results <- bind_rows(
  lapply(names(count_models), function(nm) {
    
    fit <- count_models[[nm]]
    
    stopifnot(
      fit$converged,
      nobs(fit) == 360,
      all(fitted(fit) > 0)
    )
    
    coefs <- coef(summary(fit))
    term <- "is_discordantTRUE"
    
    beta <- coefs[term, "Estimate"]
    se <- coefs[term, "Std. Error"]
    
    critical <- qt(
      0.975,
      df = df.residual(fit)
    )
    
    tibble(
      model = nm,
      n = nobs(fit),
      
      beta = beta,
      SE = se,
      
      count_ratio = exp(beta),
      
      CI_lower =
        exp(beta - critical * se),
      
      CI_upper =
        exp(beta + critical * se),
      
      p_value =
        coefs[term, "Pr(>|t|)"],
      
      dispersion =
        summary(fit)$dispersion
    )
  })
)

# ------------------------------------------------------------
# 12. Genome-wide reference model
# ------------------------------------------------------------

gw <- gf %>%
  filter(
    is.finite(plof_obs),
    is.finite(syn_obs),
    plof_obs >= 0,
    syn_obs >= 0
  )

gw_excluded <- gf %>%
  filter(!gene %in% gw$gene)

stopifnot(
  nrow(gw) == 17874,
  nrow(gw_excluded) == 3,
  all(d$gene %in% gw$gene)
)

fit_genomewide <- lm(
  log1p(plof_obs) ~ log1p(syn_obs),
  data = gw,
  na.action = na.fail
)

gw <- gw %>%
  mutate(
    genomewide_raw_residual =
      residuals(fit_genomewide),
    
    genomewide_excess_score =
      rstudent(fit_genomewide),
    
    primary_group = case_when(
      
      gene %in% d$gene[d$is_discordant] ~
        "Discordant",
      
      gene %in% d$gene[!d$is_discordant] ~
        "Background",
      
      TRUE ~ "Outside primary set"
    )
  )

stopifnot(
  all(is.finite(gw$genomewide_excess_score)),
  sum(gw$primary_group == "Discordant") == 32,
  sum(gw$primary_group == "Background") == 328
)

# The genome-wide distribution includes the primary groups.
# These distributions are descriptive, not independent samples.

genomewide_summary <- bind_rows(
  
  gw %>%
    mutate(group = "Genome-wide"),
  
  gw %>%
    filter(primary_group == "Discordant") %>%
    mutate(group = "Discordant"),
  
  gw %>%
    filter(primary_group == "Background") %>%
    mutate(group = "Background")
  
) %>%
  group_by(group) %>%
  summarise(
    n = n(),
    
    median_score =
      median(genomewide_excess_score),
    
    IQR_score =
      IQR(genomewide_excess_score),
    
    Q1 =
      quantile(genomewide_excess_score, 0.25),
    
    Q3 =
      quantile(genomewide_excess_score, 0.75),
    
    proportion_positive =
      mean(genomewide_excess_score > 0),
    
    .groups = "drop"
  )

d <- d %>%
  left_join(
    gw %>%
      select(
        gene,
        genomewide_raw_residual,
        genomewide_excess_score
      ),
    by = "gene"
  )

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  all(is.finite(d$genomewide_excess_score))
)

# ------------------------------------------------------------
# 13. Continuous score correlations
# ------------------------------------------------------------

score_variables <- c(
  "oe_lof",
  "loeuf",
  "genomewide_excess_score"
)

score_correlations <- bind_rows(
  lapply(score_variables, function(v) {
    
    test <- cor.test(
      d$plof_excess_score,
      d[[v]],
      method = "spearman",
      exact = FALSE
    )
    
    tibble(
      comparison = v,
      n = nrow(d),
      rho = unname(test$estimate),
      p_value = test$p.value
    )
  })
)

# ------------------------------------------------------------
# 14. Primary and genome-wide model summaries
# ------------------------------------------------------------

summarise_reference_model <- function(fit, label) {
  
  tibble(
    reference = label,
    n = nobs(fit),
    
    intercept = unname(coef(fit)[1]),
    slope = unname(coef(fit)[2]),
    
    R2 = summary(fit)$r.squared,
    adjusted_R2 = summary(fit)$adj.r.squared,
    residual_SD = summary(fit)$sigma,
    
    negative_fitted_log_counts =
      sum(fitted(fit) < 0)
  )
}

reference_models <- bind_rows(
  
  summarise_reference_model(
    fit_primary,
    "Primary population"
  ),
  
  summarise_reference_model(
    fit_genomewide,
    "Genome-wide"
  )
)

# ------------------------------------------------------------
# 15. Export supplementary manuscript tables
# ------------------------------------------------------------

write_csv(
  group_comparisons,
  file.path(
    TABLE_DIR,
    "Table_S04_burden_comparisons.csv"
  )
)

write_csv(
  regression_results,
  file.path(
    TABLE_DIR,
    "Table_S05_regression_models.csv"
  )
)

write_csv(
  count_results,
  file.path(
    TABLE_DIR,
    "Table_S06_count_model_sensitivity.csv"
  )
)

# ------------------------------------------------------------
# 16. Export QC and statistical diagnostics
# ------------------------------------------------------------

write_qc <- function(x, filename) {
  write_csv(x, file.path(QC_DIR, filename))
}

write_qc(
  vif_results,
  "04_variance_inflation_factors.csv"
)

write_qc(
  influence_results,
  "04_gene_influence.csv"
)

write_qc(
  influence_summary,
  "04_influence_summary.csv"
)

write_qc(
  influential_gene_sensitivity,
  "04_influential_gene_sensitivity.csv"
)

write_qc(
  loo_results,
  "04_leave_one_out_all.csv"
)

write_qc(
  loo_summary,
  "04_leave_one_out_summary.csv"
)

write_qc(
  gw_excluded,
  "04_genomewide_exclusions.csv"
)

write_qc(
  genomewide_summary,
  "04_genomewide_score_summary.csv"
)

write_qc(
  score_correlations,
  "04_score_correlations.csv"
)

write_qc(
  reference_models,
  "04_reference_model_summaries.csv"
)

write_qc(
  d %>%
    filter(fitted_log_plof < 0),
  "04_negative_fitted_values.csv"
)

write.csv(
  pearson_matrix,
  file.path(QC_DIR, "04_pearson_correlations.csv")
)

write.csv(
  spearman_matrix,
  file.path(QC_DIR, "04_spearman_correlations.csv")
)

# Save regression diagnostics for reproducibility.

pdf(
  file.path(QC_DIR, "04_regression_diagnostics.pdf"),
  width = 9,
  height = 8
)

for (nm in c("Primary", names(models))) {
  
  par(mfrow = c(2, 2), oma = c(0, 0, 2, 0))
  
  fit <- if (nm == "Primary") {
    fit_primary
  } else {
    models[[nm]]
  }
  
  plot(fit, which = c(1, 2, 3, 5))
  
  mtext(nm, outer = TRUE, font = 2)
}

dev.off()

# ------------------------------------------------------------
# 17. Save authoritative analytical caches
# ------------------------------------------------------------

saveRDS(
  d,
  file.path(CACHE_DIR, "primary_burden_scores.rds")
)

saveRDS(
  gw,
  file.path(CACHE_DIR, "genomewide_burden_scores.rds")
)

saveRDS(
  list(
    primary_model = fit_primary,
    linear_models = models,
    count_models = count_models,
    genomewide_model = fit_genomewide,
    
    group_comparisons = group_comparisons,
    regression_results = regression_results,
    count_results = count_results,
    
    vif_results = vif_results,
    loo_summary = loo_summary,
    
    genomewide_summary = genomewide_summary,
    score_correlations = score_correlations,
    reference_models = reference_models
  ),
  file.path(CACHE_DIR, "04_burden_analysis_results.rds")
)

# ------------------------------------------------------------
# 18. Final validation output
# ------------------------------------------------------------

cat("\nPRIMARY POPULATION\n")
print(d %>% count(group))

cat("\nGROUP COMPARISONS\n")
print(group_comparisons, n = Inf, width = Inf)

cat("\nLINEAR REGRESSION MODELS\n")
print(regression_results, n = Inf, width = Inf)

cat("\nQUASI-POISSON SENSITIVITY\n")
print(count_results, n = Inf, width = Inf)

cat("\nLEAVE-ONE-GENE-OUT STABILITY\n")
print(loo_summary, n = Inf, width = Inf)

cat("\nREFERENCE MODELS\n")
print(reference_models, width = Inf)

cat("\nGENOME-WIDE SCORE DISTRIBUTIONS\n")
print(genomewide_summary, width = Inf)

cat("\nCONTINUOUS SCORE CORRELATIONS\n")
print(score_correlations, width = Inf)

cat("\nMODULE 04: BURDEN ANALYSIS COMPLETE\n")

cat("Tables saved to:", TABLE_DIR, "\n")
cat("Caches saved to:", CACHE_DIR, "\n")
cat("QC outputs saved to:", QC_DIR, "\n")

# END OF SCRIPT
