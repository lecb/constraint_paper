
#!/usr/bin/env Rscript

# ============================================================
# MODULE 05: OPTIMAL LOEUF MATCHING
#
# Design A:
#   1:1 LOEUF matching without replacement
#
# Design B:
#   1:1 LOEUF and CDS-length matching without replacement
#
# Both designs:
#   - Maximise the number of eligible matched pairs
#   - Minimise total matching distance
#   - Preserve primary gene classification
#   - Do not use downstream biological outcomes
#
# Optimal assignment implemented in base R.
# No additional matching packages required.
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

# ------------------------------------------------------------
# 1. Paths and fixed matching parameters
# ------------------------------------------------------------

BASE_DIR <- "gnomad_lof_discordance_out/revised"

CACHE_DIR <- file.path(BASE_DIR, "cache")
TABLE_DIR <- file.path(BASE_DIR, "tables")
QC_DIR <- file.path(BASE_DIR, "qc")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

LOEUF_CALIPER <- 0.005
LOG_CDS_CALIPER <- 0.25
TOL <- 1e-10

# ------------------------------------------------------------
# 2. Load validated primary population
# ------------------------------------------------------------

d <- readRDS(
  file.path(
    CACHE_DIR,
    "primary_gene_features.rds"
  )
)

stopifnot(
  nrow(d) == 360,
  !anyDuplicated(d$gene),
  sum(d$is_discordant) == 32,
  sum(!d$is_discordant) == 328,
  
  all(is.finite(d$loeuf)),
  all(is.finite(d$cds_length)),
  all(d$cds_length > 0),
  
  all(is.finite(d$syn_obs)),
  all(d$syn_obs >= 0),
  
  all(is.finite(d$ci_width)),
  all(is.finite(d$n_precision_tx)),
  all(d$n_precision_tx >= 1)
)

d <- d %>%
  mutate(
    log_cds = log(cds_length),
    log_syn = log1p(syn_obs),
    log_n_tx = log1p(n_precision_tx)
  )

# Alphabetical ordering makes tie resolution reproducible.

disc <- d %>%
  filter(is_discordant) %>%
  arrange(gene)

bg <- d %>%
  filter(!is_discordant) %>%
  arrange(gene)

# ------------------------------------------------------------
# 3. Rectangular Hungarian assignment algorithm
#
# Rows: targets
# Columns: candidate assignments
#
# Requirements:
#   - number of columns >= number of rows
#   - finite, non-negative costs
#
# Returns one unique assigned column per row.
# ------------------------------------------------------------

hungarian_assignment <- function(cost) {
  
  cost <- as.matrix(cost)
  
  n <- nrow(cost)
  m <- ncol(cost)
  
  stopifnot(
    n >= 1,
    m >= n,
    all(is.finite(cost)),
    all(cost >= 0)
  )
  
  # Index 1 represents the algorithm's dummy column.
  # Real columns are indexed from 2 to m + 1.
  
  u <- numeric(n)
  v <- numeric(m + 1L)
  
  p <- integer(m + 1L)
  way <- integer(m + 1L)
  
  for (i in seq_len(n)) {
    
    p[1L] <- i
    j0 <- 1L
    
    minv <- rep(Inf, m + 1L)
    used <- rep(FALSE, m + 1L)
    
    repeat {
      
      used[j0] <- TRUE
      i0 <- p[j0]
      
      free_cols <- which(
        !used & seq_along(used) != 1L
      )
      
      stopifnot(length(free_cols) > 0)
      
      cur <- cost[i0, free_cols - 1L] -
        u[i0] -
        v[free_cols]
      
      improve <- cur < minv[free_cols]
      
      if (any(improve)) {
        
        jj <- free_cols[improve]
        
        minv[jj] <- cur[improve]
        way[jj] <- j0
      }
      
      j1 <- free_cols[
        which.min(minv[free_cols])
      ]
      
      delta <- minv[j1]
      
      stopifnot(is.finite(delta))
      
      for (j in which(used)) {
        
        if (p[j] > 0L) {
          u[p[j]] <- u[p[j]] + delta
        }
        
        v[j] <- v[j] - delta
      }
      
      minv[!used] <- minv[!used] - delta
      
      j0 <- j1
      
      if (p[j0] == 0L) {
        break
      }
    }
    
    repeat {
      
      j1 <- way[j0]
      
      p[j0] <- p[j1]
      j0 <- j1
      
      if (j0 == 1L) {
        break
      }
    }
  }
  
  assignment <- integer(n)
  
  for (j in seq.int(2L, m + 1L)) {
    
    if (p[j] > 0L) {
      
      assignment[p[j]] <- j - 1L
    }
  }
  
  stopifnot(
    all(assignment >= 1L),
    all(assignment <= m),
    !anyDuplicated(assignment)
  )
  
  assignment
}

# ------------------------------------------------------------
# 4. Validate assignment algorithm on known examples
# ------------------------------------------------------------

# Example 1:
# Known optimal square assignment has total cost = 5.

test_cost_1 <- matrix(
  c(
    4, 1, 3,
    2, 0, 5,
    3, 2, 2
  ),
  nrow = 3,
  byrow = TRUE
)

test_assignment_1 <- hungarian_assignment(
  test_cost_1
)

stopifnot(
  abs(
    sum(
      test_cost_1[
        cbind(
          seq_len(3),
          test_assignment_1
        )
      ]
    ) - 5
  ) < TOL
)

# Example 2:
# Greedy assignment is suboptimal.
# Optimal rectangular assignment has total cost = 3.

test_cost_2 <- matrix(
  c(
    1, 2, 100,
    1, 100, 100
  ),
  nrow = 2,
  byrow = TRUE
)

test_assignment_2 <- hungarian_assignment(
  test_cost_2
)

stopifnot(
  abs(
    sum(
      test_cost_2[
        cbind(
          seq_len(2),
          test_assignment_2
        )
      ]
    ) - 3
  ) < TOL
)

# Independent brute-force verification on small matrices.

set.seed(42)

for (iteration in seq_len(50)) {
  
  test_cost <- matrix(
    sample(
      0:20,
      size = 12,
      replace = TRUE
    ),
    nrow = 3
  )
  
  candidates <- as.matrix(
    expand.grid(
      seq_len(4),
      seq_len(4),
      seq_len(4)
    )
  )
  
  candidates <- candidates[
    apply(
      candidates,
      1,
      function(x) !anyDuplicated(x)
    ),
    ,
    drop = FALSE
  ]
  
  brute_cost <- min(
    apply(
      candidates,
      1,
      function(x) {
        sum(
          test_cost[
            cbind(seq_len(3), x)
          ]
        )
      }
    )
  )
  
  optimal_assignment <- hungarian_assignment(
    test_cost
  )
  
  optimal_cost <- sum(
    test_cost[
      cbind(
        seq_len(3),
        optimal_assignment
      )
    ]
  )
  
  stopifnot(
    abs(optimal_cost - brute_cost) < TOL
  )
}

cat("\nASSIGNMENT ALGORITHM VALIDATION PASSED\n")

# ------------------------------------------------------------
# 5. Construct matching distance matrices
# ------------------------------------------------------------

dist_loeuf <- abs(
  outer(
    disc$loeuf,
    bg$loeuf,
    FUN = "-"
  )
)

dist_cds <- abs(
  outer(
    disc$log_cds,
    bg$log_cds,
    FUN = "-"
  )
)

rownames(dist_loeuf) <- disc$gene
colnames(dist_loeuf) <- bg$gene

rownames(dist_cds) <- disc$gene
colnames(dist_cds) <- bg$gene

stopifnot(
  all(dim(dist_loeuf) == c(32, 328)),
  all(dim(dist_cds) == c(32, 328)),
  all(is.finite(dist_loeuf)),
  all(is.finite(dist_cds))
)

# Design A: LOEUF only

eligible_a <- dist_loeuf <=
  LOEUF_CALIPER + TOL

# Design B: LOEUF and log CDS length

eligible_b <- (
  dist_loeuf <= LOEUF_CALIPER + TOL
) & (
  dist_cds <= LOG_CDS_CALIPER + TOL
)

# ------------------------------------------------------------
# 6. Maximum cardinality optimal matching
#
# Dummy columns allow unmatched targets.
#
# Eligible distances are scaled to [0, 1].
# The unmatched penalty exceeds the maximum
# possible total eligible matching cost.
#
# This prioritises:
#   1. Maximum number of matched pairs
#   2. Minimum total eligible distance
#
# Ineligible assignments cost more than
# dummy assignments and therefore cannot
# be selected in an optimal solution.
# ------------------------------------------------------------

optimal_match <- function(
    eligible,
    distance,
    design
) {
  
  n_targets <- nrow(eligible)
  n_controls <- ncol(eligible)
  
  stopifnot(
    all(dim(eligible) == dim(distance)),
    all(is.finite(distance)),
    all(distance >= 0)
  )
  
  max_eligible_distance <- if (any(eligible)) {
    
    max(distance[eligible])
    
  } else {
    
    1
  }
  
  if (max_eligible_distance == 0) {
    max_eligible_distance <- 1
  }
  
  unmatched_penalty <- n_targets + 1
  
  forbidden_penalty <- (
    n_targets + 1
  ) * unmatched_penalty
  
  real_cost <- matrix(
    forbidden_penalty,
    nrow = n_targets,
    ncol = n_controls
  )
  
  real_cost[eligible] <-
    distance[eligible] /
    max_eligible_distance
  
  dummy_cost <- matrix(
    unmatched_penalty,
    nrow = n_targets,
    ncol = n_targets
  )
  
  cost <- cbind(
    real_cost,
    dummy_cost
  )
  
  assigned <- hungarian_assignment(cost)
  
  matched <- assigned <= n_controls
  
  target_idx <- which(matched)
  control_idx <- assigned[matched]
  
  if (length(target_idx) > 0) {
    
    stopifnot(
      all(
        eligible[
          cbind(
            target_idx,
            control_idx
          )
        ]
      )
    )
  }
  
  stopifnot(
    !anyDuplicated(target_idx),
    !anyDuplicated(control_idx)
  )
  
  pairs <- tibble(
    design = rep(
      design,
      length(target_idx)
    ),
    
    pair_id = sprintf(
      "%s_%02d",
      design,
      seq_along(target_idx)
    ),
    
    discordant_gene = disc$gene[target_idx],
    background_gene = bg$gene[control_idx],
    
    discordant_transcript =
      disc$transcript[target_idx],
    
    background_transcript =
      bg$transcript[control_idx],
    
    discordant_loeuf =
      disc$loeuf[target_idx],
    
    background_loeuf =
      bg$loeuf[control_idx],
    
    signed_loeuf_difference =
      disc$loeuf[target_idx] -
      bg$loeuf[control_idx],
    
    abs_loeuf_difference =
      dist_loeuf[
        cbind(
          target_idx,
          control_idx
        )
      ],
    
    discordant_cds_length =
      disc$cds_length[target_idx],
    
    background_cds_length =
      bg$cds_length[control_idx],
    
    abs_log_cds_difference =
      dist_cds[
        cbind(
          target_idx,
          control_idx
        )
      ],
    
    cds_length_ratio =
      disc$cds_length[target_idx] /
      bg$cds_length[control_idx],
    
    objective_distance =
      distance[
        cbind(
          target_idx,
          control_idx
        )
      ]
  )
  
  unmatched_idx <- which(!matched)
  
  unmatched <- tibble(
    design = rep(
      design,
      length(unmatched_idx)
    ),
    
    gene = disc$gene[unmatched_idx],
    
    loeuf = disc$loeuf[unmatched_idx],
    
    cds_length = disc$cds_length[
      unmatched_idx
    ],
    
    n_eligible_controls = rowSums(
      eligible
    )[unmatched_idx],
    
    reason = if_else(
      rowSums(eligible)[unmatched_idx] == 0,
      "No eligible control within caliper",
      "Unmatched after optimal assignment"
    )
  )
  
  list(
    pairs = pairs,
    unmatched = unmatched,
    assignment = assigned
  )
}

# ------------------------------------------------------------
# 7. Execute both matching designs
# ------------------------------------------------------------

match_a <- optimal_match(
  eligible = eligible_a,
  distance = dist_loeuf,
  design = "A"
)

match_b <- optimal_match(
  eligible = eligible_b,
  distance = dist_cds,
  design = "B"
)

pairs <- bind_rows(
  match_a$pairs,
  match_b$pairs
)

unmatched <- bind_rows(
  match_a$unmatched,
  match_b$unmatched
)

# ------------------------------------------------------------
# 8. Validate all matching constraints
# ------------------------------------------------------------

for (des in c("A", "B")) {
  
  p <- pairs %>%
    filter(design == des)
  
  um <- unmatched %>%
    filter(design == des)
  
  stopifnot(
    nrow(p) + nrow(um) == 32,
    
    !anyDuplicated(p$discordant_gene),
    !anyDuplicated(p$background_gene),
    
    all(p$discordant_gene %in% disc$gene),
    all(p$background_gene %in% bg$gene),
    
    all(
      p$abs_loeuf_difference <=
        LOEUF_CALIPER + TOL
    ),
    
    setequal(
      c(
        p$discordant_gene,
        um$gene
      ),
      disc$gene
    ),
    
    length(
      intersect(
        p$discordant_gene,
        um$gene
      )
    ) == 0
  )
  
  if (des == "B") {
    
    stopifnot(
      all(
        p$abs_log_cds_difference <=
          LOG_CDS_CALIPER + TOL
      )
    )
  }
}

stopifnot(
  nrow(match_b$pairs) <= nrow(match_a$pairs),
  
  all(
    c("A", "B") %in%
      unmatched$design[
        unmatched$gene == "CIT"
      ]
  )
)

# ------------------------------------------------------------
# 9. Independent maximum-cardinality verification
#
# Augmenting-path bipartite matching verifies
# that no additional eligible pairs could have
# been formed by either optimal assignment.
# ------------------------------------------------------------

maximum_cardinality <- function(eligible) {
  
  eligible <- as.matrix(eligible)
  
  nr <- nrow(eligible)
  nc <- ncol(eligible)
  
  control_owner <- integer(nc)
  
  augment <- function(i) {
    
    for (j in which(eligible[i, ])) {
      
      if (seen[j]) {
        next
      }
      
      seen[j] <<- TRUE
      
      if (
        control_owner[j] == 0L ||
        augment(control_owner[j])
      ) {
        
        control_owner[j] <<- i
        
        return(TRUE)
      }
    }
    
    FALSE
  }
  
  n_matched <- 0L
  
  for (i in seq_len(nr)) {
    
    seen <- rep(FALSE, nc)
    
    if (augment(i)) {
      
      n_matched <- n_matched + 1L
    }
  }
  
  n_matched
}

max_a <- maximum_cardinality(eligible_a)
max_b <- maximum_cardinality(eligible_b)

stopifnot(
  nrow(match_a$pairs) == max_a,
  nrow(match_b$pairs) == max_b
)

cat("\nMAXIMUM-CARDINALITY VALIDATION PASSED\n")

# ------------------------------------------------------------
# 10. Long-format authoritative matched membership
#
# One row per gene per matching design.
# Each pair contains exactly two genes.
# ------------------------------------------------------------

membership <- bind_rows(
  
  pairs %>%
    transmute(
      design,
      pair_id,
      gene = discordant_gene,
      partner_gene = background_gene,
      is_discordant = TRUE,
      group = "Discordant"
    ),
  
  pairs %>%
    transmute(
      design,
      pair_id,
      gene = background_gene,
      partner_gene = discordant_gene,
      is_discordant = FALSE,
      group = "Background"
    )
  
) %>%
  
  arrange(
    design,
    pair_id,
    desc(is_discordant)
  )

pair_counts <- membership %>%
  count(
    design,
    pair_id,
    name = "n_members"
  )

stopifnot(
  all(pair_counts$n_members == 2),
  
  !anyDuplicated(
    membership[c("design", "gene")]
  )
)

# ------------------------------------------------------------
# 11. Matching feasibility by target gene
# ------------------------------------------------------------

feasibility <- tibble(
  gene = disc$gene,
  
  loeuf = disc$loeuf,
  
  cds_length = disc$cds_length,
  
  nearest_loeuf_distance = apply(
    dist_loeuf,
    1,
    min
  ),
  
  n_eligible_A = rowSums(
    eligible_a
  ),
  
  n_eligible_B = rowSums(
    eligible_b
  ),
  
  matched_A =
    disc$gene %in%
    match_a$pairs$discordant_gene,
  
  matched_B =
    disc$gene %in%
    match_b$pairs$discordant_gene
)

# ------------------------------------------------------------
# 12. Covariate balance
#
# All standardised mean differences use
# the SAME original pooled SD denominator.
#
# This ensures direct comparison of
# pre- and post-matching balance.
# ------------------------------------------------------------

balance_metrics <- c(
  "loeuf",
  "log_cds",
  "log_syn",
  "ci_width",
  "log_n_tx"
)

reference_sd <- vapply(
  
  balance_metrics,
  
  function(metric) {
    
    sqrt(
      (
        var(disc[[metric]]) +
          var(bg[[metric]])
      ) / 2
    )
  },
  
  numeric(1)
)

stopifnot(
  all(is.finite(reference_sd)),
  all(reference_sd > 0)
)

calculate_balance <- function(
    target_genes,
    control_genes,
    stage,
    design
) {
  
  x <- d %>%
    filter(gene %in% target_genes)
  
  y <- d %>%
    filter(gene %in% control_genes)
  
  stopifnot(
    nrow(x) > 0,
    nrow(y) > 0,
    all(x$is_discordant),
    all(!y$is_discordant)
  )
  
  bind_rows(
    
    lapply(
      balance_metrics,
      function(metric) {
        
        xmean <- mean(x[[metric]])
        ymean <- mean(y[[metric]])
        
        smd <- (
          xmean - ymean
        ) / reference_sd[[metric]]
        
        tibble(
          design = design,
          stage = stage,
          covariate = metric,
          
          n_discordant = nrow(x),
          n_background = nrow(y),
          
          mean_discordant = xmean,
          mean_background = ymean,
          
          reference_pooled_sd =
            reference_sd[[metric]],
          
          SMD = smd,
          
          absolute_SMD = abs(smd),
          
          below_0_1 =
            abs(smd) < 0.1
        )
      }
    )
  )
}

balance <- calculate_balance(
  target_genes = disc$gene,
  control_genes = bg$gene,
  stage = "Unmatched primary population",
  design = "Unmatched"
)

for (des in c("A", "B")) {
  
  p <- pairs %>%
    filter(design == des)
  
  if (nrow(p) > 0) {
    
    # Retained target genes compared with
    # the original full control pool.
    
    balance <- bind_rows(
      
      balance,
      
      calculate_balance(
        target_genes = p$discordant_gene,
        control_genes = bg$gene,
        stage = "Retained targets before matching",
        design = des
      ),
      
      calculate_balance(
        target_genes = p$discordant_gene,
        control_genes = p$background_gene,
        stage = "After matching",
        design = des
      )
    )
  }
}

# ------------------------------------------------------------
# 13. Matching summary
# ------------------------------------------------------------

matching_summary <- bind_rows(
  
  lapply(
    c("A", "B"),
    function(des) {
      
      p <- pairs %>%
        filter(design == des)
      
      tibble(
        design = des,
        
        n_discordant_original = 32,
        
        n_pairs = nrow(p),
        
        n_unmatched = 32 - nrow(p),
        
        n_unique_controls = n_distinct(
          p$background_gene
        ),
        
        n_exact_loeuf = sum(
          p$abs_loeuf_difference < TOL
        ),
        
        median_loeuf_distance =
          median(p$abs_loeuf_difference),
        
        max_loeuf_distance =
          if (nrow(p) > 0) {
            max(p$abs_loeuf_difference)
          } else {
            NA_real_
          },
        
        total_objective_distance =
          sum(p$objective_distance),
        
        median_abs_log_cds_difference =
          median(p$abs_log_cds_difference),
        
        max_abs_log_cds_difference =
          if (nrow(p) > 0) {
            max(p$abs_log_cds_difference)
          } else {
            NA_real_
          },
        
        maximum_cardinality =
          if (des == "A") max_a else max_b
      )
    }
  )
)

# ------------------------------------------------------------
# 14. Export permanent tables
# ------------------------------------------------------------

write_csv(
  pairs,
  file.path(
    TABLE_DIR,
    "Table_S07_loeuf_matched_genes.csv"
  )
)

write_csv(
  balance,
  file.path(
    TABLE_DIR,
    "Table_S08_loeuf_matching_balance.csv"
  )
)

# ------------------------------------------------------------
# 15. Export QC files
# ------------------------------------------------------------

write_csv(
  unmatched,
  file.path(
    QC_DIR,
    "05_unmatched_discordant_genes.csv"
  )
)

write_csv(
  matching_summary,
  file.path(
    QC_DIR,
    "05_matching_summary.csv"
  )
)

write_csv(
  feasibility,
  file.path(
    QC_DIR,
    "05_matching_feasibility.csv"
  )
)

write_csv(
  membership,
  file.path(
    QC_DIR,
    "05_matched_membership.csv"
  )
)

# ------------------------------------------------------------
# 16. Save authoritative analytical caches
# ------------------------------------------------------------

saveRDS(
  membership,
  file.path(
    CACHE_DIR,
    "loeuf_matched_membership.rds"
  )
)

saveRDS(
  list(
    parameters = list(
      loeuf_caliper = LOEUF_CALIPER,
      log_cds_caliper = LOG_CDS_CALIPER,
      
      ratio = "1:1",
      replacement = FALSE,
      
      objective_A = "Absolute LOEUF distance",
      
      objective_B =
        "Absolute log CDS distance"
    ),
    
    pairs = pairs,
    
    membership = membership,
    
    unmatched = unmatched,
    
    balance = balance,
    
    matching_summary = matching_summary,
    
    feasibility = feasibility,
    
    reference_sd = reference_sd
  ),
  
  file.path(
    CACHE_DIR,
    "05_loeuf_matching_results.rds"
  )
)

# ------------------------------------------------------------
# 17. Final console validation
# ------------------------------------------------------------

cat("\n============================================\n")
cat("MODULE 05: OPTIMAL MATCHING RESULTS\n")
cat("============================================\n")

cat("\nCHECK 1: MATCHING SUMMARY\n")

print(
  matching_summary,
  n = Inf,
  width = Inf
)

cat("\nCHECK 2: UNMATCHED DISCORDANT GENES\n")

print(
  unmatched,
  n = Inf,
  width = Inf
)

cat("\nCHECK 3: MATCHING FEASIBILITY\n")

print(
  feasibility,
  n = Inf,
  width = Inf
)

cat("\nCHECK 4: COVARIATE BALANCE\n")

balance %>%
  select(
    design,
    stage,
    covariate,
    n_discordant,
    n_background,
    SMD,
    absolute_SMD,
    below_0_1
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

cat("\nCHECK 5: ALL MATCHED PAIRS\n")

pairs %>%
  select(
    design,
    pair_id,
    discordant_gene,
    background_gene,
    discordant_loeuf,
    background_loeuf,
    abs_loeuf_difference,
    abs_log_cds_difference,
    cds_length_ratio
  ) %>%
  print(
    n = Inf,
    width = Inf
  )

cat("\nCHECK 6: SAVED FILES\n")

expected_files <- c(
  
  file.path(
    TABLE_DIR,
    "Table_S07_loeuf_matched_genes.csv"
  ),
  
  file.path(
    TABLE_DIR,
    "Table_S08_loeuf_matching_balance.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_unmatched_discordant_genes.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_matching_summary.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_matching_feasibility.csv"
  ),
  
  file.path(
    QC_DIR,
    "05_matched_membership.csv"
  ),
  
  file.path(
    CACHE_DIR,
    "loeuf_matched_membership.rds"
  ),
  
  file.path(
    CACHE_DIR,
    "05_loeuf_matching_results.rds"
  )
)

stopifnot(
  all(file.exists(expected_files))
)

print(
  tibble(
    file = expected_files,
    exists = file.exists(expected_files)
  ),
  n = Inf,
  width = Inf
)

cat("\n============================================\n")
cat("MODULE 05 MATCHING SUCCESSFULLY COMPLETED\n")
cat("============================================\n")

# END OF SCRIPT
