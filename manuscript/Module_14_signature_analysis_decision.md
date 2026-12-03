# Module 14: Quantitative signature of discordance

## Status

Historical analysis audited and retired from the revised manuscript.

## Historical implementation

Script: `scripts/core/10_LAS_model_from_trunc_position_table.R`

Script MD5: a96c480d97e8158357e1b6fcaa2435dc

The historical analysis compared sites-only and
position-only logistic regression models with a
combined burden-position elastic-net model.

The historical input dataset and model outputs
were unavailable at the identified paths.

## Reasons for retirement

- Observed variant burden overlaps with information
  used to define discordance.
- Cross-validation does not resolve this conceptual
  dependence between predictors and outcome definition.
- Raw positional IQR is sensitive to observed variant count.
- Historical imputation preceded cross-validation.
- Historical ROC direction was selected automatically.
- Baseline and combined models used different estimators.
- Historical numerical results could not be independently
  reproduced from surviving analytical resources.

## Revised analytical decision

No replacement classifier or composite signature was fitted.

The individual burden and positional analyses in
Modules 04-07 provide direct characterisation of
the relevant features without requiring a predictive model.

The remaining variant-context analyses are retained.

Historical scripts are preserved for provenance but
are not part of the revised analytical workflow.

The historical quantitative signature Methods and
Results sections, figure and legend are retired.

Discussion, Abstract and Conclusion reconciliation
is deferred until final manuscript review.

## Outputs

- New models fitted: 0
- New statistical tests: 0
- New figures: 0
- New supplementary tables: 0
- Figure/table register entries added: 0

Existing register entries: 166

Register MD5: 907df8716d3be762e10eeb72704ae0c9
