# Summarize a LeakFit object

Prints a compact console report for a \[LeakFit\] object created by
\[fit_resample()\]. The report lists task/outcome metadata, learners,
total folds, and cross-validated metrics summarized as mean and standard
deviation across completed folds, plus a one-line overview of the
per-fold audit (number of folds with results, train/test sizes and
retained feature counts, as a value or a range). With \`folds = TRUE\`
it prints the per-fold audit table (first five rows) instead.

## Usage

``` r
# S3 method for class 'LeakFit'
summary(object, digits = 3, ..., folds = FALSE)
```

## Arguments

- object:

  A \[LeakFit\] object returned by \[fit_resample()\]. It should contain
  \`metric_summary\` and \`audit\` slots; missing entries result in
  empty sections in the printed report.

- digits:

  Integer scalar. Number of decimal places to print in numeric summary
  tables. Defaults to 3; affects printed output only, not the returned
  data.

- ...:

  Unused. Included for S3 method compatibility; changing these values
  has no effect.

- folds:

  Logical scalar, given by name. If \`TRUE\`, print the first five rows
  of the per-fold audit table (\`object@audit\`) instead of the one-line
  overview. Defaults to \`FALSE\`. The overview leaves out the
  train/test sizes when they are not recorded.

## Value

Invisibly returns \`object@metric_summary\`, a data frame of per-learner
metric means and standard deviations computed across folds. This
function does not recompute metrics.

## Details

This summary is meant for quick sanity checks of the resampling setup
and performance. It does not run leakage diagnostics and will not detect
target leakage, duplicate samples, or batch/study confounding; use
\[audit_leakage()\] or \`summary()\` on a \[LeakAudit\] object for those
checks.

## Examples

``` r
set.seed(1)
df <- data.frame(
  subject = rep(1:6, each = 2),
  outcome = factor(rep(c(0, 1), each = 6)),
  x1 = rnorm(12),
  x2 = rnorm(12)
)
splits <- make_split_plan(
  df,
  outcome = "outcome",
  mode = "subject_grouped",
  group = "subject",
  v = 3,
  stratify = TRUE,
  progress = FALSE
)
custom <- list(
  glm = list(
    fit = function(x, y, task, weights, ...) {
      stats::glm(y ~ ., data = data.frame(y = y, x),
                 family = stats::binomial(), weights = weights)
    },
    predict = function(object, newdata, task, ...) {
      as.numeric(stats::predict(object,
                                newdata = as.data.frame(newdata),
                                type = "response"))
    }
  )
)
fit <- fit_resample(df, outcome = "outcome", splits = splits,
                    learner = "glm", custom_learners = custom,
                    metrics = "auc", seed = 1)
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======================                                               |  33%
  |                                                                            
  |===============================================                       |  67%
  |                                                                            
  |======================================================================| 100%
summary_df <- summary(fit)
#> 
#> ===========================
#>  bioLeak Model Fit Summary
#> ===========================
#> 
#> Task: binomial
#> Outcome: outcome
#> Positive class: 1
#> Learners: glm
#> Total folds: 3
#> Fold status: 3 success, 0 skipped, 0 failed
#> Refit performed: Yes
#> Hash: h73da5e12
#> 
#> Cross-validated metrics (mean ± SD):
#>   learner auc_mean auc_sd auc_ci_lo auc_ci_hi
#> 1     glm    0.417  0.144     -0.15     0.984
#> 
#> Per-fold audit: 3 folds; train 8 / test 4 rows; 2 features
#>   (summary(..., folds = TRUE) prints up to 5 rows of the table)
#> 
summary_df
#>   learner  auc_mean    auc_sd  auc_ci_lo auc_ci_hi
#> 1     glm 0.4166667 0.1443376 -0.1502576 0.9835909
```
