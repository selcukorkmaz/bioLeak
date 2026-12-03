# J7 (JSS revision): summary() of LeakFit and LeakAudit prints less by
# default. summary(fit) gives a one-line per-fold audit overview unless
# folds = TRUE; summary(audit) omits the Mechanism Risk Assessment table
# unless details = TRUE. The full output is unchanged under those arguments.

.j7_fit <- function(n = 40, v = 4, seed = 1) {
  set.seed(seed)
  df <- make_class_df(n)
  splits <- make_split_plan_quiet(df, outcome = "outcome",
                                  mode = "subject_grouped", group = "subject",
                                  v = v, seed = seed)
  fit_resample_quiet(df, outcome = "outcome", splits = splits,
                     learner = "glm", custom_learners = make_custom_learners(),
                     metrics = "auc", refit = FALSE, seed = seed)
}

.j7_audit <- function(leak = FALSE) {
  set.seed(1)
  df <- make_class_df(40)
  if (leak) df$leak <- as.numeric(df$outcome) + rnorm(nrow(df), sd = 0.01)
  splits <- make_split_plan_quiet(df, outcome = "outcome",
                                  mode = "subject_grouped", group = "subject",
                                  v = 4, seed = 1)
  fit <- fit_resample_quiet(df, outcome = "outcome", splits = splits,
                            learner = "glm",
                            custom_learners = make_custom_learners(),
                            metrics = "auc", refit = FALSE, seed = 1)
  xcols <- c("x1", "x2", if (leak) "leak")
  suppressWarnings(suppressMessages(
    audit_leakage(fit, metric = "auc", B = 9, X_ref = df[, xcols],
                  seed = 1)
  ))
}

.j7_out <- function(expr) capture.output(expr)

# ---- LeakFit ---------------------------------------------------------------

test_that("summary(fit) prints a one-line audit overview by default", {
  fit <- .j7_fit()
  out <- .j7_out(summary(fit))
  expect_false(any(grepl("^Audit overview:", out)))
  line <- grep("^Per-fold audit:", out, value = TRUE)
  expect_length(line, 1L)
  a <- fit@audit
  expect_match(line, sprintf("%d folds", length(unique(a$fold))), fixed = TRUE)
  expect_match(line, sprintf("train %d / test %d rows",
                             a$n_train[1], a$n_test[1]), fixed = TRUE)
  expect_true(any(grepl("folds = TRUE", out, fixed = TRUE)))
  expect_true(all(nchar(out) <= 80))
})

test_that("summary(fit, folds = TRUE) prints the per-fold table as before", {
  fit <- .j7_fit()
  full <- .j7_out(summary(fit, folds = TRUE))
  i <- grep("^Audit overview:", full)
  expect_length(i, 1L)
  tab <- capture.output(print(utils::head(fit@audit, 5), row.names = FALSE))
  expect_identical(full[i + seq_along(tab)], tab)
  expect_false(any(grepl("^Per-fold audit:", full)))
  # Everything before the audit section is the same in both modes.
  short <- .j7_out(summary(fit))
  j <- grep("^Per-fold audit:", short)
  expect_identical(short[seq_len(j - 1L)], full[seq_len(i - 1L)])
})

test_that("summary(fit) returns the metric summary in both modes", {
  fit <- .j7_fit()
  r1 <- NULL; r2 <- NULL
  invisible(capture.output(r1 <- summary(fit)))
  invisible(capture.output(r2 <- summary(fit, folds = TRUE)))
  expect_identical(r1, fit@metric_summary)
  expect_identical(r2, fit@metric_summary)
})

test_that("audit overview shows ranges when fold sizes differ", {
  fit <- .j7_fit(n = 23, v = 3, seed = 2)
  a <- fit@audit
  skip_if(length(unique(a$n_train)) < 2L, "fixture gave equal fold sizes")
  line <- grep("^Per-fold audit:", .j7_out(summary(fit)), value = TRUE)
  expect_match(line, sprintf("train %d-%d", min(a$n_train), max(a$n_train)),
               fixed = TRUE)
})

test_that("audit overview counts folds, not learner rows, and handles NA features", {
  fit <- .j7_fit()
  a <- fit@audit
  a2 <- rbind(a, transform(a, learner = "other"))
  a2$features_final <- NA_integer_
  fit@audit <- a2
  line <- grep("^Per-fold audit:", .j7_out(summary(fit)), value = TRUE)
  expect_match(line, sprintf("%d folds", length(unique(a$fold))), fixed = TRUE)
  expect_match(line, "features not recorded", fixed = TRUE)
})

test_that("a single-fold audit is described without a range", {
  fit <- .j7_fit()
  fit@audit <- fit@audit[1, , drop = FALSE]
  line <- grep("^Per-fold audit:", .j7_out(summary(fit)), value = TRUE)
  expect_match(line, "^Per-fold audit: 1 fold;")
})

test_that("an empty audit reads the same in both modes", {
  fit <- .j7_fit()
  fit@audit <- fit@audit[0, , drop = FALSE]
  expect_true(any(grepl("No audit information stored.",
                        .j7_out(summary(fit)), fixed = TRUE)))
  expect_identical(.j7_out(summary(fit)), .j7_out(summary(fit, folds = TRUE)))
})

test_that("audit overview prints large counts in fixed notation", {
  line <- .summary_fit_audit_line(data.frame(
    fold = 1:3, n_train = c(200000L, 200000L, 300000L), n_test = 100000L,
    features_final = 1e6))
  expect_match(line, "train 200000-300000 / test 100000 rows; 1000000 features",
               fixed = TRUE)
})

test_that("audit overview ignores NA fold ids and reads factor counts by label", {
  line <- .summary_fit_audit_line(data.frame(
    fold = c(1, 2, NA, NA), n_train = factor(c(300, 290, 310, 300)),
    n_test = 10, features_final = factor(c(50, 50, 7, 7))))
  expect_match(line, "^Per-fold audit: 2 folds;")
  expect_match(line, "train 290-310 / test 10 rows; 7-50 features", fixed = TRUE)
})

test_that("audit overview omits train/test sizes when they are not recorded", {
  fit <- .j7_fit()
  fit@audit$n_test <- NA
  line <- grep("^Per-fold audit:", .j7_out(summary(fit)), value = TRUE)
  expect_false(grepl("train", line, fixed = TRUE))
  expect_match(line, "^Per-fold audit: 4 folds; \\d+ features$")
})

test_that("audit overview uses singular forms for one fold and one feature", {
  line <- .summary_fit_audit_line(data.frame(fold = 1L, n_train = 9L,
                                             n_test = 3L, features_final = 1L))
  expect_identical(line, "Per-fold audit: 1 fold; train 9 / test 3 rows; 1 feature")
})

test_that("the fit hint does not promise more rows than the table has", {
  out <- .j7_out(summary(.j7_fit()))
  expect_true(any(grepl("folds = TRUE) prints up to 5 rows", out, fixed = TRUE)))
})

test_that("show() points to summary() without calling it the full report", {
  fit <- .j7_fit()
  audit <- .j7_audit()
  for (o in list(fit, audit)) {
    out <- capture.output(show(o))
    expect_true(any(out == "Use summary(<obj>) for the diagnostic report."))
    expect_false(any(grepl("full diagnostic report", out, fixed = TRUE)))
  }
})

test_that("new arguments do not change partial or positional matching", {
  fit <- .j7_fit()
  audit <- .j7_audit()
  # `d` and positional arguments keep meaning `digits`, as before J7.
  expect_identical(.j7_out(summary(audit, d = 5)),
                   .j7_out(summary(audit, digits = 5)))
  expect_identical(.j7_out(summary(audit, 5, TRUE)),
                   .j7_out(summary(audit, digits = 5)))
  expect_identical(.j7_out(summary(fit, 5, TRUE)),
                   .j7_out(summary(fit, digits = 5)))
  expect_identical(.j7_out(summary(fit, d = 5)),
                   .j7_out(summary(fit, digits = 5)))
})

test_that("audit overview copes with absent count columns", {
  a <- data.frame(fold = 1:3, n_train = 30L, n_test = 10L, features_final = 4L)
  expect_identical(.summary_fit_audit_line(a[, c("fold", "n_train", "features_final")]),
                   "Per-fold audit: 3 folds; 4 features")
  expect_identical(.summary_fit_audit_line(a[, c("fold", "n_train", "n_test")]),
                   "Per-fold audit: 3 folds; train 30 / test 10 rows; features not recorded")
})

test_that("summary(fit) rejects a non-logical folds argument", {
  fit <- .j7_fit()
  expect_error(summary(fit, folds = "yes"), class = "bioLeak_input_error")
  expect_error(summary(fit, folds = NA), class = "bioLeak_input_error")
  expect_error(summary(fit, folds = c(TRUE, FALSE)),
               class = "bioLeak_input_error")
})

# ---- LeakAudit ---------------------------------------------------------------

test_that("summary(audit) omits the mechanism table by default", {
  audit <- .j7_audit()
  out <- .j7_out(summary(audit))
  expect_false(any(grepl("Mechanism Risk Assessment", out)))
  expect_false(any(grepl("non_random_signal", out)))
  expect_true(any(grepl("details = TRUE", out, fixed = TRUE)))
})

test_that("details = TRUE adds only the mechanism table to the default output", {
  audit <- .j7_audit()
  short <- .j7_out(summary(audit))
  full <- .j7_out(summary(audit, details = TRUE))
  i <- grep("^Mechanism Risk Assessment:", full)
  expect_length(i, 1L)
  j <- grep("^Interpretation:", full)
  # Full output minus the table block equals the default minus its hint line.
  hint <- grep("details = TRUE", short, fixed = TRUE)
  expect_identical(full[-seq.int(i, j - 1L)], short[-hint])
  expect_false(any(grepl("details = TRUE", full, fixed = TRUE)))
})

test_that("flagged mechanisms are named in both modes", {
  audit <- .j7_audit(leak = TRUE)
  mech <- audit@info$mechanism_summary
  skip_if_not(isTRUE(mech$flagged[mech$mechanism_class == "proxy_target_leakage"]),
              "fixture did not flag the proxy")
  short <- .j7_out(summary(audit))
  full <- .j7_out(summary(audit, details = TRUE))
  fl_short <- grep("Flagged leakage mechanisms: proxy_target_leakage",
                   short, value = TRUE)
  fl_full <- grep("Flagged leakage mechanisms: proxy_target_leakage",
                  full, value = TRUE)
  expect_length(fl_short, 1L)
  expect_length(fl_full, 1L)
  expect_false(grepl("see Mechanism Risk Assessment", fl_short, fixed = TRUE))
  expect_true(grepl("see Mechanism Risk Assessment", fl_full, fixed = TRUE))
})

test_that("a missing mechanism summary prints nothing by default", {
  audit <- .j7_audit()
  audit@info$mechanism_summary <- NULL
  short <- .j7_out(summary(audit))
  expect_false(any(grepl("Mechanism Risk Assessment", short)))
  expect_false(any(grepl("details = TRUE", short, fixed = TRUE)))
  full <- .j7_out(summary(audit, details = TRUE))
  expect_true(any(grepl("Mechanism Risk Assessment: not available.", full,
                        fixed = TRUE)))
})

test_that("summary(audit) returns the object in both modes", {
  audit <- .j7_audit()
  r1 <- NULL; r2 <- NULL
  invisible(capture.output(r1 <- summary(audit)))
  invisible(capture.output(r2 <- summary(audit, details = TRUE)))
  expect_identical(r1, audit)
  expect_identical(r2, audit)
})

test_that("summary(audit) rejects a non-logical details argument", {
  audit <- .j7_audit()
  expect_error(summary(audit, details = 1), class = "bioLeak_input_error")
  expect_error(summary(audit, details = NA), class = "bioLeak_input_error")
})
