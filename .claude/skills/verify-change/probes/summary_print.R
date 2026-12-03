# Short-by-default summary() output (J7) for LeakFit and LeakAudit.
# Run from the bioLeak package root:
#   Rscript .claude/skills/verify-change/probes/summary_print.R
#
# Contract: the default output equals the full output (folds = TRUE /
# details = TRUE) with one block replaced (fit) or removed (audit; the audit
# default also drops "(see Mechanism Risk Assessment)" and adds a hint); the overview
# line counts distinct folds and reports sizes as a value or a range; flagged
# mechanisms are still named by default; the hint appears only when a
# mechanism table exists.

source(".claude/skills/verify-change/probes/_probe_helpers.R")
load_dev(".")
source("tests/testthat/helper-fixtures.R")

out <- function(expr) capture.output(expr)
cl <- make_custom_learners()
cl2 <- c(cl, list(glm2 = cl$glm))

fit_of <- function(df, outcome, v, repeats = 1, learner = "glm", seed = 1,
                   metric = "auc") {
  s <- make_split_plan_quiet(df, outcome = outcome, mode = "subject_grouped",
                             group = "subject", v = v, repeats = repeats,
                             seed = seed)
  fit_resample_quiet(df, outcome = outcome, splits = s, learner = learner,
                     custom_learners = cl2, metrics = metric, refit = FALSE,
                     seed = seed)
}

set.seed(1)
fits <- list(
  binomial      = fit_of(make_class_df(40), "outcome", v = 4),
  unequal_sizes = fit_of(make_class_df(23), "outcome", v = 3, seed = 2),
  repeats       = fit_of(make_regression_df(30), "y", v = 5, repeats = 2,
                         seed = 3, metric = "rmse"),
  two_learners  = fit_of(make_class_df(40), "outcome", v = 4,
                         learner = c("glm", "glm2"))
)

for (nm in names(fits)) {
  f <- fits[[nm]]; a <- f@audit
  full <- out(summary(f, folds = TRUE)); short <- out(summary(f))
  i <- grep("^Audit overview:", full); j <- grep("^Per-fold audit:", short)
  check("CTRL-SUM-1", length(i) == 1L,
        sprintf("%s: folds = TRUE prints the per-fold table", nm))
  tab_len <- length(capture.output(print(utils::head(a, 5), row.names = FALSE)))
  same <- length(i) == 1L && length(j) == 1L &&
    identical(full[-seq.int(i, i + tab_len)], short[-c(j, j + 1L)])
  check("INV-SUM-1", same,
        sprintf("%s: default = full output with the table replaced by 2 lines", nm))
  k <- length(unique(a$fold))
  rng <- function(x) if (min(x) == max(x)) format(min(x)) else
    paste0(min(x), "-", max(x))
  want <- sprintf("Per-fold audit: %d fold%s; train %s / test %s rows", k,
                  if (k == 1L) "" else "s", rng(a$n_train), rng(a$n_test))
  check("INV-SUM-2", length(j) == 1L && startsWith(short[j], want),
        sprintf("%s: '%s'", nm, if (length(j)) short[j] else "<missing>"))
  check("INV-SUM-3", all(nchar(short[c(j, j + 1L)]) <= 80),
        sprintf("%s: overview lines fit in 80 columns", nm))
}

set.seed(1)
df <- make_class_df(40)
df$leak <- as.numeric(df$outcome) + rnorm(nrow(df), sd = 0.01)
f_clean <- fits$binomial
f_leak <- fit_of(df, "outcome", v = 4)
aud <- function(f, x) suppressWarnings(suppressMessages(
  audit_leakage(f, metric = "auc", B = 9, X_ref = x, seed = 1)))
audits <- list(
  clean = aud(f_clean, make_class_df(40)[, c("x1", "x2")]),
  flagged = aud(f_leak, df[, c("x1", "x2", "leak")])
)
audits$no_mechanism <- audits$clean
audits$no_mechanism@info$mechanism_summary <- NULL

for (nm in names(audits)) {
  a <- audits[[nm]]
  mech <- a@info$mechanism_summary
  has_mech <- is.data.frame(mech) && nrow(mech) > 0
  full <- out(summary(a, details = TRUE)); short <- out(summary(a))
  i <- grep("^Mechanism Risk Assessment", full); j <- grep("^Interpretation:", full)
  hint <- grep("details = TRUE", short, fixed = TRUE)
  check("CTRL-SUM-2", length(i) == 1L,
        sprintf("%s: details = TRUE prints the mechanism block", nm))
  strip_see <- function(x) sub(" (see Mechanism Risk Assessment)", "", x, fixed = TRUE)
  same <- length(i) == 1L &&
    identical(strip_see(full[-seq.int(i, j - 1L)]),
              if (length(hint)) short[-hint] else short)
  check("INV-SUM-4", same,
        sprintf("%s: default = full output without the mechanism block", nm))
  check("INV-SUM-5", identical(length(hint) == 1L, has_mech),
        sprintf("%s: hint printed iff a mechanism table exists (%s)", nm, has_mech))
  if (has_mech) {
    fl <- setdiff(mech$mechanism_class[mech$flagged %in% TRUE], "non_random_signal")
    named <- all(vapply(fl, function(m) any(grepl(m, short, fixed = TRUE)), logical(1)))
    check("INV-SUM-6", named,
          sprintf("%s: flagged mechanisms named by default (%s)", nm,
                  if (length(fl)) paste(fl, collapse = ", ") else "none flagged"))
  }
}
check("CTRL-SUM-3",
      isTRUE(audits$flagged@info$mechanism_summary$flagged[
        audits$flagged@info$mechanism_summary$mechanism_class == "proxy_target_leakage"]),
      "flagged fixture flags proxy_target_leakage")

probe_finish()
