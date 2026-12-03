# audit_leakage(): permutation gap, batch association, target scan, duplicates, trail ----

.cosine_sim_block <- function(A, B = NULL) {
  if (is.null(B)) B <- A
  A <- as.matrix(A); B <- as.matrix(B)
  An <- sqrt(rowSums(A * A)); Bn <- sqrt(rowSums(B * B))
  S <- A %*% t(B)
  S / (An %o% Bn + 1e-12)
}

# Row-normalize (L2) to allow cosine distance via Euclidean NN
.row_l2_normalize <- function(M) {
  M <- as.matrix(M)
  nrm <- sqrt(rowSums(M * M))
  nrm[nrm == 0] <- 1
  M / nrm
}

.row_center <- function(M) {
  M <- as.matrix(M)
  mu <- rowMeans(M, na.rm = TRUE)
  sweep(M, 1, mu, "-")
}

# Safe chi^2 with Cramer's V
.chisq_assoc <- function(tab) {
  if (is.null(tab) || length(tab) == 0) {
    return(list(stat = NA_real_, df = NA_integer_, pval = NA_real_, cramer_v = NA_real_))
  }
  if (!is.null(dim(tab))) {
    row_sums <- rowSums(tab)
    col_sums <- colSums(tab)
    if (any(row_sums == 0) || any(col_sums == 0)) {
      tab <- tab[row_sums > 0, col_sums > 0, drop = FALSE]
    }
  }
  if (any(dim(tab) < 2) || sum(tab) == 0) {
    return(list(stat = NA_real_, df = NA_integer_, pval = NA_real_, cramer_v = NA_real_))
  }
  cs <- suppressWarnings(stats::chisq.test(tab))
  n <- sum(tab)
  v <- sqrt(unname(cs$statistic) / (n * (min(dim(tab)) - 1)))
  list(stat = unname(cs$statistic), df = unname(cs$parameter),
       pval = unname(cs$p.value), cramer_v = as.numeric(v))
}

.chisq_assoc_soft <- function(tab) {
  if (any(dim(tab) < 2) || sum(tab) == 0) {
    return(list(stat = NA_real_, df = NA_integer_, pval = NA_real_, cramer_v = NA_real_))
  }
  cs <- suppressWarnings(stats::chisq.test(tab))
  n <- sum(tab)
  v <- sqrt(unname(cs$statistic) / (n * (min(dim(tab)) - 1)))
  list(stat = unname(cs$statistic), df = unname(cs$parameter),
       pval = unname(cs$p.value), cramer_v = as.numeric(v))
}

# Expected number of near-duplicate pairs under a no-duplicate null (JSS
# review, L3.4). Null rows come from a Gaussian copula fitted to the data:
# each column is turned into normal scores, rows with the scores' covariance
# are drawn (rows of G %*% Z / sqrt(n - 1), G standard normal), and each
# column is mapped back through the data's empirical quantiles (interpolated
# for columns without ties; observed values for columns with ties, so chance
# ties are kept). Null rows share the features' marginal distributions and
# rank dependence, but no row copies another. They pass through the same
# feature-space transform and rule as the data. With m = min(n, 1000) null
# rows, the chance rate per pair is scaled to the pairs in scope: all pairs,
# or the train/test pairs of the split (fraction from 20000 random pairs).
# RNG state is restored.
.dup_null_expected <- function(X_cent, to_space, find_candidates, cross_fold_fn,
                               scope, reps, seed) {
  n <- nrow(X_cent)
  m <- min(n, 1000L)
  old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  set.seed(seed + 7919L)
  Z <- apply(X_cent, 2, function(x) stats::qnorm(rank(x, ties.method = "average") / (n + 1)))
  Z <- sweep(Z, 2, colMeans(Z), "-")
  z_sd <- apply(Z, 2, stats::sd)
  z_sd[!is.finite(z_sd) | z_sd == 0] <- 1
  tied <- apply(X_cent, 2, anyDuplicated) > 0
  X_sorted <- apply(X_cent, 2, sort)
  # empirical quantiles of every column at once: type 7 (interpolated) for
  # columns without ties, type 1 (observed values) for columns with ties;
  # same values as stats::quantile(), without a loop over columns
  to_margins <- function(Z0) {
    U <- stats::pnorm(sweep(Z0, 2, z_sd, "/"))
    cols <- rep(seq_len(ncol(U)), each = nrow(U))
    h <- (n - 1) * U + 1
    lo <- pmin(floor(h), n)
    hi <- pmin(lo + 1, n)
    v7 <- X_sorted[cbind(as.vector(lo), cols)] +
      (as.vector(h) - as.vector(lo)) *
      (X_sorted[cbind(as.vector(hi), cols)] - X_sorted[cbind(as.vector(lo), cols)])
    j1 <- pmax(1, ceiling(n * U - 1e-9))
    v1 <- X_sorted[cbind(as.vector(j1), cols)]
    out <- ifelse(rep(tied, each = nrow(U)), v1, v7)
    matrix(out, nrow(U), ncol(U))
  }
  counts <- vapply(seq_len(reps), function(r) {
    G <- matrix(stats::rnorm(m * n), m, n)
    X0 <- to_margins((G %*% Z) / sqrt(n - 1))
    cp <- find_candidates(to_space(X0))
    if (is.null(cp)) 0 else nrow(cp)
  }, numeric(1))
  frac <- 1
  if (identical(scope, "train_test")) {
    n_s <- 20000L
    si <- sample.int(n, n_s, replace = TRUE)
    sj <- sample.int(n, n_s, replace = TRUE)
    ok <- si != sj
    cf <- cross_fold_fn(data.frame(i = pmin(si[ok], sj[ok]), j = pmax(si[ok], sj[ok])))
    frac <- if (length(cf) && !all(is.na(cf))) mean(cf %in% TRUE) else NA_real_
  }
  rate <- mean(counts) / (m * (m - 1) / 2)
  data.frame(scope = scope, observed = NA_integer_,
             expected = rate * frac * n * (n - 1) / 2, enrichment = NA_real_,
             null_rows = m, reps = reps, stringsAsFactors = FALSE)
}

# Batch x outcome association (JSS review, L1.2). Classification outcomes:
# chi-square test of the batch x class table, effect size Cramer's V.
# Regression: Kruskal-Wallis test of the outcome across batches, effect size
# epsilon^2 = H / (n - 1). Survival outcomes are not tested (NA).
# `outcome_effect_min` is the "small effect" bound used by the
# confounding_alignment rule (V >= 0.1, epsilon^2 >= 0.01).
# Rows of one subject are not independent (CLAUDE.md section 3; testing rows
# gave a 68-74% false-alarm rate with repeated rows per subject). The test
# runs on the plan's own independent units (`unit`): each unit counts once,
# with its most frequent batch and its majority class (or mean outcome)
# ("units"). This is valid whenever the plan's units are independent, which
# the split itself assumes. When batch varies within units, within-unit
# association is not tested (a within-unit permutation assumed exchangeable
# rows and gave false alarms with time-ordered visits); the row-level effect
# size is reported as `within_unit_effect`. Without `unit`, rows are the
# units ("rows"), or the test is skipped when `dependent_rows` ("not_tested":
# time-series rows without a group are autocorrelated). See the L1.2
# contract in dev/jss-revision/TRACKER.md.
.batch_outcome_assoc <- function(batch, y, task, unit = NULL, dependent_rows = FALSE,
                                 seed = 1L) {
  na_row <- data.frame(outcome_test = NA_character_, outcome_stat = NA_real_,
                       outcome_df = NA_real_, outcome_pval = NA_real_,
                       outcome_effect = NA_real_, outcome_effect_min = NA_real_,
                       outcome_n = NA_integer_, outcome_method = NA_character_,
                       within_unit_effect = NA_real_, stringsAsFactors = FALSE)
  if (identical(task, "survival") || inherits(y, "Surv")) {
    na_row$outcome_method <- "not_tested_survival"
    return(na_row)
  }
  if (is.null(batch) || is.null(y) || length(batch) != length(y)) {
    return(na_row)
  }
  has_unit <- !is.null(unit) && length(unit) == length(y)
  if (!has_unit && isTRUE(dependent_rows)) {
    na_row$outcome_method <- "not_tested"
    return(na_row)
  }
  regression <- identical(task, "gaussian") ||
    (is.numeric(y) && !identical(task, "binomial") && !identical(task, "multiclass"))
  test_of <- function(b, yy) {
    b <- as.factor(as.character(b))
    if (nlevels(b) < 2L || length(unique(yy)) < 2L) return(NULL)
    if (regression) {
      kw <- suppressWarnings(stats::kruskal.test(as.numeric(yy), b))
      h <- unname(kw$statistic)
      return(list(test = "kruskal", stat = h, df = unname(kw$parameter),
                  p = unname(kw$p.value), effect = h / (length(yy) - 1), effect_min = 0.01))
    }
    cs <- .chisq_assoc(table(b, as.factor(as.character(yy))))
    if (!is.finite(cs$pval)) return(NULL)
    list(test = "chisq", stat = cs$stat, df = cs$df, p = cs$pval,
         effect = cs$cramer_v, effect_min = 0.1)
  }
  ok <- !is.na(batch) & !is.na(y)
  if (has_unit) ok <- ok & !is.na(unit)
  b_ok <- as.character(batch[ok])
  y_ok <- y[ok]
  method <- "rows"
  within <- NA_real_
  if (has_unit) {
    method <- "units"
    u <- as.character(unit[ok])
    if (any(tapply(b_ok, u, function(v) length(unique(v))) > 1L)) {
      r_row <- test_of(b_ok, y_ok)
      within <- if (is.null(r_row)) NA_real_ else r_row$effect
    }
    # most frequent value; ties broken at random, separately for batch and
    # class (a fixed tie rule tied both to unit size and gave a 0.25 null
    # rejection rate with 1-2 samples per subject). RNG state is restored.
    old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    set.seed(seed)
    mode_of <- function(v) {
      tv <- table(as.character(v))
      top <- names(tv)[tv == max(tv)]
      if (length(top) == 1L) top else top[sample.int(length(top), 1L)]
    }
    b_ok <- vapply(split(b_ok, u), mode_of, character(1))
    y_ok <- if (regression) {
      vapply(split(as.numeric(y_ok), u), mean, numeric(1))
    } else {
      vapply(split(y_ok, u), mode_of, character(1))
    }
  }
  r <- test_of(b_ok, y_ok)
  if (is.null(r)) {
    na_row$outcome_test <- if (regression) "kruskal" else "chisq"
    na_row$outcome_method <- method
    na_row$outcome_n <- length(y_ok)
    na_row$within_unit_effect <- within
    return(na_row)
  }
  data.frame(outcome_test = r$test, outcome_stat = r$stat, outcome_df = r$df,
             outcome_pval = r$p, outcome_effect = r$effect,
             outcome_effect_min = r$effect_min, outcome_n = length(y_ok),
             outcome_method = method, within_unit_effect = within,
             stringsAsFactors = FALSE)
}

# Share of test rows, per repeat, whose batch level also occurs among that
# fold's training rows (JSS review, L1.3: condition (ii) for confounding).
# `batch_row` holds the batch of every split row; NULL when unknown.
.batch_span <- function(folds, batch_row, resolve_test, resolve_train) {
  if (is.null(batch_row) || !length(folds)) return(NULL)
  rows <- lapply(folds, function(z) {
    te <- resolve_test(z)
    tr <- resolve_train(z, te)
    bt <- batch_row[te]
    bt <- bt[!is.na(bt)]
    btr <- unique(batch_row[tr])
    btr <- btr[!is.na(btr)]
    c(repeat_id = as.integer(z$repeat_id %||% 1L), n_test = length(bt),
      n_span = sum(bt %in% btr))
  })
  m <- do.call(rbind, rows)
  agg <- stats::aggregate(cbind(n_test, n_span) ~ repeat_id, data = as.data.frame(m), FUN = sum)
  agg$span_frac <- ifelse(agg$n_test > 0, agg$n_span / agg$n_test, NA_real_)
  agg
}

# Oriented rank AUC for a 0/1 outcome (1 = positive class); delegates to the
# shared .auc_binary() so the target scans use the same orientation as the
# performance metric.
.auc_rank <- function(x, y01) {
  y01 <- as.numeric(y01)
  ok <- is.finite(as.numeric(x)) & y01 %in% c(0, 1)
  .auc_binary(factor(y01[ok], levels = c(0, 1)), as.numeric(x)[ok])
}

# Holm adjustment over the finite p-values; NA entries stay NA and do not
# count towards the family size.
.holm_adjust <- function(p) {
  p <- as.numeric(p)
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  if (any(ok)) out[ok] <- stats::p.adjust(p[ok], method = "holm")
  out
}

.cor_pval <- function(r, n) {
  if (!is.finite(r) || is.na(r) || n < 3L) return(NA_real_)
  if (abs(r) >= 1) return(0)
  tval <- r * sqrt((n - 2) / (1 - r^2))
  2 * stats::pt(-abs(tval), df = n - 2)
}

# Column whose units the permutation nulls keep together: the subject/group
# axis of subject_grouped plans, of combined plans (their primary axis) and of
# time_series plans with a group.
.audit_unit_group_col <- function(info, mode) {
  col <- switch(mode %||% "",
    subject_grouped = info$group,
    combined = info$group %||% info$primary_axis$col,
    time_series = info$group,
    NULL)
  if (is.null(col) || !length(col) || is.na(col[[1]]) || !nzchar(col[[1]])) NULL else col[[1]]
}

# Independent unit of a plan for the batch-outcome test (L1.2 contract): the
# recorded group in any mode; for combined plans a constraint axis of type
# "subject" before the primary axis; otherwise the design's unit column.
.audit_independent_unit_col <- function(info, mode) {
  ok_col <- function(col) !is.null(col) && length(col) && !is.na(col[[1]]) && nzchar(col[[1]])
  if (ok_col(info$group)) return(info$group[[1]])
  axes <- info$constraints %||% list()
  for (ax in axes) {
    if (identical(ax$type, "subject") && ok_col(ax$col)) return(ax$col[[1]])
  }
  .audit_unit_group_col(info, mode)
}

.bio_leakage_taxonomy <- function() {
  data.frame(
    mechanism_class = c(
      "non_random_signal",
      "confounding_alignment",
      "proxy_target_leakage",
      "duplicate_overlap",
      "temporal_lookahead"
    ),
    evidence_slot = c(
      "permutation_gap",
      "batch_assoc",
      "target_assoc",
      "duplicates",
      "duplicates"
    ),
    primary_statistics = c(
      "gap,p_value",
      "outcome_pval_adj,outcome_effect,span_frac",
      "score,p_value,p_value_adj",
      "similarity,cross_fold",
      "cross_fold,time-aware split"
    ),
    description = c(
      "Model signal exceeds permutation null.",
      "Batch/study is associated with the outcome and shared by training and test rows.",
      "Predictor-outcome association indicates potential target proxy leakage.",
      "Near-duplicate samples bridge train/test partitions.",
      "Similarity links violate temporal ordering constraints."
    ),
    stringsAsFactors = FALSE
  )
}

.bio_mechanism_summary <- function(perm_df, batch_df, target_df, dup_df, split_mode = NA_character_) {
  out <- list()

  perm_gap <- if (!is.null(perm_df) && nrow(perm_df)) perm_df$gap[[1]] else NA_real_
  perm_p <- if (!is.null(perm_df) && nrow(perm_df)) perm_df$p_value[[1]] else NA_real_
  out[[length(out) + 1L]] <- data.frame(
    mechanism_class = "non_random_signal",
    flagged = is.finite(perm_p) && perm_p <= 0.05 && is.finite(perm_gap) && perm_gap > 0,
    evidence = "permutation_gap",
    statistic = perm_gap,
    p_value = perm_p,
    stringsAsFactors = FALSE
  )

  # Confounding needs both conditions (JSS review, L1.3): (i) batch is
  # associated with the outcome (Holm-adjusted p <= 0.05 across batch
  # columns, with at least a small effect: Cramer's V >= 0.1 or
  # epsilon^2 >= 0.01) and (ii) the batch spans train and test (some test row
  # shares its batch with that fold's training rows). Blocked designs
  # (leave-batch-out, leave-study-out) fail (ii) and are never flagged. The
  # fold x batch table does not enter the rule.
  batch_p <- NA_real_
  batch_v <- NA_real_
  batch_flag <- FALSE
  if (!is.null(batch_df) && nrow(batch_df) &&
      all(c("outcome_pval_adj", "outcome_effect", "span_frac") %in% names(batch_df))) {
    spans <- is.finite(batch_df$span_frac) & batch_df$span_frac > 0
    p_adj <- ifelse(spans, batch_df$outcome_pval_adj, NA_real_)
    eff <- ifelse(spans, batch_df$outcome_effect, NA_real_)
    eff_min <- batch_df$outcome_effect_min %||% rep(0.1, nrow(batch_df))
    batch_p <- suppressWarnings(min(p_adj, na.rm = TRUE))
    batch_v <- suppressWarnings(max(eff, na.rm = TRUE))
    batch_flag <- any(is.finite(p_adj) & p_adj <= 0.05 & is.finite(eff) & eff >= eff_min)
  }
  if (!is.finite(batch_p)) batch_p <- NA_real_
  if (!is.finite(batch_v)) batch_v <- NA_real_
  out[[length(out) + 1L]] <- data.frame(
    mechanism_class = "confounding_alignment",
    flagged = batch_flag,
    evidence = "batch_assoc",
    statistic = batch_v,
    p_value = batch_p,
    stringsAsFactors = FALSE
  )

  proxy_flag <- FALSE
  proxy_stat <- NA_real_
  proxy_p <- NA_real_
  if (!is.null(target_df) && nrow(target_df)) {
    if ("flag_fdr" %in% names(target_df) && any(target_df$flag_fdr %in% TRUE, na.rm = TRUE)) {
      proxy_flag <- TRUE
    } else if ("flag" %in% names(target_df) && any(target_df$flag %in% TRUE, na.rm = TRUE)) {
      proxy_flag <- TRUE
    }
    if ("score" %in% names(target_df)) {
      proxy_stat <- suppressWarnings(max(target_df$score, na.rm = TRUE))
      if (!is.finite(proxy_stat)) proxy_stat <- NA_real_
    }
    p_col <- if ("p_value_adj" %in% names(target_df)) "p_value_adj" else if ("p_value" %in% names(target_df)) "p_value" else NULL
    if (!is.null(p_col)) {
      proxy_p <- suppressWarnings(min(target_df[[p_col]], na.rm = TRUE))
      if (!is.finite(proxy_p)) proxy_p <- NA_real_
    }
  }
  out[[length(out) + 1L]] <- data.frame(
    mechanism_class = "proxy_target_leakage",
    flagged = proxy_flag,
    evidence = "target_assoc",
    statistic = proxy_stat,
    p_value = proxy_p,
    stringsAsFactors = FALSE
  )

  dup_sim <- NA_real_
  dup_flag <- FALSE
  dup_cols <- c("sim", "cos_sim", "pearson")
  if (!is.null(dup_df) && nrow(dup_df)) {
    sim_col <- dup_cols[dup_cols %in% names(dup_df)]
    if (length(sim_col)) {
      dup_sim <- suppressWarnings(max(dup_df[[sim_col[[1]]]], na.rm = TRUE))
      if (!is.finite(dup_sim)) dup_sim <- NA_real_
    }
    # Only flag as leakage when cross-fold duplicates exist
    if ("cross_fold" %in% names(dup_df)) {
      dup_flag <- any(dup_df$cross_fold %in% TRUE, na.rm = TRUE)
    } else {
      dup_flag <- TRUE
    }
  }
  out[[length(out) + 1L]] <- data.frame(
    mechanism_class = "duplicate_overlap",
    flagged = dup_flag,
    evidence = "duplicates",
    statistic = dup_sim,
    p_value = NA_real_,
    stringsAsFactors = FALSE
  )

  lookahead_flag <- FALSE
  if (identical(split_mode, "time_series") && !is.null(dup_df) && nrow(dup_df) &&
      "cross_fold" %in% names(dup_df)) {
    lookahead_flag <- any(dup_df$cross_fold %in% TRUE, na.rm = TRUE)
  }
  out[[length(out) + 1L]] <- data.frame(
    mechanism_class = "temporal_lookahead",
    flagged = lookahead_flag,
    evidence = "duplicates",
    statistic = NA_real_,
    p_value = NA_real_,
    stringsAsFactors = FALSE
  )

  do.call(rbind, out)
}

.align_by_ids <- function(X, ids_chr, sample_ids = NULL, warn = TRUE, strict_align = FALSE) {
  if (is.null(X) || (!is.data.frame(X) && !is.matrix(X))) return(NULL)
  rn <- rownames(X)
  if (!is.null(rn) && all(ids_chr %in% rn)) {
    return(X[ids_chr, , drop = FALSE])
  }
  if (!is.null(sample_ids) && length(sample_ids) == nrow(X)) {
    idx <- match(ids_chr, as.character(sample_ids))
    if (all(!is.na(idx))) return(X[idx, , drop = FALSE])
  }
  ids_int <- suppressWarnings(as.integer(ids_chr))
  if (all(!is.na(ids_int)) && max(ids_int, na.rm = TRUE) <= nrow(X)) {
    return(X[ids_int, , drop = FALSE])
  }
  if (nrow(X) == length(ids_chr)) {
    if (isTRUE(strict_align)) {
      stop("X_ref rownames do not match prediction ids and strict_align = TRUE; ",
           "provide matching row names or a 'row_id' column.", call. = FALSE)
    }
    if (warn) {
      warning("X_ref rownames do not match prediction ids; assuming row order aligns to predictions.",
              call. = FALSE)
    }
    return(X)
  }
  if (warn) warning("X_ref not aligned to predictions; target leakage scan skipped.", call. = FALSE)
  NULL
}

.target_assoc_scan <- function(X, y, task, positive_class = NULL, threshold = 0.9) {
  if (is.null(X) || is.null(y)) return(data.frame())
  if (!is.data.frame(X) && !is.matrix(X)) return(data.frame())
  is_df <- is.data.frame(X)
  if (is_df) {
    n_rows <- nrow(X)
    n_cols <- ncol(X)
    col_names <- colnames(X)
    get_col <- function(j) X[[j]]
  } else {
    X_mat <- as.matrix(X)
    n_rows <- nrow(X_mat)
    n_cols <- ncol(X_mat)
    col_names <- colnames(X_mat)
    get_col <- function(j) X_mat[, j]
  }
  if (!n_rows || !n_cols) return(data.frame())
  if (length(y) != n_rows) {
    warning("X_ref rows do not match outcome length; target leakage scan skipped.", call. = FALSE)
    return(data.frame())
  }

  if (is.null(col_names)) {
    col_names <- paste0("feature_", seq_len(n_cols))
  }

  y01 <- NULL
  y_num <- NULL
  y_fac <- NULL
  if (task == "survival") {
    warning("Target leakage scan is not available for survival outcomes.", call. = FALSE)
    return(data.frame())
  }
  if (task == "binomial") {
    y01 <- y
    if (is.factor(y01)) {
      y01 <- droplevels(y01)
      if (!is.null(positive_class)) {
        pos_chr <- as.character(positive_class)
        if (pos_chr %in% levels(y01) && !identical(levels(y01)[2], pos_chr)) {
          y01 <- factor(y01, levels = c(setdiff(levels(y01), pos_chr), pos_chr))
        }
      }
      y01 <- as.numeric(y01) - 1
    } else if (is.logical(y01)) {
      y01 <- as.numeric(y01)
    } else {
      y01 <- as.numeric(y01)
      uniq <- sort(unique(y01[is.finite(y01)]))
      if (length(uniq) == 2 && !all(uniq %in% c(0, 1))) {
        y01 <- as.numeric(factor(y01, levels = uniq)) - 1
      }
    }
  } else if (task == "multiclass") {
    y_fac <- as.factor(y)
  } else {
    y_num <- as.numeric(y)
  }

  results <- lapply(seq_len(n_cols), function(j) {
    x <- get_col(j)
    if (inherits(x, c("Date", "POSIXct", "POSIXt"))) {
      x <- as.numeric(x)
    }
    is_cat <- is.factor(x) || is.character(x)

    if (is_cat) {
      x_fac <- as.factor(x)
      if (task == "binomial") {
        ok <- !is.na(x_fac) & !is.na(y01)
        x_ok <- droplevels(x_fac[ok])
        y_ok <- y01[ok]
        if (length(x_ok) < 2L || length(unique(x_ok)) < 2L || length(unique(y_ok)) < 2L) {
          return(NULL)
        }
        tab <- table(x_ok, y_ok)
        assoc <- .chisq_assoc_soft(tab)
        data.frame(
          feature = col_names[j],
          type = "categorical",
          metric = "cramer_v",
          value = assoc$cramer_v,
          score = assoc$cramer_v,
          p_value = assoc$pval,
          n = length(y_ok),
          n_levels = nlevels(x_ok),
          stringsAsFactors = FALSE
        )
      } else if (task == "multiclass") {
        ok <- !is.na(x_fac) & !is.na(y_fac)
        x_ok <- droplevels(x_fac[ok])
        y_ok <- droplevels(y_fac[ok])
        if (length(x_ok) < 2L || length(unique(x_ok)) < 2L || length(unique(y_ok)) < 2L) {
          return(NULL)
        }
        tab <- table(x_ok, y_ok)
        assoc <- .chisq_assoc_soft(tab)
        data.frame(
          feature = col_names[j],
          type = "categorical",
          metric = "cramer_v",
          value = assoc$cramer_v,
          score = assoc$cramer_v,
          p_value = assoc$pval,
          n = length(y_ok),
          n_levels = nlevels(x_ok),
          stringsAsFactors = FALSE
        )
      } else {
        ok <- !is.na(x_fac) & is.finite(y_num)
        x_ok <- droplevels(x_fac[ok])
        y_ok <- y_num[ok]
        if (length(y_ok) < 3L || nlevels(x_ok) < 2L) return(NULL)
        fit <- try(stats::lm(y_ok ~ x_ok), silent = TRUE)
        if (inherits(fit, "try-error")) return(NULL)
        an <- stats::anova(fit)
        ss_total <- sum(an$`Sum Sq`, na.rm = TRUE)
        eta_sq <- if (is.finite(ss_total) && ss_total > 0) an$`Sum Sq`[1] / ss_total else NA_real_
        p_val <- an$`Pr(>F)`[1]
        data.frame(
          feature = col_names[j],
          type = "categorical",
          metric = "eta_sq",
          value = eta_sq,
          score = eta_sq,
          p_value = p_val,
          n = length(y_ok),
          n_levels = nlevels(x_ok),
          stringsAsFactors = FALSE
        )
      }
    } else {
      x_num <- as.numeric(x)
      if (task == "binomial") {
        ok <- is.finite(x_num) & !is.na(y01)
        x_ok <- x_num[ok]
        y_ok <- y01[ok]
        if (length(x_ok) < 3L || length(unique(y_ok)) < 2L) return(NULL)
        if (stats::sd(x_ok) == 0) return(NULL)
        auc <- .auc_rank(x_ok, y_ok)
        score <- if (is.na(auc)) NA_real_ else abs(auc - 0.5) * 2
        p_val <- tryCatch(
          stats::wilcox.test(x_ok[y_ok == 1], x_ok[y_ok == 0], exact = FALSE)$p.value,
          error = function(e) NA_real_
        )
        data.frame(
          feature = col_names[j],
          type = "numeric",
          metric = "auc",
          value = auc,
          score = score,
          p_value = p_val,
          n = length(y_ok),
          n_levels = NA_integer_,
          stringsAsFactors = FALSE
        )
      } else if (task == "multiclass") {
        ok <- is.finite(x_num) & !is.na(y_fac)
        x_ok <- x_num[ok]
        y_ok <- droplevels(y_fac[ok])
        if (length(x_ok) < 3L || length(unique(y_ok)) < 2L) return(NULL)
        if (stats::sd(x_ok) == 0) return(NULL)
        fit <- try(stats::lm(x_ok ~ y_ok), silent = TRUE)
        if (inherits(fit, "try-error")) return(NULL)
        an <- stats::anova(fit)
        ss_total <- sum(an$`Sum Sq`, na.rm = TRUE)
        eta_sq <- if (is.finite(ss_total) && ss_total > 0) an$`Sum Sq`[1] / ss_total else NA_real_
        p_val <- an$`Pr(>F)`[1]
        data.frame(
          feature = col_names[j],
          type = "numeric",
          metric = "eta_sq",
          value = eta_sq,
          score = eta_sq,
          p_value = p_val,
          n = length(y_ok),
          n_levels = nlevels(y_ok),
          stringsAsFactors = FALSE
        )
      } else {
        ok <- is.finite(x_num) & is.finite(y_num)
        x_ok <- x_num[ok]
        y_ok <- y_num[ok]
        if (length(x_ok) < 3L) return(NULL)
        if (stats::sd(x_ok) == 0 || stats::sd(y_ok) == 0) return(NULL)
        r <- stats::cor(x_ok, y_ok)
        p_val <- .cor_pval(r, length(x_ok))
        data.frame(
          feature = col_names[j],
          type = "numeric",
          metric = "cor",
          value = r,
          score = abs(r),
          p_value = p_val,
          n = length(y_ok),
          n_levels = NA_integer_,
          stringsAsFactors = FALSE
        )
      }
    }
  })

  results <- results[!vapply(results, is.null, logical(1))]
  if (!length(results)) return(data.frame())
  out <- do.call(rbind, results)
  out$flag <- !is.na(out$score) & out$score >= threshold
  out <- out[order(out$score, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.target_scan_prepare_matrix <- function(X) {
  if (is.null(X) || (!is.data.frame(X) && !is.matrix(X))) return(NULL)
  X_mat <- if (is.data.frame(X)) {
    mm <- try(stats::model.matrix(~ . - 1, data = X), silent = TRUE)
    if (inherits(mm, "try-error")) return(NULL)
    mm
  } else {
    as.matrix(X)
  }
  if (!nrow(X_mat) || !ncol(X_mat)) return(NULL)
  storage.mode(X_mat) <- "numeric"
  for (j in seq_len(ncol(X_mat))) {
    col <- X_mat[, j]
    med <- stats::median(col, na.rm = TRUE)
    if (!is.finite(med)) med <- 0
    col[is.na(col)] <- med
    X_mat[, j] <- col
  }
  sdv <- vapply(seq_len(ncol(X_mat)), function(j) {
    stats::sd(X_mat[, j], na.rm = TRUE)
  }, numeric(1))
  keep <- is.finite(sdv) & sdv > 0
  X_mat <- X_mat[, keep, drop = FALSE]
  if (!ncol(X_mat)) return(NULL)
  X_mat
}

.target_scan_multivariate <- function(X, y, task, splits, folds, coldata, seed, B,
                                      max_components = 10L, interactions = TRUE,
                                      positive_class = NULL, permute_outcome = NULL) {
  if (is.null(X) || is.null(y)) return(data.frame())
  if (!task %in% c("binomial", "gaussian")) return(data.frame())
  X_mat <- .target_scan_prepare_matrix(X)
  if (is.null(X_mat)) return(data.frame())
  if (length(y) != nrow(X_mat)) return(data.frame())

  if (isTRUE(splits@info$compact) && identical(splits@mode, "time_series") && is.null(coldata)) {
    warning("time_series compact splits require coldata for multivariate target scan; skipping.",
            call. = FALSE)
    return(data.frame())
  }

  max_components <- as.integer(max_components)
  if (!is.finite(max_components) || max_components < 1L) return(data.frame())
  n <- nrow(X_mat)
  k <- min(max_components, n - 1L, ncol(X_mat))
  if (!is.finite(k) || k < 1L) return(data.frame())

  X_scaled <- scale(X_mat, center = TRUE, scale = TRUE)
  pc <- try(stats::prcomp(X_scaled, center = FALSE, scale. = FALSE, rank. = k), silent = TRUE)
  if (inherits(pc, "try-error") || is.null(pc$x)) return(data.frame())
  k_eff <- ncol(pc$x)
  if (!is.finite(k_eff) || k_eff < 1L) return(data.frame())
  X_design <- pc$x[, seq_len(k_eff), drop = FALSE]
  colnames(X_design) <- paste0("PC", seq_len(ncol(X_design)))

  n_interactions <- 0L
  if (isTRUE(interactions) && ncol(X_design) >= 2L) {
    k_int <- min(5L, ncol(X_design))
    comb <- utils::combn(k_int, 2)
    int_mat <- matrix(NA_real_, nrow = n, ncol = ncol(comb))
    colnames(int_mat) <- apply(comb, 2, function(idx) {
      paste0("PC", idx[1], "_x_PC", idx[2])
    })
    for (j in seq_len(ncol(comb))) {
      int_mat[, j] <- X_design[, comb[1, j]] * X_design[, comb[2, j]]
    }
    X_design <- cbind(X_design, int_mat)
    n_interactions <- ncol(int_mat)
  }

  score_for_y <- function(y_vec) {
    if (identical(task, "binomial")) {
      y_fac <- if (is.factor(y_vec)) droplevels(y_vec) else factor(y_vec)
      if (nlevels(y_fac) < 2L) {
        return(list(score = NA_real_, value = NA_real_, n_obs = 0L, metric = "auc"))
      }
      pos <- positive_class
      if (is.null(pos) || !as.character(pos) %in% levels(y_fac)) {
        pos <- levels(y_fac)[2]
      }
      y01 <- as.numeric(y_fac == pos)
    } else {
      y_num <- as.numeric(y_vec)
    }

    preds <- rep(NA_real_, n)
    for (i in seq_along(folds)) {
      fold_full <- try(.bio_resolve_fold_indices(splits, folds[[i]], n = n, data = coldata),
                       silent = TRUE)
      if (inherits(fold_full, "try-error")) next
      tr <- fold_full$train
      te <- fold_full$test
      if (!length(tr) || !length(te)) next
      if (identical(task, "binomial")) {
        y_tr <- y01[tr]
        ok_tr <- which(!is.na(y_tr))
        if (length(ok_tr) < 2L) next
        y_tr <- y_tr[ok_tr]
        if (length(unique(y_tr)) < 2L) next
        df_tr <- data.frame(y = y_tr, X_design[tr[ok_tr], , drop = FALSE], check.names = FALSE)
        fit <- suppressWarnings(
          try(stats::glm(y ~ ., data = df_tr, family = stats::binomial()), silent = TRUE)
        )
        if (inherits(fit, "try-error")) next
        df_te <- as.data.frame(X_design[te, , drop = FALSE], check.names = FALSE)
        pr <- try(stats::predict(fit, newdata = df_te, type = "response"), silent = TRUE)
        if (inherits(pr, "try-error")) next
        preds[te] <- as.numeric(pr)
      } else {
        y_tr <- y_num[tr]
        ok_tr <- which(is.finite(y_tr))
        if (length(ok_tr) < 2L) next
        df_tr <- data.frame(y = y_tr[ok_tr], X_design[tr[ok_tr], , drop = FALSE], check.names = FALSE)
        fit <- try(stats::lm(y ~ ., data = df_tr), silent = TRUE)
        if (inherits(fit, "try-error")) next
        df_te <- as.data.frame(X_design[te, , drop = FALSE], check.names = FALSE)
        pr <- try(stats::predict(fit, newdata = df_te), silent = TRUE)
        if (inherits(pr, "try-error")) next
        preds[te] <- as.numeric(pr)
      }
    }

    if (identical(task, "binomial")) {
      ok <- is.finite(preds) & !is.na(y01)
      if (sum(ok) < 3L) {
        return(list(score = NA_real_, value = NA_real_, n_obs = sum(ok), metric = "auc"))
      }
      auc <- .auc_rank(preds[ok], y01[ok])
      score <- if (is.na(auc)) NA_real_ else abs(auc - 0.5) * 2
      return(list(score = score, value = auc, n_obs = sum(ok), metric = "auc"))
    }
    ok <- is.finite(preds) & is.finite(y_num)
    if (sum(ok) < 3L) {
      return(list(score = NA_real_, value = NA_real_, n_obs = sum(ok), metric = "cor"))
    }
    r <- stats::cor(preds[ok], y_num[ok])
    list(score = abs(r), value = r, n_obs = sum(ok), metric = "cor")
  }

  obs <- score_for_y(y)
  perm_scores <- numeric(0)
  if (is.finite(B) && B >= 1L) {
    perm_scores <- vapply(seq_len(B), function(b) {
      set.seed(seed + b)
      y_perm <- if (!is.null(permute_outcome)) permute_outcome(b) else sample(y)
      if (length(y_perm) != length(y)) return(NA_real_)
      score_for_y(y_perm)$score
    }, numeric(1))
  }
  pval <- NA_real_
  if (is.finite(obs$score) && length(perm_scores) && any(is.finite(perm_scores))) {
    finite_perm <- is.finite(perm_scores)
    pval <- (1 + sum(perm_scores[finite_perm] >= obs$score)) / (1 + sum(finite_perm))
  }

  data.frame(
    scan = "multivariate",
    metric = obs$metric,
    value = obs$value,
    score = obs$score,
    p_value = pval,
    n = obs$n_obs,
    n_features = ncol(X_mat),
    n_components = k_eff,
    n_interactions = n_interactions,
    n_perm = length(perm_scores),
    stringsAsFactors = FALSE
  )
}

# Compute metric from predictions
.metric_value <- function(metric, task, truth, pred, pred_df = NULL) {
  if (task == "survival") {
    if (!inherits(truth, "Surv") && !is.null(pred_df)) {
      if (!requireNamespace("survival", quietly = TRUE)) return(NA_real_)
      if (all(c("truth_time", "truth_event") %in% names(pred_df))) {
        truth <- survival::Surv(pred_df$truth_time, pred_df$truth_event)
      } else if (all(c("time", "status") %in% names(pred_df))) {
        truth <- survival::Surv(pred_df$time, pred_df$status)
      }
    }
  }
  if (metric == "rmse") {
    return(sqrt(mean((as.numeric(truth) - pred)^2)))
  }
  if (metric == "accuracy" && task %in% c("binomial", "multiclass")) {
    pred_class <- if (!is.null(pred_df) && "pred_class" %in% names(pred_df)) {
      pred_df$pred_class
    } else if (is.factor(pred) || is.character(pred)) {
      pred
    } else {
      if (task == "binomial") {
        if (is.factor(truth)) {
          factor(ifelse(pred >= 0.5, levels(truth)[2], levels(truth)[1]),
                 levels = levels(truth))
        } else {
          ifelse(pred >= 0.5, 1, 0)
        }
      } else {
        pred
      }
    }
    return(.multiclass_accuracy(truth, pred_class))
  }
  if (metric == "macro_f1" && task == "multiclass") {
    pred_class <- if (!is.null(pred_df) && "pred_class" %in% names(pred_df)) {
      pred_df$pred_class
    } else {
      pred
    }
    return(.multiclass_macro_f1(truth, pred_class))
  }
  if (metric == "log_loss" && task == "multiclass") {
    prob <- NULL
    if (!is.null(pred_df)) {
      prob_cols <- grep("^\\.pred_", names(pred_df), value = TRUE)
      if (length(prob_cols)) {
        prob <- as.matrix(pred_df[, prob_cols, drop = FALSE])
      }
    }
    return(.multiclass_log_loss(truth, prob))
  }
  if (metric == "log_loss" && task == "binomial") {
    yb <- if (is.factor(truth)) as.numeric(truth) - 1 else as.numeric(truth)
    p <- pmin(pmax(as.numeric(pred), 1e-15), 1 - 1e-15)
    return(-mean(yb * log(p) + (1 - yb) * log(1 - p), na.rm = TRUE))
  }
  if (metric == "auc") {
    return(.auc_binary(truth, pred))
  }
  if (metric == "pr_auc") {
    if (requireNamespace("PRROC", quietly = TRUE)) {
      yb <- if (is.factor(truth)) as.numeric(truth) - 1 else truth
      pr <- PRROC::pr.curve(scores.class0 = pred[yb == 1],
                            scores.class1 = pred[yb == 0], curve = FALSE)
      return(pr$auc.integral)
    }
    return(NA_real_)
  }
  if (metric == "cindex") {
    if (task == "survival") {
      return(.cindex_survival(pred, truth))
    }
    return(.cindex_pairwise(pred, truth))
  }
  NA_real_
}

#' Audit leakage and confounding
#'
#' @description
#' Computes a post-hoc leakage audit for a resampled model fit. The audit
#' (1) runs a permutation-gap test comparing observed cross-validated
#' performance to a label-permutation null (by default refitting when data
#' are available; otherwise using fixed predictions),
#' (2) tests whether the outcome differs between batches or studies (one
#' observation per independent unit), describes how batches are spread over
#' folds, and flags confounding only when an associated batch is shared by
#' training and test rows,
#' (3) scans features for unusually strong outcome proxies, and (4) flags
#' duplicate or near-duplicate samples in a reference feature matrix.
#'
#' The returned [LeakAudit] summarizes these diagnostics. It relies on the
#' stored predictions, splits, and optional metadata; it does not refit models
#' unless `perm_refit = TRUE` (or `perm_refit = "auto"` with a valid
#' `perm_refit_spec`). Results are conditional on the chosen metric
#' and supplied metadata/features and should be interpreted as diagnostics,
#' not proof of leakage or its absence.
#'
#' @param fit A [LeakFit] object from [fit_resample()] containing cross-validated
#'   predictions and split metadata. If predictions include learner IDs for
#'   multiple models, you must supply `learner` to select one; if learner IDs are
#'   absent, the audit uses all predictions and may mix learners.
#' @param metric Character scalar. One of `"auc"`, `"pr_auc"`, `"accuracy"`,
#'   `"macro_f1"`, `"log_loss"`, `"rmse"`, or `"cindex"`. Defaults to `"auc"`.
#'   This controls the observed performance
#'   statistic, the permutation null, and the sign of the reported gap.
#' @param B Integer scalar. Number of permutations used to build the null
#'   distribution (default 200). Larger values reduce Monte Carlo error but
#'   increase runtime.
#' @param perm_stratify Logical scalar or `"auto"`. If TRUE, refit-based
#'   permutations (`perm_refit = TRUE`) are stratified (factor levels; numeric
#'   outcomes are binned into quantiles when enough non-missing values are
#'   available). If FALSE, no stratification is used. Defaults to FALSE.
#'   Stratification only applies when `coldata` supplies the outcome. It has no
#'   effect on fixed-prediction permutations (`perm_refit = FALSE`), which
#'   shuffle labels across the whole dataset (see `perm_mode`); a warning is
#'   raised if it is set there.
#'   It is also ignored, with a warning, for \code{batch_blocked} and
#'   \code{study_loocv} refit nulls, which permute within each batch or study:
#'   stratifying those by the outcome would leave every label in place.
#' @param perm_refit Logical scalar or `"auto"`. If FALSE, permutations keep
#'   predictions fixed and shuffle labels (association test). If TRUE, each
#'   permutation refits the model on permuted outcomes using `perm_refit_spec`.
#'   Refit-based permutations are slower but better approximate a full null
#'   distribution. The default is `"auto"`, which refits only when
#'   `perm_refit_spec` is provided and `B` is less than or equal to
#'   `perm_refit_auto_max`; otherwise it falls back to fixed-prediction
#'   permutations. A refit costs `B` x (number of folds) model fits; a
#'   message reports this number when `"auto"` refits and says when it
#'   falls back.
#' @param perm_refit_auto_max Integer scalar. Maximum `B` allowed for
#'   `perm_refit = "auto"` to trigger refitting. Defaults to 200.
#' @param perm_refit_spec List of inputs used when `perm_refit = TRUE`.
#'   Required elements: `x` (data used for fitting) and `learner` (parsnip
#'   model_spec, workflow, or legacy learner). Optional elements: `outcome`
#'   (defaults to `fit@outcome`), `preprocess`, `learner_args`,
#'   `custom_learners`, `class_weights`, `positive_class`, `parallel`, and
#'   `id_cols` (defaults to the `id_cols` used by [fit_resample()]).
#'   Survival outcomes are not supported for refit-based permutations.
#' @param perm_mode Optional character scalar to override the permutation mode
#'   used for restricted shuffles. One of `"subject_grouped"`, `"batch_blocked"`,
#'   `"study_loocv"`, or `"time_series"`. Defaults to the split metadata when
#'   available (including rsample-derived modes). Restricted shuffles are used
#'   by refit-based permutations and by the multivariate target scan. The
#'   fixed-prediction permutation gap shuffles labels across the whole dataset
#'   at the level of samples (all copies of a sample from repeated CV share one
#'   label); for `"subject_grouped"` (and `"combined"` with a group axis) whole
#'   subjects swap label vectors with subjects of the same size, and a subject
#'   with no same-size partner is shuffled within itself, which keeps the
#'   class balance exact (a warning says when few subjects can be exchanged);
#'   for `"time_series"` labels move in time blocks (`time_block`,
#'   `block_len`). The multivariate scan, which refits on each permutation,
#'   uses the subject-level scheme for grouped designs and the restricted
#'   permutation of refit audits otherwise.
#' @param time_block Character scalar, `"circular"` or `"stationary"`. Controls
#'   block permutation for `time_series` splits; ignored for other split modes
#'   and by the fixed-prediction permutation gap (a warning is raised if it is
#'   supplied with `perm_refit = FALSE`). Default is `"circular"`.
#' @param block_len Integer scalar or NULL. Block length for time-series
#'   permutations. NULL selects `max(5, floor(0.1 * fold_size))`. Larger values
#'   preserve more temporal structure and yield a more conservative null.
#'   Like `time_block`, it applies only to restricted (refit) permutations.
#' @param include_z Logical scalar. If TRUE (default), include the z-score for the
#'   permutation gap when a standard error is available; if FALSE, `z` is NA.
#' @param ci_method Character scalar, `"if"` or `"bootstrap"`. Controls how the
#'   standard error and confidence interval for the permutation gap are estimated.
#'   Default is `"if"`. `"if"` uses an influence-function estimate when available; `"bootstrap"`
#'   resamples permutation values `boot_B` times. Failed estimates yield NA.
#' @param boot_B Integer scalar. Number of bootstrap resamples when
#'   `ci_method = "bootstrap"` (default 400). Larger values are more stable but slower.
#' @param parallel Logical scalar. If TRUE and `future.apply` is available,
#'   permutations run in parallel. Results should match sequential execution.
#'   Default is FALSE.
#' @param seed Integer scalar. Random seed used for permutations and bootstrap
#'   resampling; changing it changes the randomization but not the observed metric.
#'   Default is 1.
#' @param return_perm Logical scalar. If TRUE (default), stores the permutation
#'   distribution in `audit@perm_values`. Set FALSE to reduce memory use.
#' @param batch_cols Character vector. Names of `coldata` batch/study columns
#'   to test for association with the outcome and with fold assignment (see
#'   `batch_assoc` in Details). If NULL, defaults to any of
#'   `"batch"`, `"plate"`, `"center"`, `"site"`, `"study"` found in `coldata`.
#'   Changing this controls which batch tests appear in `batch_assoc`.
#' @param coldata Optional data.frame of sample-level metadata. Rows must align
#'   to prediction ids via row names, a `row_id` column, or row order. Used to
#'   build restricted permutations (when the outcome column is present), compute
#'   batch associations, and supply outcomes for target scans. If NULL, uses
#'   `fit@splits@info$coldata` when available. If alignment fails, restricted
#'   permutations are disabled with a warning.
#' @param X_ref Optional numeric matrix/data.frame (samples x features). Used for
#'   duplicate detection and the target leakage scan. If NULL, uses
#'   `fit@info$X_ref` when available. Rows must align to sample ids (split order)
#'   via row names, a `row_id` column, or row order; misalignment disables these
#'   checks.
#' @param target_scan Logical scalar. If TRUE (default), computes per-feature
#'   outcome associations on `X_ref` and flags proxy features; if FALSE, or if
#'   `X_ref`/outcomes are unavailable, `target_assoc` is empty. Not available
#'   for survival outcomes.
#' @param target_scan_multivariate Logical scalar. If TRUE (default), fits a simple
#'   multivariate/interaction model on `X_ref` using the stored splits and
#'   reports a permutation-based score/p-value. This is slower and only
#'   implemented for binomial and gaussian tasks.
#' @param target_scan_multivariate_B Integer scalar. Number of permutations for
#'   the multivariate scan (default 100). Larger values stabilize the p-value.
#' @param target_scan_multivariate_components Integer scalar. Maximum number of
#'   principal components used in the multivariate scan (default 10).
#' @param target_scan_multivariate_interactions Logical scalar. If TRUE (default),
#'   adds pairwise interactions among the top components in the multivariate scan.
#' @param target_threshold Numeric scalar in (0,1). Threshold applied to the
#'   association score used to flag proxy features. Higher values are stricter.
#'   Default is 0.9.
#' @param target_p_adjust Character scalar. Multiple-testing correction method
#'   applied to finite `target_assoc$p_value` values. One of `"none"` (default),
#'   `"BH"`, `"BY"`, `"holm"`, or `"bonferroni"`. Adds columns
#'   `p_value_adj` and `flag_fdr` to `target_assoc`.
#' @param target_alpha Numeric scalar in (0,1). Significance level used for
#'   `flag_fdr` when `target_p_adjust != "none"`. Default is 0.05.
#' @param feature_space Character scalar, `"raw"` or `"rank"`. If `"rank"`,
#'   each row of `X_ref` is rank-transformed before similarity calculations.
#'   This affects duplicate detection only. Default is `"raw"`.
#' @param sim_method Character scalar, `"cosine"` or `"pearson"`. Similarity
#'   metric for duplicate detection. `"pearson"` row-centers before cosine.
#'   Default is `"cosine"`.
#' @param sim_threshold Numeric scalar in (0,1). Similarity cutoff for reporting
#'   duplicate pairs (default 0.995). Higher values yield fewer pairs.
#' @param nn_k Integer scalar. For larger datasets (`n > 500` or
#'   `n * p > 1.5e6`) with `RANN` installed, checks only the nearest `nn_k`
#'   neighbors per row, so some pairs above `sim_threshold` can be missed. Larger values
#'   increase sensitivity but slow the search. Ignored when full comparisons are used.
#'   Default is 50.
#' @param max_pairs Integer scalar. Maximum number of duplicate pairs returned.
#'   If more pairs are found, only the most similar are kept. This does not
#'   affect permutation results. Default is 5000.
#' @param duplicate_scope Character scalar. One of `"train_test"` (default) or
#'   `"all"`. `"train_test"` retains only near-duplicate pairs that appear in
#'   train vs test in at least one repeat; `"all"` reports all near-duplicate
#'   pairs in `X_ref` regardless of fold assignment.
#' @param duplicate_null_reps Integer scalar. Number of null draws used to
#'   estimate how many pairs would pass the duplicate rule by chance (stored
#'   in `info$duplicate_null`, see Details). `0` skips the estimate. Default
#'   is 3.
#' @param learner Optional character scalar. When predictions include multiple
#'   learner IDs, selects the learner to audit. If NULL and multiple learners
#'   are present, the function errors; if predictions lack learner IDs, this
#'   argument is ignored with a warning. Default is NULL.
#' @param strict_align Logical scalar. If TRUE, errors instead of warning when
#'   \code{X_ref} or \code{coldata} cannot be aligned to predictions by row
#'   names or IDs and would otherwise fall back to row-order matching. Default
#'   is FALSE for backward compatibility. Set to TRUE in production pipelines to
#'   catch silent misalignment.
#' @param perm_folds Character scalar, `"auto"`, `"fixed"`, or `"redraw"`.
#'   Controls the folds used by refit-based permutations (`perm_refit = TRUE`);
#'   ignored for fixed-prediction permutations. `"fixed"` reuses the observed
#'   folds for every permutation. `"redraw"` re-draws the split plan for each
#'   permutation by calling [make_split_plan()] on the permuted outcome with
#'   the observed plan's mode, grouping columns, constraints, `v`, `repeats`,
#'   and `stratify`, and seed `splits@info$seed + b` for permutation `b`, so
#'   the null reproduces the design's own fold construction. It requires a
#'   plan built by [make_split_plan()] whose stored metadata aligns with
#'   `perm_refit_spec$x`, and errors otherwise. `"auto"` (default) re-draws
#'   when the observed plan is stratified (`splits@info$stratify = TRUE`) and
#'   can be re-drawn, and keeps the observed folds otherwise (with a message
#'   when a stratified plan cannot be re-drawn). See Details.
#' @param perm_summary Character scalar, `"pooled"` (default) or
#'   `"fold_mean"`. How out-of-fold predictions are summarised into the
#'   observed metric and each permutation value. `"pooled"` computes the metric
#'   on predictions pooled across folds (the historical behaviour).
#'   `"fold_mean"` averages the per-fold metric values (unweighted, over all
#'   folds and repeats; folds where the metric is undefined, such as
#'   single-class test folds for AUC, are dropped). The fold mean does not
#'   compare predictions from different fold models, so it is insensitive to
#'   between-fold baseline shifts. Refit-based audits report both summaries in
#'   `audit_info(audit)$perm_gap_summaries` whichever is chosen. The fold mean
#'   requires a refit null: with fixed predictions (`perm_refit = FALSE`) it is
#'   not calibrated, so `"pooled"` is used with a warning.
#' @return A \code{\linkS4class{LeakAudit}} S4 object containing:
#'   \describe{
#'     \item{\code{fit}}{The \code{LeakFit} object that was audited.}
#'     \item{\code{permutation_gap}}{One-row data.frame from the permutation-gap
#'       test with columns: \code{metric_obs} (observed cross-validated metric),
#'       \code{perm_mean} (mean of permuted metrics), \code{perm_sd} (standard
#'       deviation), \code{gap} (observed minus permuted mean, or vice versa for
#'       loss metrics), \code{z} (standardized gap), \code{p_value}
#'       (permutation p-value), and \code{n_perm} (number of permutations). A
#'       large positive gap and small p-value suggest the model captures signal
#'       beyond random label assignment.}
#'     \item{\code{perm_values}}{Numeric vector of length \code{B} containing
#'       the metric value from each permutation. Useful for plotting the null
#'       distribution. Empty if \code{return_perm = FALSE}.}
#'     \item{\code{batch_assoc}}{Data.frame, one row per batch/study column
#'       and repeat: the fold-batch association test (how batches are spread
#'       over folds), the batch-outcome association test, and the share of
#'       test rows whose batch also occurs in training (\code{span_frac}).
#'       See Details.}
#'     \item{\code{target_assoc}}{Data.frame of per-feature outcome associations
#'       with columns: \code{feature}, \code{type} (\code{"numeric"} or
#'       \code{"categorical"}), \code{metric} (AUC, correlation, eta_sq, or
#'       Cramer's V depending on task), \code{value}, \code{score} (scaled
#'       effect size), \code{p_value}, \code{n}, and \code{flag} (TRUE if
#'       \code{score >= target_threshold}). Flagged features may indicate
#'       target leakage.}
#'     \item{\code{duplicates}}{Data.frame of near-duplicate sample pairs with
#'       columns: \code{i}, \code{j} (row indices in \code{X_ref}), \code{sim}
#'       (similarity value), and \code{cross_fold} (whether the pair spans
#'       train vs test). Duplicates across folds can inflate performance.}
#'     \item{\code{trail}}{List capturing audit parameters and intermediate
#'       results for reproducibility, including \code{metric}, \code{B},
#'       \code{seed}, \code{perm_stratify}, \code{perm_refit}, and timing info.}
#'     \item{\code{info}}{List with additional metadata including multivariate
#'       scan results when \code{target_scan_multivariate = TRUE} and the
#'       permutation-null descriptors \code{perm_null},
#'       \code{perm_folds}, \code{perm_folds_reason}, \code{perm_scheme},
#'       \code{perm_summary}, and \code{perm_gap_summaries} (see Details).}
#'   }
#'   Use \code{summary()} to print a human-readable report. For
#'   programmatic access to slot contents, the recommended interface
#'   is the set of S4 accessor methods registered for \code{LeakAudit}:
#'   \itemize{
#'     \item \code{\link{audit_perm_gap}(audit)} -- permutation-gap
#'       test data frame (the \code{permutation_gap} slot).
#'     \item \code{\link{audit_batch_assoc}(audit)} -- batch / study
#'       association data frame (\code{batch_assoc}): fold-batch and
#'       batch-outcome tests and \code{span_frac}.
#'     \item \code{\link{audit_target_assoc}(audit)} -- per-predictor
#'       target-association scan results (\code{target_assoc}).
#'     \item \code{\link{audit_duplicates}(audit)} -- near-duplicate
#'       sample-pair data frame (\code{duplicates}).
#'     \item \code{\link{audit_info}(audit)} -- auxiliary information
#'       list including the multivariate target-scan results
#'       (\code{info}).
#'   }
#'   The remaining slots (\code{fit}, \code{perm_values},
#'   \code{trail}) do not have dedicated accessors; the full list of
#'   accessor methods for the class is available through
#'   \code{methods(class = "LeakAudit")}.
#' @details
#' The `permutation_gap` slot reports `metric_obs`, `perm_mean`, `perm_sd`,
#' `gap`, `z`, `p_value`, and `n_perm`. The gap is defined as
#' `metric_obs - perm_mean` for metrics where higher is better (AUC, PR-AUC,
#' accuracy, macro-F1, C-index) and `perm_mean - metric_obs` for RMSE/log-loss.
#
#' By default, `perm_refit = "auto"` refits models when refit data are available
#' and `B` is not too large; otherwise it keeps predictions fixed and shuffles
#' labels. Fixed-prediction permutations quantify prediction-label association
#' rather than a full refit null. They pool the out-of-fold predictions and
#' shuffle labels globally (not within folds, which would preserve fold-level
#' class balance and inflate the null), so `perm_stratify`, `time_block`, and
#' `block_len` do not apply to them. AUC is always oriented so that
#' higher predictions indicate the positive class (the second outcome level),
#' so anti-correlated predictions give AUC below 0.5 and the permutation null
#' centres at 0.5. Set `perm_refit = FALSE` to force fixed
#' predictions, or `perm_refit = TRUE` (with `perm_refit_spec`) to always refit.
#'
#' \strong{Refit nulls, restricted permutations, and fold construction.}
#' Refit-based permutations refit the whole pipeline on permuted outcomes. For
#' grouped, blocked, study, and time-series plans the permutation is restricted
#' to the design (for `subject_grouped` plans, whole outcome vectors are
#' swapped between groups of equal size) when the outcome and the design column
#' are available in `perm_refit_spec$coldata` (or in `perm_refit_spec$x` when it
#' is a data.frame). Otherwise the refit null is an unrestricted label shuffle
#' that ignores the grouping; a `bioLeak_permutation_warning` is raised in that
#' case, because breaking the within-group outcome correlation makes the null
#' too narrow.
#'
#' Stratified plans (`make_split_plan(stratify = TRUE)`) balance each fold on
#' the observed labels. If the observed folds are reused under permuted
#' labels, especially with group-restricted permutations, the permuted class
#' balance varies from fold to fold. Each fold model's baseline prediction
#' follows its training-set class balance, which is anti-correlated with the
#' class balance of its test fold, so AUC computed on predictions pooled
#' across folds is biased below 0.5 under the null (Parker, Gunter and Bedo,
#' 2007). The observed statistic does not suffer this imbalance, so the gap is
#' inflated and the p-value is anti-conservative. With `perm_folds = "auto"`
#' (the default) a stratified plan is therefore re-drawn on each permuted
#' outcome, so that observed and permuted statistics come from the same fold
#' construction. `perm_summary = "fold_mean"` additionally removes the
#' between-fold baseline component from the statistic itself. In a pure-noise
#' simulation (40 families of six plus 24 singletons, stratified five-fold
#' grouped CV, logistic regression) the fixed-fold pooled null centred near
#' about 0.40 to 0.46, and the re-drawn fold-mean null near 0.5.
#'
#' `info$perm_null` records the null used: `"global_shuffle"` (fixed
#' predictions), `"refit_fixed_folds"`, or `"refit_redrawn_folds"`.
#' `info$perm_folds` (`"fixed"` or `"redrawn"`, `NA` for fixed predictions)
#' and `info$perm_folds_reason` explain the fold choice; `info$perm_scheme`
#' is the label permutation (`"global_shuffle"`, `"group_restricted"`,
#' `"within_batch"`, `"within_study"`, `"time_block"`, or `"unrestricted"`);
#' `info$perm_summary` is the summary used in `permutation_gap`; and, for
#' refit nulls, `info$perm_gap_summaries` is a data.frame with the observed
#' value, null mean and SD, gap, and p-value for both the pooled and the
#' fold-mean summary.
#'
#' `batch_assoc` has one row per `batch_cols` variable and repeat, with
#' three parts.
#' (1) Fold-batch association: a chi-square test of the fold x batch table
#' (`stat`, `df`, `pval`, `cramer_v`; `pval_adj` Holm-adjusted across rows)
#' and `by_design`, TRUE for columns the split blocks on (e.g. the batch of a
#' leave-batch-out plan) or that are nested in such a column. It describes
#' how batches are spread over folds; it does not test confounding (a
#' blocked design gives `cramer_v = 1` by construction).
#' (2) Batch-outcome association, computed once per variable on the
#' predicted samples, on the plan's independent units: the recorded group
#' column, a constraint axis of type `"subject"` of a combined plan (else its
#' primary axis), or the group of an rsample plan. Each unit counts once, with
#' its most frequent batch and its majority class or mean outcome, ties
#' broken at random (`outcome_method = "units"`); without such a column rows are tested
#' (`"rows"`), except time-series plans, whose rows are autocorrelated
#' (`"not_tested"`). When batch varies within units, association within units
#' (e.g. paired tumour and normal samples in different batches) is not
#' tested: its row-level effect size is reported as `within_unit_effect` and
#' does not enter the flag.
#' `outcome_n` is the number
#' of rows or units tested. Columns: `outcome_test` (`"chisq"` for classification, with
#' Cramer's V as `outcome_effect`; `"kruskal"` for regression, with
#' epsilon^2 = H / (n - 1)), `outcome_stat`, `outcome_df`, `outcome_pval`,
#' `outcome_pval_adj` (Holm across variables) and `outcome_effect_min`, the
#' small-effect bound (0.1 for V, 0.01 for epsilon^2). Not computed for
#' survival outcomes.
#' (3) `span_frac`: the share of test rows whose batch level also occurs
#' among the training rows of their fold, pooled over the folds of the
#' repeat (0 for blocked designs).
#' The `confounding_alignment` rule of the mechanism summary flags when some
#' variable has `span_frac > 0`, `outcome_pval_adj <= 0.05` and
#' `outcome_effect >= outcome_effect_min`, that is, when batch is associated
#' with the outcome and shared by training and test rows, the two conditions
#' under which batch effects can inflate performance. `target_assoc`
#' reports feature-wise outcome associations on `X_ref`; numeric features use
#' AUC (binomial), `eta_sq` (multiclass), or correlation (gaussian), while
#' categorical features use Cramer's V (binomial/multiclass) or `eta_sq` from a
#' one-way ANOVA (gaussian). The
#' `score` column is the scaled effect size used for heuristic flagging
#' (`flag = score >= target_threshold`).
#' When `target_p_adjust != "none"`, finite `p_value` entries also receive
#' multiplicity-adjusted `p_value_adj` and `flag_fdr = (p_value_adj <= target_alpha)`.
#' The univariate target leakage scan can miss multivariate proxies, interaction
#' leakage, or features not included in `X_ref`. The multivariate scan (enabled
#' by default for supported tasks) adds a model-based proxy check but still only
#' covers features present in `X_ref`.
#'
#' Duplicate detection compares rows of `X_ref` using the chosen `sim_method`
#' (cosine on L2-normalized rows, or Pearson via row-centering) after each
#' column is centred (constant columns dropped), optionally followed by rank
#' transformation (`feature_space = "rank"`). Centring keeps the shared offset
#' of positive-valued features from making unrelated samples look
#' near-identical. A pair is reported when its similarity reaches
#' `sim_threshold`; noisy technical replicates (e.g. re-sequenced low-depth
#' libraries) can fall below it, so lower `sim_threshold` to look for them.
#' Both rows must also lie at a
#' similar distance from the column means (lengths within 10%), since cosine
#' ignores length, and be much closer to each other than typical pairs
#' (within 10% of the median distance between random rows; with fewer than 5
#' features, where close pairs arise by chance, only identical rows are
#' reported). Columns are not rescaled, so
#' features with larger spread weigh more; with only a few features, cosine
#' similarity is a weak duplicate criterion and chance matches are more
#' likely. By default,
#' `duplicate_scope = "train_test"` filters to pairs that appear in train vs test
#' in at least one repeat; set `duplicate_scope = "all"` to include within-fold
#' duplicates. The `duplicates` slot returns index pairs and similarity values
#' for near-duplicate samples. Only duplicates present in `X_ref` can be
#' detected, and checks are skipped if inputs cannot be aligned to splits.
#'
#' `info$duplicate_null` compares the number of pairs found in scope
#' (`observed`, counted before the `max_pairs` cap) with the number expected
#' by chance (`expected`) and gives their ratio (`enrichment`; NA when
#' `expected` is 0). The expected count applies the same rule to null rows
#' in which no sample copies another: `duplicate_null_reps` draws of
#' `min(n, 1000)` rows from a Gaussian copula with the features' empirical
#' marginal distributions and rank correlation, scaled to the number of
#' pairs in scope. Dependence beyond rank correlation (e.g. clusters of
#' similar samples such as studies or batches) is not reproduced, so
#' clustered data can show enrichment without copied samples.
#'
#' The mechanism summary (`info$mechanism_summary`) flags each class by a
#' fixed rule: `non_random_signal` when the permutation p-value is
#' <= 0.05 and the gap is positive; `confounding_alignment` as described for
#' `batch_assoc` above; `proxy_target_leakage` when any feature is flagged
#' by the target scan, by `flag_fdr` or by the unadjusted `flag` (so the flag
#' does not depend on `target_p_adjust`); `duplicate_overlap` when at least one reported pair crosses
#' train and test in some repeat (this does not compare the count with
#' `info$duplicate_null`); `temporal_lookahead` when such a pair exists in a
#' time-series split. The interpretation printed by `summary()` restates
#' the permutation result and then lists the flagged classes.
#' @references
#' Parker, B. J., \enc{Günter}{Gunter}, S. and Bedo, J. (2007). Stratification bias in low
#' signal microarray studies. \emph{BMC Bioinformatics}, 8, 326.
#' \doi{10.1186/1471-2105-8-326}
#' @examples
#' set.seed(1)
#' df <- data.frame(
#'   subject = rep(1:6, each = 2),
#'   outcome = rbinom(12, 1, 0.5),
#'   x1 = rnorm(12),
#'   x2 = rnorm(12)
#' )
#'
#' splits <- make_split_plan(df, outcome = "outcome",
#'                       mode = "subject_grouped", group = "subject", v = 3,
#'                       progress = FALSE)
#'
#' custom <- list(
#'   glm = list(
#'     fit = function(x, y, task, weights, ...) {
#'       stats::glm(y ~ ., data = as.data.frame(x),
#'                  family = stats::binomial(), weights = weights)
#'     },
#'     predict = function(object, newdata, task, ...) {
#'       as.numeric(stats::predict(object,
#'                                 newdata = as.data.frame(newdata),
#'                                 type = "response"))
#'     }
#'   )
#' )
#'
#' fit <- fit_resample(df, outcome = "outcome", splits = splits,
#'                     learner = "glm", custom_learners = custom,
#'                     metrics = "auc", refit = FALSE, seed = 1)
#'
#' audit <- audit_leakage(fit, metric = "auc", B = 10,
#'                        X_ref = df[, c("x1", "x2")])
#'
#' @export
audit_leakage <- function(fit,
                          metric = c("auc", "pr_auc", "accuracy", "macro_f1", "log_loss", "rmse", "cindex"),
                          B = 200,
                          perm_stratify = FALSE,
                          perm_refit = "auto",
                          perm_refit_auto_max = 200,
                          perm_refit_spec = NULL,
                          perm_mode = NULL,
                          time_block = c("circular", "stationary"),
                          block_len = NULL,
                          include_z = TRUE,
                          ci_method = c("if", "bootstrap"),
                          boot_B = 400,
                          parallel = FALSE,
                          seed = 1,
                          return_perm = TRUE,
                          batch_cols = NULL,
                          coldata = NULL,
                          X_ref = NULL,
                          target_scan = TRUE,
                          target_scan_multivariate = TRUE,
                          target_scan_multivariate_B = 100,
                          target_scan_multivariate_components = 10,
                          target_scan_multivariate_interactions = TRUE,
                          target_threshold = 0.9,
                          target_p_adjust = c("none", "BH", "BY", "holm", "bonferroni"),
                          target_alpha = 0.05,
                          feature_space = c("raw", "rank"),
                          sim_method = c("cosine", "pearson"),
                          sim_threshold = 0.995,
                          nn_k = 50,
                          max_pairs = 5000,
                          duplicate_scope = c("train_test", "all"),
                          duplicate_null_reps = 3L,
                          learner = NULL,
                          strict_align = FALSE,
                          perm_folds = c("auto", "fixed", "redraw"),
                          perm_summary = c("pooled", "fold_mean")) {

  # --- CRITICAL PATCH: Support LeakTune objects (via tune_resample) ---
  if (inherits(fit, "LeakTune")) {
    # If using 'tune_resample', we construct a proxy LeakFit object
    # by aggregating predictions from the outer resampling folds.

    # 1. Collect all predictions
    all_preds_list <- list()
    first_fit <- NULL
    for (i in seq_along(fit$outer_fits)) {
      of <- fit$outer_fits[[i]]
      if (is.null(of) || !methods::is(of, "LeakFit")) next
      if (is.null(first_fit)) first_fit <- of
      # LeakFit predictions are lists of dataframes
      if (length(of@predictions) > 0) {
        # Combine inner predictions (usually just one DF for outer fit)
        p_df <- do.call(rbind, lapply(of@predictions, as.data.frame))

        # CRITICAL FIX 1: Overwrite 'fold' index to match the outer loop index 'i'.
        # Individual outer_fits are trained as single-fold objects (fold=1),
        # so we must re-index them to match the original splits (1..5).
        if (nrow(p_df) > 0) {
          p_df$fold <- i
        }

        all_preds_list[[i]] <- p_df
      }
    }

    if (length(all_preds_list) == 0) {
      stop("LeakTune object contains no outer loop predictions to audit.")
    }

    # 2. Reconstruct a minimal LeakFit for auditing
    if (is.null(first_fit)) {
      stop("LeakTune object contains no valid outer fit objects to audit.")
    }

    # CRITICAL FIX 2: Safely extract feature names to satisfy S4 validation
    # (must be character, not NULL)
    fnames <- tryCatch(first_fit@feature_names, error = function(e) character(0))
    if (is.null(fnames)) fnames <- character(0)

    # Create the proxy S4 object using new() to bypass validation if needed
    fit <- new("LeakFit",
               splits = fit$splits,
               metrics = fit$metrics,
               metric_summary = fit$metric_summary,
               audit = data.frame(),
               predictions = all_preds_list,
               preprocess = list(),
               learners = list(),
               outcome = fit$info$outcome %||% first_fit@outcome,
               task = fit$info$task %||% first_fit@task,
               feature_names = fnames,
               info = list(
                 hash = fit$splits@info$hash,
                 metrics_requested = fit$info$metrics_requested,
                 metrics_used = fit$info$metrics_used,
                 class_weights = NULL,
                 positive_class = fit$info$positive_class,
                 # CRITICAL FIX 3: Use sample_ids from the first outer fit to enable valid permutation
                 sample_ids = first_fit@info$sample_ids,
                 fold_seeds = NULL,
                 refit = FALSE,
                 final_model = NULL,
                 final_preprocess = NULL,
                 learner_names = unique(fit$metrics$learner),
                 perm_refit_spec = NULL
               )
    )
  }
  # --- END PATCH ---

  metric <- match.arg(metric)
  feature_space <- match.arg(feature_space)
  sim_method    <- match.arg(sim_method)
  duplicate_scope <- match.arg(duplicate_scope)
  if (!is.numeric(duplicate_null_reps) || length(duplicate_null_reps) != 1L ||
      !is.finite(duplicate_null_reps) || duplicate_null_reps < 0) {
    stop("duplicate_null_reps must be a single non-negative number.", call. = FALSE)
  }
  duplicate_null_reps <- as.integer(duplicate_null_reps)
  time_block_supplied <- !missing(time_block)
  time_block <- match.arg(time_block)
  ci_method <- match.arg(ci_method)
  target_p_adjust <- match.arg(target_p_adjust)
  perm_folds <- match.arg(perm_folds)
  perm_summary <- match.arg(perm_summary)

  if (!is.numeric(target_threshold) || length(target_threshold) != 1L ||
      !is.finite(target_threshold) || target_threshold <= 0 || target_threshold >= 1) {
    stop("target_threshold must be a single numeric value in (0,1).")
  }
  if (!is.numeric(target_alpha) || length(target_alpha) != 1L ||
      !is.finite(target_alpha) || target_alpha <= 0 || target_alpha >= 1) {
    stop("target_alpha must be a single numeric value in (0,1).")
  }
  if (!is.logical(target_scan_multivariate) || length(target_scan_multivariate) != 1L) {
    stop("target_scan_multivariate must be TRUE or FALSE.")
  }
  target_scan_multivariate <- isTRUE(target_scan_multivariate)
  target_scan_multivariate_B <- as.integer(target_scan_multivariate_B)
  if (isTRUE(target_scan_multivariate)) {
    if (!is.finite(target_scan_multivariate_B) || target_scan_multivariate_B < 1L) {
      stop("target_scan_multivariate_B must be an integer >= 1.")
    }
    target_scan_multivariate_components <- as.integer(target_scan_multivariate_components)
    if (!is.finite(target_scan_multivariate_components) ||
        target_scan_multivariate_components < 1L) {
      stop("target_scan_multivariate_components must be an integer >= 1.")
    }
    if (!is.logical(target_scan_multivariate_interactions) ||
        length(target_scan_multivariate_interactions) != 1L) {
      stop("target_scan_multivariate_interactions must be TRUE or FALSE.")
    }
  }

  set.seed(seed)
  if (is.null(perm_refit_spec) && !is.null(fit@info$perm_refit_spec)) {
    perm_refit_spec <- fit@info$perm_refit_spec
  }


  select_refit_learner <- function(spec_learner, learner, learner_names = NULL) {
    if (is.null(spec_learner) || is.null(learner)) return(spec_learner)
    if (inherits(spec_learner, "workflow") || inherits(spec_learner, "model_spec")) {
      return(spec_learner)
    }
    if (is.list(spec_learner)) {
      nm <- names(spec_learner)
      if (!is.null(nm) && learner %in% nm) {
        return(spec_learner[[learner]])
      }
      if (!is.null(learner_names)) {
        idx <- match(learner, learner_names)
        if (is.finite(idx) && idx >= 1L && idx <= length(spec_learner)) {
          return(spec_learner[[idx]])
        }
      }
    }
    if (is.character(spec_learner) && length(spec_learner) > 1L) {
      nm <- names(spec_learner)
      if (!is.null(nm) && learner %in% nm) {
        return(spec_learner[[learner]])
      }
      if (!is.null(learner_names)) {
        idx <- match(learner, learner_names)
        if (is.finite(idx) && idx >= 1L && idx <= length(spec_learner)) {
          return(spec_learner[[idx]])
        }
      }
    }
    spec_learner
  }

  if (!is.null(perm_refit_spec) && is.list(perm_refit_spec) && !is.null(learner)) {
    perm_refit_spec$learner <- select_refit_learner(
      perm_refit_spec$learner %||% NULL,
      learner,
      fit@info$learner_names %||% NULL
    )
  }
  perm_refit_mode <- "fixed"
  perm_refit_reason <- NULL
  perm_refit_raw <- perm_refit
  if (is.character(perm_refit_raw)) {
    if (!identical(perm_refit_raw, "auto")) {
      stop("perm_refit must be TRUE, FALSE, or \"auto\".", call. = FALSE)
    }
    perm_refit_mode <- "auto-fixed"
    if (!is.numeric(perm_refit_auto_max) || length(perm_refit_auto_max) != 1L ||
        !is.finite(perm_refit_auto_max) || perm_refit_auto_max < 1L) {
      stop("perm_refit_auto_max must be a single integer >= 1.", call. = FALSE)
    }
    if (is.null(perm_refit_spec) || !is.list(perm_refit_spec)) {
      perm_refit_reason <- "perm_refit_spec missing; using fixed predictions."
      message("audit_leakage(): perm_refit_spec not supplied; using fixed-prediction ",
              "permutations (no refitting). Supply perm_refit_spec for a refit null.")
      perm_refit <- FALSE
    } else if (!is.finite(B) || B > perm_refit_auto_max) {
      perm_refit_reason <- sprintf("B=%s exceeds perm_refit_auto_max=%s; using fixed predictions.",
                                   as.character(B), as.character(perm_refit_auto_max))
      message(sprintf(paste0("audit_leakage(): B = %s exceeds perm_refit_auto_max = %s; ",
                             "using fixed-prediction permutations (no refitting)."),
                      as.character(B), as.character(perm_refit_auto_max)))
      perm_refit <- FALSE
    } else {
      perm_refit <- TRUE
      perm_refit_mode <- "auto-refit"
      # JSS review, K1: say what "auto" costs before it runs
      n_fold_fits <- length(fit@splits@indices)
      message(sprintf(paste0("audit_leakage(): perm_refit = \"auto\" refits the model on each ",
                             "permuted outcome: %s permutations x %d folds = %s model fits, ",
                             "which can be slow. Set perm_refit = FALSE for the fixed-prediction ",
                             "test (no refitting)."),
                      format(B), n_fold_fits, format(B * n_fold_fits, big.mark = ",")))
    }
  } else if (isTRUE(perm_refit_raw)) {
    perm_refit <- TRUE
    perm_refit_mode <- "refit"
  } else if (isFALSE(perm_refit_raw)) {
    perm_refit <- FALSE
    perm_refit_mode <- "fixed"
  } else {
    stop("perm_refit must be TRUE, FALSE, or \"auto\".", call. = FALSE)
  }
  perm_method <- if (isTRUE(perm_refit)) "refit" else "fixed"
  # The fold-mean summary is calibrated only for refit nulls: with fixed
  # predictions each fold's model was trained on the other folds' labels, and
  # a label shuffle cannot reproduce how the fold AUCs then co-vary (type-I
  # 0.11-0.14 at alpha = 0.05 in simulation). Use the pooled summary instead.
  if (!isTRUE(perm_refit) && identical(perm_summary, "fold_mean")) {
    .bio_warn(paste0(
      "audit_leakage(): perm_summary = \"fold_mean\" is not calibrated for fixed-prediction ",
      "permutations (perm_refit = FALSE); using \"pooled\". Supply perm_refit_spec and ",
      "perm_refit = TRUE to use the fold-mean summary."), "bioLeak_input_warning")
    perm_summary <- "pooled"
  }

  refit_x <- NULL
  refit_outcome <- NULL
  refit_learner <- NULL
  refit_preprocess <- NULL
  refit_learner_args <- list()
  refit_custom_learners <- list()
  refit_class_weights <- NULL
  refit_positive_class <- NULL
  refit_parallel <- FALSE
  refit_id_cols <- NULL
  refit_coldata <- NULL
  refit_coldata_supplied <- FALSE
  default_preprocess <- list(
    impute = list(method = "median"),
    normalize = list(method = "zscore"),
    filter = list(var_thresh = 0, iqr_thresh = 0),
    fs = list(method = "none")
  )
  if (perm_refit) {
    if (is.null(perm_refit_spec) || !is.list(perm_refit_spec)) {
      stop("perm_refit=TRUE requires perm_refit_spec as a list with x and learner.")
    }
    refit_x <- perm_refit_spec$x %||% NULL
    if (is.null(refit_x)) {
      stop("perm_refit_spec$x is required when perm_refit=TRUE.")
    }
    refit_outcome <- perm_refit_spec$outcome %||% fit@outcome
    if (is.null(refit_outcome) || !length(refit_outcome)) {
      stop("perm_refit_spec$outcome (or fit@outcome) is required when perm_refit=TRUE.")
    }
    refit_learner <- perm_refit_spec$learner %||% NULL
    if (is.null(refit_learner)) {
      stop("perm_refit_spec$learner is required when perm_refit=TRUE.")
    }
    if (!inherits(refit_learner, c("workflow", "model_spec")) &&
        ((is.list(refit_learner) && length(refit_learner) != 1L) ||
         (is.character(refit_learner) && length(refit_learner) != 1L))) {
      stop("perm_refit requires a single learner; supply learner= or a single perm_refit_spec$learner.",
           call. = FALSE)
    }
    refit_preprocess <- perm_refit_spec$preprocess %||% default_preprocess
    refit_learner_args <- perm_refit_spec$learner_args %||% list()
    refit_custom_learners <- perm_refit_spec$custom_learners %||% list()
    refit_class_weights <- perm_refit_spec$class_weights %||% fit@info$class_weights %||% NULL
    refit_positive_class <- perm_refit_spec$positive_class %||% fit@info$positive_class %||% NULL
    refit_parallel <- isTRUE(perm_refit_spec$parallel)
    refit_id_cols <- perm_refit_spec$id_cols %||% fit@info$id_cols %||% NULL
    refit_coldata_supplied <- !is.null(perm_refit_spec$coldata)
    refit_coldata <- perm_refit_spec$coldata %||% NULL
  }

  # Trail / provenance
  trail <- list(
    indices_hash = .bio_hash_indices(fit@splits@indices),
    mode = fit@splits@mode,
    info = fit@splits@info,
    seed = seed
  )
  trail$metric <- metric
  trail$perm_method <- perm_method
  if (!is.null(fit@info$learner)) trail$learner <- fit@info$learner

  # --- Reconstruct main metric from CV predictions --------------------------
  task <- fit@task
  valid_metrics <- switch(task,
                          binomial = c("auc", "pr_auc", "accuracy", "log_loss"),
                          multiclass = c("accuracy", "macro_f1", "log_loss"),
                          gaussian = c("rmse", "cindex"),
                          survival = c("cindex"),
                          c("auc", "pr_auc", "rmse", "cindex"))
  if (!metric %in% valid_metrics) {
    stop(sprintf("Metric '%s' is not supported for %s tasks.", metric, task))
  }
  folds <- fit@splits@indices
  compact <- isTRUE(fit@splits@info$compact)
  fold_assignments <- fit@splits@info$fold_assignments
  perm_mode_use <- .bio_perm_mode(fit@splits)
  if (!is.null(perm_mode)) {
    valid_modes <- c("subject_grouped", "batch_blocked", "study_loocv", "time_series")
    perm_mode <- as.character(perm_mode)
    perm_mode <- perm_mode[!is.na(perm_mode) & nzchar(perm_mode)]
    if (length(perm_mode) != 1L || !perm_mode %in% valid_modes) {
      stop("perm_mode must be one of: subject_grouped, batch_blocked, study_loocv, time_series.",
           call. = FALSE)
    }
    perm_mode_use <- perm_mode
  }
  if (identical(fit@splits@mode, "rsample") && identical(perm_mode_use, "rsample")) {
    stop(paste0("rsample splits require an explicit perm_mode; pass perm_mode= to ",
                "audit_leakage() or set split_cols/attr(splits, 'bioLeak_perm_mode') when fitting."),
         call. = FALSE)
  }
  trail$perm_mode <- perm_mode_use
  resolve_test_idx <- function(fold) {
    if (!isTRUE(compact) && !is.null(fold$test)) return(fold$test)
    if (is.null(fold_assignments) || !length(fold_assignments)) {
      stop("Compact splits require fold assignments to resolve test indices.")
    }
    r <- fold$repeat_id
    if (is.null(r) || !is.finite(r)) r <- 1L
    assign_vec <- fold_assignments[[r]]
    if (is.null(assign_vec)) {
      stop(sprintf("Missing fold assignments for repeat %s.", r))
    }
    which(assign_vec == fold$fold)
  }
  if (is.null(coldata) && !is.null(fit@splits@info$coldata)) {
    coldata <- fit@splits@info$coldata
  }
  outcome_col <- fit@splits@info$outcome
  if (is.null(outcome_col)) outcome_col <- fit@outcome
  if (length(outcome_col) != 1L || identical(task, "survival")) outcome_col <- NULL
  if (isTRUE(target_scan) && identical(task, "survival")) {
    warning("Target leakage scan is not available for survival outcomes.", call. = FALSE)
    target_scan <- FALSE
  }
  if (isTRUE(target_scan_multivariate) && !task %in% c("binomial", "gaussian")) {
    warning("Multivariate target scan is only available for binomial or gaussian tasks.",
            call. = FALSE)
    target_scan_multivariate <- FALSE
  }

  pred_list_raw <- lapply(fit@predictions, function(df) data.frame(df, stringsAsFactors = FALSE))
  pred_df <- if (length(pred_list_raw)) do.call(rbind, pred_list_raw) else NULL
  if (is.null(pred_df) || !nrow(pred_df)) {
    stop("No predictions available in LeakFit object.")
  }

  has_learner <- "learner" %in% names(pred_df)
  if (has_learner) {
    pred_df$learner <- as.character(pred_df$learner)
    learner_vals <- unique(pred_df$learner)
    if (is.null(learner)) {
      if (length(learner_vals) == 1L) {
        learner <- learner_vals[[1]]
      } else {
        stop("Multiple learners found in predictions; specify `learner` to audit a single model.")
      }
    } else {
      if (length(learner) != 1L) stop("learner must be a single value.")
      if (!learner %in% learner_vals) {
        stop(sprintf("Learner '%s' not found in predictions. Available: %s",
                     learner, paste(learner_vals, collapse = ", ")))
      }
    }
    pred_df <- pred_df[pred_df$learner == learner, , drop = FALSE]
    if (!nrow(pred_df)) {
      stop(sprintf("No predictions available for learner '%s'.", learner))
    }
  } else {
    if (!is.null(learner)) {
      warning("`learner` ignored: predictions do not include learner IDs.")
    } else if (!is.null(fit@metrics) && length(unique(fit@metrics$learner)) > 1L) {
      warning("Multiple learners were fit but predictions lack learner IDs; audit may mix learners. Refit with updated bioLeak.")
    }
  }
  if (!is.null(learner)) {
    trail$learner <- learner
  }

  resolve_sample_ids <- function(fit_obj, fallback_n = NULL) {
    ids <- fit_obj@info$sample_ids %||% NULL
    if (!is.null(ids) && length(ids)) return(as.character(ids))
    cd_lookup <- fit_obj@splits@info$coldata %||% NULL
    if (!is.null(cd_lookup)) {
      rn_cd <- rownames(cd_lookup)
      if (!is.null(rn_cd) && !anyNA(rn_cd) && all(nzchar(rn_cd)) && !anyDuplicated(rn_cd)) {
        return(as.character(rn_cd))
      }
      if ("row_id" %in% names(cd_lookup)) {
        rid <- as.character(cd_lookup[["row_id"]])
        if (length(rid) == nrow(cd_lookup) && !anyNA(rid) &&
            !anyDuplicated(rid) && all(nzchar(rid))) {
          return(rid)
        }
      }
    }
    if (!is.null(fallback_n) && is.finite(fallback_n)) {
      return(as.character(seq_len(fallback_n)))
    }
    NULL
  }

  align_coldata_for_perm <- function(cd, sample_ids, context, strict_align = FALSE) {
    if (is.null(cd)) return(NULL)
    if (is.null(sample_ids) || !length(sample_ids)) {
      warning(sprintf("%s coldata alignment failed (missing sample ids); restricted permutations disabled.", context),
              call. = FALSE)
      return(NULL)
    }
    cd <- as.data.frame(cd, check.names = FALSE)
    sample_ids <- as.character(sample_ids)
    rn <- rownames(cd)
    if (!is.null(rn) && length(rn)) {
      if (anyDuplicated(rn)) {
        warning(sprintf("%s coldata rownames are duplicated; restricted permutations disabled.", context),
                call. = FALSE)
        return(NULL)
      }
      if (all(sample_ids %in% rn)) {
        return(cd[match(sample_ids, rn), , drop = FALSE])
      }
      warning(sprintf("%s coldata rownames do not match sample ids; restricted permutations disabled.",
                      context), call. = FALSE)
      return(NULL)
    }
    if ("row_id" %in% names(cd)) {
      rid <- as.character(cd[["row_id"]])
      if (anyDuplicated(rid)) {
        warning(sprintf("%s coldata row_id values are duplicated; restricted permutations disabled.",
                        context), call. = FALSE)
        return(NULL)
      }
      if (all(sample_ids %in% rid)) {
        return(cd[match(sample_ids, rid), , drop = FALSE])
      }
      warning(sprintf("%s coldata row_id values do not match sample ids; restricted permutations disabled.",
                      context), call. = FALSE)
      return(NULL)
    }
    if (nrow(cd) == length(sample_ids)) {
      if (isTRUE(strict_align)) {
        stop(sprintf("%s coldata has no ids and strict_align = TRUE; provide matching row names or a 'row_id' column.",
                     context), call. = FALSE)
      }
      warning(sprintf("%s coldata has no ids; assuming row order aligns to splits for permutations.",
                      context), call. = FALSE)
      return(cd)
    }
    warning(sprintf("%s coldata not aligned to splits; restricted permutations disabled.", context),
            call. = FALSE)
    NULL
  }

  if ("fold" %in% names(pred_df)) {
    pred_list <- lapply(seq_along(folds), function(i) {
      pred_df[pred_df$fold == i, , drop = FALSE]
    })
  } else if (has_learner) {
    pred_list <- lapply(pred_list_raw, function(df) {
      if ("learner" %in% names(df)) df[df$learner == learner, , drop = FALSE] else df
    })
  } else {
    pred_list <- pred_list_raw
  }

  # Filter out empty (zero-row) folds to keep pred_list aligned with folds
  non_empty <- vapply(pred_list, function(df) nrow(df) > 0L, logical(1))
  if (!all(non_empty)) {
    pred_list <- pred_list[non_empty]
    folds <- folds[non_empty]
  }

  all_pred <- do.call(rbind, pred_list)
  # Fold membership of each pooled prediction, used by perm_summary = "fold_mean".
  obs_fold_key <- rep(seq_along(pred_list), vapply(pred_list, nrow, integer(1)))

  metric_obs_by <- .perm_metric_summaries(metric, task, all_pred, obs_fold_key,
                                          summaries = c("pooled", "fold_mean"))
  metric_obs <- metric_obs_by[[perm_summary]]

  delta <- NA_real_
  perm_mean <- NA_real_
  perm_sd <- NA_real_
  pval <- NA_real_
  p_se <- NA_real_

  if (is.na(metric_obs) || !is.finite(metric_obs)) {
    warning("Observed metric is NA or non-finite; skipping permutation gap calculation.")
    metric_obs <- NA_real_
  }

  # Weights per fold for IF aggregation
  weights <- vapply(folds, function(f) length(resolve_test_idx(f)), integer(1))
  weights <- weights / sum(weights)

  se_obs <- NA_real_
  if (metric == "auc" && exists(".cvauc_if", mode = "function")) {
    obs_truth <- lapply(pred_list, `[[`, "truth")
    obs_pred <- lapply(pred_list, `[[`, "pred")
    if_stat <- try(.cvauc_if(pred = obs_pred, truth = obs_truth, weights = weights), silent = TRUE)
    if (!inherits(if_stat, "try-error") && !is.null(if_stat$se_auc)) {
      se_obs <- if_stat$se_auc
    }
  }

  higher_better <- metric %in% c("auc", "pr_auc", "cindex", "accuracy", "macro_f1")

  # --- Permutations ----------------------------------------------------------
  perm_vals <- numeric(0)
  perm_mat <- NULL
  perm_scheme <- "global_shuffle"
  perm_folds_used <- NA_character_
  perm_folds_reason <- NULL
  if (perm_refit) {
    if (identical(task, "survival")) {
      stop("perm_refit=TRUE is not supported for survival tasks.", call. = FALSE)
    }
    if (length(refit_outcome) != 1L) {
      stop("perm_refit=TRUE requires a single outcome column name.", call. = FALSE)
    }

    refit_x_mat <- .bio_get_x(refit_x)
    n_refit <- nrow(refit_x_mat)
    if (!is.finite(n_refit) || n_refit < 1L) {
      stop("perm_refit_spec$x has no rows.", call. = FALSE)
    }
    if (isTRUE(compact) && length(fold_assignments)) {
      expected_n <- max(vapply(fold_assignments, length, integer(1)), na.rm = TRUE)
      if (is.finite(expected_n) && n_refit != expected_n) {
        stop("perm_refit_spec$x row count does not match compact split assignments.", call. = FALSE)
      }
    } else {
      max_idx <- suppressWarnings(max(vapply(folds, function(z) {
        idx <- c(z$train, z$test)
        if (length(idx)) max(idx) else 0L
      }, integer(1)), na.rm = TRUE))
      if (is.finite(max_idx) && n_refit < max_idx) {
        stop("perm_refit_spec$x has fewer rows than required by splits.", call. = FALSE)
      }
    }

    if (is.null(refit_coldata)) {
      if (.bio_is_se(refit_x)) {
        refit_coldata <- .bio_coldata_df(refit_x)
      } else if (is.data.frame(refit_x)) {
        refit_coldata <- refit_x
      }
    } else if (isTRUE(refit_coldata_supplied)) {
      refit_ids <- NULL
      if (.bio_is_se(refit_x)) {
        refit_ids <- rownames(SummarizedExperiment::colData(refit_x))
      } else if (is.data.frame(refit_x)) {
        refit_ids <- rownames(refit_x)
        if ((is.null(refit_ids) || !all(nzchar(refit_ids))) &&
            "row_id" %in% names(refit_x)) {
          refit_ids <- as.character(refit_x[["row_id"]])
        }
      } else if (is.matrix(refit_x)) {
        refit_ids <- rownames(refit_x)
      }
      if (!is.null(refit_ids) && all(nzchar(refit_ids))) {
        refit_coldata <- align_coldata_for_perm(refit_coldata, refit_ids,
                                                context = "perm_refit",
                                                strict_align = strict_align)
      } else if (is.null(refit_ids) && nrow(refit_coldata) == n_refit) {
        if (isTRUE(strict_align)) {
          stop("perm_refit coldata has no ids and strict_align = TRUE; provide matching row names or a 'row_id' column.",
               call. = FALSE)
        }
        warning("perm_refit coldata has no ids; assuming row order aligns to refit data.",
                call. = FALSE)
      } else if (is.null(refit_ids)) {
        warning("perm_refit coldata not aligned to refit data; restricted permutations disabled.",
                call. = FALSE)
        refit_coldata <- NULL
      }
    }

    # Plans from as_leaksplits() take their design columns (group_id,
    # batch_group, ...) from the split_spec, not from the user's data; the plan
    # stores them in info$coldata with the sample-id column. Join the missing
    # ones by sample id (also into user-supplied coldata) so the refit null
    # keeps the design.
    plan_cd <- fit@splits@info$coldata
    sid <- fit@splits@info$sample_id_col
    if (is.data.frame(refit_coldata) && is.data.frame(plan_cd) && !is.null(sid) &&
        sid %in% names(refit_coldata) && sid %in% names(plan_cd)) {
      design_cols <- unique(unlist(fit@splits@info[c("group", "batch", "study", "time")]))
      miss <- setdiff(intersect(design_cols, names(plan_cd)), names(refit_coldata))
      idx <- match(as.character(refit_coldata[[sid]]), as.character(plan_cd[[sid]]))
      if (length(miss) && !anyNA(idx)) {
        for (cc in miss) refit_coldata[[cc]] <- plan_cd[[cc]][idx]
      }
    }

    y_base <- NULL
    if (!is.null(refit_coldata) && refit_outcome %in% names(refit_coldata)) {
      y_base <- refit_coldata[[refit_outcome]]
    } else {
      y_base <- .bio_get_y(refit_x, refit_outcome)
    }
    if (length(y_base) != n_refit) {
      stop("Outcome length does not match rows in perm_refit_spec$x.", call. = FALSE)
    }

    perm_full_source <- NULL
    split_info <- fit@splits@info
    split_cd <- split_info$coldata
    restricted_modes <- c("subject_grouped", "batch_blocked", "study_loocv", "time_series")
    design_col <- switch(perm_mode_use,
                         subject_grouped = split_info$group %||% "group",
                         batch_blocked = split_info$batch %||% "batch",
                         study_loocv = split_info$study %||% "study",
                         time_series = split_info$time %||% "time",
                         NULL)
    perm_scheme <- "unrestricted"
    perm_scheme_reason <- NULL
    if (!perm_mode_use %in% restricted_modes) {
      perm_scheme_reason <- sprintf(
        "restricted permutations are not implemented for split mode '%s'; pass perm_mode= to choose one",
        perm_mode_use)
    } else if (is.null(refit_coldata) || !refit_outcome %in% names(refit_coldata)) {
      perm_scheme_reason <- sprintf(
        "no refit metadata carries the outcome; supply perm_refit_spec$coldata with columns '%s' and '%s', aligned to perm_refit_spec$x",
        refit_outcome, design_col)
    } else if (perm_mode_use %in% c("batch_blocked", "study_loocv", "time_series") &&
               !design_col %in% names(refit_coldata) &&
               !c(batch_blocked = "batch", study_loocv = "study",
                  time_series = "time")[[perm_mode_use]] %in% names(refit_coldata)) {
      perm_scheme_reason <- sprintf(
        "the refit metadata has no design column '%s'; supply perm_refit_spec$coldata with columns '%s' and '%s', aligned to perm_refit_spec$x",
        design_col, refit_outcome, design_col)
    } else {
      folds_perm <- list(list(test = seq_len(n_refit), fold = 1L, repeat_id = 1L))
      perm_full_source <- .permute_labels_factory(
        cd = refit_coldata, outcome = refit_outcome, mode = perm_mode_use,
        folds = folds_perm, perm_stratify = perm_stratify, time_block = time_block,
        block_len = block_len, seed = seed,
        group_col = split_info$group, batch_col = split_info$batch,
        study_col = split_info$study, time_col = split_info$time,
        perm_refit = TRUE
      )
      perm_scheme <- switch(perm_mode_use,
                            subject_grouped = "group_restricted",
                            batch_blocked = "within_batch",
                            study_loocv = "within_study",
                            time_series = "time_block")
      # .permute_subject_grouped() treats every sample as its own group when
      # the grouping column is absent, which is an unrestricted shuffle.
      if (identical(perm_mode_use, "subject_grouped") &&
          !design_col %in% names(refit_coldata) &&
          !"group" %in% names(refit_coldata)) {
        perm_scheme <- "unrestricted"
        perm_scheme_reason <- sprintf(
          "the refit metadata has no grouping column '%s'; supply perm_refit_spec$coldata with columns '%s' and '%s', aligned to perm_refit_spec$x",
          design_col, refit_outcome, design_col)
      }
    }
    if (identical(perm_scheme, "unrestricted")) {
      # Warn only when the splits declare a design. Custom splits carry no
      # grouping, and a grouping column that is unique per sample (e.g.
      # group = "row_id") has no structure to preserve, so an unrestricted
      # shuffle is then the design-respecting null.
      has_design <- perm_mode_use %in% c(restricted_modes, "combined")
      trivial_design <- identical(perm_mode_use, "subject_grouped") &&
        is.data.frame(split_cd) && design_col %in% names(split_cd) &&
        !anyDuplicated(split_cd[[design_col]])
      if (has_design && !trivial_design) {
        .bio_warn(sprintf(paste0(
          "audit_leakage(): the refit permutation null is an unrestricted label ",
          "shuffle that ignores the split design (mode = '%s'): %s. Permuting ",
          "labels across groups breaks the within-group outcome correlation, so ",
          "the null can be too narrow and the p-value anti-conservative."),
          fit@splits@mode, perm_scheme_reason),
          "bioLeak_permutation_warning")
      }
    }

    # Fold construction under the null. Stratified plans balance each fold on
    # the TRUE labels; refitting on permuted labels while keeping those folds
    # leaves the permuted class balance to vary across folds, and each fold
    # model's baseline then tracks its training balance, which is
    # anti-correlated with its test fold's balance. Pooled AUC under the null
    # is then biased below 0.5 (Parker, Gunter & Bedo, 2007), which inflates
    # the gap. Re-drawing the plan on each permuted outcome removes this.
    redraw_modes <- c("subject_grouped", "batch_blocked", "study_loocv", "time_series", "combined")
    split_outcome <- split_info$outcome
    split_stratified <- isTRUE(split_info$stratify)
    redraw_problem <- NULL
    if (!fit@splits@mode %in% redraw_modes) {
      redraw_problem <- sprintf("split mode '%s' was not built by make_split_plan()", fit@splits@mode)
    } else if (!is.data.frame(split_cd) || nrow(split_cd) != n_refit) {
      redraw_problem <- "split metadata (splits@info$coldata) is missing or has a different number of rows than perm_refit_spec$x"
    } else if (is.null(split_outcome) || length(split_outcome) != 1L ||
               !split_outcome %in% names(split_cd)) {
      redraw_problem <- "the split outcome column is not recorded in the split metadata"
    } else if (is.null(split_info$v) || is.null(split_info$seed)) {
      redraw_problem <- "the split plan settings (v, seed) are not recorded"
    }
    if (identical(perm_folds, "redraw")) {
      if (!is.null(redraw_problem)) {
        stop(sprintf("perm_folds = \"redraw\" is not possible: %s.", redraw_problem), call. = FALSE)
      }
      perm_folds_used <- "redrawn"
      perm_folds_reason <- "perm_folds = \"redraw\": split plan re-drawn on each permuted outcome."
    } else if (identical(perm_folds, "fixed")) {
      perm_folds_used <- "fixed"
      perm_folds_reason <- "perm_folds = \"fixed\": observed folds reused for every permutation."
    } else if (!split_stratified || !identical(split_info$stratify_by %||% split_outcome, split_outcome)) {
      perm_folds_used <- "fixed"
      perm_folds_reason <- "auto: splits are not stratified on the outcome, so the observed folds do not depend on the outcome."
    } else if (!is.null(redraw_problem)) {
      perm_folds_used <- "fixed"
      perm_folds_reason <- sprintf("auto: stratified splits but folds cannot be re-drawn (%s).", redraw_problem)
      message("audit_leakage(): the splits are stratified on the observed outcome but cannot ",
              "be re-drawn for each permutation (", redraw_problem, "). The refit null ",
              "keeps the observed folds, which can bias pooled AUC below 0.5; consider ",
              "perm_summary = \"fold_mean\".")
    } else {
      perm_folds_used <- "redrawn"
      perm_folds_reason <- "auto: stratified splits, so the split plan is re-drawn on each permuted outcome."
    }

    redraw_splits <- function(b, y_perm) {
      cd_b <- split_cd
      cd_b[[split_outcome]] <- .coerce_truth_like(split_cd[[split_outcome]], y_perm)
      is_combined <- identical(fit@splits@mode, "combined")
      # Warnings repeat those already raised when the observed plan was built.
      sp_b <- suppressWarnings(make_split_plan(
        cd_b, outcome = split_outcome, mode = fit@splits@mode,
        group = split_info$group, batch = split_info$batch,
        study = split_info$study, time = split_info$time,
        constraints = if (is_combined) split_info$constraints else NULL,
        v = split_info$v, repeats = split_info$repeats %||% 1L,
        stratify = split_stratified, stratify_by = split_info$stratify_by,
        stratify_method = split_info$stratify_method %||% "groups",
        nested = isTRUE(split_info$nested),
        seed = split_info$seed + b,
        horizon = split_info$horizon %||% 0, purge = split_info$purge %||% 0,
        embargo = split_info$embargo %||% 0,
        progress = FALSE, compact = isTRUE(split_info$compact)
      ))
      # make_split_plan() re-records every column fit_resample() keeps out of
      # the predictors except an adapter's sample-id column (as_leaksplits());
      # carry it over so permutation refits use the same predictors.
      if (!is.null(split_info$sample_id_col)) sp_b@info$sample_id_col <- split_info$sample_id_col
      sp_b
    }

    permute_outcome <- function(b) {
      if (!is.null(perm_full_source)) {
        perm_full_source(b)[[1]]
      } else {
        sample(y_base)
      }
    }

    apply_outcome <- function(x, outcome, y_perm) {
      y_perm <- .coerce_truth_like(y_base, y_perm)
      if (.bio_is_se(x)) {
        cd <- SummarizedExperiment::colData(x)
        if (!outcome %in% colnames(cd)) {
          stop("Outcome column not found in SummarizedExperiment colData.", call. = FALSE)
        }
        cd[[outcome]] <- y_perm
        SummarizedExperiment::colData(x) <- cd
        return(x)
      }
      if (is.data.frame(x)) {
        if (!outcome %in% names(x)) {
          stop("Outcome column not found in data.frame.", call. = FALSE)
        }
        x[[outcome]] <- y_perm
        return(x)
      }
      if (is.matrix(x)) {
        if (is.character(outcome) && outcome %in% colnames(x)) {
          x[, outcome] <- y_perm
          return(x)
        }
        stop("Outcome column not found in matrix input.", call. = FALSE)
      }
      stop("perm_refit_spec$x must be a SummarizedExperiment, data.frame, or matrix.", call. = FALSE)
    }

    refit_summaries <- c("pooled", "fold_mean")
    na_summaries <- stats::setNames(rep(NA_real_, length(refit_summaries)), refit_summaries)
    perm_eval_refit <- function(b) {
      set.seed(seed + b)
      y_perm <- permute_outcome(b)
      x_perm <- apply_outcome(refit_x, refit_outcome, y_perm)
      splits_b <- fit@splits
      if (identical(perm_folds_used, "redrawn")) {
        splits_b <- try(redraw_splits(b, y_perm), silent = TRUE)
        if (inherits(splits_b, "try-error")) {
          warning(sprintf("Permutation %d: re-drawing the split plan failed: %s",
                          b, conditionMessage(attr(splits_b, "condition"))),
                  call. = FALSE)
          return(na_summaries)
        }
      }
      fit_perm <- try(fit_resample(
        x_perm,
        outcome = refit_outcome,
        splits = splits_b,
        preprocess = refit_preprocess,
        learner = refit_learner,
        learner_args = refit_learner_args,
        custom_learners = refit_custom_learners,
        metrics = metric,
        class_weights = refit_class_weights,
        positive_class = refit_positive_class,
        parallel = refit_parallel,
        refit = FALSE,
        seed = seed + b,
        id_cols = refit_id_cols
      ), silent = TRUE)
      if (inherits(fit_perm, "try-error")) {
        warning(sprintf("Permutation refit %d failed: %s", b, attr(fit_perm, "condition")$message),
                call. = FALSE)
        return(na_summaries)
      }
      perm_pred <- if (length(fit_perm@predictions)) {
        do.call(rbind, lapply(fit_perm@predictions, function(df) data.frame(df, stringsAsFactors = FALSE)))
      } else {
        NULL
      }
      if (is.null(perm_pred) || !nrow(perm_pred)) return(na_summaries)
      .perm_metric_summaries(metric, task, perm_pred, perm_pred$fold,
                             summaries = refit_summaries)
    }

    perm_list <- if (parallel && requireNamespace("future.apply", quietly = TRUE)) {
      future.apply::future_lapply(seq_len(B), perm_eval_refit, future.seed = TRUE)
    } else {
      lapply(seq_len(B), perm_eval_refit)
    }
    perm_mat <- do.call(rbind, perm_list)
    perm_vals <- as.numeric(perm_mat[, perm_summary])
  } else {
    # Fixed-prediction permutations shuffle labels across the dataset (see
    # below), so the restricted-permutation arguments cannot shape this null.
    # Tell the user rather than silently ignoring an explicit request.
    ignored_args <- character(0)
    if (!isFALSE(perm_stratify)) ignored_args <- c(ignored_args, "perm_stratify")
    # time_block / block_len shape the fixed null of time_series plans
    if (time_block_supplied && !identical(perm_mode_use, "time_series")) {
      ignored_args <- c(ignored_args, "time_block")
    }
    if (!is.null(block_len) && !identical(perm_mode_use, "time_series")) {
      ignored_args <- c(ignored_args, "block_len")
    }
    if (length(ignored_args)) {
      warning(sprintf(paste0(
        "audit_leakage(): %s %s no effect on the fixed-prediction permutation ",
        "null (perm_refit = FALSE), which shuffles labels across the dataset. ",
        "Restricted permutations are applied only when perm_refit = TRUE."),
        paste(ignored_args, collapse = ", "),
        if (length(ignored_args) == 1L) "has" else "have"),
        call. = FALSE)
    }

    # Label shuffle across the full dataset (not within folds: per-fold
    # shuffling keeps within-fold class balance and inflates the null when
    # fold structure correlates with the outcome). The shuffle permutes
    # samples, not prediction rows: with repeated CV a sample appears once
    # per repeat and all its copies keep one label, and in subject-grouped
    # designs a subject's labels move together (.design_perm_donor()).
    # Shuffling rows independently made the null too narrow (type-I 0.16 with
    # 5 repeats, 0.19 with clustered samples, at alpha = 0.05).
    agg_base <- do.call(rbind, pred_list)
    unit_ids <- agg_base$id %||% NULL
    use_units <- !is.null(unit_ids) && !anyNA(unit_ids)
    if (use_units) {
      uid <- unique(unit_ids)
      unit_pos <- match(unit_ids, uid)
      unit_first <- match(uid, unit_ids)
      unit_key <- if (identical(task, "survival") &&
                      all(c("truth_time", "truth_event") %in% names(agg_base))) {
        paste(agg_base$truth_time[unit_first], agg_base$truth_event[unit_first])
      } else {
        as.character(agg_base$truth[unit_first])
      }
      unit_group <- NULL
      unit_time_perm <- NULL
      grp_col <- .audit_unit_group_col(fit@splits@info, perm_mode_use)
      time_col <- fit@splits@info$time
      cd_units <- fit@splits@info$coldata
      row_idx <- NULL
      if (is.data.frame(cd_units)) {
        row_idx <- if (is.numeric(uid)) {
          as.integer(uid)
        } else if ("row_id" %in% names(cd_units)) {
          match(as.character(uid), as.character(cd_units$row_id))
        } else {
          match(as.character(uid), rownames(cd_units))
        }
        if (anyNA(row_idx) || any(row_idx < 1L | row_idx > nrow(cd_units))) row_idx <- NULL
      }
      if (!is.null(row_idx) && !is.null(grp_col) && grp_col %in% names(cd_units)) {
        unit_group <- cd_units[[grp_col]][row_idx]
        cov <- .design_perm_coverage(unit_group)
        if (cov < 0.5) {
          .bio_warn(sprintf(paste0(
            "audit_leakage(): only %.0f%% of samples belong to a subject that has another ",
            "subject of the same size, so the subject-level permutation null leaves most ",
            "labels in place and the p-value is conservative. Use perm_refit = TRUE with ",
            "perm_folds = \"redraw\", or more subjects per size."), 100 * cov),
            "bioLeak_input_warning")
        }
      }
      if (!is.null(row_idx) && is.null(unit_group) && identical(perm_mode_use, "time_series") &&
          !is.null(time_col) && time_col %in% names(cd_units)) {
        # Autocorrelated series: permute in time blocks, as the refit null
        # does (a sample-level shuffle gave type-I 0.27 with AR(0.9) data).
        # The "outcome" handed to the factory is the unit index, so the
        # permuted vector is a donor index.
        cd_t <- data.frame(.unit = seq_along(uid), .time = cd_units[[time_col]][row_idx])
        unit_time_perm <- .permute_labels_factory(
          cd = cd_t, outcome = ".unit", mode = "time_series",
          folds = list(list(test = seq_along(uid), fold = 1L, repeat_id = 1L)),
          perm_stratify = FALSE, time_block = time_block, block_len = block_len,
          seed = seed, time_col = ".time", perm_refit = TRUE)
      }
    }
    perm_eval <- function(b) {
      n <- nrow(agg_base)
      if (n <= 1L) return(NA_real_)
      agg <- agg_base
      perm_idx <- if (use_units && !is.null(unit_time_perm)) {
        unit_first[as.integer(unit_time_perm(b)[[1]])][unit_pos]
      } else if (use_units) {
        unit_first[.design_perm_donor(unit_key, unit_group)][unit_pos]
      } else {
        sample.int(n)
      }
      if (identical(task, "survival") &&
          all(c("truth_time", "truth_event") %in% names(agg))) {
        agg$truth_time <- agg$truth_time[perm_idx]
        agg$truth_event <- agg$truth_event[perm_idx]
      } else {
        agg$truth <- agg$truth[perm_idx]
      }
      .perm_metric_summaries(metric, task, agg, obs_fold_key,
                             summaries = perm_summary)[[1]]
    }

    if (parallel && requireNamespace("future.apply", quietly = TRUE)) {
      perm_vals <- future.apply::future_sapply(seq_len(B), function(i) {
        set.seed(seed + i); perm_eval(i)
      }, future.seed = TRUE)
    } else {
      perm_vals <- sapply(seq_len(B), function(i) { set.seed(seed + i); perm_eval(i) })
    }
  }

  pv_fin <- perm_vals[is.finite(perm_vals)]
  if (length(pv_fin) > 1L && diff(range(pv_fin)) < 1e-12) {
    .bio_warn(paste0(
      "audit_leakage(): every permutation gave the same metric value, so the permutation null ",
      "is degenerate (e.g. constant predictions, or a design in which subject size or grouping ",
      "fixes every label) and the p-value is uninformative."), "bioLeak_input_warning")
  }
  gap_stats <- .perm_gap_stats(metric_obs, perm_vals, higher_better)
  perm_mean <- gap_stats$perm_mean
  perm_sd <- gap_stats$perm_sd
  pval <- gap_stats$p_value
  p_se <- gap_stats$p_se
  delta <- gap_stats$gap

  # Both summaries of the refit null, so the pooled and fold-mean gaps can be
  # compared (the fold mean is insensitive to between-fold baseline shifts).
  perm_gap_summaries <- NULL
  if (!is.null(perm_mat)) {
    perm_gap_summaries <- do.call(rbind, lapply(colnames(perm_mat), function(nm) {
      st <- .perm_gap_stats(metric_obs_by[[nm]], as.numeric(perm_mat[, nm]), higher_better)
      data.frame(summary = nm, metric_obs = metric_obs_by[[nm]],
                 perm_mean = st$perm_mean, perm_sd = st$perm_sd, gap = st$gap,
                 p_value = st$p_value, n_perm = sum(is.finite(perm_mat[, nm])),
                 stringsAsFactors = FALSE)
    }))
  }

  seci <- list(se = NA_real_, ci = c(NA_real_, NA_real_), z = NA_real_)
  if (ci_method == "if" && exists(".se_ci_delta", mode = "function") && is.finite(se_obs) && is.finite(delta)) {
    seci_try <- try(.se_ci_delta(delta, se_obs, perm_vals), silent = TRUE)
    if (!inherits(seci_try, "try-error")) {
      seci <- seci_try
    } else {
      seci <- list(se = NA_real_, ci = c(NA_real_, NA_real_), z = NA_real_)
    }
  } else if (ci_method == "bootstrap" && any(is.finite(perm_vals)) && is.finite(metric_obs)) {
    perm_vals_finite <- perm_vals[is.finite(perm_vals)]
    boot_vals <- replicate(boot_B, {
      sample_vals <- sample(perm_vals_finite, replace = TRUE)
      if (higher_better) metric_obs - mean(sample_vals) else mean(sample_vals) - metric_obs
    })
    alpha <- 0.025
    se_boot <- stats::sd(boot_vals)
    seci <- list(
      se = se_boot,
      ci = as.numeric(stats::quantile(boot_vals, probs = c(alpha, 1 - alpha))),
      z = ifelse(se_boot > 0, delta / se_boot, NA_real_)
    )
  }

  z_val <- if (isTRUE(include_z)) seci$z else NA_real_

  perm_df <- data.frame(
    metric_obs = metric_obs,
    perm_mean  = perm_mean,
    perm_sd    = perm_sd,
    gap        = delta,
    z          = z_val,
    p_value    = pval,
    n_perm     = length(perm_vals)
  )
  perm_df$mechanism_class <- "non_random_signal"
  perm_df <- perm_df[, c("mechanism_class", setdiff(names(perm_df), "mechanism_class")), drop = FALSE]

  perm_df[] <- lapply(perm_df, function(x) {
    if (!is.numeric(x)) return(x)
    signif(x, 6)
  })

  # --- Batch / study association with folds ---------------------------------
  ids_pred <- all_pred$id
  ids_pred_chr <- as.character(ids_pred)
  ids_all <- unique(ids_pred)
  ids_all_chr <- as.character(ids_all)
  fold_id <- if ("fold" %in% names(all_pred)) all_pred$fold else NULL
  repeat_vals <- if (length(fit@splits@indices)) {
    vapply(fit@splits@indices, function(z) as.integer(z$repeat_id %||% 1L), integer(1))
  } else {
    1L
  }
  repeat_vals <- repeat_vals[is.finite(repeat_vals)]
  has_repeats <- length(unique(repeat_vals)) > 1L
  skip_batch_assoc <- FALSE
  if ((is.null(fold_id) || !length(fold_id) || all(is.na(fold_id))) && isTRUE(has_repeats)) {
    warning("Predictions lack fold identifiers for repeated CV; batch association skipped to avoid pooling repeats.",
            call. = FALSE)
    skip_batch_assoc <- TRUE
  }

  sample_ids <- fit@info$sample_ids %||% NULL
  if (is.null(sample_ids) || !length(sample_ids)) {
    if (!is.null(fit@splits@info$coldata)) {
      cd_lookup <- fit@splits@info$coldata
      rn_cd <- rownames(cd_lookup)
      if (!is.null(rn_cd) && !anyNA(rn_cd) && all(nzchar(rn_cd)) && !anyDuplicated(rn_cd)) {
        sample_ids <- rn_cd
      } else if ("row_id" %in% names(cd_lookup)) {
        rid <- as.character(cd_lookup[["row_id"]])
        if (length(rid) == nrow(cd_lookup) && !anyNA(rid) &&
            !anyDuplicated(rid) && all(nzchar(rid))) {
          sample_ids <- rid
        }
      }
    }
  }
  if (!skip_batch_assoc && (is.null(fold_id) || !length(fold_id) || all(is.na(fold_id)))) {
    fold_id_map <- rep(NA_integer_, length(ids_all_chr))
    names(fold_id_map) <- ids_all_chr
    if (!is.null(sample_ids) && length(sample_ids)) {
      sample_ids <- as.character(sample_ids)
      max_idx <- max(vapply(fit@splits@indices, function(z) {
        te_idx <- resolve_test_idx(z)
        if (length(te_idx)) max(te_idx) else 0L
      }, integer(1)), na.rm = TRUE)
      if (length(sample_ids) < max_idx) {
        warning("Sample ID mapping is shorter than split indices; fold mapping may be incomplete.",
                call. = FALSE)
      } else {
        for (i in seq_along(fit@splits@indices)) {
          te_idx <- resolve_test_idx(fit@splits@indices[[i]])
          te_ids <- sample_ids[te_idx]
          fold_id_map[as.character(te_ids)] <- i
        }
      }
    } else if (is.numeric(ids_all)) {
      for (i in seq_along(fit@splits@indices)) {
        te_idx <- resolve_test_idx(fit@splits@indices[[i]])
        te_ids <- intersect(te_idx, ids_all)
        fold_id_map[as.character(te_ids)] <- i
      }
    }
    fold_id <- fold_id_map[ids_pred_chr]
  }

  fold_label <- fold_id
  repeat_id <- NULL
  if (!skip_batch_assoc && !is.null(fold_id) && length(fold_id) && length(fit@splits@indices)) {
    fold_meta <- data.frame(
      fold_seq = seq_along(fit@splits@indices),
      fold = vapply(fit@splits@indices, function(z) {
        as.integer(z$fold %||% NA_integer_)
      }, integer(1)),
      repeat_id = vapply(fit@splits@indices, function(z) {
        as.integer(z$repeat_id %||% 1L)
      }, integer(1)),
      stringsAsFactors = FALSE
    )
    fold_meta$fold[!is.finite(fold_meta$fold)] <- fold_meta$fold_seq[!is.finite(fold_meta$fold)]
    fold_idx <- match(fold_id, fold_meta$fold_seq)
    repeat_id <- fold_meta$repeat_id[fold_idx]
    fold_label <- fold_meta$fold[fold_idx]
  }

  if (is.null(coldata) && !is.null(fit@splits@info$coldata)) {
    coldata <- fit@splits@info$coldata
  }
  if (!is.null(coldata)) {
    rn <- rownames(coldata)
    aligned <- FALSE

    if (!is.null(rn) && all(ids_all_chr %in% rn)) {
      coldata <- coldata[ids_all_chr, , drop = FALSE]
      aligned <- TRUE
    } else if ("row_id" %in% names(coldata)) {
      rid_chr <- as.character(coldata[["row_id"]])
      if (!anyDuplicated(rid_chr) && all(ids_all_chr %in% rid_chr)) {
        coldata <- coldata[match(ids_all_chr, rid_chr), , drop = FALSE]
        aligned <- TRUE
      }
    }

    if (!aligned && is.numeric(ids_all) && max(ids_all, na.rm = TRUE) <= nrow(coldata)) {
      if (!is.null(rn) && !all(ids_all_chr %in% rn)) {
        if (isTRUE(strict_align)) {
          stop("`coldata` row names do not match prediction ids and strict_align = TRUE; ",
               "provide matching row names or a 'row_id' column.", call. = FALSE)
        }
        warning("`coldata` row names do not match prediction ids; aligning by row order.")
      }
      coldata <- coldata[ids_all, , drop = FALSE]
      aligned <- TRUE
    }

    if (!aligned) {
      warning("`coldata` not aligned to predictions; batch association skipped.")
      coldata <- NULL
    }
  }

  coldata_pred <- NULL
  if (!is.null(coldata)) {
    idx_pred <- match(ids_pred_chr, ids_all_chr)
    if (anyNA(idx_pred)) {
      warning("`coldata` not aligned to predictions; batch association skipped.")
    } else {
      coldata_pred <- coldata[idx_pred, , drop = FALSE]
    }
  }

  batch_df <- data.frame()
  if (!skip_batch_assoc && !is.null(coldata_pred)) {
    if (is.null(batch_cols)) {
      batch_cols <- intersect(c("batch", "plate", "center", "site", "study"), colnames(coldata_pred))
    }
    if (length(batch_cols) > 0) {
      fold_valid <- !is.na(fold_label)
      repeat_valid <- !is.null(repeat_id) && !all(is.na(repeat_id))
      batch_results <- lapply(batch_cols, function(bc) {
        if (!bc %in% colnames(coldata_pred)) return(NULL)
        if (isTRUE(repeat_valid) && any(fold_valid, na.rm = TRUE)) {
          reps <- sort(unique(repeat_id[fold_valid]))
          reps <- reps[is.finite(reps)]
          rep_rows <- lapply(reps, function(r) {
            idx <- fold_valid & repeat_id == r
            if (!any(idx)) return(NULL)
            tab <- table(
              fold = fold_label[idx],
              batch = as.factor(coldata_pred[idx, bc])
            )
            df <- as.data.frame(.chisq_assoc(tab))
            df$repeat_id <- r
            df
          })
          rep_rows <- rep_rows[!vapply(rep_rows, is.null, logical(1))]
          if (!length(rep_rows)) return(NULL)
          do.call(rbind, rep_rows)
        } else {
          tab <- table(
            fold = fold_label[fold_valid],
            batch = as.factor(coldata_pred[fold_valid, bc])
          )
          df <- as.data.frame(.chisq_assoc(tab))
          df$repeat_id <- 1L
          df
        }
      })
      names(batch_results) <- batch_cols
      keep_idx <- !vapply(batch_results, is.null, logical(1))
      if (any(keep_idx)) {
        batch_results <- batch_results[keep_idx]
        batch_df <- do.call(rbind, Map(function(nm, df) { df$batch_col <- nm; df }, names(batch_results), batch_results))
        batch_df <- batch_df[, c("batch_col", "repeat_id", "stat", "df", "pval", "cramer_v")]
        batch_df$pval_adj <- .holm_adjust(batch_df$pval)
        # Columns the split itself blocks on (leave-batch-out, leave-study-out,
        # group or constraint axes) align with the folds by construction;
        # that is the intended design, not confounding.
        si <- fit@splits@info
        # only the axis the split mode actually blocks on: a subject-grouped
        # plan may record a batch column (as_leaksplits() does) without
        # keeping batches apart, and then batch alignment is real evidence
        design_cols <- switch(fit@splits@mode,
          subject_grouped = si$group,
          batch_blocked = si$batch,
          study_loocv = si$study,
          combined = vapply(si$constraints %||% list(), function(ax) ax$col %||% "", character(1)),
          time_series = si$group,
          character(0))
        design_cols <- unique(as.character(design_cols %||% character(0)))
        design_cols <- design_cols[nzchar(design_cols) & design_cols %in% colnames(coldata_pred)]
        # a column nested in a blocked axis (e.g. site within study for
        # leave-study-out) is kept apart by the same split
        nested_in_design <- function(bc) {
          if (bc %in% design_cols) return(TRUE)
          if (!bc %in% colnames(coldata_pred)) return(FALSE)
          any(vapply(design_cols, function(dc) {
            ok <- !is.na(coldata_pred[[bc]]) & !is.na(coldata_pred[[dc]])
            if (!any(ok)) return(FALSE)
            all(tapply(as.character(coldata_pred[[dc]][ok]), as.character(coldata_pred[[bc]][ok]),
                       function(v) length(unique(v))) == 1L)
          }, logical(1)))
        }
        nest_flag <- vapply(unique(batch_df$batch_col), nested_in_design, logical(1))
        batch_df$by_design <- unname(nest_flag[batch_df$batch_col])

        # Confounding needs (i) batch associated with the outcome and (ii) a
        # batch present in both the training and the test rows of a fold
        # (JSS review, L1.2-L1.3). The fold x batch table above measures
        # neither; it is kept as a description of the split.
        y_ba <- NULL
        if (!is.null(outcome_col) && outcome_col %in% names(coldata)) {
          y_ba <- coldata[[outcome_col]]
        } else if (!identical(task, "survival")) {
          id_first <- !duplicated(as.character(all_pred$id))
          truth_map <- all_pred$truth[id_first]
          names(truth_map) <- as.character(all_pred$id[id_first])
          y_ba <- truth_map[ids_all_chr]
        }
        # independent units: the plan's group axis, when it has one
        # the plan's subject/group column, in any mode (perm_mode_use
        # resolves the design of rsample plans; study_loocv and
        # batch_blocked plans can record a group too)
        unit_col <- .audit_independent_unit_col(fit@splits@info, perm_mode_use)
        unit_ba <- NULL
        if (!is.null(unit_col)) {
          if (unit_col %in% names(coldata)) {
            unit_ba <- coldata[[unit_col]]
          } else {
            scd <- fit@splits@info$coldata
            rid <- resolve_sample_ids(fit, fallback_n = if (is.data.frame(scd)) nrow(scd) else NULL)
            if (is.data.frame(scd) && unit_col %in% names(scd) && length(rid) == nrow(scd)) {
              unit_ba <- unname(stats::setNames(as.character(scd[[unit_col]]), rid)[ids_all_chr])
            }
          }
        }
        bo <- do.call(rbind, lapply(unique(batch_df$batch_col), function(bc) {
          res <- .batch_outcome_assoc(coldata[[bc]], y_ba, task, unit = unit_ba,
                                      dependent_rows = identical(perm_mode_use, "time_series"),
                                      seed = seed)
          res$batch_col <- bc
          res
        }))
        bo$outcome_pval_adj <- .holm_adjust(bo$outcome_pval)
        batch_df <- cbind(batch_df, bo[match(batch_df$batch_col, bo$batch_col),
                                       setdiff(names(bo), "batch_col"), drop = FALSE])
        n_rows_split <- if (isTRUE(compact) && length(fold_assignments)) {
          max(vapply(fold_assignments, length, integer(1)))
        } else {
          suppressWarnings(max(vapply(folds, function(z) {
            idx <- c(z$train, resolve_test_idx(z))
            if (length(idx)) max(idx) else 0L
          }, integer(1))))
        }
        split_cd <- fit@splits@info$coldata
        row_ids <- resolve_sample_ids(fit, fallback_n = n_rows_split)
        span_by_col <- lapply(unique(batch_df$batch_col), function(bc) {
          batch_row <- if (is.data.frame(split_cd) && bc %in% names(split_cd) &&
                           nrow(split_cd) == n_rows_split) {
            as.character(split_cd[[bc]])
          } else if (!is.null(row_ids) && length(row_ids) == n_rows_split) {
            unname(stats::setNames(as.character(coldata[[bc]]), ids_all_chr)[row_ids])
          } else {
            NULL
          }
          .batch_span(folds, batch_row, resolve_test_idx,
                      function(z, te) z$train %||%
                        .bio_compact_train_indices(fit@splits, te, n_rows_split))
        })
        names(span_by_col) <- unique(batch_df$batch_col)
        batch_df$span_frac <- vapply(seq_len(nrow(batch_df)), function(i) {
          sp <- span_by_col[[batch_df$batch_col[i]]]
          if (is.null(sp)) return(NA_real_)
          v <- sp$span_frac[sp$repeat_id == batch_df$repeat_id[i]]
          if (length(v)) v[[1]] else NA_real_
        }, numeric(1))
      }
    }
  }

  # --- Target leakage scan (feature-wise outcome association) ----------------
  target_df <- data.frame()
  if (isTRUE(target_scan)) {
    y_outcome <- NULL
    if (!is.null(coldata) && !is.null(outcome_col) && outcome_col %in% names(coldata)) {
      y_outcome <- coldata[[outcome_col]]
    }
    if (is.null(y_outcome) || !length(y_outcome)) {
      id_first <- !duplicated(as.character(all_pred$id))
      truth_map <- all_pred$truth[id_first]
      names(truth_map) <- as.character(all_pred$id[id_first])
      y_outcome <- truth_map[ids_all_chr]
    }
    if (is.null(X_ref) && !is.null(fit@info$X_ref)) X_ref <- fit@info$X_ref
    if (!is.null(X_ref) && !is.null(y_outcome)) {
      X_scan <- .align_by_ids(X_ref, ids_all_chr, sample_ids = sample_ids,
                              strict_align = strict_align)
      if (!is.null(X_scan)) {
        target_df <- .target_assoc_scan(
          X_scan, y_outcome, task,
          positive_class = fit@info$positive_class,
          threshold = target_threshold
        )
      }
    }
  }

  # --- Multivariate/interaction target scan ----------------------------------
  target_multivariate <- data.frame()
  if (isTRUE(target_scan_multivariate)) {
    if (is.null(X_ref) && !is.null(fit@info$X_ref)) X_ref <- fit@info$X_ref
    max_idx <- suppressWarnings(max(vapply(folds, function(z) {
      idx <- c(z$train, z$test)
      if (length(idx)) max(idx) else 0L
    }, integer(1)), na.rm = TRUE))
    if (!is.finite(max_idx) || max_idx < 1L) max_idx <- NA_integer_
    sample_ids_scan <- resolve_sample_ids(fit, fallback_n = max_idx)
    if (!is.null(sample_ids_scan) && length(sample_ids_scan)) {
      sample_ids_scan <- as.character(sample_ids_scan)
    }
    coldata_scan <- fit@splits@info$coldata %||% NULL
    if (!is.null(coldata_scan) && !is.null(sample_ids_scan)) {
      coldata_scan <- .align_by_ids(coldata_scan, sample_ids_scan,
                                    sample_ids = sample_ids_scan, warn = FALSE)
    }
    y_outcome_scan <- NULL
    if (!is.null(coldata_scan) && !is.null(outcome_col) &&
        outcome_col %in% names(coldata_scan)) {
      y_outcome_scan <- coldata_scan[[outcome_col]]
    }
    if (is.null(y_outcome_scan) || !length(y_outcome_scan)) {
      id_first <- !duplicated(as.character(all_pred$id))
      truth_map <- all_pred$truth[id_first]
      names(truth_map) <- as.character(all_pred$id[id_first])
      if (!is.null(sample_ids_scan)) {
        y_outcome_scan <- truth_map[sample_ids_scan]
      }
    }
    if (!is.null(X_ref) && !is.null(y_outcome_scan) && length(y_outcome_scan) &&
        !is.null(sample_ids_scan) && length(sample_ids_scan)) {
      X_scan_mv <- .align_by_ids(X_ref, sample_ids_scan, sample_ids = sample_ids_scan)
      if (!is.null(X_scan_mv)) {
        permute_outcome <- NULL
        scan_group_col <- .audit_unit_group_col(fit@splits@info, perm_mode_use)
        if (!is.null(scan_group_col) && !is.null(coldata_scan) &&
            !is.null(scan_group_col) && scan_group_col %in% names(coldata_scan) &&
            length(coldata_scan[[scan_group_col]]) == length(y_outcome_scan)) {
          # The scan refits its model on each permuted outcome, so the
          # permutation must keep each subject's labels together (a free
          # shuffle gave type-I 0.31 with clustered samples).
          scan_groups <- coldata_scan[[scan_group_col]]
          permute_outcome <- function(b) {
            y_outcome_scan[.design_perm_donor(y_outcome_scan, scan_groups)]
          }
        } else if (!is.null(coldata_scan) && !is.null(outcome_col) &&
            outcome_col %in% names(coldata_scan) &&
            perm_mode_use %in% c("subject_grouped", "batch_blocked", "study_loocv", "time_series")) {
          folds_perm <- list(list(test = seq_len(length(y_outcome_scan)), fold = 1L, repeat_id = 1L))
          perm_source <- .permute_labels_factory(
            cd = coldata_scan, outcome = outcome_col, mode = perm_mode_use,
            folds = folds_perm, perm_stratify = perm_stratify, time_block = time_block,
            block_len = block_len, seed = seed,
            group_col = fit@splits@info$group, batch_col = fit@splits@info$batch,
            study_col = fit@splits@info$study, time_col = fit@splits@info$time,
            # the scan refits on each permuted outcome, so it needs the
            # design-restricted permutation (within batch / study, time blocks)
            perm_refit = TRUE
          )
          permute_outcome <- function(b) perm_source(b)[[1]]
        }
        target_multivariate <- .target_scan_multivariate(
          X_scan_mv, y_outcome_scan, task, fit@splits, folds, coldata_scan, seed,
          B = target_scan_multivariate_B,
          max_components = target_scan_multivariate_components,
          interactions = target_scan_multivariate_interactions,
          positive_class = fit@info$positive_class,
          permute_outcome = permute_outcome
        )
      }
    }
  }

  if (nrow(batch_df)) {
    batch_df$mechanism_class <- "confounding_alignment"
    batch_df <- batch_df[, c("mechanism_class", setdiff(names(batch_df), "mechanism_class")), drop = FALSE]
  }
  if (nrow(target_df)) {
    target_df$mechanism_class <- "proxy_target_leakage"
    target_df$p_value_adj <- NA_real_
    target_df$flag_fdr <- NA
    if (identical(target_p_adjust, "none")) {
      target_df$flag_fdr <- as.logical(target_df$flag)
    } else if ("p_value" %in% names(target_df)) {
      finite_idx <- which(is.finite(target_df$p_value))
      if (length(finite_idx)) {
        target_df$p_value_adj[finite_idx] <- stats::p.adjust(
          target_df$p_value[finite_idx],
          method = target_p_adjust
        )
        target_df$flag_fdr <- !is.na(target_df$p_value_adj) &
          is.finite(target_df$p_value_adj) &
          target_df$p_value_adj <= target_alpha
      } else {
        target_df$flag_fdr <- rep(FALSE, nrow(target_df))
      }
    }
    target_df <- target_df[, c("mechanism_class", setdiff(names(target_df), "mechanism_class")), drop = FALSE]
  }
  if (nrow(target_multivariate)) {
    target_multivariate$mechanism_class <- "proxy_target_leakage"
    target_multivariate <- target_multivariate[, c("mechanism_class", setdiff(names(target_multivariate), "mechanism_class")), drop = FALSE]
  }

  # --- Duplicate / near-duplicate detection ---------------------------------
  dup_df <- data.frame()
  dup_null <- NULL
  if (is.null(X_ref) && !is.null(fit@info$X_ref)) X_ref <- fit@info$X_ref
  if (!is.null(X_ref)) {
    n_samples <- NA_integer_
    if (!is.null(fit@info$sample_ids)) {
      n_samples <- length(fit@info$sample_ids)
    }
    if (!is.finite(n_samples) || n_samples < 1L) {
      if (!is.null(fit@splits@info$coldata)) {
        n_samples <- nrow(fit@splits@info$coldata)
      }
    }
    if (!is.finite(n_samples) || n_samples < 1L) {
      if (isTRUE(compact) && length(fold_assignments)) {
        n_samples <- max(vapply(fold_assignments, length, integer(1)), na.rm = TRUE)
      }
    }
    if (!is.finite(n_samples) || n_samples < 1L) {
      n_samples <- suppressWarnings(max(vapply(folds, function(z) {
        idx <- c(z$train, z$test)
        if (length(idx)) max(idx) else 0L
      }, integer(1)), na.rm = TRUE))
    }
    if (!is.finite(n_samples) || n_samples < 1L) n_samples <- NA_integer_

    sample_ids_all <- resolve_sample_ids(fit, fallback_n = n_samples)
    if (!is.null(sample_ids_all) && length(sample_ids_all)) {
      sample_ids_all <- as.character(sample_ids_all)
    }

    X_use <- NULL
    if (!is.null(sample_ids_all) && length(sample_ids_all)) {
      X_use <- .align_by_ids(
        X_ref, sample_ids_all, sample_ids = sample_ids_all,
        warn = identical(duplicate_scope, "train_test"),
        strict_align = strict_align
      )
    }
    if (is.null(X_use)) {
      if (identical(duplicate_scope, "train_test")) {
        warning("X_ref not aligned to splits; duplicate_scope='train_test' skipped.", call. = FALSE)
      } else {
        warning("X_ref not aligned to splits; proceeding with duplicate_scope='all'.", call. = FALSE)
        X_use <- X_ref
      }
    }

    if (is.null(X_use)) {
      # skip duplicate detection when train/test alignment is required
    } else {
      X <- as.matrix(X_use)
    # Replace NA/NaN/Inf with column medians so RANN::nn2 doesn't fail
    if (anyNA(X) || any(!is.finite(X))) {
      col_med <- apply(X, 2, function(v) { v <- v[is.finite(v)]; if (length(v)) stats::median(v) else 0 })
      for (j in seq_len(ncol(X))) { bad <- !is.finite(X[, j]); if (any(bad)) X[bad, j] <- col_med[j] }
    }
    # Centre the columns first: on uncentred tabular data (age, glucose,
    # cholesterol, ...) every row points in nearly the same direction, so
    # unrelated rows looked like near-duplicates (1803 of 11175 pairs in a
    # test without duplicates). Columns are not scaled to unit variance: that
    # inflates noisy low-variance features (e.g. low-count genes) and hid
    # technical replicates. Identical rows stay identical.
    col_sd <- apply(X, 2, stats::sd)
    keep_col <- is.finite(col_sd) & col_sd > 0
    if (any(keep_col)) {
      X <- sweep(X[, keep_col, drop = FALSE], 2, colMeans(X[, keep_col, drop = FALSE]), "-")
    }
    X_cent <- X
    # choose feature space (also applied to the null rows below)
    to_space <- function(X) {
      if (feature_space == "rank") {
        X <- t(apply(X, 1, function(row) rank(row, ties.method = "average", na.last = "keep")))
        X[is.na(X)] <- 0
      }
      if (sim_method == "pearson") {
        X <- .row_center(X)
      }
      X
    }
    X <- to_space(X)
    # typical distance between two rows, from random pairs (RNG state kept)
    ref_dist <- NA_real_
    if (nrow(X) >= 10L) {
      old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
      set.seed(seed)
      n_ref <- min(2000L, nrow(X) * (nrow(X) - 1L) / 2L)
      ri <- sample.int(nrow(X), n_ref, replace = TRUE)
      rj <- sample.int(nrow(X), n_ref, replace = TRUE)
      if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old_seed, envir = globalenv())
      ok_ref <- ri != rj
      ref_dist <- stats::median(sqrt(rowSums((X[ri[ok_ref], , drop = FALSE] - X[rj[ok_ref], , drop = FALSE])^2)))
    }
    # Candidate pairs of one matrix under the full rule (angle, length,
    # distance); reused on null rows for the expected chance count.
    find_candidates <- function(X) {
    # row lengths (distance from the column means) before normalising:
    # duplicates point the same way AND lie at the same distance
    row_len <- sqrt(rowSums(X^2))
    X_dist <- X
    Xn <- .row_l2_normalize(X)
    n <- nrow(Xn)
    p <- ncol(Xn)
    candidate_pairs <- NULL

    sim_cut <- sim_threshold

    use_ann <- (n > 500 || (n * p > 1.5e6)) &&
               requireNamespace("RANN", quietly = TRUE)

    if (use_ann) {
      # approximate k-NN search; cosine/pearson ~ 1 - 0.5*||u - v||^2 for unit vectors
      nn <- RANN::nn2(Xn, k = min(nn_k + 1, n))  # includes self
      idx <- rep(seq_len(n), times = ncol(nn$nn.idx))
      jdx <- as.vector(nn$nn.idx)
      mask <- (idx != jdx)
      idx <- idx[mask]
      jdx <- jdx[mask]
      # compute similarity for candidate pairs
      simv <- rowSums(Xn[idx, , drop = FALSE] * Xn[jdx, , drop = FALSE])
      keep <- which(simv >= sim_cut)
      if (length(keep)) {
        candidate_pairs <- data.frame(i = idx[keep], j = jdx[keep], sim = simv[keep])
      }
    } else if (n > 500) {
      # chunked exact computation — avoids full n*n allocation
      block_size <- 200L
      pair_list <- list()
      for (start in seq(1L, n, by = block_size)) {
        end <- min(start + block_size - 1L, n)
        block_idx <- start:end
        S_block <- Xn[block_idx, , drop = FALSE] %*% t(Xn)
        # zero out self-matches and upper triangle within the block
        for (bi in seq_along(block_idx)) {
          ri <- block_idx[bi]
          S_block[bi, ri:n] <- 0
        }
        hits <- which(S_block >= sim_cut, arr.ind = TRUE)
        if (nrow(hits) > 0) {
          pair_list[[length(pair_list) + 1L]] <- data.frame(
            i = block_idx[hits[, 1]],
            j = hits[, 2],
            sim = S_block[hits]
          )
        }
      }
      if (length(pair_list)) {
        candidate_pairs <- do.call(rbind, pair_list)
      }
    } else {
      # exact small-n path
      S <- .cosine_sim_block(Xn)
      S[upper.tri(S, TRUE)] <- 0
      which_dup <- which(S >= sim_cut, arr.ind = TRUE)
      if (nrow(which_dup) > 0)
        candidate_pairs <- data.frame(i = which_dup[, 1], j = which_dup[, 2], sim = S[which_dup])
    }

    if (!is.null(candidate_pairs)) {
      # Cosine ignores length; in low dimensions unrelated rows often point the
      # same way by chance (28 false pairs with 3 tabular features). Keep pairs
      # whose lengths agree within 10%.
      len_i <- row_len[candidate_pairs$i]; len_j <- row_len[candidate_pairs$j]
      len_ok <- (pmin(len_i, len_j) / pmax(len_i, len_j, 1e-12)) >= 0.9 |
        pmax(len_i, len_j) < 1e-12
      # and much closer than typical pairs (10% of the median distance):
      # in a few dimensions, outlying rows that point the same way passed the
      # angle and length checks by chance (a "duplicate" among 3 random
      # features in the README example). At the 0.995 cut-off two rows of
      # equal length are ~7% of a typical distance apart, so this only
      # removes chance pairs.
      if (is.finite(ref_dist) && ref_dist > 0) {
        d_ij <- sqrt(rowSums((X_dist[candidate_pairs$i, , drop = FALSE] -
                              X_dist[candidate_pairs$j, , drop = FALSE])^2))
        # with fewer than 5 features chance near-matches are common (two
        # patients close on 3 variables), so only identical rows count
        d_max <- if (ncol(X_dist) < 5L) 1e-8 * ref_dist else 0.1 * ref_dist
        len_ok <- len_ok & d_ij <= d_max
      }
      candidate_pairs <- candidate_pairs[len_ok %in% TRUE, , drop = FALSE]
      if (!nrow(candidate_pairs)) candidate_pairs <- NULL
    }
    if (!is.null(candidate_pairs)) {
      # Canonicalize and deduplicate pairs (kNN branch may produce (i,j) and (j,i))
      swap <- candidate_pairs$i > candidate_pairs$j
      tmp <- candidate_pairs$i[swap]
      candidate_pairs$i[swap] <- candidate_pairs$j[swap]
      candidate_pairs$j[swap] <- tmp
      candidate_pairs <- candidate_pairs[!duplicated(candidate_pairs[, c("i", "j")]), ]
    }
    candidate_pairs
    }
    candidate_pairs <- find_candidates(X)
    n <- nrow(X)
      compute_cross_fold <- function(pairs) {
        n_pairs <- nrow(pairs)
        if (!n_pairs) return(logical(0))
        if (!is.finite(n_samples) || n_samples < 1L) return(rep(NA, n_pairs))
        if (is.null(folds) || !length(folds)) return(rep(NA, n_pairs))
        split_mode <- fit@splits@mode %||% NA_character_

        if (!identical(split_mode, "time_series")) {
          fold_map_by_repeat <- NULL
          if (isTRUE(compact) && length(fold_assignments)) {
            ok_len <- all(vapply(fold_assignments, function(vec) {
              length(vec) == n_samples
            }, logical(1)))
            if (isTRUE(ok_len)) {
              fold_map_by_repeat <- lapply(fold_assignments, function(vec) as.integer(vec))
            }
          }
          if (is.null(fold_map_by_repeat)) {
            repeat_ids <- vapply(folds, function(f) {
              as.integer(f$repeat_id %||% 1L)
            }, integer(1))
            n_rep <- suppressWarnings(max(repeat_ids, na.rm = TRUE))
            if (!is.finite(n_rep) || n_rep < 1L) return(rep(NA, n_pairs))
            fold_map_by_repeat <- lapply(seq_len(n_rep), function(r) rep(NA_integer_, n_samples))
            for (i in seq_along(folds)) {
              r <- repeat_ids[[i]]
              test <- resolve_test_idx(folds[[i]])
              if (length(test)) {
                fold_id <- folds[[i]]$fold %||% i
                fold_map_by_repeat[[r]][test] <- fold_id
              }
            }
          }
          cross <- rep(FALSE, n_pairs)
          i_idx <- pairs$i
          j_idx <- pairs$j
          for (fm in fold_map_by_repeat) {
            if (length(fm) != n_samples) next
            fi <- fm[i_idx]
            fj <- fm[j_idx]
            valid <- !is.na(fi) & !is.na(fj)
            cross <- cross | (valid & fi != fj)
          }
          return(cross)
        }

        fold_map <- rep(NA_integer_, n_samples)
        time_vec <- NULL
        time_col <- fit@splits@info$time %||% NULL
        cd_time <- fit@splits@info$coldata %||% NULL
        if (!is.null(cd_time) && !is.null(time_col) && time_col %in% names(cd_time)) {
          time_vec <- cd_time[[time_col]]
        }
        fold_tmin <- NULL
        if (!is.null(time_vec) && length(time_vec) == n_samples) {
          fold_tmin <- rep(time_vec[1], length(folds))
          fold_tmin[] <- NA
        }
        for (i in seq_along(folds)) {
          test <- resolve_test_idx(folds[[i]])
          if (!length(test)) next
          fold_map[test] <- i
          if (!is.null(fold_tmin)) {
            fold_tmin[i] <- suppressWarnings(min(time_vec[test]))
          }
        }
        if (!is.null(time_vec) && length(time_vec) == n_samples && !is.null(fold_tmin)) {
          split_horizon <- fit@splits@info$horizon %||% 0
          cross <- rep(FALSE, n_pairs)
          i_idx <- pairs$i
          j_idx <- pairs$j
          fi <- fold_map[i_idx]
          fj <- fold_map[j_idx]
          idx_i <- which(!is.na(fi))
          if (length(idx_i)) {
            tmin_i <- fold_tmin[fi[idx_i]]
            valid_i <- which(!is.na(tmin_i))
            if (length(valid_i)) {
              idx_i <- idx_i[valid_i]
              tmin_i <- tmin_i[valid_i]
              if (split_horizon == 0) {
                cross[idx_i] <- time_vec[j_idx[idx_i]] < tmin_i
              } else {
                cutoff <- tmin_i - split_horizon
                cross[idx_i] <- time_vec[j_idx[idx_i]] <= cutoff
              }
            }
          }
          idx_j <- which(!is.na(fj))
          if (length(idx_j)) {
            tmin_j <- fold_tmin[fj[idx_j]]
            valid_j <- which(!is.na(tmin_j))
            if (length(valid_j)) {
              idx_j <- idx_j[valid_j]
              tmin_j <- tmin_j[valid_j]
              if (split_horizon == 0) {
                cross[idx_j] <- cross[idx_j] | (time_vec[i_idx[idx_j]] < tmin_j)
              } else {
                cutoff <- tmin_j - split_horizon
                cross[idx_j] <- cross[idx_j] | (time_vec[i_idx[idx_j]] <= cutoff)
              }
            }
          }
          return(cross)
        }

        has_train <- any(vapply(folds, function(f) !is.null(f$train), logical(1)))
        if (!has_train) return(rep(NA, n_pairs))
        cross <- rep(FALSE, n_pairs)
        for (i in seq_along(folds)) {
          fold <- folds[[i]]
          if (is.null(fold$train) || is.null(fold$test)) next
          train <- fold$train
          test <- fold$test
          if (!length(train) || !length(test)) next
          train_mask <- rep(FALSE, n_samples)
          test_mask <- rep(FALSE, n_samples)
          train_mask[train] <- TRUE
          test_mask[test] <- TRUE
          cross <- cross | (test_mask[pairs$i] & train_mask[pairs$j]) |
            (test_mask[pairs$j] & train_mask[pairs$i])
        }
        cross
      }

    n_dup_observed <- 0L
    if (!is.null(candidate_pairs)) {
      cross_fold <- compute_cross_fold(candidate_pairs)
      if (length(cross_fold)) {
        candidate_pairs$cross_fold <- cross_fold
      }
      if (identical(duplicate_scope, "train_test")) {
        keep <- which(!is.na(cross_fold) & cross_fold)
        if (length(keep)) {
          candidate_pairs <- candidate_pairs[keep, , drop = FALSE]
        } else {
          candidate_pairs <- candidate_pairs[0, , drop = FALSE]
        }
      }
      n_dup_observed <- nrow(candidate_pairs)

      if (nrow(candidate_pairs) > 0) {
        if (sim_method == "cosine") {
          candidate_pairs$cos_sim <- candidate_pairs$sim
        } else if (sim_method == "pearson") {
          candidate_pairs$pearson <- candidate_pairs$sim
        }
        # sort and cap
        ord <- order(candidate_pairs$sim, decreasing = TRUE)
        candidate_pairs <- candidate_pairs[ord, , drop = FALSE]
        if (nrow(candidate_pairs) > max_pairs)
          candidate_pairs <- candidate_pairs[seq_len(max_pairs), , drop = FALSE]
        dup_df <- candidate_pairs
      }
    }
    # Expected number of pairs passing the same rule by chance (JSS review,
    # L3.4): null rows drawn from a Gaussian with the observed feature
    # covariance (no sample is a copy of another), scaled to the pairs in
    # scope.
    if (duplicate_null_reps > 0L && n >= 10L) {
      dup_null <- .dup_null_expected(
        X_cent, to_space, find_candidates, compute_cross_fold,
        scope = duplicate_scope, reps = duplicate_null_reps, seed = seed
      )
      dup_null$observed <- n_dup_observed
      dup_null$enrichment <- if (is.finite(dup_null$expected) && dup_null$expected > 0) {
        n_dup_observed / dup_null$expected
      } else {
        NA_real_
      }
      dup_null <- dup_null[, c("scope", "observed", "expected", "enrichment",
                               "null_rows", "reps")]
    }
    }
  }
  if (nrow(dup_df)) {
    dup_df$mechanism_class <- "duplicate_overlap"
    dup_df <- dup_df[, c("mechanism_class", setdiff(names(dup_df), "mechanism_class")), drop = FALSE]
  }

  mechanism_summary <- .bio_mechanism_summary(
    perm_df = perm_df,
    batch_df = batch_df,
    target_df = target_df,
    dup_df = dup_df,
    split_mode = fit@splits@mode %||% NA_character_
  )

  # --- Assemble S4 object ----------------------------------------------------
  perm_values <- if (isTRUE(return_perm)) perm_vals else numeric(0)

  new("LeakAudit",
      fit = fit,
      permutation_gap = perm_df,
      perm_values = perm_values,
      batch_assoc = batch_df,
      target_assoc = target_df,
      duplicates = dup_df,
      trail = trail,
      info = list(
        n_perm = B,
        perm_stratify = perm_stratify,
        perm_method = perm_method,
        perm_mode = perm_mode_use,
        perm_null = if (isTRUE(perm_refit)) {
          paste0("refit_", perm_folds_used, "_folds")
        } else {
          "global_shuffle"
        },
        perm_folds = perm_folds_used,
        perm_folds_reason = perm_folds_reason,
        perm_scheme = perm_scheme,
        perm_summary = perm_summary,
        perm_gap_summaries = perm_gap_summaries,
        perm_refit_mode = perm_refit_mode,
        perm_refit_reason = perm_refit_reason,
        perm_refit_auto_max = perm_refit_auto_max,
        parallel = parallel,
        target_scan = target_scan,
        target_scan_multivariate = target_scan_multivariate,
        target_scan_multivariate_B = target_scan_multivariate_B,
        target_scan_multivariate_components = target_scan_multivariate_components,
        target_scan_multivariate_interactions = target_scan_multivariate_interactions,
        target_multivariate = target_multivariate,
        target_threshold = target_threshold,
        target_p_adjust = target_p_adjust,
        target_alpha = target_alpha,
        sim_method = sim_method,
        feature_space = feature_space,
        duplicate_threshold = sim_threshold,
        duplicate_scope = duplicate_scope,
        duplicate_null = dup_null,
        taxonomy = .bio_leakage_taxonomy(),
        mechanism_summary = mechanism_summary,
        nn_k = nn_k,
        max_pairs = max_pairs,
        batch_cols = batch_cols,
        permutation_se = p_se,
        ci_delta = seci$ci,
        se_delta = seci$se,
        ci_method = ci_method,
        include_z = include_z,
        provenance = fit@info$provenance %||% NULL
      ))
}

#' Audit leakage per learner
#'
#' Runs [audit_leakage()] separately for each learner recorded in a [LeakFit]
#' and returns a named list of [LeakAudit] objects. Use this when a single fit
#' contains predictions for multiple models and you want model-specific audits.
#' If predictions do not include learner IDs, only a single audit can be run and
#' requesting multiple learners is an error.
#'
#' @param fit A [LeakFit] object produced by [fit_resample()]. It must contain
#'   predictions and split metadata. Learner IDs must be present in predictions
#'   to audit multiple models.
#' @param metric Character scalar. One of `"auc"`, `"pr_auc"`, `"accuracy"`,
#'   `"macro_f1"`, `"log_loss"`, `"rmse"`, or `"cindex"`. Controls which metric
#'   is audited for each learner.
#' @param learners Character vector or NULL. If NULL (default), audits all
#'   learners found in predictions. If provided, must match learner IDs stored in
#'   the predictions. Supplying more than one learner requires learner IDs.
#' @param parallel_learners Logical scalar. If TRUE, runs per-learner audits in
#'   parallel using `future.apply` (if installed). This changes runtime but not
#'   the audit results.
#' @param mc.cores Integer scalar or NULL. Number of workers used when
#'   `parallel_learners = TRUE`. Defaults to the minimum of available cores and
#'   the number of learners.
#' @param ... Additional named arguments forwarded to [audit_leakage()] for each
#'   learner. These control the audit itself. Common options include:
#'   `B` (integer permutations), `perm_stratify` (logical or `"auto"`),
#'   `perm_refit` (logical), `perm_refit_spec` (list),
#'   `time_block` (character), `block_len` (integer or NULL), `include_z`
#'   (logical), `ci_method` (character), `boot_B` (integer), `parallel`
#'   (logical), `seed` (integer), `return_perm` (logical), `batch_cols`
#'   (character vector), `coldata` (data.frame), `X_ref` (matrix/data.frame),
#'   `target_scan` (logical), `target_threshold` (numeric),
#'   `target_p_adjust` (character), `target_alpha` (numeric),
#'   `feature_space` (character), `sim_method` (character), `sim_threshold` (numeric),
#'   `nn_k` (integer), `max_pairs` (integer), and `duplicate_scope` (character).
#'   See [audit_leakage()] for full definitions; changing these values changes
#'   each learner's audit.
#' @return A named list of \code{\linkS4class{LeakAudit}} objects, where each
#'   element is keyed by the learner ID (character string). Each
#'   \code{LeakAudit} object contains the same slots as described in
#'   \code{\link{audit_leakage}}: \code{fit}, \code{permutation_gap},
#'   \code{perm_values}, \code{batch_assoc}, \code{target_assoc},
#'   \code{duplicates}, \code{trail}, and \code{info}. Use \code{names()} to
#'   retrieve learner IDs, and access individual audits with \code{[[learner_id]]}
#'   or \code{$learner_id}. Each audit reflects the performance and diagnostics
#'   for that specific learner's predictions.
#' @examples
#' set.seed(1)
#' df <- data.frame(
#'   subject = rep(1:6, each = 2),
#'   outcome = factor(rep(c(0, 1), 6)),
#'   x1 = rnorm(12),
#'   x2 = rnorm(12)
#' )
#' splits <- make_split_plan(df, outcome = "outcome",
#'                       mode = "subject_grouped", group = "subject",
#'                       v = 3, progress = FALSE)
#' custom <- list(
#'   glm = list(
#'     fit = function(x, y, task, weights, ...) {
#'       stats::glm(y ~ ., data = data.frame(y = y, x),
#'                  family = stats::binomial(), weights = weights)
#'     },
#'     predict = function(object, newdata, task, ...) {
#'       as.numeric(stats::predict(object,
#'                                 newdata = as.data.frame(newdata),
#'                                 type = "response"))
#'     }
#'   )
#' )
#' custom$glm2 <- custom$glm
#' fit <- fit_resample(df, outcome = "outcome", splits = splits,
#'                     learner = c("glm", "glm2"), custom_learners = custom,
#'                     metrics = "auc", refit = FALSE, seed = 1)
#' audits <- audit_leakage_by_learner(fit, metric = "auc", B = 10,
#'                                    perm_stratify = FALSE)
#' names(audits)
#'
#' @export
audit_leakage_by_learner <- function(fit,
                                     metric = c("auc", "pr_auc", "accuracy", "macro_f1", "log_loss", "rmse", "cindex"),
                                     learners = NULL,
                                     parallel_learners = FALSE,
                                     mc.cores = NULL,
                                     ...) {
  metric <- match.arg(metric)
  dots <- list(...)
  if ("learner" %in% names(dots)) {
    stop("Use `learners` to select models; do not pass `learner` to audit_leakage_by_learner().")
  }

  pred_list <- lapply(fit@predictions, function(df) data.frame(df, stringsAsFactors = FALSE))
  pred_df <- if (length(pred_list)) do.call(rbind, pred_list) else NULL
  if (is.null(pred_df) || !nrow(pred_df)) {
    stop("No predictions available in LeakFit object.")
  }

  has_learner <- "learner" %in% names(pred_df)
  if (is.null(learners)) {
    if (has_learner) {
      learners <- unique(as.character(pred_df$learner))
    } else if (!is.null(fit@metrics) && "learner" %in% names(fit@metrics)) {
      learners <- unique(as.character(fit@metrics$learner))
    } else {
      learners <- character(0)
    }
  }

  if (!length(learners)) {
    stop("No learner names found to audit.")
  }

  if (has_learner) {
    available <- unique(as.character(pred_df$learner))
    missing <- setdiff(learners, available)
    if (length(missing)) {
      stop(sprintf("Learner(s) not found in predictions: %s", paste(missing, collapse = ", ")))
    }
  } else if (length(learners) > 1L) {
    stop("Predictions do not include learner IDs; cannot audit per learner. Refit with updated bioLeak.")
  } else {
    warning("Predictions do not include learner IDs; returning a single audit without learner filtering.")
  }

  if (isTRUE(parallel_learners)) {
    if (!requireNamespace("future.apply", quietly = TRUE)) {
      warning("parallel_learners=TRUE requires the 'future.apply' package; using sequential execution.")
      parallel_learners <- FALSE
    }
  }
  if (isTRUE(parallel_learners)) {
    if (is.null(mc.cores)) {
      detected <- parallel::detectCores()
      if (is.na(detected) || detected < 1L) detected <- 1L
      mc.cores <- min(length(learners), detected)
    }
    mc.cores <- max(1L, as.integer(mc.cores))
    if (requireNamespace("future", quietly = TRUE)) {
      old_plan <- future::plan()
      on.exit(future::plan(old_plan), add = TRUE)
      future::plan(future::multisession, workers = mc.cores)
    }
  }

  runner <- function(ln) {
    audit_leakage(fit, metric = metric, learner = if (has_learner) ln else NULL, ...)
  }
  audits <- if (isTRUE(parallel_learners)) {
    future.apply::future_lapply(learners, runner, future.seed = TRUE)
  } else {
    lapply(learners, runner)
  }
  names(audits) <- learners
  class(audits) <- c("LeakAuditList", class(audits))
  audits
}

#' @export
print.LeakAuditList <- function(x, digits = 3, ...) {
  n <- length(x)
  cat(sprintf("LeakAuditList with %d learner%s\n", n, ifelse(n == 1L, "", "s")))
  if (!n) return(invisible(x))

  learners <- names(x)
  if (is.null(learners) || any(!nzchar(learners))) {
    learners <- paste0("learner_", seq_len(n))
  }

  summary_rows <- lapply(seq_along(x), function(i) {
    aud <- x[[i]]
    pg <- if (inherits(aud, "LeakAudit")) aud@permutation_gap else NULL
    metric_obs <- NA_real_
    perm_mean <- NA_real_
    gap <- NA_real_
    p_value <- NA_real_
    z_val <- NA_real_
    n_perm <- NA_real_
    if (!is.null(pg) && nrow(pg) > 0) {
      metric_obs <- pg$metric_obs[1]
      perm_mean <- pg$perm_mean[1]
      gap <- pg$gap[1]
      p_value <- pg$p_value[1]
      if ("z" %in% names(pg)) z_val <- pg$z[1]
      if ("n_perm" %in% names(pg)) n_perm <- pg$n_perm[1]
    }

    batch_df <- if (inherits(aud, "LeakAudit")) aud@batch_assoc else NULL
    # batch-outcome evidence (JSS review, L1.1): the fold x batch table
    # describes the split and is not shown here
    batch_outcome_p <- NA_real_
    batch_outcome_col <- NA_character_
    batch_outcome_effect <- NA_real_
    batch_span_max <- NA_real_
    if (!is.null(batch_df) && nrow(batch_df) > 0 && "outcome_pval_adj" %in% names(batch_df)) {
      pvals <- batch_df$outcome_pval_adj
      if (any(is.finite(pvals))) {
        idx <- which.min(pvals)
        batch_outcome_p <- pvals[idx]
        batch_outcome_col <- as.character(batch_df$batch_col[idx])
        batch_outcome_effect <- batch_df$outcome_effect[idx]
      }
      if (any(is.finite(batch_df$span_frac))) {
        batch_span_max <- max(batch_df$span_frac, na.rm = TRUE)
      }
    }
    ms <- if (inherits(aud, "LeakAudit")) aud@info$mechanism_summary else NULL
    confounding_flag <- if (is.data.frame(ms) && nrow(ms)) {
      isTRUE(ms$flagged[ms$mechanism_class == "confounding_alignment"])
    } else {
      NA
    }

    dup_df <- if (inherits(aud, "LeakAudit")) aud@duplicates else NULL
    dup_pairs <- NA_real_
    dup_max_sim <- NA_real_
    if (!is.null(dup_df)) {
      if (nrow(dup_df) > 0) {
        dup_pairs <- nrow(dup_df)
        if ("sim" %in% names(dup_df)) {
          dup_max_sim <- max(dup_df$sim, na.rm = TRUE)
        } else if ("cos_sim" %in% names(dup_df)) {
          dup_max_sim <- max(dup_df$cos_sim, na.rm = TRUE)
        } else if ("pearson" %in% names(dup_df)) {
          dup_max_sim <- max(dup_df$pearson, na.rm = TRUE)
        }
      } else if (ncol(dup_df) > 0) {
        dup_pairs <- 0
      }
    }
    dup_threshold <- if (inherits(aud, "LeakAudit") &&
                         !is.null(aud@info$duplicate_threshold)) {
      aud@info$duplicate_threshold
    } else {
      NA_real_
    }

    data.frame(
      learner = learners[[i]],
      metric_obs = metric_obs,
      perm_mean = perm_mean,
      gap = gap,
      p_value = p_value,
      z = z_val,
      n_perm = n_perm,
      batch_outcome_p = batch_outcome_p,
      batch_outcome_col = batch_outcome_col,
      batch_outcome_effect = batch_outcome_effect,
      batch_span_max = batch_span_max,
      confounding_flag = confounding_flag,
      dup_pairs = dup_pairs,
      dup_threshold = dup_threshold,
      dup_max_sim = dup_max_sim,
      stringsAsFactors = FALSE
    )
  })

  summary_df <- do.call(rbind, summary_rows)
  if (nrow(summary_df)) {
    numeric_cols <- vapply(summary_df, is.numeric, logical(1))
    summary_df[numeric_cols] <- lapply(summary_df[numeric_cols], function(v) round(v, digits))
    print(summary_df, row.names = FALSE)
  }
  invisible(x)
}

.coerce_truth_like <- function(template, values) {
  if (inherits(template, "Surv")) {
    values
  } else if (is.factor(template)) {
    factor(values, levels = levels(template))
  } else if (is.logical(template)) {
    as.logical(values)
  } else if (is.numeric(template)) {
    as.numeric(values)
  } else {
    values
  }
}


# Mean of the per-fold metric values (folds where the metric is undefined,
# e.g. a single-class test fold for AUC, are dropped). Unlike the pooled
# metric, it does not compare predictions across fold models, so it is
# insensitive to between-fold shifts in the models' baselines.
.fold_mean_metric <- function(metric, task, pred_df, fold) {
  if (is.null(pred_df) || !nrow(pred_df) || is.null(fold) || length(fold) != nrow(pred_df)) {
    return(NA_real_)
  }
  vals <- vapply(split(seq_len(nrow(pred_df)), fold), function(ix) {
    d <- pred_df[ix, , drop = FALSE]
    v <- tryCatch(.metric_value(metric, task, d$truth, d$pred, pred_df = d),
                  error = function(e) NA_real_)
    if (length(v) != 1L || !is.finite(v)) NA_real_ else as.numeric(v)
  }, numeric(1))
  if (!any(is.finite(vals))) return(NA_real_)
  mean(vals, na.rm = TRUE)
}

# Named vector of the requested summaries ("pooled" and/or "fold_mean") of
# out-of-fold predictions.
.perm_metric_summaries <- function(metric, task, pred_df, fold,
                                   summaries = c("pooled", "fold_mean")) {
  out <- stats::setNames(rep(NA_real_, length(summaries)), summaries)
  if (is.null(pred_df) || !nrow(pred_df)) return(out)
  if ("pooled" %in% summaries) {
    out[["pooled"]] <- .metric_value(metric, task, pred_df$truth, pred_df$pred,
                                     pred_df = pred_df)
  }
  if ("fold_mean" %in% summaries) {
    out[["fold_mean"]] <- .fold_mean_metric(metric, task, pred_df, fold)
  }
  out
}

# Permutation-gap statistics for one observed value and its null draws.
.perm_gap_stats <- function(obs, vals, higher_better) {
  out <- list(perm_mean = NA_real_, perm_sd = NA_real_, p_value = NA_real_,
              p_se = NA_real_, gap = NA_real_)
  finite_perm <- is.finite(vals)
  if (length(obs) != 1L || !is.finite(obs) || !any(finite_perm)) return(out)
  out$perm_mean <- mean(vals, na.rm = TRUE)
  out$perm_sd <- stats::sd(vals, na.rm = TRUE)
  exceed <- if (higher_better) vals[finite_perm] >= obs else vals[finite_perm] <= obs
  out$p_value <- (1 + sum(exceed)) / (1 + sum(finite_perm))
  out$p_se <- sqrt(out$p_value * (1 - out$p_value) / (sum(finite_perm) + 1))
  out$gap <- if (higher_better) obs - out$perm_mean else out$perm_mean - obs
  out
}
