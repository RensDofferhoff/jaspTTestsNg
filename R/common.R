# Shared helpers for all 6 analyses in `jaspTTestsNg` (Classical + Bayesian).
# Uses base R + `jaspNg` + `jaspGraphsNg` (+ `BayesFactor`/`logspline` in Bayesian core; zero `car`/`plyr`/`ggplot2`/`jaspBase`).

.norm_ci <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.finite(v) && v > 1.0 && v < 100.0) v / 100.0 else v
}

.r_alt <- function(alt) {
  if (identical(alt, "greater")) "greater"
  else if (identical(alt, "less")) "less"
  else "two.sided"
}

.jg_hyp <- function(alt) {
  if (identical(alt, "greater")) "greater"
  else if (identical(alt, "less")) "less"
  else "two-sided"
}

.vovk_sellke_mpr <- function(p) {
  jaspBayesNg::jb_vovk_sellke_mpr(p)
}

#' Normalize `pairs` option from QML (`{types, value}`), JSON list-of-lists, or 2-col matrix.
.parse_pairs <- function(raw_pairs) {
  if (is.null(raw_pairs) || length(raw_pairs) == 0L) return(list())
  if (is.list(raw_pairs) && !is.null(names(raw_pairs)) && "value" %in% names(raw_pairs)) {
    raw_pairs <- raw_pairs$value
  }
  out <- list()
  if (is.matrix(raw_pairs)) {
    if (ncol(raw_pairs) < 2L) return(list())
    for (r in seq_len(nrow(raw_pairs))) {
      v1 <- as.character(raw_pairs[r, 1L])
      v2 <- as.character(raw_pairs[r, 2L])
      if (!is.na(v1) && !is.na(v2) && nzchar(v1) && nzchar(v2)) {
        out[[length(out) + 1L]] <- c(v1, v2)
      }
    }
    return(out)
  }
  if (is.list(raw_pairs)) {
    for (el in raw_pairs) {
      if (is.list(el) && !is.null(names(el)) && "value" %in% names(el)) el <- el$value
      vec <- as.character(unlist(el, use.names = FALSE))
      if (length(vec) >= 2L && !is.na(vec[1L]) && !is.na(vec[2L]) && nzchar(vec[1L]) && nzchar(vec[2L])) {
        out[[length(out) + 1L]] <- c(vec[1L], vec[2L])
      }
    }
  }
  out
}

#' Validate `min_numeric_levels = 2L` for columns selected inside `pairs` (`opt_list`).
.validate_pairs_min_numeric_levels <- function(data, all_vars) {
  if (length(all_vars) == 0L) return(invisible(NULL))
  cols <- unique(all_vars[all_vars %in% data$columns])
  if (length(cols) == 0L) return(invisible(NULL))
  df <- data$select(cols)$to_data_frame()
  errs <- list()
  for (i in seq_along(cols)) {
    col <- cols[i]
    vec <- df[[i]]
    num <- if (is.numeric(vec)) vec else suppressWarnings(as.numeric(as.character(vec)))
    actual_num <- length(unique(num[is.finite(num)]))
    if (actual_num < 2L) {
      disp <- data$display_name(col)
      errs[[length(errs) + 1L]] <- jaspNg::jasp_option_error(
        option   = "pairs",
        message  = sprintf(
          "Minimum number of numeric values is 2. Variable %s has only %d different numeric values.",
          disp, actual_num
        ),
        variable = disp,
        code     = "min_numeric_levels"
      )
    }
  }
  if (length(errs) > 0L) {
    jaspNg::jasp_validation_error(option_errors = errs)
  }
  invisible(NULL)
}

#' Exact non-central t confidence limits (MBESS v4.6 M1/M2 method, matches Classic jaspTTests).
.conf_limits_nct <- function(ncp, df, alpha_lower, alpha_upper, tol = 1e-9) {
  if (!is.finite(ncp) || !is.finite(df) || df <= 0) {
    return(c(NA_real_, NA_real_))
  }
  m1 <- tryCatch({
    min_ncp <- min(-150, -5 * abs(ncp) - 20)
    max_ncp <- max(150, 5 * abs(ncp) + 20)
    fn_lo <- function(v) (stats::qt(alpha_lower, df = df, ncp = v, lower.tail = FALSE) - ncp)^2
    fn_hi <- function(v) (stats::qt(alpha_upper, df = df, ncp = v, lower.tail = TRUE) - ncp)^2
    lo <- if (alpha_lower == 0) -Inf else suppressWarnings(stats::optimize(fn_lo, c(min_ncp, max_ncp), tol = tol)$minimum)
    hi <- if (alpha_upper == 0) Inf else suppressWarnings(stats::optimize(fn_hi, c(min_ncp, max_ncp), tol = tol)$minimum)
    p_lo <- if (alpha_lower == 0) 0 else suppressWarnings(stats::pt(ncp, df = df, ncp = lo, lower.tail = FALSE))
    p_hi <- if (alpha_upper == 0) 0 else suppressWarnings(stats::pt(ncp, df = df, ncp = hi, lower.tail = TRUE))
    list(lo = lo, p_lo = p_lo, hi = hi, p_hi = p_hi)
  }, error = function(e) NULL)

  m2 <- tryCatch({
    fn_lo <- function(v) (stats::qt(alpha_lower, df = df, ncp = v, lower.tail = FALSE) - ncp)^2
    fn_hi <- function(v) (stats::qt(alpha_upper, df = df, ncp = v, lower.tail = TRUE) - ncp)^2
    lo <- if (alpha_lower == 0) -Inf else suppressWarnings(stats::nlm(fn_lo, p = ncp)$estimate)
    hi <- if (alpha_upper == 0) Inf else suppressWarnings(stats::nlm(fn_hi, p = ncp)$estimate)
    p_lo <- if (alpha_lower == 0) 0 else suppressWarnings(stats::pt(ncp, df = df, ncp = lo, lower.tail = FALSE))
    p_hi <- if (alpha_upper == 0) 0 else suppressWarnings(stats::pt(ncp, df = df, ncp = hi, lower.tail = TRUE))
    list(lo = lo, p_lo = p_lo, hi = hi, p_hi = p_hi)
  }, error = function(e) NULL)

  pick <- function(val1, err1, val2, err2) {
    ok1 <- !is.null(val1) && is.finite(err1)
    ok2 <- !is.null(val2) && is.finite(err2)
    if (ok1 && ok2) if (err1 <= err2) val1 else val2
    else if (ok1) val1
    else if (ok2) val2
    else NA_real_
  }

  lo <- pick(
    if (!is.null(m1)) m1$lo else NULL,
    if (!is.null(m1)) (m1$p_lo - alpha_lower)^2 else Inf,
    if (!is.null(m2)) m2$lo else NULL,
    if (!is.null(m2)) (m2$p_lo - alpha_lower)^2 else Inf
  )
  hi <- pick(
    if (!is.null(m1)) m1$hi else NULL,
    if (!is.null(m1)) (m1$p_hi - alpha_upper)^2 else Inf,
    if (!is.null(m2)) m2$hi else NULL,
    if (!is.null(m2)) (m2$p_hi - alpha_upper)^2 else Inf
  )
  c(as.numeric(lo), as.numeric(hi))
}

#' Exact Fisher-z CI for rank-biserial correlation (matches Classic jaspTTests).
.rank_biserial_ci <- function(r_rb, se_z, ci_level, alt_r) {
  if (!is.finite(r_rb) || !is.finite(se_z)) return(c(NA_real_, NA_real_))
  z_r <- suppressWarnings(atanh(r_rb))
  if (identical(alt_r, "two.sided")) {
    sort(c(
      tanh(z_r + stats::qnorm((1 - ci_level) / 2) * se_z),
      tanh(z_r + stats::qnorm((1 + ci_level) / 2) * se_z)
    ))
  } else if (identical(alt_r, "less")) {
    sort(c(-Inf, tanh(z_r + stats::qnorm(ci_level) * se_z)))
  } else {
    sort(c(tanh(z_r + stats::qnorm(1 - ci_level) * se_z), Inf))
  }
}

#' Exact one-sample Z-test (matches Classic `alexanderZTest.R`).
.z_test_one_sample <- function(x, mu = 0, sigma = 1, alt_r = "two.sided",
                               ci_mean = 0.95, ci_es = 0.95) {
  n <- length(x)
  if (n <= 1L) jaspNg::jasp_validation_error("At least 2 finite observations are required.")
  if (!is.finite(sigma) || sigma <= 0) {
    jaspNg::jasp_validation_error("Z-test standard deviation must be positive.")
  }
  xbar <- mean(x)
  est <- xbar - mu
  d <- est / sigma
  z <- sqrt(n) * d
  se_mean <- sigma / sqrt(n)

  ci_from_z <- function(z_val, ci_lvl, sd_err) {
    alpha <- if (identical(alt_r, "two.sided")) (1 - ci_lvl) / 2 else 1 - ci_lvl
    dev <- stats::qnorm(1 - alpha)
    if (identical(alt_r, "two.sided")) c(sd_err * z_val - sd_err * dev, sd_err * z_val + sd_err * dev)
    else if (identical(alt_r, "greater")) c(sd_err * z_val - sd_err * dev, Inf)
    else c(-Inf, sd_err * z_val + sd_err * dev)
  }

  p_val <- switch(alt_r,
    two.sided = 2 * stats::pnorm(-abs(z)),
    less      = stats::pnorm(z),
    greater   = 1 - stats::pnorm(z)
  )

  list(
    stat = as.numeric(z),
    p = as.numeric(p_val),
    estimate = as.numeric(est),
    conf_int = ci_from_z(z, ci_mean, se_mean),
    d = as.numeric(d),
    se_es = sqrt(1 / n + (d * d) / (2 * n)),
    es_ci = ci_from_z(z, ci_es, 1 / sqrt(n))
  )
}

#' Exact Shapiro-Wilk wrapper (returns NA cleanly outside [3, 5000] or constant data).
.shapiro_safe <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) >= 3L && length(x) <= 5000L && stats::sd(x) > 0) {
    sw <- stats::shapiro.test(x)
    list(w = as.numeric(sw$statistic), p = as.numeric(sw$p.value))
  } else {
    list(w = NA_real_, p = NA_real_)
  }
}

#' Exact Brown-Forsythe (median) / Levene (mean) equality of variances F-test.
.levene_bf_test <- function(g1, g2, type = "brownForsythe") {
  n1 <- length(g1); n2 <- length(g2)
  center_fn <- if (identical(type, "levene")) mean else stats::median
  z1 <- abs(g1 - center_fn(g1))
  z2 <- abs(g2 - center_fn(g2))
  fit <- stats::anova(stats::lm(c(z1, z2) ~ factor(c(rep(1L, n1), rep(2L, n2)))))
  list(
    f   = as.numeric(fit$`F value`[1L]),
    df1 = as.numeric(fit$Df[1L]),
    df2 = as.numeric(fit$Df[2L]),
    p   = as.numeric(fit$`Pr(>F)`[1L])
  )
}

#' Descriptives summary for a single numeric vector (with t-based CI / credible interval).
.vec_descriptives <- function(x, ci_level = 0.95, bar_ci_level = 0.95) {
  x <- x[is.finite(x)]
  n <- length(x)
  m <- if (n > 0L) mean(x) else NA_real_
  s <- if (n > 1L) stats::sd(x) else NA_real_
  se <- if (n > 1L) s / sqrt(n) else NA_real_
  tc <- if (n > 1L) stats::qt(0.5 + 0.5 * ci_level, df = n - 1L) else NA_real_
  tc_bar <- if (n > 1L) stats::qt(0.5 + 0.5 * bar_ci_level, df = n - 1L) else NA_real_
  list(
    n = n,
    mean = m,
    sd = s,
    se = se,
    cv = if (is.finite(m) && m != 0 && is.finite(s)) s / abs(m) else NA_real_,
    ci_lo = if (is.finite(tc)) m - tc * se else NA_real_,
    ci_hi = if (is.finite(tc)) m + tc * se else NA_real_,
    bar_ci_lo = if (is.finite(tc_bar)) m - tc_bar * se else NA_real_,
    bar_ci_hi = if (is.finite(tc_bar)) m + tc_bar * se else NA_real_
  )
}

#' Morey (2008) within-subject normalized CI half-width for two paired conditions.
.morey_paired_ci <- function(c1, c2, ci_level = 0.95) {
  n <- length(c1)
  if (n < 2L) return(c(NA_real_, NA_real_))
  subj_means <- 0.5 * (c1 + c2)
  grand_mean <- mean(c(c1, c2))
  norm1 <- c1 - subj_means + grand_mean
  norm2 <- c2 - subj_means + grand_mean
  # Morey (2008) correction factor for K = 2 conditions: sqrt(K / (K - 1)) = sqrt(2)
  corr <- sqrt(2.0)
  tc <- stats::qt(0.5 + 0.5 * ci_level, df = n - 1L)
  se1 <- stats::sd(norm1) / sqrt(n) * corr
  se2 <- stats::sd(norm2) / sqrt(n) * corr
  c(tc * se1, tc * se2)
}

#' Format Bayesian BF column label matching Classic jaspTTests.
.bf_col_label <- function(bf_type, alternative) {
  jaspGraphsNg::jg_bf_symbol(bf_type, .jg_hyp(alternative))
}

#' Convert a list or character vector of plain strings into `jasp_footnote()` objects.
.make_footnotes <- function(texts) {
  if (is.null(texts) || length(texts) == 0L) return(NULL)
  texts <- as.character(unlist(texts, use.names = FALSE))
  texts <- texts[nzchar(texts)]
  if (length(texts) == 0L) return(NULL)
  lapply(seq_along(texts), function(i) jaspNg::jasp_footnote(paste0("fn", i), texts[i]))
}
