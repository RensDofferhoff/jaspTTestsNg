# Shared helpers for all 6 analyses in `jaspTTestsNg` (Classical + Bayesian).
# Uses base R + `jaspNg` + `jaspStatsNg` + `jaspGraphsNg` (+ `BayesFactor`/`logspline` in Bayesian core; zero `car`/`plyr`/`ggplot2`/`jaspBase`).

.r_alt <- function(alt) {
  if (identical(alt, "greater")) "greater"
  else if (identical(alt, "less")) "less"
  else "two.sided"
}

.jg_hyp <- function(alt) {
  jaspBayesNg::jb_normalize_hypothesis(alt)
}

.vovk_sellke_mpr <- function(p) {
  jaspStatsNg::js_vovk_sellke_mpr(p)
}

#' Exact one-sample Z-test (matches Classic `alexanderZTest.R`).
.z_test_one_sample <- function(x, mu = 0, sigma = 1, alt_r = "two.sided",
                               ci_mean = 0.95, ci_es = 0.95) {
  n <- length(x)
  if (n <= 1L) jaspNg::jasp_validation_error("At least 2 finite observations are required.")
  if (!is.finite(sigma) || sigma <= 0) {
    jaspNg::jasp_validation_error("Z-test standard deviation must be positive.")
  }
  xbar <- jaspStatsNg::js_safe_mean(x)
  est <- xbar - mu
  d <- est / sigma
  z <- sqrt(n) * d
  se_mean <- sigma / sqrt(n)

  p_val <- switch(alt_r,
    two.sided = 2 * stats::pnorm(-abs(z)),
    less      = stats::pnorm(z),
    greater   = 1 - stats::pnorm(z)
  )

  list(
    stat = as.numeric(z),
    p = as.numeric(p_val),
    estimate = as.numeric(est),
    conf_int = jaspStatsNg::js_z_ci(est, se_mean, ci_level = ci_mean, alternative = alt_r),
    d = as.numeric(d),
    se_es = sqrt(1 / n + (d * d) / (2 * n)),
    es_ci = jaspStatsNg::js_z_ci(d, 1 / sqrt(n), ci_level = ci_es, alternative = alt_r)
  )
}

#' Exact scale-invariant two-sample Student / Welch t-test using `s_max = max(abs(s1), abs(s2))`.
#' Avoids `stats::t.test()` Welch `stderr^4` overflow on ~1e99 and underflow on ~1e-100,
#' and handles essentially constant data cleanly without throwing an unhandled error.
.two_sample_t_test <- function(g1, g2, var_equal = TRUE, alt_r = "two.sided", conf_level = 0.95) {
  n1 <- as.numeric(length(g1))
  n2 <- as.numeric(length(g2))
  ms1 <- jaspStatsNg::js_safe_mean_and_std(g1)
  ms2 <- jaspStatsNg::js_safe_mean_and_std(g2)
  m1 <- ms1$mean; m2 <- ms2$mean
  diff_m <- m1 - m2
  s1 <- ms1$sd; s2 <- ms2$sd
  s_max <- max(abs(s1), abs(s2))

  if (!is.finite(s_max) || s_max == 0) {
    return(list(
      stat = NaN, df = if (isTRUE(var_equal)) n1 + n2 - 2 else NA_real_,
      p = NaN, diff = diff_m, se = 0.0, conf_int = c(NA_real_, NA_real_),
      sp = 0.0, s_welch = 0.0, s1 = s1, s2 = s2, zero_var = TRUE
    ))
  }

  r1 <- s1 / s_max
  r2 <- s2 / s_max
  df_pool <- n1 + n2 - 2
  sp_scaled <- sqrt(((n1 - 1) * r1 * r1 + (n2 - 1) * r2 * r2) / df_pool)
  s_welch_scaled <- sqrt(0.5 * (r1 * r1 + r2 * r2))

  if (isTRUE(var_equal)) {
    df <- df_pool
    se_scaled <- sp_scaled * sqrt(1 / n1 + 1 / n2)
  } else {
    w1 <- (r1 * r1) / n1
    w2 <- (r2 * r2) / n2
    w_sum <- w1 + w2
    se_scaled <- sqrt(w_sum)
    df <- (w_sum * w_sum) / ((w1 * w1) / (n1 - 1) + (w2 * w2) / (n2 - 1))
  }
  se <- s_max * se_scaled
  scale_ref <- max(abs(m1), abs(m2))
  if (!is.finite(se) || se == 0 || (scale_ref > 0 && se <= 10 * .Machine$double.eps * scale_ref)) {
    return(list(
      stat = NaN, df = as.numeric(df), p = NaN, diff = diff_m, se = as.numeric(se),
      conf_int = c(NA_real_, NA_real_),
      sp = s_max * sp_scaled, s_welch = s_max * s_welch_scaled, s1 = s1, s2 = s2, zero_var = TRUE
    ))
  }

  t_stat <- (diff_m / s_max) / se_scaled
  p_val <- switch(alt_r,
    two.sided = 2 * stats::pt(-abs(t_stat), df = df),
    less      = stats::pt(t_stat, df = df),
    greater   = stats::pt(t_stat, df = df, lower.tail = FALSE)
  )
  ci <- jaspStatsNg::js_t_ci(diff_m, se, df, ci_level = conf_level, alternative = alt_r)

  list(
    stat = as.numeric(t_stat), df = as.numeric(df), p = as.numeric(p_val),
    diff = as.numeric(diff_m), se = as.numeric(se), conf_int = as.numeric(ci),
    sp = s_max * sp_scaled, s_welch = s_max * s_welch_scaled,
    s_max = s_max, sp_scaled = sp_scaled, s_welch_scaled = s_welch_scaled,
    s1 = s1, s2 = s2, zero_var = FALSE
  )
}

#' Exact scale-invariant one-sample / paired-difference Student t-test.
.one_sample_t_test <- function(x, mu = 0, alt_r = "two.sided", conf_level = 0.95, scale_extra = 0) {
  n <- as.numeric(length(x))
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  m <- ms$mean
  diff_m <- m - mu
  s <- ms$sd
  se <- s / sqrt(n)
  df <- n - 1
  scale_ref <- max(abs(m), abs(mu), as.numeric(scale_extra))

  if (!is.finite(s) || s == 0 || !is.finite(se) || se == 0 ||
      (scale_ref > 0 && se <= 10 * .Machine$double.eps * scale_ref)) {
    return(list(
      stat = NaN, df = as.numeric(df), p = NaN, diff = as.numeric(diff_m),
      se = as.numeric(se), sd = as.numeric(s), conf_int = c(NA_real_, NA_real_), zero_var = TRUE
    ))
  }

  t_stat <- diff_m / se
  p_val <- switch(alt_r,
    two.sided = 2 * stats::pt(-abs(t_stat), df = df),
    less      = stats::pt(t_stat, df = df),
    greater   = stats::pt(t_stat, df = df, lower.tail = FALSE)
  )
  ci <- jaspStatsNg::js_t_ci(diff_m, se, df, ci_level = conf_level, alternative = alt_r)

  list(
    stat = as.numeric(t_stat), df = as.numeric(df), p = as.numeric(p_val),
    diff = as.numeric(diff_m), se = as.numeric(se), sd = as.numeric(s),
    conf_int = as.numeric(ci), zero_var = FALSE
  )
}

#' Descriptives summary for a single numeric vector (with t-based CI / credible interval).
.vec_descriptives <- function(x, ci_level = 0.95, bar_ci_level = 0.95) {
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  n <- ms$n
  m <- ms$mean
  s <- ms$sd
  se <- if (n > 1L) s / sqrt(n) else NA_real_
  ci <- if (n > 1L) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = ci_level) else c(NA_real_, NA_real_)
  bar_ci <- if (n > 1L) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = bar_ci_level) else c(NA_real_, NA_real_)
  list(
    n = n,
    mean = m,
    sd = s,
    se = se,
    cv = if (is.finite(m) && m != 0 && is.finite(s)) s / abs(m) else NA_real_,
    ci_lo = ci[1L],
    ci_hi = ci[2L],
    bar_ci_lo = bar_ci[1L],
    bar_ci_hi = bar_ci[2L]
  )
}

#' Format Bayesian BF column label matching Classic jaspTTests.
.bf_col_label <- function(bf_type, alternative) {
  jaspBayesNg::jb_bf_header(bf_type, alternative)
}
