# Pure R NG Bayesian T-Test core engine (`jaspTTestsNg`)
# Uses `BayesFactor::ttest.tstat` (default Cauchy JZS), exact informed-prior integrals
# (Gronau et al. 2020: Cauchy / Student-t / Normal), and van Doorn et al. (2020)
# latent-normal data-augmentation Gibbs samplers + `logspline` Savage-Dickey density.

.one_sided_code <- function(alternative) {
  if (identical(alternative, "greater")) "right"
  else if (identical(alternative, "less")) "left"
  else FALSE
}

.recode_bf <- function(bf10, bf_type = "BF10", log_bf10 = NULL) {
  jaspBayesNg::jb_recode_bf(bf10, bf_type, log_bf10 = log_bf10)
}

# ---- Informed prior helpers (Gronau et al. 2020, exact match to Classic) ----

.dtss <- function(delta, mu_delta, r, kappa, log = FALSE) {
  out <- -log(r) + lgamma((kappa + 1) / 2) - 0.5 * (log(pi) + log(kappa)) -
    lgamma(kappa / 2) - ((kappa + 1) / 2) * log(1 + ((delta - mu_delta) / r)^2 / kappa)
  if (!isTRUE(log)) out <- exp(out)
  out
}

.integrand_t <- function(delta, t, n, nu, mu_delta, gamma, kappa) {
  suppressWarnings(
    stats::dt(x = t, df = nu, ncp = sqrt(n) * delta) *
      (1 / gamma) * stats::dt((delta - mu_delta) / gamma, df = kappa)
  )
}

.posterior_t_dens <- function(delta, t, neff, nu, mu_delta, gamma, kappa, denom = NULL) {
  num <- suppressWarnings(
    stats::dt(x = t, df = nu, ncp = sqrt(neff) * delta) *
      (1 / gamma) * stats::dt((delta - mu_delta) / gamma, df = kappa)
  )
  if (is.null(denom)) {
    denom <- stats::integrate(
      .integrand_t, lower = -Inf, upper = Inf,
      t = t, n = neff, nu = nu, mu_delta = mu_delta, gamma = gamma, kappa = kappa
    )$value
  }
  out <- num / denom
  out[!is.finite(out) | out < 0] <- 0
  out
}

.cdf_t <- function(x, t, neff, nu, mu_delta, gamma, kappa, denom = NULL) {
  if (is.null(denom)) {
    denom <- stats::integrate(
      .integrand_t, lower = -Inf, upper = Inf,
      t = t, n = neff, nu = nu, mu_delta = mu_delta, gamma = gamma, kappa = kappa
    )$value
  }
  val <- stats::integrate(
    .posterior_t_dens, lower = -Inf, upper = x,
    t = t, neff = neff, nu = nu, mu_delta = mu_delta, gamma = gamma, kappa = kappa, denom = denom
  )$value
  max(0.0, min(1.0, val))
}

.bf10_t_exact <- function(t, n1, n2 = NULL, one_sided = FALSE, independent = FALSE,
                          prior_location = 0, prior_scale = sqrt(0.5), prior_df = 1) {
  neff <- if (isTRUE(independent)) (n1 * n2) / (n1 + n2) else n1
  nu   <- if (isTRUE(independent)) n1 + n2 - 2 else n1 - 1
  int <- stats::integrate(
    .integrand_t, lower = -Inf, upper = Inf,
    t = t, n = neff, nu = nu,
    mu_delta = prior_location, gamma = prior_scale, kappa = prior_df
  )
  num <- int$value
  den <- stats::dt(x = t, df = nu)
  bf10 <- num / den
  err <- if (is.finite(bf10) && bf10 > 0 && int$abs.error > 0) {
    exp(log(int$abs.error) - log(bf10))
  } else {
    0.0
  }
  if (isFALSE(one_sided)) {
    return(list(bf = as.numeric(bf10), error = as.numeric(err)))
  }
  prior_smaller0 <- stats::pt(-prior_location / prior_scale, df = prior_df)
  post_smaller0  <- .cdf_t(0, t = t, neff = neff, nu = nu,
                           mu_delta = prior_location, gamma = prior_scale, kappa = prior_df,
                           denom = num)
  bf <- if (identical(one_sided, "left")) {
    (post_smaller0 / prior_smaller0) * bf10
  } else {
    ((1 - post_smaller0) / (1 - prior_smaller0)) * bf10
  }
  list(bf = as.numeric(bf), error = as.numeric(err))
}

.posterior_normal_dens <- function(delta, t, neff, nu, prior_mean, prior_var) {
  num <- suppressWarnings(
    stats::dt(x = t, df = nu, ncp = sqrt(neff) * delta) *
      stats::dnorm(delta, mean = prior_mean, sd = sqrt(prior_var))
  )
  den <- (1 / sqrt(1 + neff * prior_var)) *
    suppressWarnings(stats::dt(
      x = t / sqrt(1 + neff * prior_var),
      df = nu,
      ncp = sqrt(neff / (1 + neff * prior_var)) * prior_mean
    ))
  out <- num / den
  out[!is.finite(out) | out < 0] <- 0
  out
}

.cdf_normal <- function(x, t, neff, nu, prior_mean, prior_var) {
  val <- stats::integrate(
    .posterior_normal_dens, lower = -Inf, upper = x,
    t = t, neff = neff, nu = nu, prior_mean = prior_mean, prior_var = prior_var
  )$value
  max(0.0, min(1.0, val))
}

.bf10_normal_exact <- function(t, n1, n2 = NULL, one_sided = FALSE, independent = FALSE,
                               prior_mean = 0, prior_sd = sqrt(0.5)) {
  neff <- if (isTRUE(independent)) (n1 * n2) / (n1 + n2) else n1
  nu   <- if (isTRUE(independent)) n1 + n2 - 2 else n1 - 1
  g <- prior_sd^2
  num <- (1 / sqrt(1 + neff * g)) *
    suppressWarnings(stats::dt(
      x = t / sqrt(1 + neff * g),
      df = nu,
      ncp = sqrt(neff / (1 + neff * g)) * prior_mean
    ))
  den <- stats::dt(x = t, df = nu)
  bf10 <- num / den
  if (isFALSE(one_sided)) {
    return(list(bf = as.numeric(bf10), error = NA_real_))
  }
  prior_smaller0 <- stats::pnorm(0, mean = prior_mean, sd = prior_sd)
  post_smaller0  <- .cdf_normal(0, t = t, neff = neff, nu = nu, prior_mean = prior_mean, prior_var = g)
  bf <- if (identical(one_sided, "left")) {
    (post_smaller0 / prior_smaller0) * bf10
  } else {
    ((1 - post_smaller0) / (1 - prior_smaller0)) * bf10
  }
  list(bf = as.numeric(bf), error = NA_real_)
}

#' Compute Bayesian Student t-test BF10 matching Classic `jaspTTests::.generalTtestBF`.
.compute_bayesian_student_bf <- function(t_val, n1, n2 = 0, independent = FALSE,
                                         alternative = "twoSided",
                                         effect_size_standardized = "default",
                                         prior_width = sqrt(0.5),
                                         informative_type = "cauchy",
                                         cauchy_loc = 0, cauchy_scale = sqrt(0.5),
                                         t_loc = 0, t_scale = sqrt(0.5), t_df = 1,
                                         norm_mean = 0, norm_sd = sqrt(0.5)) {
  if (!is.finite(t_val)) {
    return(list(bf10 = NA_real_, log_bf10 = NA_real_, error_pct = NA_real_, method = "non-finite-t"))
  }
  one_sided <- .one_sided_code(alternative)
  if (identical(effect_size_standardized, "default")) {
    null_iv <- if (isFALSE(one_sided)) c(-Inf, Inf)
               else if (identical(one_sided, "right")) c(0, Inf)
               else c(-Inf, 0)
    # Known CRAN `BayesFactor 0.9.12-4.8` caveat: extreme opposing-tail one-sided JZS
    # t-tests experience `1 - cdf` cancellation at |t| >= 12; intentionally retained
    # untouched here so `jaspTTestsNg` remains a faithful CRAN reference.
    bf_obj <- BayesFactor::ttest.tstat(
      t = t_val,
      n1 = as.numeric(n1),
      n2 = if (isTRUE(independent)) as.numeric(n2) else 0,
      rscale = prior_width,
      nullInterval = null_iv
    )
    list(
      bf10      = as.numeric(exp(bf_obj$bf)),
      log_bf10  = as.numeric(bf_obj$bf),
      error_pct = as.numeric(100 * bf_obj$properror),
      method    = as.character(bf_obj$method %||% "")
    )
  } else if (identical(informative_type, "cauchy")) {
    r <- .bf10_t_exact(
      t = t_val, n1 = n1, n2 = if (isTRUE(independent)) n2 else NULL,
      one_sided = one_sided, independent = independent,
      prior_location = cauchy_loc, prior_scale = cauchy_scale, prior_df = 1
    )
    list(bf10 = r$bf, log_bf10 = log(r$bf), error_pct = 100 * r$error, method = "informed-cauchy")
  } else if (identical(informative_type, "t")) {
    r <- .bf10_t_exact(
      t = t_val, n1 = n1, n2 = if (isTRUE(independent)) n2 else NULL,
      one_sided = one_sided, independent = independent,
      prior_location = t_loc, prior_scale = t_scale, prior_df = t_df
    )
    list(bf10 = r$bf, log_bf10 = log(r$bf), error_pct = 100 * r$error, method = "informed-t")
  } else {
    r <- .bf10_normal_exact(
      t = t_val, n1 = n1, n2 = if (isTRUE(independent)) n2 else NULL,
      one_sided = one_sided, independent = independent,
      prior_mean = norm_mean, prior_sd = norm_sd
    )
    list(bf10 = r$bf, log_bf10 = log(r$bf), error_pct = NA_real_, method = "informed-normal")
  }
}

# ---- Prior & Posterior curves + quantiles (fast vectorized trapezoid on adaptive grid) ----

.prior_density_vec <- function(delta, alternative, effect_size_standardized, prior_width,
                               informative_type, cauchy_loc, cauchy_scale,
                               t_loc, t_scale, t_df, norm_mean, norm_sd) {
  one_sided <- .one_sided_code(alternative)
  is_def <- identical(effect_size_standardized, "default")
  if (is_def || identical(informative_type, "cauchy")) {
    loc <- if (is_def) 0 else cauchy_loc
    sc  <- if (is_def) prior_width else cauchy_scale
    d <- .dtss(delta, mu_delta = loc, r = sc, kappa = 1)
    area_left <- stats::pt(-loc / sc, df = 1)
  } else if (identical(informative_type, "t")) {
    d <- .dtss(delta, mu_delta = t_loc, r = t_scale, kappa = t_df)
    area_left <- stats::pt(-t_loc / t_scale, df = t_df)
  } else {
    d <- stats::dnorm(delta, mean = norm_mean, sd = norm_sd)
    area_left <- stats::pnorm(0, mean = norm_mean, sd = norm_sd)
  }
  if (identical(one_sided, "right")) {
    d <- ifelse(delta < 0, 0, d / max(1e-15, 1 - area_left))
  } else if (identical(one_sided, "left")) {
    d <- ifelse(delta > 0, 0, d / max(1e-15, area_left))
  }
  d[!is.finite(d) | d < 0] <- 0
  d
}

.compute_student_prior_posterior <- function(t_val, n1, n2 = 0, independent = FALSE,
                                             alternative = "twoSided", ci_level = 0.95,
                                             effect_size_standardized = "default",
                                             prior_width = sqrt(0.5),
                                             informative_type = "cauchy",
                                             cauchy_loc = 0, cauchy_scale = sqrt(0.5),
                                             t_loc = 0, t_scale = sqrt(0.5), t_df = 1,
                                             norm_mean = 0, norm_sd = sqrt(0.5)) {
  neff <- if (isTRUE(independent)) (n1 * n2) / (n1 + n2) else n1
  nu   <- if (isTRUE(independent)) n1 + n2 - 2 else n1 - 1
  d_hat <- t_val / sqrt(neff)
  se_hat <- max(0.35, 1 / sqrt(neff) * sqrt(1 + d_hat^2 / 2))
  int_lo <- min(-6.0, d_hat - 8 * se_hat)
  int_hi <- max(6.0, d_hat + 8 * se_hat)
  one_sided <- .one_sided_code(alternative)
  if (identical(one_sided, "right")) int_lo <- 0.0
  if (identical(one_sided, "left"))  int_hi <- 0.0

  # Step 1: Wide high-res integration grid for exact normalization & credible interval
  near_lo <- max(int_lo, d_hat - 3 * se_hat)
  near_hi <- min(int_hi, d_hat + 3 * se_hat)
  int_grid <- sort(unique(c(
    0.0,
    seq(int_lo, int_hi, length.out = 400L),
    if (near_hi > near_lo) seq(near_lo, near_hi, length.out = 160L) else numeric(0),
    if (identical(one_sided, "right")) seq(0.0, min(int_hi, 0.5), length.out = 80L) else numeric(0),
    if (identical(one_sided, "left"))  seq(max(int_lo, -0.5), 0.0, length.out = 80L) else numeric(0)
  )))
  int_grid <- int_grid[int_grid >= int_lo & int_grid <= int_hi]

  prior_int <- .prior_density_vec(
    int_grid, alternative, effect_size_standardized, prior_width,
    informative_type, cauchy_loc, cauchy_scale, t_loc, t_scale, t_df, norm_mean, norm_sd
  )
  log_lik_int <- suppressWarnings(stats::dt(x = t_val, df = nu, ncp = sqrt(neff) * int_grid, log = TRUE))
  log_unnorm_int <- ifelse(prior_int > 0 & is.finite(log_lik_int), log_lik_int + log(prior_int), -Inf)
  m_log <- max(log_unnorm_int)
  unnorm_int <- if (is.finite(m_log)) exp(log_unnorm_int - m_log) else rep(0, length(int_grid))

  dx <- diff(int_grid)
  trap <- 0.5 * (unnorm_int[-length(unnorm_int)] + unnorm_int[-1L]) * dx
  area <- sum(trap)
  cdf <- c(0.0, cumsum(trap) / max(area, 1e-300))

  q_fn <- function(p) {
    idx <- which(cdf >= p)[1L]
    if (is.na(idx)) return(int_grid[length(int_grid)])
    if (idx <= 1L) return(int_grid[1L])
    c0 <- cdf[idx - 1L]; c1 <- cdf[idx]
    if (c1 <= c0) return(int_grid[idx])
    int_grid[idx - 1L] + (p - c0) / (c1 - c0) * (int_grid[idx] - int_grid[idx - 1L])
  }
  alpha <- (1 - ci_level) / 2
  med   <- q_fn(0.5)
  ci_lo <- q_fn(alpha)
  ci_hi <- q_fn(1 - alpha)

  # Step 2: Canonical display window shared with Python `jasp_ttests`
  ci_span <- if (is.finite(ci_lo) && is.finite(ci_hi)) max(ci_hi - ci_lo, 0.1) else 0.5
  if (identical(effect_size_standardized, "default")) {
    pr_lo <- -2.5
    pr_hi <- 2.5
  } else {
    p_loc <- if (identical(informative_type, "cauchy")) cauchy_loc
             else if (identical(informative_type, "t")) t_loc
             else norm_mean
    p_sc  <- if (identical(informative_type, "cauchy")) cauchy_scale
             else if (identical(informative_type, "t")) t_scale
             else norm_sd
    pr_lo <- min(-2.5, p_loc - 2.0 * p_sc)
    pr_hi <- max(2.5, p_loc + 2.0 * p_sc)
  }
  lo_x <- if (is.finite(ci_lo)) min(pr_lo, ci_lo - 1.5 * ci_span) else pr_lo
  hi_x <- if (is.finite(ci_hi)) max(pr_hi, ci_hi + 1.5 * ci_span) else pr_hi
  if (identical(one_sided, "right")) lo_x <- 0.0
  if (identical(one_sided, "left"))  hi_x <- 0.0

  ci_seg <- if (is.finite(ci_lo) && is.finite(ci_hi) && min(hi_x, ci_hi) > max(lo_x, ci_lo)) {
    seq(max(lo_x, ci_lo), min(hi_x, ci_hi), length.out = 60L)
  } else {
    numeric(0)
  }
  x_grid <- sort(unique(c(
    if (lo_x <= 0.0 && hi_x >= 0.0) 0.0 else numeric(0),
    seq(lo_x, hi_x, length.out = 260L),
    ci_seg
  )))
  prior_y <- .prior_density_vec(
    x_grid, alternative, effect_size_standardized, prior_width,
    informative_type, cauchy_loc, cauchy_scale, t_loc, t_scale, t_df, norm_mean, norm_sd
  )
  log_lik <- suppressWarnings(stats::dt(x = t_val, df = nu, ncp = sqrt(neff) * x_grid, log = TRUE))
  log_unnorm <- ifelse(prior_y > 0 & is.finite(log_lik), log_lik + log(prior_y), -Inf)
  unnorm <- if (is.finite(m_log)) exp(log_unnorm - m_log) else rep(0, length(x_grid))
  post_y <- if (area > 0) unnorm / area else rep(0, length(x_grid))

  i0 <- which.min(abs(x_grid))
  list(
    x                 = x_grid,
    prior_density     = prior_y,
    posterior_density = post_y,
    median            = med,
    ci_lo             = ci_lo,
    ci_hi             = ci_hi,
    prior_at_zero     = prior_y[i0],
    posterior_at_zero = post_y[i0]
  )
}

# ---- Bayesian Mann-Whitney / Wilcoxon MCMC (van Doorn et al. 2020) ----

.trunc_norm_sample <- function(l_bound = -Inf, u_bound = Inf, mu = 0, sd = 1) {
  l_u <- stats::pnorm(l_bound, mean = mu, sd = sd)
  u_u <- stats::pnorm(u_bound, mean = mu, sd = sd)
  if (l_u >= u_u) return(max(l_bound, min(u_bound, mu)))
  stats::qnorm(stats::runif(1L, l_u, u_u), mean = mu, sd = sd)
}

.upper_lower_trunc <- function(ranks, values, cur_rank) {
  under <- if (cur_rank == min(ranks)) -Inf else max(values[ranks < cur_rank])
  upper <- if (cur_rank == max(ranks)) Inf else min(values[ranks > cur_rank])
  list(under = under, upper = upper)
}

.gibbs_two_sample_wilcox <- function(x, y, n_iter = 10L, rscale = sqrt(0.5), g = 1.0) {
  meanx <- mean(x); meany <- mean(y)
  n1 <- length(x); n2 <- length(y)
  ntot <- n1 + n2
  diff_sum <- n2 * meany - n1 * meanx
  delta <- 0.0
  for (i in seq_len(n_iter)) {
    var_mu <- (4 * g) / (4 + g * ntot)
    mean_mu <- (2 * g * diff_sum) / (g * ntot + 4)
    mu <- stats::rnorm(1L, mean_mu, sqrt(var_mu))
    beta_g <- (mu^2 + rscale^2) / 2
    g <- 1 / stats::rgamma(1L, 1, beta_g)
    delta <- mu
  }
  var_post <- (4 * g) / (4 + g * ntot)
  mean_post <- (2 * g * diff_sum) / (g * ntot + 4)
  list(delta = delta, g = g, mean_cond_jasp = -mean_post, sd_cond = sqrt(var_post))
}

.gibbs_one_sample_wilcox <- function(diff_scores, n_iter = 10L, rscale = sqrt(0.5), g = NULL) {
  ybar <- mean(diff_scores)
  n <- length(diff_scores)
  if (is.null(g)) g <- ybar^2 + 1
  delta <- ybar
  for (i in seq_len(n_iter)) {
    var_mu <- g / (1 + n * g)
    mean_mu <- (n * g * ybar) / (1 + n * g)
    mu <- stats::rnorm(1L, mean_mu, sqrt(var_mu))
    scale_g <- (mu^2 + rscale^2) / 2
    g <- 1 / stats::rgamma(1L, 1, scale_g)
    delta <- mu
  }
  var_post <- g / (1 + n * g)
  mean_post <- (n * g * ybar) / (1 + n * g)
  list(delta = delta, g = g, mean_cond = mean_post, sd_cond = sqrt(var_post))
}

.gelman_rhat <- function(mat) {
  n_samples <- nrow(mat)
  n_chains  <- ncol(mat)
  if (n_chains < 2L || n_samples < 2L) return(NA_real_)
  chain_means <- colMeans(mat)
  between_var <- (n_samples / (n_chains - 1)) * sum((chain_means - mean(mat))^2)
  within_var  <- mean(apply(mat, 2L, stats::var))
  if (!is.finite(within_var) || within_var <= 0) return(NA_real_)
  full_var <- ((n_samples - 1) / n_samples) * within_var + (between_var / n_samples)
  as.numeric(sqrt(full_var / within_var))
}

.norm_seed_tt <- function(set_seed, seed) {
  if (!isTRUE(set_seed)) return(NULL)
  s <- suppressWarnings(as.integer(seed)[1L])
  if (is.finite(s)) s else NULL
}

.normalize_prior_args <- function(opts, effect_size_standardized = opts$effect_size_standardized,
                                  prior_width = opts$prior_width) {
  if (identical(effect_size_standardized, "default")) {
    list(
      effect_size_standardized = "default",
      prior_width              = prior_width,
      informative_type         = NULL,
      cauchy_loc               = NULL,
      cauchy_scale             = NULL,
      t_loc                    = NULL,
      t_scale                  = NULL,
      t_df                     = NULL,
      norm_mean                = NULL,
      norm_sd                  = NULL
    )
  } else {
    itype <- opts$informative_standardized_effect_size
    list(
      effect_size_standardized = effect_size_standardized,
      prior_width              = NULL,
      informative_type         = itype,
      cauchy_loc               = if (identical(itype, "cauchy")) opts$informative_cauchy_location else NULL,
      cauchy_scale             = if (identical(itype, "cauchy")) opts$informative_cauchy_scale else NULL,
      t_loc                    = if (identical(itype, "t")) opts$informative_t_location else NULL,
      t_scale                  = if (identical(itype, "t")) opts$informative_t_scale else NULL,
      t_df                     = if (identical(itype, "t")) opts$informative_t_df else NULL,
      norm_mean                = if (identical(itype, "normal")) opts$informative_normal_mean else NULL,
      norm_sd                  = if (identical(itype, "normal")) opts$informative_normal_std else NULL
    )
  }
}

.rank_sum_gibbs_impl <- function(g1, g2, n_samples = 1000L, rscale = sqrt(0.5), seed = NULL) {
  run_call <- function() {
    n1 <- length(g1); n2 <- length(g2)
    ntot <- n1 + n2
    all_ranks <- rank(c(g1, g2))
    n_chains <- 5L
    n_samples <- as.integer(n_samples)
    n_burnin <- max(100L, as.integer(n_samples %/% 4L))
    mat <- matrix(0.0, nrow = n_samples, ncol = n_chains)
    rb_log_d0 <- numeric(n_samples * n_chains)
    rb_p_le0  <- numeric(n_samples * n_chains)
    rb_p_gt0  <- numeric(n_samples * n_chains)
    idx_out <- 0L

    for (ch in seq_len(n_chains)) {
      cur_vals <- sort(stats::rnorm(ntot))[all_ranks]
      old_delta <- 0.0
      g_state <- 1.0
      delta_s <- numeric(n_samples)
      for (j in seq_len(n_samples + n_burnin)) {
        if ((j %% 100L) == 0L) jaspNg::jasp_check_cancelled()
        for (i in sample.int(ntot)) {
          b <- .upper_lower_trunc(all_ranks, cur_vals, all_ranks[i])
          # Local mu_i per van Doorn et al. (2020) — fixes Classic JASP bug
          # (ttestbayesianindependentsamples.R:281-285) that overwrote oldDeltaProp in-place.
          mu_i <- if (i <= n1) -0.5 * old_delta else 0.5 * old_delta
          cur_vals[i] <- .trunc_norm_sample(b$under, b$upper, mu = mu_i, sd = 1)
        }
        step_res <- .gibbs_two_sample_wilcox(
          cur_vals[seq_len(n1)], cur_vals[(n1 + 1L):ntot], 10L, rscale, g = g_state
        )
        old_delta <- step_res$delta
        g_state <- step_res$g
        if (j > n_burnin) {
          k <- j - n_burnin
          delta_s[k] <- old_delta
          idx_out <- idx_out + 1L
          rb_log_d0[idx_out] <- stats::dnorm(0.0, mean = step_res$mean_cond_jasp, sd = step_res$sd_cond, log = TRUE)
          rb_p_le0[idx_out]  <- stats::pnorm(-step_res$mean_cond_jasp / step_res$sd_cond)
          rb_p_gt0[idx_out]  <- stats::pnorm( step_res$mean_cond_jasp / step_res$sd_cond)
        }
      }
      mat[, ch] <- -delta_s
    }
    w_stat <- as.numeric(suppressWarnings(stats::wilcox.test(g1, g2, paired = FALSE)$statistic))
    list(
      delta_samples = as.vector(mat), rhat = .gelman_rhat(mat), w_stat = w_stat,
      rb_log_d0 = rb_log_d0, rb_p_le0 = rb_p_le0, rb_p_gt0 = rb_p_gt0
    )
  }
  if (!is.null(seed)) {
    jaspNg::jasp_with_seed(seed, run_call())
  } else {
    run_call()
  }
}

.rank_sum_gibbs_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(g1, g2, n_samples = 1000L, rscale = sqrt(0.5), seed = NULL) {
    .rank_sum_gibbs_impl(g1, g2, n_samples = n_samples, rscale = rscale, seed = seed)
  }

.rank_sum_gibbs <- function(g1, g2, n_samples = 1000L, rscale = sqrt(0.5), set_seed = FALSE, seed = 1L) {
  seed_val <- .norm_seed_tt(set_seed, seed)
  if (!is.null(seed_val)) {
    .rank_sum_gibbs_step(g1, g2, n_samples = n_samples, rscale = rscale, seed = seed_val)
  } else {
    .rank_sum_gibbs_impl(g1, g2, n_samples = n_samples, rscale = rscale, seed = NULL)
  }
}

.sign_rank_gibbs_impl <- function(diff_scores, n_samples = 1000L, rscale = sqrt(0.5), seed = NULL) {
  run_call <- function() {
    n <- length(diff_scores)
    diff_signs <- sign(diff_scores)
    abs_ranks <- rank(abs(diff_scores))
    n_chains <- 5L
    n_samples <- as.integer(n_samples)
    n_burnin <- max(100L, as.integer(n_samples %/% 4L))
    mat <- matrix(0.0, nrow = n_samples, ncol = n_chains)
    rb_log_d0 <- numeric(n_samples * n_chains)
    rb_p_le0  <- numeric(n_samples * n_chains)
    rb_p_gt0  <- numeric(n_samples * n_chains)
    idx_out <- 0L

    for (ch in seq_len(n_chains)) {
      mags_init <- abs(sort(abs(stats::rnorm(n)))[abs_ranks])
      z_vals <- ifelse(
        diff_signs == 0,
        mags_init * sample(c(-1, 1), n, replace = TRUE),
        diff_signs * mags_init
      )
      old_delta <- 0.0
      g_state <- 1.0
      delta_s <- numeric(n_samples)
      for (j in seq_len(n_samples + n_burnin)) {
        if ((j %% 100L) == 0L) jaspNg::jasp_check_cancelled()
        for (i in sample.int(n)) {
          b <- .upper_lower_trunc(abs_ranks, abs(z_vals), abs_ranks[i])
          if (is.infinite(b$under)) b$under <- 0
          if (diff_signs[i] > 0) {
            z_vals[i] <- .trunc_norm_sample(b$under, b$upper, mu = old_delta, sd = 1)
          } else if (diff_signs[i] < 0) {
            z_vals[i] <- .trunc_norm_sample(-b$upper, -b$under, mu = old_delta, sd = 1)
          } else {
            mag <- .trunc_norm_sample(b$under, b$upper, mu = abs(old_delta), sd = 1)
            z_vals[i] <- mag * sample(c(-1, 1), 1L)
          }
        }
        step_res <- .gibbs_one_sample_wilcox(z_vals, 10L, rscale, g = g_state)
        old_delta <- step_res$delta
        g_state <- step_res$g
        if (j > n_burnin) {
          k <- j - n_burnin
          delta_s[k] <- old_delta
          idx_out <- idx_out + 1L
          rb_log_d0[idx_out] <- stats::dnorm(0.0, mean = step_res$mean_cond, sd = step_res$sd_cond, log = TRUE)
          rb_p_le0[idx_out]  <- stats::pnorm(-step_res$mean_cond / step_res$sd_cond)
          rb_p_gt0[idx_out]  <- stats::pnorm( step_res$mean_cond / step_res$sd_cond)
        }
      }
      mat[, ch] <- delta_s
    }
    d_nz <- diff_scores[diff_scores != 0]
    w_stat <- if (length(d_nz) > 0L) {
      as.numeric(suppressWarnings(stats::wilcox.test(d_nz)$statistic))
    } else {
      0.0
    }
    list(
      delta_samples = as.vector(mat), rhat = .gelman_rhat(mat), w_stat = w_stat,
      rb_log_d0 = rb_log_d0, rb_p_le0 = rb_p_le0, rb_p_gt0 = rb_p_gt0
    )
  }
  if (!is.null(seed)) {
    jaspNg::jasp_with_seed(seed, run_call())
  } else {
    run_call()
  }
}

.sign_rank_gibbs_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(diff_scores, n_samples = 1000L, rscale = sqrt(0.5), seed = NULL) {
    .sign_rank_gibbs_impl(diff_scores, n_samples = n_samples, rscale = rscale, seed = seed)
  }

.sign_rank_gibbs <- function(diff_scores, n_samples = 1000L, rscale = sqrt(0.5), set_seed = FALSE, seed = 1L) {
  seed_val <- .norm_seed_tt(set_seed, seed)
  if (!is.null(seed_val)) {
    .sign_rank_gibbs_step(diff_scores, n_samples = n_samples, rscale = rscale, seed = seed_val)
  } else {
    .sign_rank_gibbs_impl(diff_scores, n_samples = n_samples, rscale = rscale, seed = NULL)
  }
}

.wilcox_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mc, rscale, alternative) {
    delta_samples <- mc$delta_samples
    rb_log_d0 <- mc$rb_log_d0
    rb_p_le0  <- mc$rb_p_le0
    rb_p_gt0  <- mc$rb_p_gt0
    one_sided <- .one_sided_code(alternative)
    post_fit <- logspline::logspline(delta_samples)
    log_prior0 <- stats::dcauchy(0, scale = rscale, log = TRUE)
    d_prior0 <- exp(log_prior0)

    if (!is.null(rb_log_d0) && length(rb_log_d0) > 0L) {
      m_max <- max(rb_log_d0)
      log_d_post0 <- m_max + log(mean(exp(rb_log_d0 - m_max)))
      d_post0 <- exp(log_d_post0)
      if (isFALSE(one_sided)) {
        log_bf10 <- log_prior0 - log_d_post0
      } else {
        cor_post <- if (identical(one_sided, "right")) max(1e-300, mean(rb_p_gt0)) else max(1e-300, mean(rb_p_le0))
        cor_prior <- stats::pcauchy(0, scale = rscale, lower.tail = !identical(one_sided, "right"))
        log_bf10 <- (log_prior0 - log(cor_prior)) - (log_d_post0 - log(cor_post))
      }
      bf10 <- exp(log_bf10)
    } else {
      d_post0 <- logspline::dlogspline(0, post_fit)
      p_post_le0 <- logspline::plogspline(0, post_fit)
      cor_post <- if (identical(one_sided, "right")) 1 - p_post_le0 else p_post_le0
      cor_prior <- stats::pcauchy(0, scale = rscale, lower.tail = !identical(one_sided, "right"))
      bf10 <- if (isFALSE(one_sided)) {
        d_prior0 / d_post0
      } else {
        (d_prior0 / cor_prior) / (d_post0 / cor_post)
      }
      log_bf10 <- if (is.finite(bf10) && bf10 > 0) log(bf10) else NA_real_
    }

    s_lo <- stats::quantile(delta_samples, 0.005, names = FALSE)
    s_hi <- stats::quantile(delta_samples, 0.995, names = FALSE)
    lo_x <- min(-2.0, s_lo - 0.5)
    hi_x <- max(2.0, s_hi + 0.5)
    if (identical(one_sided, "right")) lo_x <- 0.0
    if (identical(one_sided, "left"))  hi_x <- 0.0

    x_grid <- sort(unique(c(0.0, seq(lo_x, hi_x, length.out = 220L))))
    prior_y <- stats::dcauchy(x_grid, scale = rscale)
    post_y  <- logspline::dlogspline(x_grid, post_fit)
    p_le0   <- logspline::plogspline(0, post_fit)
    if (identical(one_sided, "right")) {
      prior_y <- ifelse(x_grid < 0, 0, 2 * prior_y)
      post_y  <- ifelse(x_grid < 0, 0, post_y / max(1e-12, 1 - p_le0))
    } else if (identical(one_sided, "left")) {
      prior_y <- ifelse(x_grid > 0, 0, 2 * prior_y)
      post_y  <- ifelse(x_grid > 0, 0, post_y / max(1e-12, p_le0))
    }
    i0 <- which.min(abs(x_grid))

    list(
      bf10              = as.numeric(bf10),
      log_bf10          = as.numeric(log_bf10),
      d_prior0          = as.numeric(d_prior0),
      d_post0           = as.numeric(d_post0),
      x                 = as.numeric(x_grid),
      prior_density     = as.numeric(prior_y),
      posterior_density = as.numeric(post_y),
      prior_at_zero     = as.numeric(prior_y[i0]),
      posterior_at_zero = as.numeric(post_y[i0])
    )
  }

.wilcox_prior_posterior <- function(delta_samples, wilcox_curve, alternative, ci_level = 0.95) {
  one_sided <- .one_sided_code(alternative)
  s_use <- if (identical(one_sided, "right")) delta_samples[delta_samples >= 0]
           else if (identical(one_sided, "left")) delta_samples[delta_samples <= 0]
           else delta_samples
  if (length(s_use) < 5L) s_use <- delta_samples
  alpha <- (1 - ci_level) / 2
  qs <- stats::quantile(s_use, probs = c(alpha, 0.5, 1 - alpha), names = FALSE)
  list(
    x                 = wilcox_curve$x,
    prior_density     = wilcox_curve$prior_density,
    posterior_density = wilcox_curve$posterior_density,
    ci_lo             = qs[1L],
    median            = qs[2L],
    ci_hi             = qs[3L],
    prior_at_zero     = wilcox_curve$prior_at_zero,
    posterior_at_zero = wilcox_curve$posterior_at_zero
  )
}

# ---- Cached Bayesian plot steps (robustness + sequential) ----

.bf_robustness_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative) {
    if (!is.finite(t_val)) {
      return(list(rscale = numeric(0), log_bf10 = numeric(0), bf10 = numeric(0)))
    }
    r_grid <- sort(unique(c(
      0.0005, seq(0.005, 1.5, length.out = 55L),
      sqrt(0.5), 1.0, sqrt(2.0)
    )))
    r_grid <- r_grid[r_grid > 0]
    one_sided <- .one_sided_code(alternative)
    null_iv <- if (isFALSE(one_sided)) c(-Inf, Inf)
               else if (identical(one_sided, "right")) c(0, Inf)
               else c(-Inf, 0)
    log_bfs <- vapply(r_grid, function(rw) {
      # Faithful CRAN `BayesFactor::ttest.tstat` reference (see caveat in `.compute_bayesian_student_bf`).
      res <- tryCatch(
        BayesFactor::ttest.tstat(
          t = t_val, n1 = as.numeric(n1), n2 = if (isTRUE(independent)) as.numeric(n2) else 0,
          rscale = rw, nullInterval = null_iv
        )$bf,
        error = function(e) NA_real_
      )
      as.numeric(res)
    }, numeric(1L))
    ok <- is.finite(log_bfs)
    list(rscale = r_grid[ok], log_bf10 = log_bfs[ok], bf10 = exp(log_bfs[ok]))
  }

.bf_sequential_one_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, alternative, effect_size_standardized = "default", prior_width = sqrt(0.5),
           informative_type = "cauchy", cauchy_loc = 0, cauchy_scale = sqrt(0.5),
           t_loc = 0, t_scale = sqrt(0.5), t_df = 1, norm_mean = 0, norm_sd = sqrt(0.5)) {
    n_tot <- length(x)
    if (n_tot < 2L) return(list(n = integer(0), bf10 = numeric(0), log_bf10 = numeric(0)))
    ns <- if (n_tot <= 100L) seq.int(2L, n_tot) else unique(as.integer(round(seq(2, n_tot, length.out = 100L))))
    log_bfs <- vapply(ns, function(k) {
      sub <- x[seq_len(k)]
      s <- .safe_sd(sub)
      if (!is.finite(s) || s == 0) return(0.0)
      tv <- mean(sub) / (s / sqrt(k))
      tryCatch(
        .compute_bayesian_student_bf(
          t_val = tv, n1 = k, n2 = 0, independent = FALSE,
          alternative = alternative,
          effect_size_standardized = effect_size_standardized,
          prior_width = prior_width, informative_type = informative_type,
          cauchy_loc = cauchy_loc, cauchy_scale = cauchy_scale,
          t_loc = t_loc, t_scale = t_scale, t_df = t_df,
          norm_mean = norm_mean, norm_sd = norm_sd
        )$log_bf10,
        error = function(e) NA_real_
      )
    }, numeric(1L))
    ok <- is.finite(log_bfs)
    list(n = ns[ok], log_bf10 = log_bfs[ok], bf10 = exp(log_bfs[ok]))
  }

.bf_sequential_ind_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g, lvls, alternative, effect_size_standardized = "default", prior_width = sqrt(0.5),
           informative_type = "cauchy", cauchy_loc = 0, cauchy_scale = sqrt(0.5),
           t_loc = 0, t_scale = sqrt(0.5), t_df = 1, norm_mean = 0, norm_sd = sqrt(0.5)) {
    n_tot <- length(y)
    ns <- if (n_tot <= 100L) seq.int(3L, n_tot) else unique(as.integer(round(seq(3, n_tot, length.out = 100L))))
    out_n <- integer(0); out_lbf <- numeric(0)
    for (k in ns) {
      sub_y <- y[seq_len(k)]; sub_g <- g[seq_len(k)]
      a <- sub_y[sub_g == lvls[1L]]; b <- sub_y[sub_g == lvls[2L]]
      if (length(a) < 2L || length(b) < 2L) next
      tv <- .two_sample_t_test(a, b, var_equal = TRUE)$stat
      if (!is.finite(tv)) next
      lbf <- tryCatch(
        .compute_bayesian_student_bf(
          t_val = tv, n1 = length(a), n2 = length(b), independent = TRUE,
          alternative = alternative,
          effect_size_standardized = effect_size_standardized,
          prior_width = prior_width, informative_type = informative_type,
          cauchy_loc = cauchy_loc, cauchy_scale = cauchy_scale,
          t_loc = t_loc, t_scale = t_scale, t_df = t_df,
          norm_mean = norm_mean, norm_sd = norm_sd
        )$log_bf10,
        error = function(e) NA_real_
      )
      if (is.finite(lbf)) {
        out_n <- c(out_n, k)
        out_lbf <- c(out_lbf, lbf)
      }
    }
    list(n = out_n, log_bf10 = out_lbf, bf10 = exp(out_lbf))
  }
