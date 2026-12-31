# All 3 Bayesian T-Test analyses (`jaspTTestsNg`) — R NG SDK
# Wired 1:1 to upstream `TTestBayesian{IndependentSamples,PairedSamples,OneSample}.qml`.

.bayesian_common_options <- function(extra_fields) {
  base_fields <- list(
    test                                 = jaspNg::opt_enum(c("student", "wilcoxon"), default = "student"),
    wilcoxon_samples                     = jaspNg::opt_int(default = 1000L, min = 100L, max = 10000L),
    bayes_factor_type                    = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
    alternative                          = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
    effect_size                          = jaspNg::opt_enum(c("standardized", "dienes"), default = "standardized"),
    effect_size_standardized             = jaspNg::opt_enum(c("default", "informative"), default = "default"),
    default_standardized_effect_size     = jaspNg::opt_enum(c("cauchy"), default = "cauchy"),
    prior_width                          = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_standardized_effect_size = jaspNg::opt_enum(c("cauchy", "t", "normal"), default = "cauchy"),
    informative_cauchy_location          = jaspNg::opt_number(default = 0.0),
    informative_cauchy_scale             = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_t_location               = jaspNg::opt_number(default = 0.0),
    informative_t_scale                  = jaspNg::opt_number(default = 0.707, min = 1e-6),
    informative_t_df                     = jaspNg::opt_number(default = 1.0, min = 1e-6),
    informative_normal_mean              = jaspNg::opt_number(default = 0.0),
    informative_normal_std               = jaspNg::opt_number(default = 0.707, min = 1e-6),
    prior_and_posterior_plot             = jaspNg::opt_bool(default = FALSE),
    prior_and_posterior_plot_additional_info = jaspNg::opt_bool(default = TRUE),
    prior_and_posterior_plot_ci_level    = jaspNg::opt_ci(default = 0.95),
    bf_robustness_plot                   = jaspNg::opt_bool(default = FALSE),
    bf_robustness_plot_additional_info   = jaspNg::opt_bool(default = TRUE),
    bf_sequential_plot                   = jaspNg::opt_bool(default = FALSE),
    bf_sequential_plot_robustness        = jaspNg::opt_bool(default = FALSE),
    descriptives                         = jaspNg::opt_bool(default = FALSE),
    descriptives_plot                    = jaspNg::opt_bool(default = FALSE),
    descriptives_plot_ci_level           = jaspNg::opt_ci(default = 0.95),
    bar_plot                             = jaspNg::opt_bool(default = FALSE),
    bar_plot_error_type                  = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
    bar_plot_ci_level                    = jaspNg::opt_ci(default = 0.95),
    bar_plot_y_axis_fixed_to_zero        = jaspNg::opt_bool(default = TRUE),
    raincloud_plot                       = jaspNg::opt_bool(default = FALSE),
    raincloud_plot_horizontal            = jaspNg::opt_bool(default = FALSE),
    set_seed                             = jaspNg::opt_bool(default = FALSE),
    seed                                 = jaspNg::opt_int(default = 1L),
    na_action                            = jaspNg::opt_enum(c("perDependent", "perVariable", "listwise"), default = "perDependent")
  )
  do.call(jaspNg::jasp_options, c(extra_fields, base_fields))
}

TTestBayesianIndependentOptions <- .bayesian_common_options(list(
  dependent = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  group     = jaspNg::opt_var(default = NULL, min_levels = 2L, max_levels = 2L)
))

TTestBayesianPairedOptions <- .bayesian_common_options(list(
  pairs                                = jaspNg::opt_pairs(default = list(), min_numeric_levels = 2L),
  difference_raincloud_plot            = jaspNg::opt_bool(default = FALSE),
  difference_raincloud_plot_horizontal = jaspNg::opt_bool(default = FALSE)
))

TTestBayesianOneSampleOptions <- .bayesian_common_options(list(
  dependent                = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  test_value               = jaspNg::opt_number(default = 0.0),
  standardized_effect_size = jaspNg::opt_bool(default = TRUE)
))

.bayesian_student_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(t_val, n1, n2, independent, alternative, prior_args) {
    .compute_bayesian_student_bf(
      t_val = t_val, n1 = n1, n2 = n2, independent = independent,
      alternative = alternative, prior_args = prior_args
    )
  }

.bayesian_main_cols <- function(opts, is_wilcox, paired = FALSE) {
  bf_lbl <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type, opts$alternative)
  cols <- if (isTRUE(paired)) {
    list(
      jaspNg::jasp_col("v1", "Measure 1", "string"),
      jaspNg::jasp_col("v2", "Measure 2", "string")
    )
  } else {
    list(jaspNg::jasp_col("var", "", "string"))
  }
  cols <- c(cols, list(jaspNg::jasp_col("bf", bf_lbl, "number")))
  if (isTRUE(is_wilcox)) {
    c(cols, list(
      jaspNg::jasp_col("w", "W", "number", symbol = "W"),
      jaspNg::jasp_col("rhat", "Rhat", "number")
    ))
  } else {
    c(cols, list(jaspNg::jasp_col("error_pct", "error %", "number")))
  }
}

.emit_bayesian_plots <- function(report, tag, label, opts, bf10, log_bf10,
                                 is_wilcox, t_val = NULL, n1 = NULL, n2 = 0,
                                 independent = FALSE,
                                 wilcox_samples = NULL, wilcox_curve = NULL,
                                 seq_x = NULL, seq_y = NULL, seq_g = NULL, seq_lvls = NULL) {
  hyp <- jaspBayesNg::jb_normalize_hypothesis(opts$alternative)
  bf_type <- opts$bayes_factor_type
  pp_ci <- opts$prior_and_posterior_plot_ci_level

  if (isTRUE(opts$prior_and_posterior_plot) && is.finite(bf10)) {
    pp <- if (isTRUE(is_wilcox)) {
      .wilcox_prior_posterior(wilcox_samples, wilcox_curve, opts$alternative, ci_level = pp_ci)
    } else {
      .compute_student_prior_posterior(
        t_val = t_val, n1 = n1, n2 = n2, independent = independent,
        alternative = opts$alternative, ci_level = pp_ci,
        prior_args = .normalize_prior_args(opts)
      )
    }
    spec <- jaspGraphsNg::jg_prior_and_posterior(
      x                 = pp$x,
      prior_density     = pp$prior_density,
      posterior_density = pp$posterior_density,
      bf10              = bf10,
      log_bf10          = log_bf10,
      median            = pp$median,
      ci_lower          = pp$ci_lo,
      ci_upper          = pp$ci_hi,
      ci_level          = pp_ci,
      prior_at_zero     = pp$prior_at_zero,
      posterior_at_zero = pp$posterior_at_zero,
      hypothesis        = hyp,
      bf_type           = bf_type,
      show_pizza        = isTRUE(opts$prior_and_posterior_plot_additional_info),
      show_cri          = isTRUE(opts$prior_and_posterior_plot_additional_info)
    )
    report$plot(
      sprintf("plots/prior_post/%s", tag),
      sprintf("Prior and Posterior \u2014 %s", label),
      spec,
      export = list(
        variable        = label,
        bfType          = bf_type,
        bf10            = as.numeric(bf10),
        bf01            = if (is.finite(bf10) && bf10 > 0) 1 / as.numeric(bf10) else NA_real_,
        logBF10         = as.numeric(log_bf10),
        medianDelta     = as.numeric(pp$median),
        ciLow           = as.numeric(pp$ci_lo),
        ciHigh          = as.numeric(pp$ci_hi),
        ciLevel         = as.numeric(pp_ci),
        priorWidth      = as.numeric(opts$prior_width),
        priorType       = as.character(opts$effect_size_standardized),
        alternative     = as.character(opts$alternative),
        priorAtZero     = as.numeric(pp$prior_at_zero),
        posteriorAtZero = as.numeric(pp$posterior_at_zero)
      )
    )
  }

  if (isTRUE(opts$bf_robustness_plot) && !isTRUE(is_wilcox) && identical(opts$effect_size_standardized, "default")) {
    rob <- .bf_robustness_step(
      t_val = t_val, n1 = n1, n2 = n2, independent = independent,
      alternative = opts$alternative
    )
    ur <- as.numeric(opts$prior_width)
    if (is.finite(ur) && ur > 0 && is.finite(log_bf10) && !any(abs(rob$rscale - ur) <= 1e-12)) {
      rs <- c(rob$rscale, ur)
      lbfs <- c(rob$log_bf10, as.numeric(log_bf10))
      ord <- order(rs)
      rob <- list(rscale = rs[ord], log_bf10 = lbfs[ord], bf10 = jaspBayesNg::jb_safe_exp(lbfs[ord]))
    }
    if (length(rob$rscale) >= 2L) {
      spec <- jaspGraphsNg::jg_bf_robustness(
        rscale              = rob$rscale,
        bf10                = rob$bf10,
        log_bf10            = rob$log_bf10,
        user_rscale         = opts$prior_width,
        user_bf10           = bf10,
        user_log_bf10       = log_bf10,
        hypothesis          = hyp,
        bf_type             = bf_type,
        show_max_bf         = isTRUE(opts$bf_robustness_plot_additional_info),
        show_pizza          = isTRUE(opts$bf_robustness_plot_additional_info)
      )
      rob_bf_at <- function(target_r) {
        idx <- which.min(abs(rob$rscale - target_r))
        .recode_bf(rob$bf10[idx], bf_type, log_bf10 = rob$log_bf10[idx])
      }
      fin_idx <- which(is.finite(rob$log_bf10))
      best_idx <- if (length(fin_idx) > 0L) {
        if (identical(bf_type, "BF01")) fin_idx[which.min(rob$log_bf10[fin_idx])]
        else fin_idx[which.max(rob$log_bf10[fin_idx])]
      } else 1L
      report$plot(
        sprintf("plots/robustness/%s", tag),
        sprintf("Bayes Factor Robustness Check \u2014 %s", label),
        spec,
        export = list(
          variable         = label,
          bfType           = bf_type,
          alternative      = as.character(opts$alternative),
          userPriorWidth   = as.numeric(opts$prior_width),
          userPriorBF      = .recode_bf(bf10, bf_type, log_bf10 = log_bf10),
          maxBF            = .recode_bf(rob$bf10[best_idx], bf_type, log_bf10 = rob$log_bf10[best_idx]),
          maxBFPriorWidth  = as.numeric(rob$rscale[best_idx]),
          mediumPriorBF    = rob_bf_at(sqrt(2) / 2),
          widePriorBF      = rob_bf_at(1.0),
          ultrawidePriorBF = rob_bf_at(sqrt(2))
        )
      )
    }
  }

  if (isTRUE(opts$bf_sequential_plot) && !isTRUE(is_wilcox)) {
    run_seq <- function(prior_args) {
      if (isTRUE(independent)) {
        .bf_sequential_ind_step(seq_y, seq_g, seq_lvls, opts$alternative, prior_args)
      } else {
        .bf_sequential_one_step(seq_x, opts$alternative, prior_args)
      }
    }
    seq_res <- run_seq(.normalize_prior_args(opts))
    if (length(seq_res$n) >= 2L) {
      rob_curves <- if (isTRUE(opts$bf_sequential_plot_robustness) && identical(opts$effect_size_standardized, "default")) {
        stats::setNames(
          list(
            run_seq(.normalize_prior_args(opts, effect_size_standardized = "default", prior_width = 1.0)),
            run_seq(.normalize_prior_args(opts, effect_size_standardized = "default", prior_width = sqrt(2.0)))
          ),
          c("Wide (r = 1)", "Ultrawide (r = \u221a2)")
        )
      } else {
        NULL
      }
      spec <- jaspGraphsNg::jg_bf_sequential(
        n                 = seq_res$n,
        bf10              = seq_res$bf10,
        log_bf10          = seq_res$log_bf10,
        hypothesis        = hyp,
        bf_type           = bf_type,
        robustness_curves = rob_curves,
        show_pizza        = TRUE
      )
      report$plot(sprintf("plots/sequential/%s", tag), sprintf("Sequential Analysis \u2014 %s", label), spec)
    }
  }
}

# ==============================================================================
# 1. Bayesian Independent Samples T-Test
# ==============================================================================

#' Bayesian Independent Samples T-Test (Student JZS / Informed + Mann-Whitney MCMC).
#' @export
TTestBayesianIndependentSamples <- jaspNg::jasp_analysis(
  "TTestBayesianIndependentSamples",
  options = TTestBayesianIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L || is.null(opts$group)) {
    report$callout(
      id = "hint",
      content = "Assign at least one Dependent Variable and a two-level Grouping Variable.",
      level = "info",
      title = "Bayesian Independent Samples T-Test"
    )
    return(report)
  }

  keep_rids <- .listwise_row_ids(data, opts$dependent, group_var = opts$group, na_action = opts$na_action)

  is_wilcox <- identical(opts$test, "wilcoxon")
  pa <- .normalize_prior_args(opts)
  grp_lbl <- data$display_name(opts$group)
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  main_cols <- .bayesian_main_cols(opts, is_wilcox, paired = FALSE)

  main_rows <- list()
  desc_rows <- list()
  per_dep   <- list()

  pb <- jaspNg::jasp_progress("Computing Bayesian Independent Samples T-Test", total = length(opts$dependent))

  for (dep in opts$dependent) {
    jaspNg::jasp_check_cancelled()
    dep_lbl <- data$display_name(dep)
    view <- data$select(c(dep, opts$group))
    sp <- .extract_two_groups(view, keep_row_ids = keep_rids)
    n1 <- length(sp$g1); n2 <- length(sp$g2)

    if (is_wilcox) {
      mc <- .rank_sum_gibbs(
        g1 = sp$g1, g2 = sp$g2, n_samples = opts$wilcoxon_samples,
        rscale = opts$prior_width, set_seed = opts$set_seed, seed = opts$seed
      )
      wbf <- .wilcox_bf_step(mc, opts$prior_width, opts$alternative)
      bf10 <- wbf$bf10
      lbf10 <- wbf$log_bf10
      bf_val <- .recode_bf(bf10, opts$bayes_factor_type, log_bf10 = lbf10)
      main_rows[[length(main_rows) + 1L]] <- list(
        var = dep_lbl,
        bf = bf_val,
        w = mc$w_stat,
        rhat = mc$rhat
      )
      per_dep[[dep]] <- list(
        view = view, sp = sp, label = dep_lbl, bf10 = bf10, log_bf10 = lbf10,
        wilcox_samples = mc$delta_samples, wilcox_curve = wbf
      )
    } else {
      t_val <- .two_sample_t_test(sp$g1, sp$g2, var_equal = TRUE)$stat
      br <- .bayesian_student_step(
        t_val = t_val, n1 = n1, n2 = n2, independent = TRUE,
        alternative = opts$alternative, prior_args = pa
      )
      main_rows[[length(main_rows) + 1L]] <- list(
        var = dep_lbl,
        bf = .recode_bf(br$bf10, opts$bayes_factor_type, log_bf10 = br$log_bf10),
        error_pct = br$error_pct
      )
      per_dep[[dep]] <- list(
        view = view, sp = sp, label = dep_lbl, bf10 = br$bf10, log_bf10 = br$log_bf10,
        t_val = t_val, n1 = n1, n2 = n2
      )
    }

    if (isTRUE(opts$descriptives)) {
      for (i in seq_len(2L)) {
        gv <- if (i == 1L) sp$g1 else sp$g2
        d <- .vec_descriptives(gv, ci_level = 0.95, bar_ci_level = bar_ci_lvl)
        desc_rows[[length(desc_rows) + 1L]] <- list(
          var = dep_lbl, group = sp$levels[i], n = d$n,
          mean = d$mean, sd = d$sd, se = d$se, cv = d$cv,
          ci_lo = d$ci_lo, ci_hi = d$ci_hi
        )
      }
    }
    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  tbl_title <- if (is_wilcox) "Bayesian Mann-Whitney U Test" else "Bayesian Independent Samples T-Test"
  notes <- if (is_wilcox) {
    sprintf("Result based on data augmentation algorithm with 5 chains of %d iterations.", opts$wilcoxon_samples)
  } else {
    NULL
  }
  report$table("ttest_main", tbl_title, columns = main_cols, rows = main_rows, footnotes = notes)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "group_descriptives", "Group Descriptives",
      columns = .descriptives_table_cols(group_label = grp_lbl, include_cri = TRUE),
      rows = desc_rows
    )
  }

  for (dep in opts$dependent) {
    e <- per_dep[[dep]]
    .emit_bayesian_plots(
      report, tag = dep, label = e$label, opts = opts,
      bf10 = e$bf10, log_bf10 = e$log_bf10, is_wilcox = is_wilcox,
      t_val = e$t_val, n1 = e$n1, n2 = e$n2, independent = TRUE,
      wilcox_samples = e$wilcox_samples, wilcox_curve = e$wilcox_curve,
      seq_y = e$sp$y, seq_g = e$sp$g, seq_lvls = e$sp$levels
    )

    if (isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)) {
      d1 <- .vec_descriptives(e$sp$g1, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      d2 <- .vec_descriptives(e$sp$g2, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      .emit_desc_and_bar_plots(
        report      = report,
        tag         = dep,
        plot_label  = e$label,
        opts        = opts,
        groups      = e$sp$levels,
        means       = c(d1$mean, d2$mean),
        desc_lo     = c(d1$ci_lo, d2$ci_lo),
        desc_hi     = c(d1$ci_hi, d2$ci_hi),
        bar_se      = c(d1$se, d2$se),
        bar_lo      = c(d1$bar_ci_lo, d2$bar_ci_lo),
        bar_hi      = c(d1$bar_ci_hi, d2$bar_ci_hi),
        group_label = grp_lbl,
        value_label = e$label,
        ci_kind     = "CrI"
      )
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", dep), function() {
        spec <- .build_raincloud_step(
          e$view, keep_row_ids = keep_rids, group_label = grp_lbl,
          value_label = e$label, horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/raincloud/%s", dep), sprintf("Raincloud Plot \u2014 %s", e$label), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", e$label))
    }
  }

  report
}

# ==============================================================================
# 2. Bayesian Paired Samples T-Test
# ==============================================================================

#' Bayesian Paired Samples T-Test (Student JZS / Informed + Wilcoxon Signed-Rank MCMC).
#' @export
TTestBayesianPairedSamples <- jaspNg::jasp_analysis(
  "TTestBayesianPairedSamples",
  options = TTestBayesianPairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  pairs <- opts$pairs

  if (length(pairs) == 0L) {
    report$callout(
      id = "hint",
      content = "Assign at least one variable pair to run a Bayesian Paired Samples T-Test.",
      level = "info",
      title = "Bayesian Paired Samples T-Test"
    )
    return(report)
  }

  all_vars <- unique(unlist(pairs, use.names = FALSE))
  keep_rids <- .listwise_row_ids(data, all_vars, na_action = opts$na_action, min_vars = 3L)

  is_wilcox <- identical(opts$test, "wilcoxon")
  pa <- .normalize_prior_args(opts)
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  main_cols <- .bayesian_main_cols(opts, is_wilcox, paired = TRUE)

  main_rows <- list()
  per_pair  <- list()
  pb <- jaspNg::jasp_progress("Computing Bayesian Paired Samples T-Test", total = length(pairs))

  for (idx in seq_along(pairs)) {
    jaspNg::jasp_check_cancelled()
    p1 <- pairs[[idx]][1L]; p2 <- pairs[[idx]][2L]
    lbl1 <- data$display_name(p1); lbl2 <- data$display_name(p2)
    pair_lbl <- sprintf("%s - %s", lbl1, lbl2)
    view <- data$select(c(p1, p2))
    po <- .extract_pair(view, keep_row_ids = keep_rids)
    n1 <- length(po$diffs)

    if (is_wilcox) {
      mc <- .sign_rank_gibbs(
        diff_scores = po$diffs, n_samples = opts$wilcoxon_samples,
        rscale = opts$prior_width, set_seed = opts$set_seed, seed = opts$seed
      )
      wbf <- .wilcox_bf_step(mc, opts$prior_width, opts$alternative)
      bf10 <- wbf$bf10
      lbf10 <- wbf$log_bf10
      bf_val <- .recode_bf(bf10, opts$bayes_factor_type, log_bf10 = lbf10)
      main_rows[[length(main_rows) + 1L]] <- list(
        v1 = lbl1, v2 = lbl2,
        bf = bf_val,
        w = mc$w_stat, rhat = mc$rhat
      )
      per_pair[[idx]] <- list(
        view = view, p1 = p1, p2 = p2, lbl1 = lbl1, lbl2 = lbl2, pair_lbl = pair_lbl,
        po = po, bf10 = bf10, log_bf10 = lbf10,
        wilcox_samples = mc$delta_samples, wilcox_curve = wbf
      )
    } else {
      t_val <- .one_sample_t_test(
        po$diffs, mu = 0,
        scale_extra = max(abs(jaspStatsNg::js_safe_mean(po$c1)), abs(jaspStatsNg::js_safe_mean(po$c2)))
      )$stat
      br <- .bayesian_student_step(
        t_val = t_val, n1 = n1, n2 = 0, independent = FALSE,
        alternative = opts$alternative, prior_args = pa
      )
      main_rows[[length(main_rows) + 1L]] <- list(
        v1 = lbl1, v2 = lbl2,
        bf = .recode_bf(br$bf10, opts$bayes_factor_type, log_bf10 = br$log_bf10),
        error_pct = br$error_pct
      )
      per_pair[[idx]] <- list(
        view = view, p1 = p1, p2 = p2, lbl1 = lbl1, lbl2 = lbl2, pair_lbl = pair_lbl,
        po = po, bf10 = br$bf10, log_bf10 = br$log_bf10, t_val = t_val, n1 = n1
      )
    }
    pb$advance(1, sprintf("Finished %s", pair_lbl))
  }

  tbl_title <- if (is_wilcox) "Bayesian Wilcoxon Signed-Rank Test" else "Bayesian Paired Samples T-Test"
  notes <- if (is_wilcox) {
    sprintf("Result based on data augmentation algorithm with 5 chains of %d iterations.", opts$wilcoxon_samples)
  } else {
    NULL
  }
  report$table("ttest_main", tbl_title, columns = main_cols, rows = main_rows, footnotes = notes)

  if (isTRUE(opts$descriptives)) {
    desc_rows <- list()
    for (v in all_vars) {
      v_df <- data$select(v)$to_data_frame(include_row_id = TRUE)
      vals <- as.numeric(v_df[[2L]])
      if (!is.null(keep_rids)) vals <- vals[v_df[["__row_id"]] %in% keep_rids]
      dv <- .vec_descriptives(vals, ci_level = 0.95, bar_ci_level = bar_ci_lvl)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = data$display_name(v), n = dv$n, mean = dv$mean, sd = dv$sd,
        se = dv$se, cv = dv$cv, ci_lo = dv$ci_lo, ci_hi = dv$ci_hi
      )
    }
    report$table(
      "descriptives", "Descriptives",
      columns = .descriptives_table_cols(include_cri = TRUE),
      rows = desc_rows
    )
  }

  for (idx in seq_along(per_pair)) {
    e <- per_pair[[idx]]
    tag <- sprintf("%s_%s", e$p1, e$p2)
    .emit_bayesian_plots(
      report, tag = tag, label = e$pair_lbl, opts = opts,
      bf10 = e$bf10, log_bf10 = e$log_bf10, is_wilcox = is_wilcox,
      t_val = e$t_val, n1 = e$n1, n2 = 0, independent = FALSE,
      wilcox_samples = e$wilcox_samples, wilcox_curve = e$wilcox_curve,
      seq_x = e$po$diffs
    )

    if (isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)) {
      d1 <- .vec_descriptives(e$po$c1, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      d2 <- .vec_descriptives(e$po$c2, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      means <- c(d1$mean, d2$mean)
      mhw <- if (isTRUE(opts$descriptives_plot)) {
        jaspStatsNg::js_morey_ci(cbind(e$po$c1, e$po$c2), ci_level = desc_ci_lvl)
      } else {
        c(NA_real_, NA_real_)
      }
      .emit_desc_and_bar_plots(
        report      = report,
        tag         = tag,
        plot_label  = e$pair_lbl,
        opts        = opts,
        groups      = c(e$lbl1, e$lbl2),
        means       = means,
        desc_lo     = means - mhw,
        desc_hi     = means + mhw,
        bar_se      = c(d1$se, d2$se),
        bar_lo      = c(d1$bar_ci_lo, d2$bar_ci_lo),
        bar_hi      = c(d1$bar_ci_hi, d2$bar_ci_hi),
        group_label = "Measure",
        value_label = "Mean",
        ci_kind     = "CrI"
      )
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", tag), function() {
        spec <- .build_paired_raincloud_step(e$view, keep_row_ids = keep_rids, lbl1 = e$lbl1, lbl2 = e$lbl2)
        report$plot(sprintf("plots/raincloud/%s", tag), sprintf("Raincloud Plot \u2014 %s", e$pair_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", e$pair_lbl))
    }

    if (isTRUE(opts$difference_raincloud_plot)) {
      report$optional(sprintf("plots/diff_raincloud/%s", tag), function() {
        spec <- .build_paired_diff_raincloud_step(
          e$view, keep_row_ids = keep_rids, pair_label = e$pair_lbl,
          horizontal = isTRUE(opts$difference_raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/diff_raincloud/%s", tag), sprintf("Raincloud Difference Plot \u2014 %s", e$pair_lbl), spec)
      }, title = sprintf("Raincloud Difference Plot \u2014 %s", e$pair_lbl))
    }
  }

  report
}

# ==============================================================================
# 3. Bayesian One Sample T-Test
# ==============================================================================

#' Bayesian One Sample T-Test (Student JZS / Informed + Wilcoxon Signed-Rank MCMC).
#' @export
TTestBayesianOneSample <- jaspNg::jasp_analysis(
  "TTestBayesianOneSample",
  options = TTestBayesianOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L) {
    report$callout(
      id = "hint",
      content = "Assign at least one variable to run a Bayesian One Sample T-Test.",
      level = "info",
      title = "Bayesian One Sample T-Test"
    )
    return(report)
  }

  keep_rids <- .listwise_row_ids(data, opts$dependent, na_action = opts$na_action)

  is_wilcox <- identical(opts$test, "wilcoxon")
  pa <- .normalize_prior_args(opts)
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  main_cols <- .bayesian_main_cols(opts, is_wilcox, paired = FALSE)

  main_rows <- list()
  desc_rows <- list()
  per_dep   <- list()
  pb <- jaspNg::jasp_progress("Computing Bayesian One Sample T-Test", total = length(opts$dependent))

  for (dep in opts$dependent) {
    jaspNg::jasp_check_cancelled()
    dep_lbl <- data$display_name(dep)
    view <- data$select(dep)
    vo <- .extract_one_sample(view, keep_row_ids = keep_rids)
    shifted <- vo$x - opts$test_value
    n1 <- length(shifted)

    if (is_wilcox) {
      mc <- .sign_rank_gibbs(
        diff_scores = shifted, n_samples = opts$wilcoxon_samples,
        rscale = opts$prior_width, set_seed = opts$set_seed, seed = opts$seed
      )
      wbf <- .wilcox_bf_step(mc, opts$prior_width, opts$alternative)
      bf10 <- wbf$bf10
      lbf10 <- wbf$log_bf10
      bf_val <- .recode_bf(bf10, opts$bayes_factor_type, log_bf10 = lbf10)
      main_rows[[length(main_rows) + 1L]] <- list(
        var = dep_lbl,
        bf = bf_val,
        w = mc$w_stat, rhat = mc$rhat
      )
      per_dep[[dep]] <- list(
        view = view, vo = vo, shifted = shifted, label = dep_lbl,
        bf10 = bf10, log_bf10 = lbf10,
        wilcox_samples = mc$delta_samples, wilcox_curve = wbf
      )
    } else {
      t_val <- .one_sample_t_test(vo$x, mu = opts$test_value)$stat
      br <- .bayesian_student_step(
        t_val = t_val, n1 = n1, n2 = 0, independent = FALSE,
        alternative = opts$alternative, prior_args = pa
      )
      main_rows[[length(main_rows) + 1L]] <- list(
        var = dep_lbl,
        bf = .recode_bf(br$bf10, opts$bayes_factor_type, log_bf10 = br$log_bf10),
        error_pct = br$error_pct
      )
      per_dep[[dep]] <- list(
        view = view, vo = vo, shifted = shifted, label = dep_lbl,
        bf10 = br$bf10, log_bf10 = br$log_bf10, t_val = t_val, n1 = n1
      )
    }

    if (isTRUE(opts$descriptives)) {
      d <- .vec_descriptives(vo$x, ci_level = 0.95, bar_ci_level = bar_ci_lvl)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = dep_lbl, n = d$n, mean = d$mean, sd = d$sd, se = d$se,
        cv = d$cv, ci_lo = d$ci_lo, ci_hi = d$ci_hi
      )
    }
    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  tbl_title <- if (is_wilcox) "Bayesian Wilcoxon Signed-Rank Test" else "Bayesian One Sample T-Test"
  dir_txt <- switch(opts$alternative, greater = "greater than", less = "less than", "differs from")
  notes <- sprintf("Alternative hypothesis specifies that the population mean %s %g.", dir_txt, opts$test_value)
  if (is_wilcox) {
    notes <- c(notes, sprintf("Result based on data augmentation algorithm with 5 chains of %d iterations.", opts$wilcoxon_samples))
  }
  report$table("ttest_main", tbl_title, columns = main_cols, rows = main_rows, footnotes = notes)

  if (isTRUE(opts$descriptives)) {
    report$table(
      "descriptives", "Descriptives",
      columns = .descriptives_table_cols(include_cri = TRUE),
      rows = desc_rows
    )
  }

  for (dep in opts$dependent) {
    e <- per_dep[[dep]]
    .emit_bayesian_plots(
      report, tag = dep, label = e$label, opts = opts,
      bf10 = e$bf10, log_bf10 = e$log_bf10, is_wilcox = is_wilcox,
      t_val = e$t_val, n1 = e$n1, n2 = 0, independent = FALSE,
      wilcox_samples = e$wilcox_samples, wilcox_curve = e$wilcox_curve,
      seq_x = e$shifted
    )

    if (isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)) {
      d <- .vec_descriptives(e$vo$x, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      .emit_desc_and_bar_plots(
        report          = report,
        tag             = dep,
        plot_label      = e$label,
        opts            = opts,
        groups          = e$label,
        means           = d$mean,
        desc_lo         = d$ci_lo,
        desc_hi         = d$ci_hi,
        bar_se          = d$se,
        bar_lo          = d$bar_ci_lo,
        bar_hi          = d$bar_ci_hi,
        group_label     = "",
        value_label     = e$label,
        ci_kind         = "CrI",
        connect_groups  = FALSE,
        reference_value = opts$test_value
      )
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", dep), function() {
        spec <- .build_one_raincloud_step(
          e$view, keep_row_ids = keep_rids, dep_label = e$label,
          horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/raincloud/%s", dep), sprintf("Raincloud Plot \u2014 %s", e$label), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", e$label))
    }
  }

  report
}
