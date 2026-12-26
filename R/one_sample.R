# Classical One Sample T-Test (`jaspTTestsNg`) — R NG SDK
# Wired 1:1 to upstream `TTestOneSample.qml` with full Classic numerical parity.

TTestOneSampleOptions <- jaspNg::jasp_options(
  dependent                     = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  student                       = jaspNg::opt_bool(default = TRUE),
  wilcoxon                      = jaspNg::opt_bool(default = FALSE),
  z_test                        = jaspNg::opt_bool(default = FALSE),
  z_test_sd                     = jaspNg::opt_number(default = 1.0, min = 1e-12),
  test_value                    = jaspNg::opt_number(default = 0.0),
  alternative                   = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  mean_difference               = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci            = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level      = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  effect_size                   = jaspNg::opt_bool(default = FALSE),
  effect_size_ci                = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level          = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  vovk_sellke                   = jaspNg::opt_bool(default = FALSE),
  normality_test                = jaspNg::opt_bool(default = FALSE),
  qq_plot                       = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                    = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level              = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  descriptives                  = jaspNg::opt_bool(default = FALSE),
  descriptives_plot             = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level    = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot                      = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type           = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level             = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot_y_axis_fixed_to_zero = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                = jaspNg::opt_bool(default = FALSE),
  raincloud_plot_horizontal     = jaspNg::opt_bool(default = FALSE),
  na_action                     = jaspNg::opt_enum(c("perVariable", "perDependent", "listwise"), default = "perVariable")
)

.extract_one_sample <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  x <- as.numeric(df[[2L]])
  ok <- is.finite(x)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  x <- x[ok]; rids <- as.integer(rids[ok])
  if (length(x) < 2L) {
    jaspNg::jasp_validation_error("Each variable must contain at least 2 finite observations.")
  }
  list(x = x, row_ids = rids)
}

.compute_one_sample_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(vec_obj, student, wilcoxon, z_test, z_test_sd, test_value, alternative,
           mean_ci_level, es_ci_level) {
    x <- vec_obj$x
    n <- as.numeric(length(x))
    alt_r <- .r_alt(alternative)
    rows <- list()
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level

    if (isTRUE(student)) {
      tt <- .one_sample_t_test(x, mu = test_value, alt_r = alt_r, conf_level = m_ci_eff)
      df_s <- tt$df
      if (isTRUE(tt$zero_var)) {
        d <- NA_real_
        se_d <- NA_real_
        es_ci <- c(NA_real_, NA_real_)
      } else {
        d <- tt$diff / tt$sd
        # Borenstein et al. (2009), Ch. 4, Eq. (4.28 with r = 0.5)
        se_d <- sqrt((1 / n) + (d * d) / (2 * n))
        es_ci <- if (!is.null(es_ci_level) && is.finite(d)) {
          alpha <- if (identical(alt_r, "two.sided")) 1 - (es_ci_level + 1) / 2 else 1 - es_ci_level
          lims <- .conf_limits_nct(ncp = d * sqrt(n), df = df_s, alpha_lower = alpha, alpha_upper = alpha) / sqrt(n)
          if (identical(alt_r, "greater")) lims[2L] <- Inf
          else if (identical(alt_r, "less")) lims[1L] <- -Inf
          sort(lims)
        } else {
          c(NA_real_, NA_real_)
        }
      }

      rows[[length(rows) + 1L]] <- list(
        test = "Student", stat = tt$stat, df = df_s,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff,
        ci_lo = if (!is.null(mean_ci_level) && !isTRUE(tt$zero_var)) tt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level) && !isTRUE(tt$zero_var)) tt$conf_int[2L] else NA_real_,
        es = as.numeric(d), se_es = as.numeric(se_d),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(wilcoxon)) {
      # R >= 4.6 uses Pratt zero-handling for n < 50 while still dropping zeros for n >= 50.
      # Drop zero differences before calling stats::wilcox.test() so W, p, the Hodges-Lehmann
      # location estimate, its CI, and rank-biserial correlation (maxw = nd*(nd+1)/2) all use
      # the exact same non-zero observations on every R version (matching pre-4.6 R).
      nz <- (x - test_value) != 0
      nd <- as.numeric(sum(nz))
      if (nd > 0) {
        wt_nz <- tryCatch(
          suppressWarnings(stats::wilcox.test(
            x[nz], alternative = alt_r, mu = test_value, conf.level = m_ci_eff, conf.int = TRUE
          )),
          error = function(e) suppressWarnings(stats::wilcox.test(
            x[nz], alternative = alt_r, mu = test_value, conf.int = FALSE
          ))
        )
        v_stat <- as.numeric(wt_nz$statistic)
        p_val  <- as.numeric(wt_nz$p.value)
        hl_est <- if (!is.null(wt_nz$estimate)) as.numeric(wt_nz$estimate) - test_value else stats::median(x[nz]) - test_value
        hl_lo  <- if (!is.null(mean_ci_level) && !is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[1L]) - test_value else NA_real_
        hl_hi  <- if (!is.null(mean_ci_level) && !is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[2L]) - test_value else NA_real_
        maxw <- (nd * (nd + 1)) / 2
        d <- (v_stat / maxw) * 2 - 1
        w_se <- sqrt((nd * (nd + 1) * (2 * nd + 1)) / 6) / 2
        mr_se <- sqrt(w_se^2 * 4 / (maxw^2))
        es_ci <- if (!is.null(es_ci_level)) .rank_biserial_ci(d, mr_se, es_ci_level, alt_r) else c(NA_real_, NA_real_)
        if (all(is.finite(es_ci)) && es_ci[1L] == es_ci[2L]) es_ci <- c(NA_real_, NA_real_)
      } else {
        v_stat <- 0.0
        p_val  <- 1.0
        hl_est <- 0.0
        hl_lo  <- NA_real_
        hl_hi  <- NA_real_
        d <- 0.0
        mr_se <- NA_real_
        es_ci <- c(NA_real_, NA_real_)
      }

      rows[[length(rows) + 1L]] <- list(
        test = "Wilcoxon", stat = v_stat, df = NA_real_,
        p = p_val, mpr = .vovk_sellke_mpr(p_val),
        diff = hl_est,
        ci_lo = hl_lo,
        ci_hi = hl_hi,
        es = as.numeric(d), se_es = as.numeric(tanh(mr_se)),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(z_test)) {
      zt <- .z_test_one_sample(
        x, mu = test_value, sigma = z_test_sd, alt_r = alt_r,
        ci_mean = m_ci_eff, ci_es = if (is.null(es_ci_level)) 0.95 else es_ci_level
      )
      rows[[length(rows) + 1L]] <- list(
        test = "Z", stat = zt$stat, df = NA_real_,
        p = zt$p, mpr = .vovk_sellke_mpr(zt$p),
        diff = zt$estimate,
        ci_lo = if (!is.null(mean_ci_level)) zt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level)) zt$conf_int[2L] else NA_real_,
        es = zt$d, se_es = zt$se_es,
        es_ci_lo = if (!is.null(es_ci_level)) zt$es_ci[1L] else NA_real_,
        es_ci_hi = if (!is.null(es_ci_level)) zt$es_ci[2L] else NA_real_
      )
    }

    list(rows = rows)
  }

.build_one_qq_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/qq",
  title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  vo <- .extract_one_sample(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = vo$x - mean(vo$x),
    row_ids    = vo$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

.build_one_raincloud_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/raincloud",
  title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, dep_label, horizontal) {
  vo <- .extract_one_sample(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = rep(dep_label, length(vo$x)),
    values      = vo$x,
    row_ids     = vo$row_ids,
    group_label = "",
    value_label = dep_label,
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

#' Classical One Sample T-Test (Student, Wilcoxon signed-rank, Z-test) using the R NG SDK.
#' @export
TTestOneSample <- jaspNg::jasp_analysis(
  "TTestOneSample",
  options = TTestOneSampleOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L) {
    report$callout(
      id = "hint",
      content = "Assign at least one variable to run a One Sample T-Test.",
      level = "info",
      title = "One Sample T-Test"
    )
    return(report)
  }

  n_tests <- as.integer(isTRUE(opts$student)) + as.integer(isTRUE(opts$wilcoxon)) + as.integer(isTRUE(opts$z_test))
  if (n_tests == 0L) {
    jaspNg::jasp_validation_error("Select at least one test (Student, Wilcoxon signed-rank, or Z test).")
  }

  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(opts$dependent) > 1L) {
    lw_df <- data$select(opts$dependent)$to_data_frame(include_row_id = TRUE)
    ok_lw <- rep(TRUE, nrow(lw_df))
    for (ci in seq_along(opts$dependent)) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- .norm_ci(opts$mean_difference_ci_level)
  es_ci_lvl   <- .norm_ci(opts$effect_size_ci_level)
  desc_ci_lvl <- .norm_ci(opts$descriptives_plot_ci_level)
  bar_ci_lvl  <- .norm_ci(opts$bar_plot_ci_level)
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) .norm_ci(opts$qq_plot_ci_level) else NULL

  stat_sym <- if (n_tests > 1L) "Statistic" else if (isTRUE(opts$wilcoxon)) "V" else if (isTRUE(opts$z_test)) "Z" else "t"
  loc_lbl  <- if (n_tests > 1L) "Location Difference" else if (isTRUE(opts$wilcoxon)) "Hodges-Lehmann Estimate" else "Mean Difference"
  es_lbl   <- if (n_tests > 1L) "Effect Size" else if (isTRUE(opts$wilcoxon)) "Rank-Biserial Correlation" else "Cohen's d"

  main_cols <- list(jaspNg::jasp_col("var", "", "string", combine_above = TRUE))
  if (n_tests > 1L) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("test", "Test", "string")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym)))
  if (isTRUE(opts$student)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("df", "df", "number", symbol = "df")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")))
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("diff", loc_lbl, "number")))
    if (isTRUE(opts$mean_difference_ci)) {
      pct <- as.integer(round(mean_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", pct), "number")
      ))
    }
  }
  if (isTRUE(opts$effect_size)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("es", es_lbl, "number"),
      jaspNg::jasp_col("se_es", sprintf("SE %s", es_lbl), "number")
    ))
    if (isTRUE(opts$effect_size_ci)) {
      pct <- as.integer(round(es_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("es_ci_lo", sprintf("%d%% CI Lower (ES)", pct), "number"),
        jaspNg::jasp_col("es_ci_hi", sprintf("%d%% CI Upper (ES)", pct), "number")
      ))
    }
  }

  main_rows <- list()
  norm_rows <- list()
  desc_rows <- list()
  per_dep   <- list()

  pb <- jaspNg::jasp_progress("Computing One Sample T-Test", total = length(opts$dependent))

  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL
  z_sd_arg    <- if (isTRUE(opts$z_test)) opts$z_test_sd else NULL
  need_desc   <- isTRUE(opts$descriptives) || isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)

  for (dep in opts$dependent) {
    jaspNg::jasp_check_cancelled()
    dep_lbl <- data$display_name(dep)
    view <- data$select(dep)
    vo <- .extract_one_sample(view, keep_row_ids = keep_rids)
    st <- .compute_one_sample_stats(
      vec_obj       = vo,
      student       = opts$student,
      wilcoxon      = opts$wilcoxon,
      z_test        = opts$z_test,
      z_test_sd     = z_sd_arg,
      test_value    = opts$test_value,
      alternative   = opts$alternative,
      mean_ci_level = mean_ci_arg,
      es_ci_level   = es_ci_arg
    )
    desc_d <- if (need_desc) {
      .vec_descriptives(vo$x, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
    } else {
      NULL
    }
    per_dep[[dep]] <- list(view = view, label = dep_lbl, stats = st, desc = desc_d)

    for (r in st$rows) {
      row <- list(var = dep_lbl, stat = r$stat, p = r$p)
      if (n_tests > 1L) row$test <- r$test
      if (isTRUE(opts$student)) row$df <- r$df
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$normality_test)) {
      sw <- .shapiro_safe(vo$x)
      norm_rows[[length(norm_rows) + 1L]] <- list(var = dep_lbl, w = sw$w, p = sw$p)
    }
    if (isTRUE(opts$descriptives)) {
      d <- desc_d
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = dep_lbl, n = d$n, mean = d$mean, sd = d$sd, se = d$se, cv = d$cv
      )
    }
    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  dir_txt <- switch(opts$alternative, greater = "greater than", less = "less than", "different from")
  notes <- list(sprintf("Alternative hypothesis specifies that the location is %s %g.", dir_txt, opts$test_value))
  report$table("ttest_main", "One Sample T-Test", columns = main_cols, rows = main_rows, footnotes = .make_footnotes(notes))

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = .make_footnotes("Significant results suggest a deviation from normality.")
    )
  }

  if (isTRUE(opts$descriptives)) {
    report$table(
      "descriptives", "Descriptives",
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("n", "N", "int", symbol = "N"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number")
      ),
      rows = desc_rows
    )
  }

  for (dep in opts$dependent) {
    entry <- per_dep[[dep]]
    dep_lbl <- entry$label
    d <- entry$desc

    if (isTRUE(opts$descriptives_plot)) {
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups = dep_lbl, estimates = d$mean, ci_lower = d$ci_lo, ci_upper = d$ci_hi,
        group_label = "", value_label = dep_lbl,
        interval_label = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100))),
        connect_groups = FALSE,
        reference_value = opts$test_value,
        width = 420L, height = 300L
      )
      report$plot(sprintf("plots/desc/%s", dep), sprintf("Descriptives Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      if (identical(opts$bar_plot_error_type, "se")) {
        lo <- d$mean - d$se; hi <- d$mean + d$se
      } else {
        lo <- d$bar_ci_lo; hi <- d$bar_ci_hi
      }
      spec <- jaspGraphsNg::jg_bar_plot(
        groups = dep_lbl, estimates = d$mean, ci_lower = lo, ci_upper = hi,
        group_label = "", value_label = dep_lbl,
        interval_label = if (identical(opts$bar_plot_error_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100))),
        fix_zero = isTRUE(opts$bar_plot_y_axis_fixed_to_zero),
        reference_value = opts$test_value,
        width = 420L, height = 300L
      )
      report$plot(sprintf("plots/bar/%s", dep), sprintf("Bar Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      report$optional(sprintf("plots/qq/%s", dep), function() {
        spec <- .build_one_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(sprintf("plots/qq/%s", dep), sprintf("Q-Q Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", dep_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", dep), function() {
        spec <- .build_one_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          dep_label = dep_lbl, horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/raincloud/%s", dep), sprintf("Raincloud Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", dep_lbl))
    }
  }

  report
}
