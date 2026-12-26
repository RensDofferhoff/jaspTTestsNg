# Classical Independent Samples T-Test (`jaspTTestsNg`) — R NG SDK
# Wired 1:1 to upstream `TTestIndependentSamples.qml` with full Classic numerical parity.

TTestIndependentOptions <- jaspNg::jasp_options(
  dependent                       = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  group                           = jaspNg::opt_var(default = NULL, min_levels = 2L, max_levels = 2L),
  student                         = jaspNg::opt_bool(default = TRUE),
  welch                           = jaspNg::opt_bool(default = FALSE),
  mann_whitney_u                  = jaspNg::opt_bool(default = FALSE),
  alternative                     = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  mean_difference                 = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci              = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level        = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  effect_size                     = jaspNg::opt_bool(default = FALSE),
  effect_size_type                = jaspNg::opt_enum(c("cohen", "glass", "hedges"), default = "cohen"),
  effect_size_ci                  = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level            = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  vovk_sellke                     = jaspNg::opt_bool(default = FALSE),
  normality_test                  = jaspNg::opt_bool(default = FALSE),
  equality_of_variances_test      = jaspNg::opt_bool(default = FALSE),
  equality_of_variances_test_type = jaspNg::opt_enum(c("brownForsythe", "levene"), default = "brownForsythe"),
  qq_plot                         = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                      = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level                = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  descriptives                    = jaspNg::opt_bool(default = FALSE),
  descriptives_plot               = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level      = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot                        = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type             = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level               = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot_y_axis_fixed_to_zero   = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                  = jaspNg::opt_bool(default = FALSE),
  raincloud_plot_horizontal       = jaspNg::opt_bool(default = FALSE),
  na_action                       = jaspNg::opt_enum(c("perDependent", "listwise"), default = "perDependent")
)

.extract_two_groups <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  y <- as.numeric(df[[2L]])
  g_raw <- df[[3L]]

  ok <- is.finite(y) & !is.na(g_raw)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  y <- y[ok]
  g <- as.character(g_raw[ok])
  rids <- as.integer(rids[ok])

  lvls <- if (is.factor(g_raw)) intersect(levels(g_raw), unique(g)) else sort(unique(g))
  if (length(lvls) != 2L) {
    jaspNg::jasp_validation_error(
      sprintf("Grouping variable must have exactly 2 non-empty levels (found %d).", length(lvls)),
      option = "group"
    )
  }
  g1 <- y[g == lvls[1L]]
  g2 <- y[g == lvls[2L]]
  if (length(g1) < 2L || length(g2) < 2L) {
    jaspNg::jasp_validation_error("Each group must contain at least 2 finite observations.")
  }

  m1 <- mean(g1); m2 <- mean(g2)
  resid <- ifelse(g == lvls[1L], y - m1, y - m2)
  sd_r <- .safe_sd(resid)
  std_resid <- if (is.finite(sd_r) && sd_r > 0) resid / sd_r else resid

  list(
    levels    = lvls,
    g1        = g1,
    g2        = g2,
    y         = y,
    g         = g,
    row_ids   = rids,
    residuals = resid,
    std_resid = std_resid
  )
}

.compute_ttest_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(split_obj, student, welch, mann_whitney_u, alternative,
           effect_size_type, mean_ci_level, es_ci_level) {
    g1 <- split_obj$g1
    g2 <- split_obj$g2
    n1 <- as.numeric(length(g1))
    n2 <- as.numeric(length(g2))
    m1 <- mean(g1); m2 <- mean(g2)
    s1 <- .safe_sd(g1); s2 <- .safe_sd(g2)
    s_max <- max(abs(s1), abs(s2))
    r1 <- if (is.finite(s_max) && s_max > 0) s1 / s_max else 0.0
    r2 <- if (is.finite(s_max) && s_max > 0) s2 / s_max else 0.0
    alt_r <- .r_alt(alternative)
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level

    a_df <- n1 + n2 - 2
    sp_scaled <- sqrt(((n1 - 1) * r1 * r1 + (n2 - 1) * r2 * r2) / a_df)
    s_welch_scaled <- sqrt(0.5 * (r1 * r1 + r2 * r2))
    j_hedges <- exp(lgamma(a_df / 2) - (log(sqrt(a_df / 2)) + lgamma((a_df - 1) / 2)))

    calc_es <- function(df_test, is_welch = FALSE) {
      if (is.null(effect_size_type)) {
        return(list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_))
      }
      diff_m <- m1 - m2
      s_den_scaled <- if (is_welch) s_welch_scaled else sp_scaled
      if (identical(effect_size_type, "glass")) {
        d <- if (is.finite(s2) && s2 > 0) diff_m / s2 else NA_real_
        j_factor <- 1.0
        ni_sum <- n2
        df_es <- n2 - 1
      } else if (identical(effect_size_type, "hedges")) {
        d <- if (is.finite(s_max) && s_max > 0 && s_den_scaled > 0) ((diff_m / s_max) / s_den_scaled) * j_hedges else NA_real_
        j_factor <- j_hedges
        ni_sum <- n1 + n2
        df_es <- df_test
      } else {
        d <- if (is.finite(s_max) && s_max > 0 && s_den_scaled > 0) (diff_m / s_max) / s_den_scaled else NA_real_
        j_factor <- 1.0
        ni_sum <- n1 + n2
        df_es <- df_test
      }
      # Borenstein, Hedges, Higgins & Rothstein (2009), Ch. 4, Eq. (4.20/4.24)
      se_d <- if (is.finite(d)) {
        sqrt(j_factor^2 * ((n1 + n2) / (n1 * n2) + (d * d) / (2 * ni_sum)))
      } else {
        NA_real_
      }
      es_ci <- c(NA_real_, NA_real_)
      if (!is.null(es_ci_level) && is.finite(d) && is.finite(df_es) && df_es > 0) {
        alpha <- if (identical(alt_r, "two.sided")) 1 - (es_ci_level + 1) / 2 else 1 - es_ci_level
        lims <- .conf_limits_nct(
          ncp = d * sqrt((n1 * n2) / (n1 + n2)),
          df = df_es,
          alpha_lower = alpha,
          alpha_upper = alpha
        ) * sqrt((n1 + n2) / (n1 * n2))
        if (identical(alt_r, "greater")) lims[2L] <- Inf
        else if (identical(alt_r, "less")) lims[1L] <- -Inf
        es_ci <- sort(lims)
      }
      list(es = as.numeric(d), se_es = as.numeric(se_d), es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L])
    }

    rows <- list()

    if (isTRUE(student)) {
      tt <- .two_sample_t_test(g1, g2, var_equal = TRUE, alt_r = alt_r, conf_level = m_ci_eff)
      df_s <- tt$df
      es <- if (isTRUE(tt$zero_var)) list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_) else calc_es(df_s, is_welch = FALSE)
      rows[[length(rows) + 1L]] <- list(
        test = "Student", stat = tt$stat, df = df_s,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = tt$se,
        ci_lo = if (!is.null(mean_ci_level)) tt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level)) tt$conf_int[2L] else NA_real_,
        es = es$es, se_es = es$se_es, es_ci_lo = es$es_ci_lo, es_ci_hi = es$es_ci_hi
      )
    }

    if (isTRUE(welch)) {
      tt <- .two_sample_t_test(g1, g2, var_equal = FALSE, alt_r = alt_r, conf_level = m_ci_eff)
      df_w <- tt$df
      es <- if (isTRUE(tt$zero_var)) list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_) else calc_es(df_w, is_welch = TRUE)
      rows[[length(rows) + 1L]] <- list(
        test = "Welch", stat = tt$stat, df = df_w,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = tt$se,
        ci_lo = if (!is.null(mean_ci_level)) tt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level)) tt$conf_int[2L] else NA_real_,
        es = es$es, se_es = es$se_es, es_ci_lo = es$es_ci_lo, es_ci_hi = es$es_ci_hi
      )
    }

    if (isTRUE(mann_whitney_u)) {
      wt <- tryCatch(
        suppressWarnings(stats::wilcox.test(g1, g2, alternative = alt_r, conf.int = TRUE, conf.level = m_ci_eff)),
        error = function(e) suppressWarnings(stats::wilcox.test(g1, g2, alternative = alt_r, conf.int = FALSE))
      )
      u_stat <- as.numeric(wt$statistic)
      # Kerby (2014) rank-biserial sign matching Classic jaspTTests (PR #392): (2*U)/(n1*n2) - 1
      r_rb <- (2.0 * u_stat) / (n1 * n2) - 1.0
      w_se <- sqrt((n1 * n2 * (n1 + n2 + 1)) / 12)
      rank_bis_se <- sqrt(4 * (1 / (n1 * n2)^2) * w_se^2)
      es_ci <- if (!is.null(es_ci_level)) .rank_biserial_ci(r_rb, rank_bis_se, es_ci_level, alt_r) else c(NA_real_, NA_real_)
      rows[[length(rows) + 1L]] <- list(
        test = "Mann-Whitney", stat = u_stat, df = NA_real_,
        p = as.numeric(wt$p.value), mpr = .vovk_sellke_mpr(as.numeric(wt$p.value)),
        diff = if (!is.null(wt$estimate)) as.numeric(wt$estimate) else (stats::median(g1) - stats::median(g2)),
        se = NA_real_,
        ci_lo = if (!is.null(mean_ci_level) && !is.null(wt$conf.int)) as.numeric(wt$conf.int[1L]) else NA_real_,
        ci_hi = if (!is.null(mean_ci_level) && !is.null(wt$conf.int)) as.numeric(wt$conf.int[2L]) else NA_real_,
        es = as.numeric(r_rb), se_es = as.numeric(tanh(rank_bis_se)),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    list(rows = rows)
  }

.build_raincloud_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/raincloud",
  title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, group_label, value_label, horizontal) {
  split_obj <- .extract_two_groups(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = split_obj$g,
    values      = split_obj$y,
    row_ids     = split_obj$row_ids,
    group_label = group_label,
    value_label = value_label,
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

.build_qq_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/qq",
  title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  split_obj <- .extract_two_groups(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = split_obj$residuals,
    row_ids    = split_obj$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

#' Classical Independent Samples T-Test (Student, Welch, Mann-Whitney) using the R NG SDK.
#' @export
TTestIndependentSamples <- jaspNg::jasp_analysis(
  "TTestIndependentSamples",
  options = TTestIndependentOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L || is.null(opts$group)) {
    report$callout(
      id = "hint",
      content = "Assign at least one Dependent Variable and a two-level Grouping Variable.",
      level = "info",
      title = "Independent Samples T-Test"
    )
    return(report)
  }

  if (!opts$student && !opts$welch && !opts$mann_whitney_u) {
    jaspNg::jasp_validation_error("Select at least one test (Student, Welch, or Mann-Whitney).")
  }

  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(opts$dependent) > 1L) {
    lw_df <- data$select(c(opts$dependent, opts$group))$to_data_frame(include_row_id = TRUE)
    ok_lw <- !is.na(lw_df[[ncol(lw_df)]])
    for (ci in seq_len(length(opts$dependent))) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- .norm_ci(opts$mean_difference_ci_level)
  es_ci_lvl   <- .norm_ci(opts$effect_size_ci_level)
  desc_ci_lvl <- .norm_ci(opts$descriptives_plot_ci_level)
  bar_ci_lvl  <- .norm_ci(opts$bar_plot_ci_level)
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) .norm_ci(opts$qq_plot_ci_level) else NULL

  grp_lbl  <- data$display_name(opts$group)
  es_label <- switch(opts$effect_size_type, cohen = "Cohen's d", glass = "Glass's delta", hedges = "Hedges' g")

  stat_sym <- if (opts$mann_whitney_u && (opts$student || opts$welch)) {
    "Statistic"
  } else if (opts$mann_whitney_u) {
    "W"
  } else {
    "t"
  }

  main_cols <- list(
    jaspNg::jasp_col("var", "", "string", combine_above = TRUE),
    jaspNg::jasp_col("test", "Test", "string"),
    jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym),
    jaspNg::jasp_col("df", "df", "number", symbol = "df"),
    jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
  )
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("diff", "Mean Difference", "number"),
      jaspNg::jasp_col("se", "SE Difference", "number")
    ))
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
      jaspNg::jasp_col("es", es_label, "number"),
      jaspNg::jasp_col("se_es", "SE Effect Size", "number")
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
  desc_rows <- list()
  norm_rows <- list()
  var_rows  <- list()
  per_dep   <- list()

  pb <- jaspNg::jasp_progress("Computing Independent Samples T-Test", total = length(opts$dependent))

  es_type_arg <- if (isTRUE(opts$effect_size)) opts$effect_size_type else NULL
  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL
  need_desc   <- isTRUE(opts$descriptives) || isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)

  for (dep in opts$dependent) {
    jaspNg::jasp_check_cancelled()
    dep_lbl <- data$display_name(dep)
    view <- data$select(c(dep, opts$group))
    split_obj <- .extract_two_groups(view, keep_row_ids = keep_rids)
    stats_res <- .compute_ttest_stats(
      split_obj        = split_obj,
      student          = opts$student,
      welch            = opts$welch,
      mann_whitney_u   = opts$mann_whitney_u,
      alternative      = opts$alternative,
      effect_size_type = es_type_arg,
      mean_ci_level    = mean_ci_arg,
      es_ci_level      = es_ci_arg
    )
    desc_list <- NULL
    if (need_desc) {
      n1_i <- length(split_obj$g1); n2_i <- length(split_obj$g2)
      all_ranks <- if (isTRUE(opts$descriptives) && isTRUE(opts$mann_whitney_u)) {
        rank(c(split_obj$g1, split_obj$g2))
      } else NULL
      desc_list <- lapply(seq_len(2L), function(i) {
        gv <- if (i == 1L) split_obj$g1 else split_obj$g2
        d <- .vec_descriptives(gv, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
        d$group <- split_obj$levels[i]
        if (!is.null(all_ranks)) {
          rk <- if (i == 1L) all_ranks[seq_len(n1_i)] else all_ranks[n1_i + seq_len(n2_i)]
          d$mean_rank <- mean(rk)
          d$sum_rank  <- sum(rk)
        }
        d
      })
    }
    per_dep[[dep]] <- list(view = view, split = split_obj, stats = stats_res, desc = desc_list, label = dep_lbl)

    for (r in stats_res$rows) {
      row <- list(var = dep_lbl, test = r$test, stat = r$stat, df = r$df, p = r$p)
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff; row$se <- r$se
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$descriptives)) {
      for (d in desc_list) {
        drow <- list(
          var = dep_lbl, group = d$group, n = d$n,
          mean = d$mean, sd = d$sd, se = d$se, cv = d$cv
        )
        if (isTRUE(opts$mann_whitney_u)) {
          drow$mean_rank <- d$mean_rank
          drow$sum_rank  <- d$sum_rank
        }
        desc_rows[[length(desc_rows) + 1L]] <- drow
      }
    }
    if (isTRUE(opts$normality_test)) {
      # Classic jaspTTests runs Shapiro-Wilk on group-centered residuals (1 row per variable)
      sw <- .shapiro_safe(split_obj$residuals)
      norm_rows[[length(norm_rows) + 1L]] <- list(var = dep_lbl, w = sw$w, p = sw$p)
    }
    if (isTRUE(opts$equality_of_variances_test)) {
      lv <- .levene_bf_test(split_obj$g1, split_obj$g2, type = opts$equality_of_variances_test_type)
      var_rows[[length(var_rows) + 1L]] <- list(var = dep_lbl, f = lv$f, df1 = lv$df1, df2 = lv$df2, p = lv$p)
    }

    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  report$table("ttest_main", "Independent Samples T-Test", columns = main_cols, rows = main_rows)

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("var", "Residuals", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = .make_footnotes("Significant results suggest a deviation from normality.")
    )
  }

  if (isTRUE(opts$equality_of_variances_test)) {
    eq_title <- if (identical(opts$equality_of_variances_test_type, "levene")) {
      "Test of Equality of Variances (Levene's)"
    } else {
      "Test of Equality of Variances (Brown-Forsythe)"
    }
    report$table(
      "assumption_equality", eq_title,
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("f", "F", "number", symbol = "F"),
        jaspNg::jasp_col("df1", "df1", "number", symbol = "df1"),
        jaspNg::jasp_col("df2", "df2", "number", symbol = "df2"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = var_rows
    )
  }

  if (isTRUE(opts$descriptives)) {
    desc_cols <- list(
      jaspNg::jasp_col("var", "", "string", combine_above = TRUE),
      jaspNg::jasp_col("group", grp_lbl, "string"),
      jaspNg::jasp_col("n", "N", "int", symbol = "N"),
      jaspNg::jasp_col("mean", "Mean", "number"),
      jaspNg::jasp_col("sd", "SD", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("cv", "Coefficient of variation", "number")
    )
    if (isTRUE(opts$mann_whitney_u)) {
      desc_cols <- c(desc_cols, list(
        jaspNg::jasp_col("mean_rank", "Mean Rank", "number"),
        jaspNg::jasp_col("sum_rank", "Sum Rank", "number")
      ))
    }
    report$table("group_descriptives", "Group Descriptives", columns = desc_cols, rows = desc_rows)
  }

  for (dep in opts$dependent) {
    entry <- per_dep[[dep]]
    dep_lbl <- entry$label
    desc <- entry$desc
    groups <- if (!is.null(desc)) vapply(desc, `[[`, character(1L), "group") else NULL
    means  <- if (!is.null(desc)) vapply(desc, `[[`, numeric(1L), "mean") else NULL

    if (isTRUE(opts$descriptives_plot)) {
      ci_lo <- vapply(desc, `[[`, numeric(1L), "ci_lo")
      ci_hi <- vapply(desc, `[[`, numeric(1L), "ci_hi")
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups = groups, estimates = means, ci_lower = ci_lo, ci_upper = ci_hi,
        group_label = grp_lbl, value_label = dep_lbl,
        interval_label = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100)))
      )
      report$plot(sprintf("plots/desc/%s", dep), sprintf("Descriptives Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      if (identical(opts$bar_plot_error_type, "se")) {
        se_v <- vapply(desc, `[[`, numeric(1L), "se")
        lo <- means - se_v; hi <- means + se_v
      } else {
        lo <- vapply(desc, `[[`, numeric(1L), "bar_ci_lo")
        hi <- vapply(desc, `[[`, numeric(1L), "bar_ci_hi")
      }
      spec <- jaspGraphsNg::jg_bar_plot(
        groups = groups, estimates = means, ci_lower = lo, ci_upper = hi,
        group_label = grp_lbl, value_label = dep_lbl,
        interval_label = if (identical(opts$bar_plot_error_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100))),
        fix_zero = isTRUE(opts$bar_plot_y_axis_fixed_to_zero)
      )
      report$plot(sprintf("plots/bar/%s", dep), sprintf("Bar Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      report$optional(sprintf("plots/qq/%s", dep), function() {
        spec <- .build_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(sprintf("plots/qq/%s", dep), sprintf("Q-Q Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", dep_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", dep), function() {
        spec <- .build_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          group_label = grp_lbl, value_label = dep_lbl,
          horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/raincloud/%s", dep), sprintf("Raincloud Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", dep_lbl))
    }
  }

  report
}
