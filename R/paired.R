# Classical Paired Samples T-Test (`jaspTTestsNg`) — R NG SDK
# Wired 1:1 to upstream `TTestPairedSamples.qml` with full Classic numerical parity.

TTestPairedOptions <- jaspNg::jasp_options(
  pairs                              = jaspNg::opt_list(default = list()),
  student                            = jaspNg::opt_bool(default = TRUE),
  wilcoxon                           = jaspNg::opt_bool(default = FALSE),
  alternative                        = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  mean_difference                    = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci                 = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level           = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  effect_size                        = jaspNg::opt_bool(default = FALSE),
  effect_size_correction             = jaspNg::opt_bool(default = FALSE),
  effect_size_ci                     = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level               = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  vovk_sellke                        = jaspNg::opt_bool(default = FALSE),
  normality_test                     = jaspNg::opt_bool(default = FALSE),
  qq_plot                            = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                         = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level                   = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  descriptives                       = jaspNg::opt_bool(default = FALSE),
  descriptives_plot                  = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level         = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot                           = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type                = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level                  = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  bar_plot_y_axis_fixed_to_zero      = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                     = jaspNg::opt_bool(default = FALSE),
  difference_raincloud_plot          = jaspNg::opt_bool(default = FALSE),
  difference_raincloud_plot_horizontal = jaspNg::opt_bool(default = FALSE),
  na_action                          = jaspNg::opt_enum(c("perDependent", "listwise"), default = "perDependent")
)

.extract_pair <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  c1 <- as.numeric(df[[2L]])
  c2 <- as.numeric(df[[3L]])
  ok <- is.finite(c1) & is.finite(c2)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  c1 <- c1[ok]; c2 <- c2[ok]; rids <- as.integer(rids[ok])
  if (length(c1) < 2L) {
    jaspNg::jasp_validation_error("Each pair must contain at least 2 complete finite observations.")
  }
  diffs <- c1 - c2
  list(c1 = c1, c2 = c2, diffs = diffs, row_ids = rids)
}

.compute_paired_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(pair_obj, student, wilcoxon, alternative, effect_size_correction,
           mean_ci_level, es_ci_level) {
    c1 <- pair_obj$c1
    c2 <- pair_obj$c2
    diffs <- pair_obj$diffs
    n <- as.numeric(length(c1))
    alt_r <- .r_alt(alternative)
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level
    rows <- list()

    if (isTRUE(student)) {
      tt <- .one_sample_t_test(
        diffs, mu = 0, alt_r = alt_r, conf_level = m_ci_eff,
        scale_extra = max(abs(mean(c1)), abs(mean(c2)))
      )
      df_s <- tt$df
      t_stat <- tt$stat
      sed <- tt$se
      r_cor <- .safe_cor(c1, c2)
      if (isTRUE(tt$zero_var)) {
        d <- NA_real_
        se_d <- NA_real_
        es_ci <- c(NA_real_, NA_real_)
      } else {
        d <- if (isTRUE(effect_size_correction)) {
          if (is.finite(r_cor)) sqrt(2 * max(0, 1 - r_cor) / n) * t_stat else NA_real_
        } else {
          mean(diffs) / tt$sd
        }
        # Borenstein et al. (2009), Ch. 4, Eq. (4.28)
        se_d <- if (is.finite(d) && is.finite(r_cor)) {
          sqrt(((1 / n) + (d * d) / (2 * n)) * (2 * max(0, 1 - r_cor)))
        } else {
          NA_real_
        }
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

      ci_lo <- if (is.null(mean_ci_level) || isTRUE(tt$zero_var)) NA_real_ else if (identical(alt_r, "less")) -Inf else tt$conf_int[1L]
      ci_hi <- if (is.null(mean_ci_level) || isTRUE(tt$zero_var)) NA_real_ else if (identical(alt_r, "greater")) Inf else tt$conf_int[2L]

      rows[[length(rows) + 1L]] <- list(
        test = "Student", stat = t_stat, zstat = NA_real_, df = df_s,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = as.numeric(sed),
        ci_lo = ci_lo, ci_hi = ci_hi,
        es = as.numeric(d), se_es = as.numeric(se_d),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(wilcoxon)) {
      # R >= 4.6 uses Pratt zero-handling for n < 50 while still dropping zeros for n >= 50.
      # Drop zero-difference pairs before calling stats::wilcox.test() so W+, p, z, the
      # Hodges-Lehmann location estimate, its CI, and rank-biserial correlation
      # (maxw = nd*(nd+1)/2) all use the exact same non-zero pairs on every R version
      # (matching pre-4.6 R).
      nz <- diffs != 0
      nd <- as.numeric(sum(nz))
      if (nd > 0) {
        wt_nz <- tryCatch(
          suppressWarnings(stats::wilcox.test(
            c1[nz], c2[nz], paired = TRUE, conf.level = m_ci_eff, conf.int = TRUE, alternative = alt_r
          )),
          error = function(e) suppressWarnings(stats::wilcox.test(
            c1[nz], c2[nz], paired = TRUE, conf.int = FALSE, alternative = alt_r
          ))
        )
        w_stat <- as.numeric(wt_nz$statistic)
        p_val  <- as.numeric(wt_nz$p.value)
        hl_est <- if (!is.null(wt_nz$estimate)) as.numeric(wt_nz$estimate) else stats::median(diffs[nz])
        ci_lo  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "less")) -Inf else if (!is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[1L]) else NA_real_
        ci_hi  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "greater")) Inf else if (!is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[2L]) else NA_real_
        maxw <- (nd * (nd + 1)) / 2
        d <- (w_stat / maxw) * 2 - 1
        zstat <- (w_stat - (nd * (nd + 1)) / 4) / sqrt(((nd * (nd + 1)) * (2 * nd + 1)) / 24)
        w_se <- sqrt((nd * (nd + 1) * (2 * nd + 1)) / 6) / 2
        mr_se <- sqrt(w_se^2 * 4 / (maxw^2))
        es_ci <- if (!is.null(es_ci_level)) .rank_biserial_ci(d, mr_se, es_ci_level, alt_r) else c(NA_real_, NA_real_)
      } else {
        w_stat <- 0.0
        p_val  <- 1.0
        hl_est <- 0.0
        ci_lo  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "less")) -Inf else NA_real_
        ci_hi  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "greater")) Inf else NA_real_
        d <- 0.0
        zstat <- NA_real_
        mr_se <- NA_real_
        es_ci <- c(NA_real_, NA_real_)
      }

      rows[[length(rows) + 1L]] <- list(
        test = "Wilcoxon", stat = w_stat, zstat = as.numeric(zstat), df = NA_real_,
        p = p_val, mpr = .vovk_sellke_mpr(p_val),
        diff = hl_est,
        se = NA_real_,
        ci_lo = ci_lo, ci_hi = ci_hi,
        es = as.numeric(d), se_es = as.numeric(tanh(mr_se)),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    list(rows = rows)
  }

.build_paired_qq_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/qq",
  title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  po <- .extract_pair(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = po$diffs - mean(po$diffs),
    row_ids    = po$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

.build_paired_raincloud_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/raincloud",
  title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, lbl1, lbl2) {
  po <- .extract_pair(view, keep_row_ids = keep_row_ids)
  n <- length(po$c1)
  jaspGraphsNg::jg_raincloud(
    groups      = c(rep(lbl1, n), rep(lbl2, n)),
    values      = c(po$c1, po$c2),
    row_ids     = c(po$row_ids, po$row_ids),
    group_label = "Measure",
    value_label = "Value",
    horizontal  = FALSE,
    selectable  = TRUE
  )
}

.build_paired_diff_raincloud_step <- jaspNg::jasp_step(
  cache = "auto",
  max_rows = 50000L,
  limit_id = "plots/diff_raincloud",
  title = "Raincloud Difference Plot"
) %jasp% function(view, keep_row_ids, pair_label, horizontal) {
  po <- .extract_pair(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = rep(pair_label, length(po$diffs)),
    values      = po$diffs,
    row_ids     = po$row_ids,
    group_label = "",
    value_label = sprintf("Difference (%s)", pair_label),
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

#' Classical Paired Samples T-Test (Student, Wilcoxon signed-rank) using the R NG SDK.
#' @export
TTestPairedSamples <- jaspNg::jasp_analysis(
  "TTestPairedSamples",
  options = TTestPairedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  pairs <- .parse_pairs(opts$pairs)

  if (length(pairs) == 0L) {
    report$callout(
      id = "hint",
      content = "Assign at least one variable pair to run a Paired Samples T-Test.",
      level = "info",
      title = "Paired Samples T-Test"
    )
    return(report)
  }

  if (!opts$student && !opts$wilcoxon) {
    jaspNg::jasp_validation_error("Select at least one test (Student or Wilcoxon signed-rank).")
  }

  all_vars <- unique(unlist(pairs, use.names = FALSE))
  .validate_pairs_min_numeric_levels(data, all_vars)
  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(all_vars) > 2L) {
    lw_df <- data$select(all_vars)$to_data_frame(include_row_id = TRUE)
    ok_lw <- rep(TRUE, nrow(lw_df))
    for (ci in seq_along(all_vars)) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- .norm_ci(opts$mean_difference_ci_level)
  es_ci_lvl   <- .norm_ci(opts$effect_size_ci_level)
  desc_ci_lvl <- .norm_ci(opts$descriptives_plot_ci_level)
  bar_ci_lvl  <- .norm_ci(opts$bar_plot_ci_level)
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) .norm_ci(opts$qq_plot_ci_level) else NULL

  both_tests <- isTRUE(opts$student) && isTRUE(opts$wilcoxon)
  stat_sym <- if (both_tests) "Statistic" else if (isTRUE(opts$wilcoxon)) "W" else "t"
  loc_lbl  <- if (both_tests) "Location Parameter" else if (isTRUE(opts$wilcoxon)) "Hodges-Lehmann Estimate" else "Mean Difference"
  es_lbl   <- if (both_tests) "Effect Size" else if (isTRUE(opts$wilcoxon)) "Rank-Biserial Correlation" else "Cohen's d"

  main_cols <- list(
    jaspNg::jasp_col("v1", "Measure 1", "string", combine_above = TRUE),
    jaspNg::jasp_col("v2", "Measure 2", "string", combine_above = TRUE)
  )
  if (both_tests) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("test", "Test", "string")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym)))
  if (isTRUE(opts$wilcoxon)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("zstat", "z", "number", symbol = "z")))
  }
  main_cols <- c(main_cols, list(
    jaspNg::jasp_col("df", "df", "number", symbol = "df"),
    jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
  ))
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("diff", loc_lbl, "number")))
    if (isTRUE(opts$student)) {
      main_cols <- c(main_cols, list(jaspNg::jasp_col("se", "SE Difference", "number")))
    }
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
  per_pair  <- list()

  pb <- jaspNg::jasp_progress("Computing Paired Samples T-Test", total = length(pairs))

  es_corr_arg <- if (isTRUE(opts$effect_size) && isTRUE(opts$student)) isTRUE(opts$effect_size_correction) else NULL
  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL

  for (idx in seq_along(pairs)) {
    jaspNg::jasp_check_cancelled()
    p1 <- pairs[[idx]][1L]; p2 <- pairs[[idx]][2L]
    if (identical(p1, p2)) {
      jaspNg::jasp_validation_error(
        sprintf("Paired variables must be distinct (got '%s' twice).", data$display_name(p1)),
        option = "pairs",
        variable = data$display_name(p1)
      )
    }
    lbl1 <- data$display_name(p1)
    lbl2 <- data$display_name(p2)
    pair_lbl <- sprintf("%s - %s", lbl1, lbl2)
    view <- data$select(c(p1, p2))
    po <- .extract_pair(view, keep_row_ids = keep_rids)
    st <- .compute_paired_stats(
      pair_obj               = po,
      student                = opts$student,
      wilcoxon               = opts$wilcoxon,
      alternative            = opts$alternative,
      effect_size_correction = es_corr_arg,
      mean_ci_level          = mean_ci_arg,
      es_ci_level            = es_ci_arg
    )
    per_pair[[idx]] <- list(view = view, po = po, p1 = p1, p2 = p2, lbl1 = lbl1, lbl2 = lbl2, pair_lbl = pair_lbl, stats = st)

    for (r in st$rows) {
      row <- list(v1 = lbl1, v2 = lbl2, stat = r$stat, df = r$df, p = r$p)
      if (both_tests) row$test <- r$test
      if (isTRUE(opts$wilcoxon)) row$zstat <- r$zstat
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff
        if (isTRUE(opts$student)) row$se <- r$se
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$normality_test)) {
      sw <- .shapiro_safe(po$diffs)
      norm_rows[[length(norm_rows) + 1L]] <- list(
        v1 = lbl1, v2 = lbl2, w = sw$w, p = sw$p
      )
    }

    pb$advance(1, sprintf("Finished %s", pair_lbl))
  }

  notes <- list()
  if (isTRUE(opts$effect_size_correction)) {
    notes[[length(notes) + 1L]] <- "Cohen's d corrected for correlation between observations."
  }
  report$table("ttest_main", "Paired Samples T-Test", columns = main_cols, rows = main_rows, footnotes = .make_footnotes(notes))

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("v1", "Measure 1", "string"),
        jaspNg::jasp_col("v2", "Measure 2", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = .make_footnotes("Significant results suggest a deviation from normality.")
    )
  }

  if (isTRUE(opts$descriptives)) {
    desc_rows <- list()
    for (v in all_vars) {
      v_df <- data$select(v)$to_data_frame(include_row_id = TRUE)
      vals <- as.numeric(v_df[[2L]])
      if (!is.null(keep_rids)) vals <- vals[v_df[["__row_id"]] %in% keep_rids]
      dv <- .vec_descriptives(vals, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = data$display_name(v), n = dv$n, mean = dv$mean, sd = dv$sd, se = dv$se, cv = dv$cv
      )
    }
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

  need_pair_desc <- isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)
  for (idx in seq_along(per_pair)) {
    entry <- per_pair[[idx]]
    tag <- sprintf("%s_%s", entry$p1, entry$p2)
    groups <- c(entry$lbl1, entry$lbl2)
    d1 <- NULL; d2 <- NULL; means <- NULL
    if (need_pair_desc) {
      d1 <- .vec_descriptives(entry$po$c1, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      d2 <- .vec_descriptives(entry$po$c2, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      means <- c(d1$mean, d2$mean)
    }

    if (isTRUE(opts$descriptives_plot)) {
      morey_hw <- .morey_paired_ci(entry$po$c1, entry$po$c2, ci_level = desc_ci_lvl)
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups = groups, estimates = means,
        ci_lower = means - morey_hw,
        ci_upper = means + morey_hw,
        group_label = "Measure", value_label = "Mean",
        interval_label = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100))),
        width = 420L, height = 300L
      )
      report$plot(sprintf("plots/desc/%s", tag), sprintf("Descriptives Plot \u2014 %s", entry$pair_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      if (identical(opts$bar_plot_error_type, "se")) {
        lo <- means - c(d1$se, d2$se)
        hi <- means + c(d1$se, d2$se)
      } else {
        lo <- c(d1$bar_ci_lo, d2$bar_ci_lo)
        hi <- c(d1$bar_ci_hi, d2$bar_ci_hi)
      }
      spec <- jaspGraphsNg::jg_bar_plot(
        groups = groups, estimates = means, ci_lower = lo, ci_upper = hi,
        group_label = "Measure", value_label = "Mean",
        interval_label = if (identical(opts$bar_plot_error_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100))),
        fix_zero = isTRUE(opts$bar_plot_y_axis_fixed_to_zero),
        width = 420L, height = 300L
      )
      report$plot(sprintf("plots/bar/%s", tag), sprintf("Bar Plot \u2014 %s", entry$pair_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      report$optional(sprintf("plots/qq/%s", tag), function() {
        spec <- .build_paired_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(sprintf("plots/qq/%s", tag), sprintf("Q-Q Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", entry$pair_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      report$optional(sprintf("plots/raincloud/%s", tag), function() {
        spec <- .build_paired_raincloud_step(entry$view, keep_row_ids = keep_rids, lbl1 = entry$lbl1, lbl2 = entry$lbl2)
        report$plot(sprintf("plots/raincloud/%s", tag), sprintf("Raincloud Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", entry$pair_lbl))
    }

    if (isTRUE(opts$difference_raincloud_plot)) {
      report$optional(sprintf("plots/diff_raincloud/%s", tag), function() {
        spec <- .build_paired_diff_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          pair_label = entry$pair_lbl,
          horizontal = isTRUE(opts$difference_raincloud_plot_horizontal)
        )
        report$plot(sprintf("plots/diff_raincloud/%s", tag), sprintf("Raincloud Difference Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Raincloud Difference Plot \u2014 %s", entry$pair_lbl))
    }
  }

  report
}
