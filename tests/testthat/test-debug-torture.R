# Regression tests for extreme-scale (1e99 / 1e-100) and degenerate data handling in `jaspTTestsNg`.

test_that("Independent Samples T-Test (Student + Welch + ES + Levene) is scale-invariant on 1e99 and 1e-100", {
  set.seed(42)
  n <- 50L
  y0 <- c(rnorm(n, mean = 0.2, sd = 1.1), rnorm(n, mean = -0.3, sd = 1.6))
  g  <- factor(rep(c("A", "B"), each = n), levels = c("A", "B"))
  df <- data.frame(
    y_base   = y0,
    y_wide   = y0 * 1e99,
    y_narrow = y0 * 1e-100,
    grp      = g
  )

  make_opts <- function(dep, es_type = "cohen") {
    list(
      dependent = dep, group = "grp",
      student = TRUE, welch = TRUE, mann_whitney_u = TRUE,
      mean_difference = TRUE, mean_difference_ci = TRUE,
      effect_size = TRUE, effect_size_type = es_type, effect_size_ci = TRUE,
      vovk_sellke = TRUE, normality_test = TRUE, equality_of_variances_test = TRUE,
      descriptives = TRUE
    )
  }

  for (es_type in c("cohen", "hedges", "glass")) {
    r_base   <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, df, make_opts("y_base", es_type))
    r_wide   <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, df, make_opts("y_wide", es_type))
    r_narrow <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, df, make_opts("y_narrow", es_type))

    for (r_ext in list(r_wide, r_narrow)) {
      scale_f <- if (identical(r_ext, r_wide)) 1e99 else 1e-100
      m_b <- r_base$table("ttest_main")$rows
      m_e <- r_ext$table("ttest_main")$rows
      expect_equal(length(m_e), length(m_b))
      for (i in 1:2) {
        # Student (1) and Welch (2): t, df, p, VS-MPR, ES, SE(ES), ES CI all exact & scale-invariant
        for (k in c("stat", "df", "p", "mpr", "es", "se_es", "es_ci_lo", "es_ci_hi")) {
          expect_true(is.finite(m_e[[i]][[k]]), info = paste(es_type, i, k))
          expect_equal(m_e[[i]][[k]], m_b[[i]][[k]], tolerance = 1e-6, info = paste(es_type, i, k))
        }
        for (k in c("diff", "se", "ci_lo", "ci_hi")) {
          expect_true(is.finite(m_e[[i]][[k]]), info = paste(es_type, i, k))
          expect_equal(m_e[[i]][[k]] / scale_f, m_b[[i]][[k]], tolerance = 1e-6, info = paste(es_type, i, k))
        }
      }
      # Levene / Brown-Forsythe & Shapiro-Wilk are scale-invariant
      lv_b <- r_base$table("assumption_equality")$rows[[1L]]
      lv_e <- r_ext$table("assumption_equality")$rows[[1L]]
      expect_equal(lv_e$f, lv_b$f, tolerance = 1e-6)
      expect_equal(lv_e$p, lv_b$p, tolerance = 1e-6)
      sw_b <- r_base$table("assumption_normality")$rows[[1L]]
      sw_e <- r_ext$table("assumption_normality")$rows[[1L]]
      expect_equal(sw_e$w, sw_b$w, tolerance = 1e-6)
      expect_equal(sw_e$p, sw_b$p, tolerance = 1e-6)
    }
  }
})

test_that("Constant within-group and constant paired-difference data never crash classical or Bayesian t-tests", {
  set.seed(11)
  x1 <- rnorm(40)
  df <- data.frame(
    grp      = factor(rep(c("A", "B"), each = 20L), levels = c("A", "B")),
    const_g  = rep(c(1.0, 2.0), each = 20L),
    collin1  = x1,
    collin2  = x1 + 2.0,
    equal1   = x1,
    equal2   = x1
  )

  # Independent samples with zero within-group variance (Student + Welch + Mann-Whitney + plots)
  r_ind <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, df, list(
    dependent = "const_g", group = "grp",
    student = TRUE, welch = TRUE, mann_whitney_u = TRUE,
    mean_difference = TRUE, mean_difference_ci = TRUE,
    effect_size = TRUE, effect_size_ci = TRUE,
    normality_test = TRUE, equality_of_variances_test = TRUE,
    qq_plot = TRUE, raincloud_plot = TRUE
  ))
  jaspNg::expect_valid_document(r_ind$document)

  # Paired samples with constant non-zero offset (c1 - c2 == -2) + identical pair (c1 - c2 == 0)
  r_pair <- jaspNg::jasp_test_run(jaspTTestsNg::TTestPairedSamples, df, list(
    pairs = list(list("collin1", "collin2"), list("equal1", "equal2")),
    student = TRUE, wilcoxon = TRUE,
    mean_difference = TRUE, mean_difference_ci = TRUE,
    effect_size = TRUE, effect_size_ci = TRUE
  ))
  jaspNg::expect_valid_document(r_pair$document)
  expect_equal(length(r_pair$table("ttest_main")$rows), 4L)

  # Bayesian paired samples with robustness/sequential plots on constant differences
  r_bpair <- jaspNg::jasp_test_run(jaspTTestsNg::TTestBayesianPairedSamples, df, list(
    pairs = list(list("collin1", "collin2")),
    prior_and_posterior_plot = TRUE, bf_robustness_plot = TRUE, bf_sequential_plot = TRUE
  ))
  jaspNg::expect_valid_document(r_bpair$document)
})
