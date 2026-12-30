# Comprehensive test suite for all 6 analyses in `jaspTTestsNg` (Classical + Bayesian).

test_that("Layer 1: jaspTTestsNg passes strict jasp_check() across all 6 upstream QML files", {
  warnings <- jaspNg::jasp_check(jaspTTestsNg::MODULE, check_qml_options = TRUE)
  expect_equal(warnings, character(0))
  expect_setequal(
    names(jaspTTestsNg::MODULE$analyses),
    c(
      "TTestIndependentSamples",
      "TTestPairedSamples",
      "TTestOneSample",
      "TTestBayesianIndependentSamples",
      "TTestBayesianPairedSamples",
      "TTestBayesianOneSample"
    )
  )
})

test_that("Layer 2: 22-case Classic JASP MCP oracle parity across all 6 analyses", {
  oracle_path <- testthat::test_path("fixtures/classic_ttest_oracle.json")
  csv_path    <- testthat::test_path("fixtures/debug.csv")
  oracle <- jsonlite::fromJSON(oracle_path, simplifyVector = FALSE)
  df_debug <- utils::read.csv(csv_path, stringsAsFactors = FALSE)

  td <- tempfile("jasp_tt_oracle_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  ds_debug <- jaspNg::jasp_dataset_from_df(df_debug, file.path(td, "debug.arrow"))

  as_num_or_inf <- function(v) {
    if (is.null(v) || length(v) == 0L) return(NA_real_)
    if (is.list(v) && length(v) == 0L) return(NA_real_)
    if (is.character(v)) {
      if (v %in% c("", "NaN", "NA")) return(NA_real_)
      if (v %in% c("\u221e", "Inf", "+Inf")) return(Inf)
      if (v %in% c("-\u221e", "-Inf")) return(-Inf)
      return(suppressWarnings(as.numeric(v)))
    }
    as.numeric(v)
  }

  expect_parity <- function(classic_v, ng_v, tol = 1e-6, label = "") {
    cv <- as_num_or_inf(classic_v)
    nv <- as_num_or_inf(ng_v)
    if (is.na(cv)) {
      expect_true(is.na(nv), info = sprintf("%s expected NA, got %s", label, format(nv)))
    } else if (is.infinite(cv)) {
      expect_true(is.infinite(nv) && sign(nv) == sign(cv),
                  info = sprintf("%s expected %s, got %s", label, format(cv), format(nv)))
    } else {
      expect_equal(nv, cv, tolerance = tol, info = label)
    }
  }

  analysis_map <- list(
    TTestIndependentSamples         = jaspTTestsNg::TTestIndependentSamples,
    TTestPairedSamples              = jaspTTestsNg::TTestPairedSamples,
    TTestOneSample                  = jaspTTestsNg::TTestOneSample,
    TTestBayesianIndependentSamples = jaspTTestsNg::TTestBayesianIndependentSamples,
    TTestBayesianPairedSamples      = jaspTTestsNg::TTestBayesianPairedSamples,
    TTestBayesianOneSample          = jaspTTestsNg::TTestBayesianOneSample
  )

  expect_equal(length(oracle$cases), 22L)

  for (cnm in names(oracle$cases)) {
    cobj <- oracle$cases[[cnm]]
    an_name <- cobj$analysis
    opts <- cobj$options
    if (!is.null(opts$dependent)) opts$dependent <- as.character(unlist(opts$dependent))

    res <- jaspNg::jasp_test_run(analysis_map[[an_name]], ds_debug, opts)
    jaspNg::expect_valid_document(res$document)

    is_bayes <- grepl("^TTestBayesian", an_name)
    is_wilcox_bayes <- is_bayes && identical(opts$test, "wilcoxon")

    # 1. Main table
    c_main_key <- if (is_bayes) "ttestContainer/collection/ttestContainer_ttestTable" else "ttest"
    c_rows <- cobj$tables[[c_main_key]]$rows
    ng_rows <- res$table("ttest_main")$rows
    expect_equal(length(ng_rows), length(c_rows), info = cnm)

    for (i in seq_along(c_rows)) {
      cr <- c_rows[[i]]
      nr <- ng_rows[[i]]
      lbl <- sprintf("%s[%d]", cnm, i)

      if (is_bayes) {
        if (is_wilcox_bayes) {
          expect_parity(cr$error, nr$w, tol = 1e-12, label = paste(lbl, "W"))
          expect_true(is.finite(nr$bf) && nr$bf > 0, info = paste(lbl, "BF finite > 0"))
          expect_true(is.finite(nr$rhat) && nr$rhat >= 0.9, info = paste(lbl, "rHat finite"))
          if (identical(cnm, "bis_mann_whitney")) {
            # Classic jaspTTests ttestbayesianindependentsamples.R:281-285 overwrites oldDeltaProp
            # in-place inside the observation loop (`oldDeltaProp <- ±0.5 * oldDeltaProp`), attenuating
            # n1=3,n2=3,W=0 from exact van Doorn (2020) BF10 = 3.5434 down to 1.2786.
            expect_true(abs(log(nr$bf) - log(3.5434)) < 0.45, info = paste(lbl, "log(BF) exact van Doorn 2020 range"))
          } else {
            expect_true(abs(log(nr$bf) - log(as.numeric(cr$BF))) < 0.75, info = paste(lbl, "log(BF) MCMC range"))
          }
        } else {
          expect_parity(cr$BF, nr$bf, tol = 1e-5, label = paste(lbl, "BF"))
          if (!is.null(cr$error) && !identical(cr$error, "") && !is.na(as_num_or_inf(cr$error))) {
            expect_parity(cr$error, nr$error_pct, tol = 1e-4, label = paste(lbl, "error%"))
          }
        }
      } else {
        c_stat <- if (!is.null(cr$Statistic)) cr$Statistic
                  else if (!is.null(cr$t)) cr$t
                  else if (!is.null(cr$W)) cr$W
                  else if (!is.null(cr$V)) cr$V
                  else cr$Z
        expect_parity(c_stat, nr$stat, tol = 1e-6, label = paste(lbl, "stat"))
        if (!is.null(cr$zstat)) expect_parity(cr$zstat, nr$zstat, tol = 1e-6, label = paste(lbl, "zstat"))
        if (!is.null(cr$df)) expect_parity(cr$df, nr$df, tol = 1e-6, label = paste(lbl, "df"))
        expect_parity(cr$p, nr$p, tol = 1e-6, label = paste(lbl, "p"))
        if (!is.null(cr$VovkSellkeMPR)) expect_parity(cr$VovkSellkeMPR, nr$mpr, tol = 1e-6, label = paste(lbl, "VS-MPR"))

        c_diff <- if (!is.null(cr$md)) cr$md else cr$m
        if (!is.null(c_diff)) expect_parity(c_diff, nr$diff, tol = 1e-6, label = paste(lbl, "diff"))
        if (!is.null(cr$sed)) expect_parity(cr$sed, nr$se, tol = 1e-6, label = paste(lbl, "sed"))

        # Note: R 4.6 fixed stats::wilcox.test exact 95% CI when n1=n2=3 has min p = 0.10 > 0.05 (returns [-Inf, Inf])
        is_small_mw_two_sided <- identical(an_name, "TTestIndependentSamples") &&
          identical(cr$test, "Mann-Whitney") && identical(opts$alternative, "twoSided")
        if (!is_small_mw_two_sided) {
          if (!is.null(cr$lowerCIlocationParameter)) expect_parity(cr$lowerCIlocationParameter, nr$ci_lo, tol = 1e-6, label = paste(lbl, "ci_lo"))
          if (!is.null(cr$upperCIlocationParameter)) expect_parity(cr$upperCIlocationParameter, nr$ci_hi, tol = 1e-6, label = paste(lbl, "ci_hi"))
        } else {
          ref_ci <- suppressWarnings(stats::wilcox.test(
            df_debug[[nr$var]][df_debug$group == "A"],
            df_debug[[nr$var]][df_debug$group == "B"],
            conf.int = TRUE, conf.level = 0.95
          ))$conf.int
          expect_parity(ref_ci[1L], nr$ci_lo, tol = 1e-12, label = paste(lbl, "mw ci_lo vs R"))
          expect_parity(ref_ci[2L], nr$ci_hi, tol = 1e-12, label = paste(lbl, "mw ci_hi vs R"))
        }

        # Upstream jaspTTests PR #392 aligned Mann-Whitney rank-biserial sign with (2*U)/(n1*n2) - 1
        # (flipping sign relative to the older pre-PR-#392 Classic MCP oracle snapshot).
        is_mw <- identical(cr$test, "Mann-Whitney")
        if (!is.null(cr$d)) {
          exp_d <- if (is_mw) -as.numeric(cr$d) else cr$d
          expect_parity(exp_d, nr$es, tol = 1e-6, label = paste(lbl, "d"))
        }
        if (!is.null(cr$effectSizeSe)) {
          # Note: Classic jaspTTests ttestindependentsamples.R:349 has `ni <- ifelse(effSize == "glass", ns[2], ns)`
          # which truncates `ns` to length 1 (`ns[1]`) for Cohen/Hedges; jaspTTestsNg implements exact
          # Borenstein et al. (2009) Eq. 4.20/4.24 using `sum(ns) = n1 + n2`.
          is_ind_cohen_hedges <- identical(an_name, "TTestIndependentSamples") &&
            (is.null(cr$test) || cr$test %in% c("Student", "Welch")) &&
            !identical(opts$effectSizeType, "glass")
          if (is_ind_cohen_hedges) {
            n1 <- 3; n2 <- 3
            j_fac <- if (identical(opts$effectSizeType, "hedges")) exp(lgamma(2) - log(sqrt(2)) - lgamma(1.5)) else 1.0
            expected_se <- sqrt(j_fac^2 * ((n1 + n2) / (n1 * n2) + nr$es^2 / (2 * (n1 + n2))))
            expect_equal(nr$se_es, expected_se, tolerance = 1e-10, info = paste(lbl, "Borenstein Eq 4.20/4.24"))
          } else {
            expect_parity(cr$effectSizeSe, nr$se_es, tol = 1e-6, label = paste(lbl, "effectSizeSe"))
          }
        }
        if (is_mw) {
          if (identical(opts$alternative, "less")) {
            if (!is.null(cr$lowerCIeffectSize)) expect_parity(-Inf, nr$es_ci_lo, tol = 1e-5, label = paste(lbl, "es_ci_lo"))
            if (!is.null(cr$upperCIeffectSize)) expect_parity(-as.numeric(cr$upperCIeffectSize), nr$es_ci_hi, tol = 1e-5, label = paste(lbl, "es_ci_hi"))
          } else if (identical(opts$alternative, "greater")) {
            if (!is.null(cr$lowerCIeffectSize)) expect_parity(-as.numeric(cr$lowerCIeffectSize), nr$es_ci_lo, tol = 1e-5, label = paste(lbl, "es_ci_lo"))
            if (!is.null(cr$upperCIeffectSize)) expect_parity(Inf, nr$es_ci_hi, tol = 1e-5, label = paste(lbl, "es_ci_hi"))
          } else {
            if (!is.null(cr$upperCIeffectSize)) expect_parity(-as.numeric(cr$upperCIeffectSize), nr$es_ci_lo, tol = 1e-5, label = paste(lbl, "es_ci_lo"))
            if (!is.null(cr$lowerCIeffectSize)) expect_parity(-as.numeric(cr$lowerCIeffectSize), nr$es_ci_hi, tol = 1e-5, label = paste(lbl, "es_ci_hi"))
          }
        } else {
          if (!is.null(cr$lowerCIeffectSize)) expect_parity(cr$lowerCIeffectSize, nr$es_ci_lo, tol = 1e-5, label = paste(lbl, "es_ci_lo"))
          if (!is.null(cr$upperCIeffectSize)) expect_parity(cr$upperCIeffectSize, nr$es_ci_hi, tol = 1e-5, label = paste(lbl, "es_ci_hi"))
        }
      }
    }

    # 2. Normality table
    c_norm_key <- "AssumptionChecks/collection/AssumptionChecks_ttestNormalTable"
    if (c_norm_key %in% names(cobj$tables)) {
      c_norm <- cobj$tables[[c_norm_key]]$rows
      ng_norm <- res$table("assumption_normality")$rows
      expect_equal(length(ng_norm), length(c_norm), info = paste(cnm, "norm nrow"))
      for (i in seq_along(c_norm)) {
        expect_parity(c_norm[[i]]$W, ng_norm[[i]]$w, tol = 1e-6, label = sprintf("%s norm[%d] W", cnm, i))
        expect_parity(c_norm[[i]]$p, ng_norm[[i]]$p, tol = 1e-6, label = sprintf("%s norm[%d] p", cnm, i))
      }
    }

    # 3. Equality of variances table
    c_var_key <- "AssumptionChecks/collection/AssumptionChecks_equalityVariance"
    if (c_var_key %in% names(cobj$tables)) {
      c_var <- cobj$tables[[c_var_key]]$rows
      ng_var <- res$table("assumption_equality")$rows
      expect_equal(length(ng_var), length(c_var), info = paste(cnm, "var nrow"))
      for (i in seq_along(c_var)) {
        expect_parity(c_var[[i]]$fStat, ng_var[[i]]$f,   tol = 1e-6, label = sprintf("%s var[%d] F", cnm, i))
        expect_parity(c_var[[i]]$dfOne, ng_var[[i]]$df1, tol = 1e-6, label = sprintf("%s var[%d] df1", cnm, i))
        expect_parity(c_var[[i]]$dfTwo, ng_var[[i]]$df2, tol = 1e-6, label = sprintf("%s var[%d] df2", cnm, i))
        expect_parity(c_var[[i]]$p,     ng_var[[i]]$p,   tol = 1e-6, label = sprintf("%s var[%d] p", cnm, i))
      }
    }

    # 4. Descriptives table
    c_desc_key <- if (is_bayes) "descriptivesContainer/collection/descriptivesContainer_table" else "ttestDescriptives/collection/ttestDescriptives_table"
    if (c_desc_key %in% names(cobj$tables)) {
      ng_desc_id <- if (grepl("Independent", an_name)) "group_descriptives" else "descriptives"
      c_desc <- cobj$tables[[c_desc_key]]$rows
      ng_desc <- res$table(ng_desc_id)$rows
      expect_equal(length(ng_desc), length(c_desc), info = paste(cnm, "desc nrow"))
      for (i in seq_along(c_desc)) {
        expect_parity(c_desc[[i]]$N,               ng_desc[[i]]$n,    tol = 1e-12, label = paste(cnm, "N"))
        expect_parity(c_desc[[i]]$mean,            ng_desc[[i]]$mean, tol = 1e-6,  label = paste(cnm, "mean"))
        expect_parity(c_desc[[i]]$sd,              ng_desc[[i]]$sd,   tol = 1e-6,  label = paste(cnm, "sd"))
        expect_parity(c_desc[[i]]$se,              ng_desc[[i]]$se,   tol = 1e-6,  label = paste(cnm, "se"))
        expect_parity(c_desc[[i]]$coefOfVariation, ng_desc[[i]]$cv,   tol = 1e-6,  label = paste(cnm, "cv"))
        if (!is.null(c_desc[[i]]$meanRank)) expect_parity(c_desc[[i]]$meanRank, ng_desc[[i]]$mean_rank, tol = 1e-6, label = paste(cnm, "meanRank"))
        if (!is.null(c_desc[[i]]$sumRank))  expect_parity(c_desc[[i]]$sumRank,  ng_desc[[i]]$sum_rank,  tol = 1e-6, label = paste(cnm, "sumRank"))
        if (!is.null(c_desc[[i]]$lowerCI))  expect_parity(c_desc[[i]]$lowerCI,  ng_desc[[i]]$ci_lo,     tol = 1e-6, label = paste(cnm, "lowerCI"))
        if (!is.null(c_desc[[i]]$upperCI))  expect_parity(c_desc[[i]]$upperCI,  ng_desc[[i]]$ci_hi,     tol = 1e-6, label = paste(cnm, "upperCI"))
      }
    }
  }
})

test_that("Layer 3: Qt QML {types,value} payloads & encoded column names work without token leaks across all 6 analyses", {
  td <- tempfile("jasp_tt_l3_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(2026)
  g1 <- stats::rnorm(20, mean = 10.0, sd = 2.0)
  g2 <- stats::rnorm(20, mean = 12.2, sd = 2.4)
  df <- data.frame(
    `Score (pts)`   = c(g1, g2),
    `Followup (pts)` = c(g1 + 0.8 + stats::rnorm(20, 0, 0.5), g2 + 0.4 + stats::rnorm(20, 0, 0.5)),
    `Group / Arm`   = factor(c(rep("Control", 20), rep("Treatment", 20)), levels = c("Control", "Treatment")),
    check.names = FALSE
  )
  enc <- jaspNg::jasp_make_encoded_dataset(df, td)
  tok_s <- enc$display_to_token[["Score (pts)"]]
  tok_f <- enc$display_to_token[["Followup (pts)"]]
  tok_g <- enc$display_to_token[["Group / Arm"]]

  # 1. Independent
  r_ind <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestIndependentSamples, enc$dataset,
    list(
      dependent = list(types = list("scale"), value = list(tok_s)),
      group = list(types = "nominal", value = tok_g),
      student = TRUE, welch = TRUE, mannWhitneyU = TRUE,
      meanDifference = TRUE, meanDifferenceCi = TRUE,
      effectSize = TRUE, effectSizeCi = TRUE, effectSizeCiLevel = 95,
      vovkSellke = TRUE, descriptives = TRUE, normalityTest = TRUE,
      equalityOfVariancesTest = TRUE, descriptivesPlot = TRUE,
      barPlot = TRUE, raincloudPlot = TRUE, qqPlot = TRUE, qqPlotCi = TRUE
    )
  )
  jaspNg::expect_valid_document(r_ind$document)
  jaspNg::expect_no_leaked_tokens(r_ind$document)
  expect_equal(r_ind$table("ttest_main")$rows[[1L]]$var, "Score (pts)")

  # 2. Paired (QML {types, value} pairs + matrix pairs)
  r_pair <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestPairedSamples, enc$dataset,
    list(
      pairs = list(types = list(list("scale", "scale")), value = list(list(tok_s, tok_f))),
      student = TRUE, wilcoxon = TRUE, meanDifference = TRUE, effectSize = TRUE,
      descriptives = TRUE, normalityTest = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE,
      raincloudPlot = TRUE, differenceRaincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_pair$document)
  jaspNg::expect_no_leaked_tokens(r_pair$document)
  expect_equal(r_pair$table("ttest_main")$rows[[1L]]$v1, "Score (pts)")
  expect_equal(r_pair$table("ttest_main")$rows[[1L]]$v2, "Followup (pts)")

  # 3. One Sample
  r_one <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestOneSample, enc$dataset,
    list(
      dependent = list(types = list("scale"), value = list(tok_s)),
      testValue = 10, student = TRUE, wilcoxon = TRUE, zTest = TRUE, zTestSd = 2.0,
      descriptives = TRUE, normalityTest = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE, raincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_one$document)
  jaspNg::expect_no_leaked_tokens(r_one$document)
  expect_equal(length(r_one$table("ttest_main")$rows), 3L)

  # 4-6. Bayesian Independent, Paired, One Sample with all Bayesian plots
  r_bi <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianIndependentSamples, enc$dataset,
    list(
      dependent = list(types = list("scale"), value = list(tok_s)),
      group = list(types = "nominal", value = tok_g),
      descriptives = TRUE, priorAndPosteriorPlot = TRUE,
      bfRobustnessPlot = TRUE, bfSequentialPlot = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, raincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_bi$document)
  jaspNg::expect_no_leaked_tokens(r_bi$document)

  r_bp <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianPairedSamples, enc$dataset,
    list(
      pairs = matrix(c(tok_s, tok_f), nrow = 1L),
      descriptives = TRUE, priorAndPosteriorPlot = TRUE,
      bfRobustnessPlot = TRUE, bfSequentialPlot = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, raincloudPlot = TRUE, differenceRaincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_bp$document)
  jaspNg::expect_no_leaked_tokens(r_bp$document)

  r_bo <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianOneSample, enc$dataset,
    list(
      dependent = list(types = list("scale"), value = list(tok_s)),
      testValue = 10, descriptives = TRUE, priorAndPosteriorPlot = TRUE,
      bfRobustnessPlot = TRUE, bfSequentialPlot = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, raincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_bo$document)
  jaspNg::expect_no_leaked_tokens(r_bo$document)
})

test_that("Layer 4: mathematical invariants (affine invariance, group-swap antisymmetry, BF identities)", {
  td <- tempfile("jasp_tt_l4_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(999)
  for (trial in seq_len(10L)) {
    n1 <- sample(6:20, 1L)
    n2 <- sample(6:20, 1L)
    g1 <- stats::rnorm(n1, mean = stats::runif(1, -50, 50), sd = stats::runif(1, 0.5, 10))
    g2 <- stats::rnorm(n2, mean = stats::runif(1, -50, 50), sd = stats::runif(1, 0.5, 10))
    scale <- stats::runif(1, 0.05, 100.0)
    shift <- stats::runif(1, -500, 500)

    ds0 <- jaspNg::jasp_dataset_from_df(
      data.frame(y = c(g1, g2), g = factor(c(rep("A", n1), rep("B", n2)), levels = c("A", "B"))),
      file.path(td, sprintf("t%d_0.arrow", trial))
    )
    ds_aff <- jaspNg::jasp_dataset_from_df(
      data.frame(y = scale * c(g1, g2) + shift, g = factor(c(rep("A", n1), rep("B", n2)), levels = c("A", "B"))),
      file.path(td, sprintf("t%d_aff.arrow", trial))
    )
    ds_swap <- jaspNg::jasp_dataset_from_df(
      data.frame(y = c(g1, g2), g = factor(c(rep("A", n1), rep("B", n2)), levels = c("B", "A"))),
      file.path(td, sprintf("t%d_swap.arrow", trial))
    )

    opts <- list(dependent = "y", group = "g", student = TRUE, effectSize = TRUE)
    r0 <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, ds0, opts)$table("ttest_main")$rows[[1L]]
    ra <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, ds_aff, opts)$table("ttest_main")$rows[[1L]]
    rs <- jaspNg::jasp_test_run(jaspTTestsNg::TTestIndependentSamples, ds_swap, opts)$table("ttest_main")$rows[[1L]]

    expect_equal(ra$stat, r0$stat, tolerance = 1e-8)
    expect_equal(ra$p,    r0$p,    tolerance = 1e-8)
    expect_equal(ra$es,   r0$es,   tolerance = 1e-8)
    expect_equal(rs$stat, -r0$stat, tolerance = 1e-8)
    expect_equal(rs$es,   -r0$es,   tolerance = 1e-8)
    expect_equal(rs$p,     r0$p,    tolerance = 1e-8)

    # Bayesian two-sided affine & swap invariance + BF01 == 1/BF10 & LogBF10 == log(BF10)
    b10 <- jaspNg::jasp_test_run(jaspTTestsNg::TTestBayesianIndependentSamples, ds0,
                                 list(dependent = "y", group = "g", bayesFactorType = "BF10"))$table("ttest_main")$rows[[1L]]$bf
    b01 <- jaspNg::jasp_test_run(jaspTTestsNg::TTestBayesianIndependentSamples, ds0,
                                 list(dependent = "y", group = "g", bayesFactorType = "BF01"))$table("ttest_main")$rows[[1L]]$bf
    blg <- jaspNg::jasp_test_run(jaspTTestsNg::TTestBayesianIndependentSamples, ds0,
                                 list(dependent = "y", group = "g", bayesFactorType = "LogBF10"))$table("ttest_main")$rows[[1L]]$bf
    b_sw <- jaspNg::jasp_test_run(jaspTTestsNg::TTestBayesianIndependentSamples, ds_swap,
                                  list(dependent = "y", group = "g", bayesFactorType = "BF10"))$table("ttest_main")$rows[[1L]]$bf
    expect_equal(b01, 1 / b10, tolerance = 1e-10)
    expect_equal(blg, log(b10), tolerance = 1e-10)
    expect_equal(b_sw, b10, tolerance = 1e-8)
  }
})

test_that("Layer 5: CAS caches heavy Classical + Bayesian MCMC steps across option toggles", {
  td <- tempfile("jasp_tt_cas_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(11)
  ds <- jaspNg::jasp_dataset_from_df(
    data.frame(
      y = c(stats::rnorm(25, 0, 1), stats::rnorm(25, 1, 1)),
      g = c(rep("A", 25), rep("B", 25))
    ),
    file.path(td, "d.arrow")
  )
  cas <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))

  # Classical: toggling raincloudPlot hits cached extract + stats steps
  r1 <- jaspNg::jasp_run_analysis(
    jaspTTestsNg::TTestIndependentSamples, ds,
    list(dependent = "y", group = "g", student = TRUE, raincloudPlot = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  expect_equal(r1$stats$hits, 0L)
  expect_gte(r1$stats$misses_persisted, 2L)

  r2 <- jaspNg::jasp_run_analysis(
    jaspTTestsNg::TTestIndependentSamples, ds,
    list(dependent = "y", group = "g", student = TRUE, raincloudPlot = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(r2$stats$hits, 2L)

  # Bayesian Wilcoxon MCMC: toggling BF10 -> BF01 + priorAndPosteriorPlot reuses cached Gibbs draws!
  m1 <- jaspNg::jasp_run_analysis(
    jaspTTestsNg::TTestBayesianIndependentSamples, ds,
    list(dependent = "y", group = "g", test = "wilcoxon", wilcoxonSamples = 200L,
         setSeed = TRUE, seed = 42L, bayesFactorType = "BF10", priorAndPosteriorPlot = FALSE),
    cache = cas, cas_threshold_ms = 0
  )
  m2 <- jaspNg::jasp_run_analysis(
    jaspTTestsNg::TTestBayesianIndependentSamples, ds,
    list(dependent = "y", group = "g", test = "wilcoxon", wilcoxonSamples = 200L,
         setSeed = TRUE, seed = 42L, bayesFactorType = "BF01", priorAndPosteriorPlot = TRUE),
    cache = cas, cas_threshold_ms = 0
  )
  expect_gte(m2$stats$hits, 2L)
  bf10 <- m1$document$nodes[[1L]]$rows[[1L]]$bf
  bf01 <- m2$document$nodes[[1L]]$rows[[1L]]$bf
  expect_equal(bf01, 1 / bf10, tolerance = 1e-12)
})

test_that("Layer 6: jaspBayesNg delegation preserves exact LogBF10 beyond float64 overflow & VS-MPR parity", {
  td <- tempfile("jasp_tt_l6_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # Direct helper checks (exact log_bf10 recoding + Vovk-Sellke MPR delegation)
  expect_equal(.recode_bf(Inf, "LogBF10", log_bf10 = 1000.0), 1000.0)
  expect_equal(.recode_bf(Inf, "BF01",    log_bf10 = 1000.0), 0.0)
  expect_equal(.recode_bf(0.0, "LogBF10", log_bf10 = -1000.0), -1000.0)
  expect_equal(.recode_bf(0.0, "BF01",    log_bf10 = -1000.0), Inf)
  expect_equal(.vovk_sellke_mpr(0.01), jaspBayesNg::jb_vovk_sellke_mpr(0.01), tolerance = 1e-15)

  # End-to-end extreme one-sample t-test where exp(log_bf10) overflows to Inf,
  # yet LogBF10 returns the exact finite log_bf10 from BayesFactor::ttest.tstat
  set.seed(2026)
  x_ext <- stats::rnorm(250L, mean = 50.0, sd = 1.0)
  ds_ext <- jaspNg::jasp_dataset_from_df(data.frame(y = x_ext), file.path(td, "ext.arrow"))
  r_log <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianOneSample, ds_ext,
    list(dependent = "y", bayesFactorType = "LogBF10")
  )
  r_10 <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianOneSample, ds_ext,
    list(dependent = "y", bayesFactorType = "BF10")
  )
  r_01 <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianOneSample, ds_ext,
    list(dependent = "y", bayesFactorType = "BF01")
  )
  lbf <- r_log$table("ttest_main")$rows[[1L]]$bf
  expect_true(is.numeric(lbf) && is.finite(lbf) && lbf > 750.0)
  expect_identical(r_10$table("ttest_main")$rows[[1L]]$bf, "Inf")
  expect_equal(r_01$table("ttest_main")$rows[[1L]]$bf, 0.0)
})

test_that("Layer 7: declarative column constraints check observed factor levels and tag option_errors", {
  td <- tempfile("jasp_tt_l7_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  all_lvls <- c("L1", "L2", "L3", "L4", "L5")

  # 5 declared levels, only 2 observed -> MUST pass min_levels=2, max_levels=2
  df_2obs <- data.frame(
    y     = c(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
    y_con = rep(5.0, 8L),
    g2    = factor(c("L2", "L2", "L2", "L2", "L4", "L4", "L4", "L4"), levels = all_lvls),
    g3    = factor(c("L1", "L1", "L1", "L2", "L2", "L2", "L3", "L3"), levels = all_lvls),
    g1    = factor(rep("L1", 8L), levels = all_lvls),
    y_na  = c(1.0, 2.0, 3.0, 4.0, NA_real_, NA_real_, NA_real_, NA_real_)
  )
  ds <- jaspNg::jasp_dataset_from_df(df_2obs, file.path(td, "levels.arrow"))

  res_ok <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestIndependentSamples, ds,
    list(dependent = "y", group = "g2", student = TRUE, descriptives = TRUE)
  )
  jaspNg::expect_valid_document(res_ok$document)
  desc_rows <- res_ok$table("group_descriptives")$rows
  expect_identical(vapply(desc_rows, `[[`, character(1L), "group"), c("L2", "L4"))

  res_bok <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestBayesianIndependentSamples, ds,
    list(dependent = "y", group = "g2")
  )
  jaspNg::expect_valid_document(res_bok$document)

  # 5 declared levels, 3 observed -> raises jasp_validation_error with option == "group"
  err3 <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestIndependentSamples, ds,
        list(dependent = "y", group = "g3", student = TRUE)
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err3, "jasp_validation_error")
  expect_length(err3$option_errors, 1L)
  expect_identical(err3$option_errors[[1L]]$option, "group")
  expect_identical(err3$option_errors[[1L]]$code, "max_levels")

  # 5 declared levels, 1 observed -> raises jasp_validation_error with option == "group"
  err1 <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestIndependentSamples, ds,
        list(dependent = "y", group = "g1", student = TRUE)
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err1, "jasp_validation_error")
  expect_identical(err1$option_errors[[1L]]$option, "group")
  expect_identical(err1$option_errors[[1L]]$code, "min_levels")

  # Post-NA level drop (2 observed in group overall, but 1 group all-NA in y_na) -> option == "group"
  err_na <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestIndependentSamples, ds,
        list(dependent = "y_na", group = "g2", student = TRUE)
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err_na, "jasp_validation_error")
  expect_identical(err_na$option_errors[[1L]]$option, "group")

  # Constant dependent column -> option == "dependent"
  err_dep <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestIndependentSamples, ds,
        list(dependent = "y_con", group = "g2", student = TRUE)
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err_dep, "jasp_validation_error")
  expect_identical(err_dep$option_errors[[1L]]$option, "dependent")
  expect_identical(err_dep$option_errors[[1L]]$code, "min_numeric_levels")

  # Constant column inside pairs -> option == "pairs"
  err_pair <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestPairedSamples, ds,
        list(pairs = list(c("y", "y_con")), student = TRUE)
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err_pair, "jasp_validation_error")
  expect_identical(err_pair$option_errors[[1L]]$option, "pairs")
  expect_identical(err_pair$option_errors[[1L]]$code, "min_numeric_levels")

  # Constant column inside Bayesian paired -> option == "pairs" via opt_pairs()
  err_bpair <- tryCatch(
    {
      jaspNg::jasp_run_analysis(
        jaspTTestsNg::TTestBayesianPairedSamples, ds,
        list(pairs = list(c("y", "y_con")))
      )
      NULL
    },
    jasp_validation_error = function(e) e
  )
  expect_s3_class(err_bpair, "jasp_validation_error")
  expect_identical(err_bpair$option_errors[[1L]]$option, "pairs")
  expect_identical(err_bpair$option_errors[[1L]]$code, "min_numeric_levels")
})

test_that("Consolidated jaspNg/jaspGraphsNg APIs: opt_ci, opt_pairs QML envelope, and jg_pair_bar parity", {
  set.seed(101)
  df <- data.frame(
    a = c(10.2, 11.5, 9.8, 12.1, 10.9, 13.0, 11.2, 10.4, 12.6, 11.8),
    b = c(8.9,  10.1, 9.2, 10.8,  9.7, 11.4, 10.0,  9.1, 11.2, 10.3)
  )

  # opt_ci() accepts 0.90, 90, "90%", and list(value = 90) identically
  ci_inputs <- list(0.90, 90, "90%", list(value = 90))
  lo_vals <- vapply(ci_inputs, function(lv) {
    r <- jaspNg::jasp_test_run(
      jaspTTestsNg::TTestOneSample, df,
      list(dependent = list("a"), student = TRUE, meanDifference = TRUE,
           meanDifferenceCi = TRUE, meanDifferenceCiLevel = lv)
    )
    jaspNg::expect_valid_document(r$document)
    as.numeric(r$table("ttest_main")$rows[[1L]]$ci_lo)
  }, numeric(1L))
  expect_equal(lo_vals, rep(lo_vals[[1L]], length(ci_inputs)), tolerance = 1e-12)

  # opt_pairs() unwraps QML {value, types} envelopes and jg_pair_bar emits valid VL6 bar plots (SE & CI)
  pairs_qml <- list(value = list(list("a", "b")), types = list(list("scale", "scale")))
  r_ci <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestPairedSamples, df,
    list(pairs = pairs_qml, student = TRUE, barPlot = TRUE,
         barPlotErrorType = "ci", barPlotCiLevel = "95%")
  )
  r_se <- jaspNg::jasp_test_run(
    jaspTTestsNg::TTestPairedSamples, df,
    list(pairs = pairs_qml, student = TRUE, barPlot = TRUE,
         barPlotErrorType = "se")
  )
  jaspNg::expect_valid_document(r_ci$document)
  jaspNg::expect_valid_document(r_se$document)
  bp_ci <- Filter(function(n) identical(n$type, "plot") && grepl("^plots/bar/", n$id), r_ci$document$nodes)[[1L]]
  bp_se <- Filter(function(n) identical(n$type, "plot") && grepl("^plots/bar/", n$id), r_se$document$nodes)[[1L]]
  expect_true(grepl("95% CI", jsonlite::toJSON(bp_ci$spec, auto_unbox = TRUE), fixed = TRUE))
  expect_true(grepl("SE", jsonlite::toJSON(bp_se$spec, auto_unbox = TRUE), fixed = TRUE))

  # Verify Morey (2008) within-subject SE matches exact formula
  s_mean <- 0.5 * (df$a + df$b)
  g_mean <- mean(s_mean)
  se_expected <- sqrt(2) * stats::sd(df$a - s_mean + g_mean) / sqrt(nrow(df))
  bar_vals <- bp_se$spec$layer[[1L]]$data$values
  expect_equal(as.numeric(bar_vals$ci_hi[1L]) - as.numeric(bar_vals$estimate[1L]), se_expected, tolerance = 1e-10)
  expect_equal(as.numeric(bar_vals$estimate[1L]) - as.numeric(bar_vals$ci_lo[1L]), se_expected, tolerance = 1e-10)
})
