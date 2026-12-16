# jaspTTestsNg

Prototype port of **all 6 analyses** of Classic `jaspTTests` to the NEO JASP R Next-Generation SDK ([`RensDofferhoff/jaspNg`](https://github.com/RensDofferhoff/jaspNg) + [`RensDofferhoff/jaspGraphsNg`](https://github.com/RensDofferhoff/jaspGraphsNg)).

## Analyses Included
- **Classical:**
  - `TTestIndependentSamples` (`R/independent.R`) — Student, Welch, Mann-Whitney, Cohen's *d* / Hedges' *g* / Glass's Δ, exact non-central *t* & Fisher-*z* CIs, group-centered Shapiro-Wilk residuals, Brown-Forsythe & Levene's tests, Vovk-Sellke MPR, Group Descriptives (+ `meanRank`/`sumRank`), Descriptives / Bar / Q-Q / Raincloud plots.
  - `TTestPairedSamples` (`R/paired.R`) — Student, Wilcoxon signed-rank, correlation-corrected Cohen's *d*, exact non-central *t* CIs, Shapiro-Wilk on differences, Morey within-subject CI descriptives plot, Bar / Q-Q / Raincloud / Difference Raincloud plots.
  - `TTestOneSample` (`R/one_sample.R`) — Student, Wilcoxon *V*, Alexander Z-test *Z*, exact CIs, Shapiro-Wilk, Descriptives / Bar / Q-Q / Raincloud plots.
- **Bayesian:**
  - `TTestBayesianIndependentSamples`, `TTestBayesianPairedSamples`, `TTestBayesianOneSample` (`R/bayesian_core.R`, `R/bayesian.R`) — `BayesFactor::ttest.tstat` default Cauchy JZS, exact Gronau et al. (2020) informed Cauchy / *t* / Normal integrals, `BF10` / `BF01` / `LogBF10`, two-sided / greater / less, van Doorn et al. (2020) 5-chain latent-normal Gibbs samplers + `logspline` Savage-Dickey BF (with CAS caching & cooperative cancellation), Prior & Posterior, Robustness Check, Sequential Analysis, Descriptives (with 95% CrI), and interactive Vega-Lite v6 plots.

## Key Differences from Classic `jaspTTests`
- Keeps Classic's real statistical engines (`BayesFactor`, `logspline`) as normal module dependencies, while dropping `jaspBase`, `jaspGraphs`, `ggplot2`, `car`, `plotrix`, and `plyr`.
- Automatic content-addressed step caching (e.g., toggling `BF10`/`BF01`/`LogBF10` or plot options reuses cached Gibbs MCMC draws without recomputing).
- Theme-free Vega-Lite v6 plots (`jaspGraphsNg`) — live Plot Editor (<16 ms), APA/Dark themes, Arrow streaming (>3,000 rows), and point selection → Exclude/Subset filters work automatically in NEO JASP.
- Wired 1:1 to upstream `jaspTTests` QML (`inst/qml/`, verified with 0 warnings via `jaspNg::jasp_check()`).
- Verified against a 22-case Classic JASP oracle fixture (`tests/testthat/fixtures/classic_ttest_oracle.json`, **586/586** `testthat` assertions passing).

## Installation & Testing

```r
remotes::install_github("RensDofferhoff/jaspNg")
remotes::install_github("RensDofferhoff/jaspGraphsNg")
remotes::install_github("RensDofferhoff/jaspTTestsNg")

# Run full test suite (includes strict QML check + 22-case Classic parity oracle)
testthat::test_local(".")
```
