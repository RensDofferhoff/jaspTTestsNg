#' Module descriptor for `jaspTTestsNg` (auto-discovered by `RNgRunner/runner_ng.R`).
#' @export
MODULE <- jaspNg::jasp_module(
  name    = "jaspTTestsNg",
  version = "0.1.0",
  analyses = list(
    TTestIndependentSamples         = TTestIndependentSamples,
    TTestPairedSamples              = TTestPairedSamples,
    TTestOneSample                  = TTestOneSample,
    TTestBayesianIndependentSamples = TTestBayesianIndependentSamples,
    TTestBayesianPairedSamples      = TTestBayesianPairedSamples,
    TTestBayesianOneSample          = TTestBayesianOneSample
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
