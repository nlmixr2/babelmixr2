library(testthat)
library(babelmixr2)

# Test thread policy: cap rxode2 threads to 2 on CRAN (two-core policy) and
# force serial testthat workers on CI/CRAN (a single parallel
# worker only adds the callr message pipe, which base64-serializes large
# objects inlined in an erroring test's backtrace and can blow R's 2GB string
# cap).  Locally, everything is managed normally.
.onCran <- !identical(Sys.getenv("NOT_CRAN"), "true")
.onCI <- isTRUE(as.logical(Sys.getenv("CI", "false")))

if (.onCI || .onCran) {
  options(Ncpus = 1L)
  Sys.setenv(TESTTHAT_CPUS = "1")
  Sys.setenv(TESTTHAT_PARALLEL = "FALSE")
}
if (.onCran && requireNamespace("rxode2", quietly = TRUE)) {
  rxode2::setRxThreads(2L)
}

# -------------------------------------------------------------------------
# CI test selection lives in .github/workflows/ci.yaml, not here: the fast
# tier runs tests/ci-core.txt and the nightly full tier runs every file, both
# sharded by .github/scripts/ci-shards.R and run through testthat::test_dir().
# R CMD check (NOT_CRAN=false) runs every file; the estimation files skip
# themselves there via skip_on_cran().  Coverage sets BABELMIXR2_TEST_FILTER to
# the files it can afford.
# -------------------------------------------------------------------------
.filter <- NULL
if (nzchar(Sys.getenv("BABELMIXR2_TEST_FILTER"))) {
  .filter <- Sys.getenv("BABELMIXR2_TEST_FILTER")
}

# stop_on_failure stays TRUE (the default): with FALSE, R CMD check never
# errors on a test failure, so `checking tests` would pass no matter what.
test_check("babelmixr2", filter = .filter, perl = TRUE)
