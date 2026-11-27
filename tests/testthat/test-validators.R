test_that("validate_quaqc returns TRUE for a valid quaqc object", {
  expect_true(quaqcr:::validate_quaqc(FIXTURE))
})

test_that("validate_quaqc errors on non-quaqc input", {
  expect_error(quaqcr:::validate_quaqc(list()), "Object is not of class 'quaqc'")
  expect_error(quaqcr:::validate_quaqc(42L), "Object is not of class 'quaqc'")
})

test_that("validate_quaqc_report returns TRUE for a valid quaqc_report object", {
  expect_true(quaqcr:::validate_quaqc_report(FIXTURE$reports[[1]]))
})

test_that("validate_quaqc_report errors on non-quaqc_report input", {
  expect_error(
    quaqcr:::validate_quaqc_report(list()),
    "Object is not of class 'quaqc_report'"
  )
  expect_error(
    quaqcr:::validate_quaqc_report(FIXTURE),
    "Object is not of class 'quaqc_report'"
  )
})

test_that("identical_params returns TRUE when comparing a report with itself", {
  rep <- FIXTURE$reports[[1]]
  expect_true(quaqcr:::identical_params(rep, rep))
})

test_that("identical_params errors on non-quaqc_report inputs", {
  expect_error(
    quaqcr:::identical_params(list(), list()),
    "'x' and 'y' must be 'quaqc_report' objects"
  )
  expect_error(
    quaqcr:::identical_params(FIXTURE$reports[[1]], list()),
    "'x' and 'y' must be 'quaqc_report' objects"
  )
})

test_that("remove_fails keeps successful reports unchanged", {
  result <- quaqcr:::remove_fails(FIXTURE)
  expect_equal(length(result$reports), 1)
  expect_equal(result$metadata$samples, 1)
})

test_that("remove_fails removes failed reports and updates sample count", {
  failed <- FIXTURE
  failed$reports[[1]]$success <- FALSE
  result <- quaqcr:::remove_fails(failed)
  expect_equal(length(result$reports), 0)
  expect_equal(result$metadata$samples, 0)
})

test_that("identical_params compares params by name", {
  f <- gzfile(system.file("extdata", "report-dev.json.gz", package = "quaqcr"), "rt")
  j <- jsonlite::fromJSON(readLines(f), simplifyDataFrame = FALSE)
  close(f)
  x <- parse_quaqc(j)$reports[[1]]
  j$quaqc_params$peaks_gsize <- 1e8
  y <- parse_quaqc(j)$reports[[1]]
  expect_equal(length(x$params$integer), length(y$params$integer))
  msgs <- function(expr) {
    out <- character()
    withCallingHandlers(expr, message = function(m) {
      out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    out
  }
  expect_warning(m <- msgs(expect_false(quaqcr:::identical_params(x, y))), NA)
  expect_equal(m, c("Found the following differences:\n",
    "  peaks_gsize: x=NA y=1e+08\n"))
  # A key present in only one report is reported, not misaligned.
  y$params$integer <- y$params$integer[names(y$params$integer) != "tn5_fwd"]
  y$params$integer[["peaks_gsize"]] <- NA
  m <- msgs(expect_false(quaqcr:::identical_params(x, y)))
  expect_equal(m[-1], "  tn5_fwd: x=4 y=(missing)\n")
})
