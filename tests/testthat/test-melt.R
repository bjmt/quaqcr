test_that("melt_reports errors on non-quaqc input", {
  expect_error(melt_reports(list()), "'report' must be a 'quaqc' class object")
  expect_error(melt_reports("not a report"), "'report' must be a 'quaqc' class object")
})

test_that("melt_reports errors on invalid section argument", {
  expect_error(melt_reports(FIXTURE, "no_such_section"))
})

test_that("melt_reports drops failed reports and emits a message", {
  failed_report <- structure(
    list(sample = "fake.bam", success = FALSE,
      params = FIXTURE$reports[[1]]$params,
      genome = NULL, unfiltered = NULL, filtered = NULL),
    class = "quaqc_report"
  )
  mixed <- FIXTURE
  mixed$reports <- c(mixed$reports, list(failed_report))
  mixed$metadata$samples <- 2L
  expect_message(melt_reports(mixed, "bam_stats"), "Dropped 1 failed")
  result <- suppressMessages(melt_reports(mixed, "bam_stats"))
  expect_equal(nrow(result), 4L)
})

test_that("bam_stats section returns expected columns", {
  result <- melt_reports(FIXTURE, "bam_stats")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Reads", "Count"))
  expect_gt(nrow(result), 0)
})

test_that("overview_unfilt section returns expected columns", {
  result <- melt_reports(FIXTURE, "overview_unfilt")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Reads", "Nuclear", "Mitochondrial", "Plastidic"))
  expect_gt(nrow(result), 0)
})

test_that("overview_filt section returns expected columns", {
  result <- melt_reports(FIXTURE, "overview_filt")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Reads", "Nuclear", "Mitochondrial", "Plastidic"))
  expect_gt(nrow(result), 0)
})

test_that("nucl_stats section returns expected columns", {
  result <- melt_reports(FIXTURE, "nucl_stats")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Reads", "AlignmentSize", "FragmentSize", "MAPQ",
    "ReadDepth", "GCPercent"))
  expect_gt(nrow(result), 0)
})

test_that("nucl_addn section returns expected columns", {
  result <- melt_reports(FIXTURE, "nucl_addn")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "GenomeCoverage", "AlnNoMAPQ"))
  expect_equal(nrow(result), 1)
})

test_that("peak_stats section returns expected columns", {
  result <- melt_reports(FIXTURE, "peak_stats")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Called", "PeakCount", "PeakGenomeCov", "FRIP"))
})

test_that("tss_stats section returns expected columns", {
  result <- melt_reports(FIXTURE, "tss_stats")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "TSSCount", "TES"))
})

test_that("tss_pileup section returns expected columns", {
  result <- melt_reports(FIXTURE, "tss_pileup")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Coordinate", "Depth"))
})

test_that("aln_hist section returns expected columns", {
  result <- melt_reports(FIXTURE, "aln_hist")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "AlnSize", "Count"))
})

test_that("frag_hist section returns expected columns", {
  result <- melt_reports(FIXTURE, "frag_hist")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "FragSize", "Count"))
})

test_that("gc_hist section returns expected columns", {
  result <- melt_reports(FIXTURE, "gc_hist")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "GCPercent", "Count"))
})

test_that("depth_hist section returns expected columns", {
  result <- melt_reports(FIXTURE, "depth_hist")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "ReadDepth", "Count"))
})

test_that("genome section returns expected columns", {
  result <- melt_reports(FIXTURE, "genome")
  expect_s3_class(result, "data.frame")
  expect_named(result, c("Sample", "Sequence", "Count", "Size"))
  expect_equal(nrow(result), 5)
})

test_that("use.basename strips directory components from Sample column", {
  with_dir <- melt_reports(FIXTURE, "bam_stats", use.basename = FALSE)
  with_base <- melt_reports(FIXTURE, "bam_stats", use.basename = TRUE)
  expect_equal(with_base$Sample, basename(with_dir$Sample))
})

test_that("normalize.hist = 'proportion' makes counts sum to 1", {
  result <- melt_reports(FIXTURE, "aln_hist", normalize.hist = "proportion")
  expect_equal(sum(result$Count), 1, tolerance = 1e-10)
})

test_that("normalize.hist = 'max' makes the maximum count equal to 1", {
  result <- melt_reports(FIXTURE, "aln_hist", normalize.hist = "max")
  expect_equal(max(result$Count), 1)
})

test_that("normalize.tss options all return numeric Depth values", {
  for (norm in c("no", "bkg", "rpm")) {
    result <- melt_reports(FIXTURE, "tss_pileup", normalize.tss = norm)
    expect_true(is.numeric(result$Depth),
      info = paste("normalize.tss =", norm))
  }
})

test_that("peak and TSS sections melt for reports without peaks or TSSs", {
  r <- FIXTURE
  r$reports[[1]]$filtered$nuclear$peaks <- NULL
  r$reports[[1]]$filtered$nuclear$tss <- NULL
  pk <- melt_reports(r, "peak_stats")
  expect_equal(nrow(pk), 1)
  expect_true(is.na(pk$FRIP))
  expect_true(is.na(melt_reports(r, "tss_stats")$TES))
  expect_equal(nrow(melt_reports(r, "tss_pileup")), 0)
})

test_that("histogram sections melt when no report has the histogram", {
  r <- FIXTURE
  r$reports <- list(r$reports[[1]], r$reports[[1]])
  r$reports[[2]]$sample <- "second.bam"
  sections <- c(aln_hist = "alignment", frag_hist = "fragment",
    gc_hist = "gc", depth_hist = "depth")
  cols <- c(aln_hist = "AlnSize", frag_hist = "FragSize",
    gc_hist = "GCPercent", depth_hist = "ReadDepth")
  for (s in names(sections)) {
    none <- r
    for (i in 1:2) none$reports[[i]]$filtered$nuclear$histograms[sections[[s]]] <- list(NULL)
    out <- melt_reports(none, s, normalize.hist = "max")
    expect_equal(nrow(out), 0)
    expect_named(out, c("Sample", cols[[s]], "Count"))
    mixed <- r
    mixed$reports[[1]]$filtered$nuclear$histograms[sections[[s]]] <- list(NULL)
    expect_silent(out <- melt_reports(mixed, s, normalize.hist = "max"))
    expect_equal(unique(out$Sample), "second.bam")
    expect_equal(max(out$Count), 1)
  }
})
