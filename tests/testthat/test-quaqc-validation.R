test_that("quaqc errors when bin is NULL", {
  expect_error(
    quaqc(bam.files = "x.bam", bin = NULL),
    "Please specify the location of the quaqc binary"
  )
})

test_that("quaqc errors when peaks is not a character or GRanges", {
  expect_error(
    quaqc(bam.files = "x.bam", peaks = 42L, bin = "quaqc"),
    "Expected a filename or GRanges object for peaks"
  )
})

test_that("quaqc errors when tss is not a character or GRanges", {
  expect_error(
    quaqc(bam.files = "x.bam", tss = 42L, bin = "quaqc"),
    "Expected a filename or GRanges object for tss"
  )
})

test_that("quaqc errors when target.list is not a character or GRanges", {
  expect_error(
    quaqc(bam.files = "x.bam", target.list = 42L, bin = "quaqc"),
    "Expected a filename or GRanges object for target.list"
  )
})

test_that("quaqc errors when blacklist is not a character or GRanges", {
  expect_error(
    quaqc(bam.files = "x.bam", blacklist = 42L, bin = "quaqc"),
    "Expected a filename or GRanges object for blacklist"
  )
})

test_that("quaqc without bam.files returns a character vector of help text", {
  skip_if(Sys.which(getOption("quaqc.bin", "quaqc")) == "", "quaqc binary not on PATH")
  result <- quaqc()
  expect_type(result, "character")
  expect_gt(length(result), 0)
})

test_that("quaqc() rejects a frags.tn5 not of length 2", {
  expect_error(
    quaqc(bam.files = "x.bam", frags = TRUE, frags.tn5 = 4, bin = "quaqc"),
    "'frags.tn5' must be of length 2"
  )
})

test_that("quaqc() rejects a non-character sc.whitelist", {
  expect_error(
    quaqc(bam.files = "x.bam", sc.whitelist = 1:3, bin = "quaqc"),
    "'sc.whitelist' must be a filename or a character vector"
  )
})

test_that("GRanges-like ranges are written with names, not factor codes", {
  gr <- data.frame(
    seqnames = factor(c("Chr2", "Chr5"), levels = paste0("Chr", 1:5)),
    start = c(100L, 200L), end = c(100L, 210L),
    strand = factor(c("-", "*"), levels = c("+", "-", "*"))
  )
  f <- quaqcr:::write_granges_bed(gr, "test")
  on.exit(unlink(f))
  expect_equal(readLines(f),
    c("Chr2\t99\t100\t.\t0\t-", "Chr5\t199\t210\t.\t0\t."))
})

test_that("GRanges inputs reach quaqc as valid BED files", {
  skip_on_os("windows")
  skip_if_not_installed("GenomicRanges")
  stub <- make_stub()
  # Not via :: so that R CMD check does not want GenomicRanges in Suggests
  GRanges <- getExportedValue("GenomicRanges", "GRanges")
  gr <- GRanges(c("Chr2:100-100:-", "Chr5:200-200:*"))
  suppressMessages(quaqc("x.bam", tss = gr, json = NULL, verbose = 0,
    bin = stub$bin))
  argv <- readLines(stub$log)
  expect_true(all(c("Chr2\t99\t100\t.\t0\t-", "Chr5\t199\t200\t.\t0\t.") %in% argv))
})

test_that("arguments with spaces or quotes and empty sequence lists survive", {
  skip_on_os("windows")
  stub <- make_stub()
  suppressMessages(quaqc("/x/my file.bam", mitochondria = "", plastids = character(),
    title = "Ben's run", json = NULL, verbose = 0, bin = stub$bin))
  argv <- readLines(stub$log)
  expect_equal(argv[length(argv)], "[/x/my file.bam]")
  expect_equal(argv[which(argv == "[--mitochondria]") + 1], "[ ]")
  expect_equal(argv[which(argv == "[--plastids]") + 1], "[ ]")
  expect_equal(argv[which(argv == "[--title]") + 1], "[Ben's run]")
  expect_true("[--no-output]" %in% argv)
  expect_equal(quaqcr:::seq_list(c("ChrM", "ChrC")), "ChrM,ChrC")
})

test_that("mitochondria = \"\" does not swallow --no-output in a real run", {
  skip_if(Sys.which(getOption("quaqc.bin", "quaqc")) == "", "quaqc binary not on PATH")
  bam <- Sys.getenv("QUAQCR_TEST_BAM")
  skip_if(!nzchar(bam) || !file.exists(bam), "QUAQCR_TEST_BAM not set")
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  file.copy(bam, file.path(dir, "my reads.bam"))
  r <- suppressMessages(quaqc(file.path(dir, "my reads.bam"), mitochondria = "",
    verbose = 0))
  expect_true(r$reports[[1]]$success)
  expect_false(file.exists(file.path(dir, "my reads.quaqc.txt")))
})

test_that("float arguments ignore options(OutDec) and options(digits)", {
  old <- options(OutDec = ",", digits = 4)
  on.exit(options(old))
  expect_equal(quaqcr:::fmt_num(0.01, "x"), "0.01")
  expect_equal(quaqcr:::fmt_num(1.5, "x"), "1.5")
  expect_equal(quaqcr:::fmt_num(1.2e8, "x"), "120000000")
  expect_equal(quaqcr:::fmt_num(1e-20, "x"), "1e-20")
  expect_equal(quaqcr:::fmt_num(0.012345, "x"), "0.012345")
  expect_error(quaqcr:::fmt_num(NA, "peaks.qval"), "'peaks.qval' must be a finite number")
  skip_on_os("windows")
  stub <- make_stub()
  suppressMessages(quaqc("x.bam", peaks.qval = 0.01, bedgraph.scale = 1.5,
    json = NULL, verbose = 0, bin = stub$bin))
  argv <- readLines(stub$log)
  expect_equal(argv[which(argv == "[--peaks-qval]") + 1], "[0.01]")
  expect_equal(argv[which(argv == "[--bedGraph-scale]") + 1], "[1.5]")
})

test_that("a single sc.whitelist string that looks like a missing file errors", {
  expect_error(
    quaqc(bam.files = "x.bam", sc.whitelist = "nowhere/cells.txt", bin = "quaqc"),
    "'sc.whitelist' file not found: nowhere/cells.txt"
  )
  expect_error(
    quaqc(bam.files = "x.bam", sc.whitelist = "barcodes.tsv.gz", bin = "quaqc"),
    "'sc.whitelist' file not found"
  )
  expect_false(quaqcr:::looks_like_path("AAACGAAAGACTCGGA-1"))
  skip_on_os("windows")
  stub <- make_stub()
  suppressMessages(quaqc("x.bam", sc.whitelist = "AAACGAAAGACTCGGA-1",
    json = NULL, verbose = 0, bin = stub$bin))
  expect_true("[--sc-whitelist]" %in% readLines(stub$log))
})

test_that("bigwig arguments reach quaqc", {
  skip_on_os("windows")
  stub <- make_stub()
  d <- tempfile("bw")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  suppressMessages(quaqc("x.bam", bigwig = TRUE, bigwig.dir = d, bigwig.ext = ".bigWig",
    json = NULL, verbose = 0, bin = stub$bin))
  argv <- readLines(stub$log)
  expect_true("[--bigWig]" %in% argv)
  expect_equal(argv[which(argv == "[--bigWig-ext]") + 1], "[.bigWig]")
  expect_equal(argv[which(argv == "[--bigWig-dir]") + 1], paste0("[", normalizePath(d), "]"))
  expect_equal(argv[length(argv)], "[x.bam]")
})
