test_that("1.8-dev fields are parsed", {
  r <- FIXTURE_DEV$reports[[1]]
  expect_true(r$success)
  expect_equal(unname(r$filtered$nuclear$complexity[c("fragments", "distinct")]), c(1493, 1201))
  expect_equal(unname(round(r$filtered$nuclear$complexity["pbc2"], 3)), 4.766)
  expect_named(r$filtered$nuclear$nucleosome, c("nucleosome_free_fraction",
    "mononucleosome_fraction", "dinucleosome_fraction", "trinucleosome_fraction",
    "mono_to_nfr_ratio"))
  expect_s3_class(r$sequences, "data.frame")
  expect_true(all(c("name", "type", "reads", "passing_filters") %in% names(r$sequences)))
  expect_equal(r$barcodes$file, "./reads.barcodes.tsv.gz")
  expect_true(r$params$boolean[["sc"]])
  expect_equal(r$params$character[["sc_tag"]], "CB")
  expect_equal(unname(r$params$integer["sc_min_frags"]), 1)
})

test_that("older reports give NULL for the 1.8-dev fields", {
  r <- FIXTURE$reports[[1]]
  expect_null(r$filtered$nuclear$complexity)
  expect_null(r$filtered$nuclear$nucleosome)
  expect_null(r$sequences)
  expect_null(r$barcodes)
})

test_that("complexity, nucleosome and sequences melt", {
  cx <- melt_reports(FIXTURE_DEV, "complexity")
  expect_equal(names(cx), c("Sample", "Fragments", "Distinct", "NRF", "PBC1", "PBC2"))
  expect_equal(cx$Distinct, 1201)
  nuc <- melt_reports(FIXTURE_DEV, "nucleosome")
  expect_equal(nrow(nuc), 1)
  expect_true(all(nuc[, -1] >= 0))
  sq <- melt_reports(FIXTURE_DEV, "sequences")
  expect_equal(sum(sq$Reads), FIXTURE_DEV$reports[[1]]$unfiltered$total[["mapped"]])
  expect_true(all(is.na(melt_reports(FIXTURE, "complexity")[, -1])))
  expect_equal(nrow(melt_reports(FIXTURE, "sequences")), 0)
})

test_that("read_barcodes reads the per-barcode table", {
  ext <- system.file("extdata", package = "quaqcr")
  all <- read_barcodes(FIXTURE_DEV, dir = ext)
  expect_named(all, "reads")
  bc <- read_barcodes(FIXTURE_DEV$reports[[1]], dir = ext)
  expect_identical(bc, all[["reads"]])
  expect_equal(names(bc)[1:4], c("barcode", "reads", "passing_filters", "fragments"))
  expect_equal(nrow(bc), FIXTURE_DEV$reports[[1]]$barcodes$written)
  expect_type(bc$barcode, "character")
  expect_type(bc$tss_enrichment, "double")
  expect_false(is.unsorted(rev(bc$fragments)))
})

test_that("print mentions the new slots when present", {
  expect_output(print(FIXTURE_DEV$reports[[1]]), "\\$barcodes")
  expect_output(print(FIXTURE_DEV$reports[[1]]), "\\$sequences")
})

test_that("output paths drop BAM/CRAM and fragments file suffixes", {
  expect_equal(quaqcr:::sample_base("/a/b/S1.bam"), "S1")
  expect_equal(quaqcr:::sample_base("S1.CRAM"), "S1")
  expect_equal(quaqcr:::sample_base("x/fragments.tsv.gz"), "fragments")
  expect_equal(quaqcr:::sample_base("f.tsv"), "f")
  expect_equal(quaqcr:::quaqc_output_path("d/fragments.tsv.gz", NULL, ".barcodes.tsv.gz"),
    file.path("d", "fragments.barcodes.tsv.gz"))
})

test_that("read_fragments reads a --frags-out file", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  con <- gzfile(file.path(dir, "reads.fragments.tsv.gz"), "w")
  writeLines(c("Chr1\t10\t150\tAAAC-1\t2", "Chr1\t20\t90\tAAAG-1\t1"), con)
  close(con)
  fr <- read_fragments(FIXTURE_DEV$reports[[1]], dir = dir)
  expect_equal(names(fr), c("chrom", "start", "end", "barcode", "count"))
  expect_equal(fr$end - fr$start, c(140L, 70L))
  expect_equal(fr$count, c(2L, 1L))
})

test_that("readers keep '#' and quotes in names", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  con <- gzfile(file.path(dir, "SRR26098097.Chr4MtPt.bed.gz"), "w")
  writeLines(c("Chr4\t10\t60\tHWI:6:73:941:1971#0/1\t42\t+",
    "Chr4\t20\t70\tHWI:6:73:941:1972#0'q/2\t42\t-"), con)
  close(con)
  bed <- read_bed(FIXTURE$reports[[1]], dir = dir)
  expect_equal(bed$name, c("HWI:6:73:941:1971#0/1", "HWI:6:73:941:1972#0'q/2"))
  expect_equal(bed$strand, c("+", "-"))
  qf <- file.path(dir, "quant.tsv")
  writeLines(c("peak\tS#1.bam", "p'1#a\t3"), qf)
  q <- read_quant(FIXTURE, qf)
  expect_named(q, c("peak", "S#1.bam"))
  expect_equal(q$peak, "p'1#a")
  # Readers without these arguments still work.
  rd <- function(file, sep, header, stringsAsFactors, col.names, colClasses)
    utils::read.table(file, sep = sep, header = header, comment.char = "",
      quote = "", col.names = col.names, colClasses = colClasses)
  expect_equal(read_bed(FIXTURE$reports[[1]], dir = dir, reader = rd)$name, bed$name)
})

test_that("read_summary skips the MultiQC header and reads NA values", {
  f <- tempfile(fileext = "_mqc.tsv")
  on.exit(unlink(f))
  writeLines(c("# id: 'quaqc'", "# headers:", "#     frip:",
    "sample\treads\tfrip\ttss_enrichment",
    "a/s1.bam\t3116\t0.12505\t3.04564",
    "b/bad.bam\tNA\tNA\tNA"), f)
  s <- read_summary(f)
  expect_equal(names(s), c("sample", "reads", "frip", "tss_enrichment"))
  expect_equal(s$sample, c("a/s1.bam", "b/bad.bam"))
  expect_equal(s$frip, c(0.12505, NA))
  expect_type(s$reads, "integer")
  expect_error(read_summary(tempfile()), "Cannot find summary file")
})
