FIXTURE <- parse_quaqc_file(
  system.file("extdata", "report.json.gz", package = "quaqcr")
)

# Report from quaqc 1.8, run with --sc on a
# small CB-tagged BAM; its barcode table is extdata/reads.barcodes.tsv.gz.
FIXTURE_DEV <- parse_quaqc_file(
  system.file("extdata", "report-dev.json.gz", package = "quaqcr")
)
