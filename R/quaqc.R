#' Run quaqc from within R.
#'
#' Interactive wrapper for running quaqc from within R. For a detailed
#' description of the program, see the manual: execute \code{man quaqc} from the
#' command line or open `doc/quaqc.1.md` in the program folder. For a brief
#' description of the command parameters, as well as to see default values,
#' call `quaqc()` without any arguments.
#'
#' @param bam.files Character vector of BAM file names (or fragments files with
#' `frags = TRUE`). Must be coordinate sorted. If no index file can be found
#' for a BAM, `quaqc` will generate one.
#' @param mitochondria Character vector of mitochondria names. Provide `""`
#' to clear the defaults.
#' @param plastids Character vector of plastid names. Provide `""` to clear
#' the defaults.
#' @param peaks Either (1) a filename of a BED file containing peaks, or (2) a
#' `GRanges` object from the \pkg{GenomicRanges} package.
#' @param tss Either (1) a filename of a BED file containing TSSs, or (2) a
#' `GRanges` object from the \pkg{GenomicRanges} package.
#' @param target.names Character vector of sequence names to restrict `quaqc`.
#' @param target.list Either (1) a filename of a BED file containing ranges
#' to restrict `quaqc`, or (2) a `GRanges` object from the \pkg{GenomicRanges}
#' package.
#' @param blacklist Either (1) a filename of a BED file containing blacklist
#' ranges, or (2) a `GRanges` object from the \pkg{GenomicRanges}
#' package.
#' @param rg.names A character vector of read group (RG) names to restrict
#' `quaqc`.
#' @param rg.list Filename of a text file containing read group (RG) names to
#' restrict `quaqc`, one name per line.
#' @param rg.tag Character, alternate SAM tag to match `rg.names`/`rg.list`
#' against instead of the RG tag (e.g. `"CB"` for cell barcodes). Requires
#' `quaqc` >= 1.3.
#' @param use.secondary Logical, allow secondary alignments.
#' @param use.nomate Logical, allow PE reads when the mate does not align
#' properly.
#' @param use.dups Logical, allow duplicate reads.
#' @param use.chimeric Logical, allow supplemental or chimeric alignments.
#' @param use.dovetails Logical, allow dovetailing PE reads.
#' @param no.se Logical, discard SE reads.
#' @param mapq Integer, min MAPQ score.
#' @param min.qlen Integer, min alignment length.
#' @param min.flen Integer, min fragment length.
#' @param max.qlen Integer, max alignment length.
#' @param max.flen Integer, max fragment length.
#' @param use.all Logical, discard all filters and keep all reads.
#' @param max.depth Integer, max base depth for read depth histogram.
#' @param max.qhist Integer, max alignment length for histogram.
#' @param max.fhist Integer, max fragment length for histogram.
#' @param tss.size Integer, size of the TSS region for pileup.
#' @param tss.qlen Integer, resize reads (centered on the 5-prime end for pileup.
#' @param tss.tn5 Logical, shift 5-prime end coordinates +4/-4 bases for pileup
#' (was +4/-5 in `quaqc` <= 1.6). The shift can be customised via `tn5.fwd` and
#' `tn5.rev` in `quaqc` >= 1.7.
#' @param omit.gc Logical, omit calculation of read GC content.
#' @param omit.depth Logical, omit calculation of read depths.
#' @param fast Logical, turn on fast mode.
#' @param lenient Logical, turn on lenient mode.
#' @param strict Logical, turn on strict mode.
#' @param nfr Logical, turn on NFR mode.
#' @param nbr Logical, turn on NBR mode.
#' @param footprint Logical, turn on footprinting mode.
#' @param chip Logical, turn on ChIP-seq mode.
#' @param output.dir Name of directory to save QC report if not that of input.
#' @param output.ext Filename extension for output files.
#' @param no.output Logical, suppress creation of output QC reports. Note that
#' option is turned on by default when run from \pkg{quaqcr}.
#' @param json Filename of JSON file to save combined QC results to. Set to
#' `NULL` to suppress this. The default is to pipe the JSON output directly to
#' R and not save to a file.
#' @param keep Logical, save passing nuclear reads to a new BAM file.
#' @param keep.dir Directory name to save filtered BAMs.
#' @param keep.ext Extension of filtered BAMs.
#' @param bedgraph Logical, output a gzipped read density bedGraph per sample.
#' Requires `quaqc` >= 1.2. As of `quaqc` >= 1.7 the file is BGZF (block-gzip)
#' and so is tabix-indexable, but still readable with `gzip -dc`/`zcat`.
#' @param bedgraph.qlen Integer, resize reads (centered on the 5-prime end)
#' for the bedGraph. Requires `quaqc` >= 1.2.
#' @param bedgraph.tn5 Logical, shift 5-prime end coordinates by the Tn5
#' offset (default +4/-4) for the bedGraph. Requires `quaqc` >= 1.2.
#' @param bedgraph.dir Directory in which to write bedGraphs if not that of
#' the input BAM.
#' @param bedgraph.ext Filename extension for bedGraph output files. With the
#' development version of `quaqc`, extensions not ending in ".gz" give plain
#' text files.
#' @param bed Logical, output a gzipped BED6 of passing reads per sample.
#' Requires `quaqc` >= 1.4. As of `quaqc` >= 1.7 the file is BGZF, but still
#' readable with `gzip -dc`/`zcat`.
#' @param bed.ins Logical, write 5-prime insertion coordinates in BED3 instead
#' of full-length alignments. Requires `quaqc` >= 1.4.
#' @param bed.tn5 Logical, adjust BED coordinates for the Tn5 shift. Requires
#' `quaqc` >= 1.5.
#' @param bed.dir Directory in which to write BED files if not that of the
#' input BAM.
#' @param bed.ext Filename extension for BED output files (plain text if not
#' ending in ".gz" with the development version of `quaqc`).
#' @param summary File path to write a table of headline metrics, one row
#' per sample (see [read_summary()]). Naming it e.g. `"quaqc_mqc.tsv"` makes
#' MultiQC show it. Requires the development version of `quaqc`.
#' @param quant File path to write a TSV of per-peak read counts (rows: peaks,
#' columns: samples). Requires `quaqc` >= 1.5. The peaks themselves are
#' supplied via `peaks`.
#' @param quant.ins Logical, quantify based on 5-prime insertion coordinates
#' instead of full alignments. Requires `quaqc` >= 1.5.
#' @param quant.tn5 Logical, adjust quantification coordinates for the Tn5
#' shift. Requires `quaqc` >= 1.5.
#' @param quant.pn Logical, use pretty (basename) sample names in the
#' quantification TSV header. Requires `quaqc` >= 1.5.
#' @param call.peaks Logical, perform MACS3-style, no-control peak calling
#' and write a per-sample `narrowPeak.gz` file. When `peaks` is not also
#' supplied, the called peaks drive the FRIP value in the JSON report.
#' Requires `quaqc` >= 1.7.
#' @param peaks.extsize Integer, Tn5 insertion extension window for peak
#' calling (default 150). Requires `quaqc` >= 1.7.
#' @param peaks.llocal Integer, large local lambda window size for peak
#' calling (default 10000). Requires `quaqc` >= 1.7.
#' @param peaks.qval Numeric, q-value (FDR) cutoff for peak calling (default
#' 0.05). Requires `quaqc` >= 1.7.
#' @param peaks.gsize Numeric, effective genome size used for the local
#' lambda and Benjamini-Hochberg correction (e.g. `1.2e8`). Defaults to the
#' effective nuclear genome size computed by `quaqc`. Requires `quaqc` >= 1.7.
#' @param peaks.min.len Integer, minimum peak length (defaults to
#' `peaks.extsize`). Requires `quaqc` >= 1.7.
#' @param peaks.max.gap Integer, maximum gap between adjacent passing
#' segments to merge into a single peak (default 1). Requires `quaqc` >= 1.7.
#' @param peaks.split Numeric in (0, 1), enable splitting of multi-modal
#' peaks at valleys whose pileup is less than `peaks.split` times the lower
#' adjacent summit. Off by default. Requires `quaqc` >= 1.7.
#' @param peaks.qscore Logical, also write a per-sample -log10(q) bedGraph
#' track. Requires `quaqc` >= 1.7.
#' @param peaks.dir Output directory for peak files.
#' @param peaks.ext Filename extension for the narrowPeak output.
#' @param qscore.ext Filename extension for the qscore bedGraph output.
#' @param tn5.fwd Integer, override the global Tn5 shift for forward reads
#' (default 4). Affects every `*.tn5` option. Requires `quaqc` >= 1.7.
#' @param tn5.rev Integer, override the global Tn5 shift for reverse reads
#' (default 4 in `quaqc` >= 1.7; was effectively 5 in earlier versions).
#' Requires `quaqc` >= 1.7.
#' @param frags Logical, read `bam.files` as fragments files (e.g. from Cell
#' Ranger) instead of BAMs. Requires the development version of `quaqc`.
#' @param frags.tn5 With `frags`, a length 2 integer vector giving the Tn5 shift
#' the fragments were made with (e.g. `c(4, 5)` for Cell Ranger), added back to
#' fragment sizes. Requires the development version of `quaqc`.
#' @param frags.out Logical, output a Cell Ranger-style fragments file of
#' passing read pairs (see [read_fragments()]). Requires the development
#' version of `quaqc`.
#' @param frags.out.dir Directory in which to write fragments files if not
#' that of the input.
#' @param frags.out.ext Filename extension for fragments files.
#' @param mapq.255 Logical, treat a MAPQ of 255 as a score rather than as
#' missing. Requires the development version of `quaqc`.
#' @param quant.frag Logical, count fragments instead of reads with `quant`.
#' Requires the development version of `quaqc`.
#' @param bedgraph.scale Numeric, multiply bedGraph values by this factor.
#' Requires the development version of `quaqc`.
#' @param bedgraph.rpm Logical, scale bedGraph values to reads per million
#' passing nuclear reads. Requires the development version of `quaqc`.
#' @param bigwig Logical, output the read density track as a bigWig (with or
#' without `bedgraph`, and with the same `bedgraph.*` options). Requires the
#' development version of `quaqc`.
#' @param bigwig.dir Directory in which to write bigWigs if not that of the
#' input.
#' @param bigwig.ext Filename extension for bigWigs (default `".bw"`).
#' @param bedgraph.rpm.peaks Logical, as `bedgraph.rpm` but per million reads in
#' `peaks`. Requires the development version of `quaqc`.
#' @param chrom.sizes With `frags`, a file of sequence names and lengths (a
#' FASTA index works too). Without it, lengths are taken from the largest
#' fragment ends.
#' @param sc Logical, write a per-barcode QC table for single-cell data (see
#' [read_barcodes()]). Requires the development version of `quaqc`.
#' @param sc.tag Character, the tag holding the cell barcode (default `"CB"`).
#' @param sc.min.frags Integer, minimum passing nuclear fragments for a barcode
#' to be written (default 1).
#' @param sc.dir Directory in which to write barcode tables if not that of
#' the input.
#' @param sc.ext Filename extension for barcode tables.
#' @param sc.whitelist Only use reads with these barcodes (e.g. those called as
#' cells), either a file with one barcode per line or a character vector of
#' barcodes. Barcodes must match exactly, including any `"-1"` suffix.
#' Requires the development version of `quaqc`.
#' @param threads Integer, number of threads. Max one per sample in `quaqc`
#' <= 1.7; with the development version, extra threads are used for BAM
#' decompression and output compression.
#' @param title Assign a title to run.
#' @param continue Logical, do not return an error and instead continue running
#' if samples trigger program errors.
#' @param verbose Integer, a value from 0 to 2 for the level of program verbosity.
#' @param timeout Integer, number of seconds before stopping quaqc. By default
#' it is allowed to run indefinitely. See [base::system2()].
#' @param env A character vector of environment variables to set when
#' running quaqc. See [base::system2()].
#' @param stderr.file Filename to save quaqc messages. By default they are
#' printed in the console.
#' @param bin Path to quaqc binary. Alternatively, set `options(quaqc.bin)`.
#' If the binary is present in the current working directory, provide `"./quaqc"`.
#' The default, set when \pkg{quaqcr} is loaded, is to assume the binary is
#' present in your PATH.
#'
#' @return If nothing is provided to `bam.files`, then the help message is
#' printed to the console and returned as a character vector, invisibly.
#' Alternatively: if `json = NULL` then `NULL`, otherwise the JSON
#' output as parsed by \pkg{jsonlite}.
#'
#' @examples
#' \donttest{
#' if (nzchar(Sys.which("quaqc"))) {
#'   ## To check that you are properly linking to the binary and view help:
#'   quaqc()
#' }
#' }
#'
#' @author Benjamin Jean-Marie Tremblay, \email{benjmtremblay@@gmail.com}
#' @seealso [base::system2()], [quaqcr::parse_quaqc()], [quaqcr::parse_quaqc_file()]
#' @export
quaqc <- function(bam.files, mitochondria = NULL, plastids = NULL, peaks = NULL,
  tss = NULL, target.names = NULL, target.list = NULL, blacklist = NULL,
  rg.names = NULL, rg.list = NULL, rg.tag = NULL,
  use.secondary = FALSE, use.nomate = FALSE,
  use.dups = FALSE, use.chimeric = FALSE, use.dovetails = FALSE, no.se = FALSE,
  mapq = NULL, min.qlen = NULL, min.flen = NULL, max.qlen = NULL,
  max.flen = NULL, use.all = FALSE, max.depth = NULL, max.qhist = NULL,
  max.fhist = NULL, tss.size = NULL, tss.qlen = NULL, tss.tn5 = FALSE,
  omit.gc = FALSE, omit.depth = FALSE, fast = FALSE, lenient = FALSE, strict = FALSE,
  nfr = FALSE, nbr = FALSE, footprint = FALSE, chip = FALSE, output.dir = NULL,
  output.ext = NULL, no.output = TRUE, json = "-", keep = FALSE,
  keep.dir = NULL, keep.ext = NULL,
  bedgraph = FALSE, bedgraph.qlen = NULL, bedgraph.tn5 = FALSE,
  bedgraph.dir = NULL, bedgraph.ext = NULL,
  bed = FALSE, bed.ins = FALSE, bed.tn5 = FALSE,
  bed.dir = NULL, bed.ext = NULL,
  quant = NULL, quant.ins = FALSE, quant.tn5 = FALSE, quant.pn = FALSE, summary = NULL,
  call.peaks = FALSE, peaks.extsize = NULL, peaks.llocal = NULL,
  peaks.qval = NULL, peaks.gsize = NULL, peaks.min.len = NULL,
  peaks.max.gap = NULL, peaks.split = NULL, peaks.qscore = FALSE,
  peaks.dir = NULL, peaks.ext = NULL, qscore.ext = NULL,
  tn5.fwd = NULL, tn5.rev = NULL,
  frags = FALSE, chrom.sizes = NULL, frags.tn5 = NULL,
  frags.out = FALSE, frags.out.dir = NULL, frags.out.ext = NULL,
  mapq.255 = FALSE, quant.frag = FALSE, bedgraph.scale = NULL, bedgraph.rpm = FALSE,
  bedgraph.rpm.peaks = FALSE, bigwig = FALSE, bigwig.dir = NULL, bigwig.ext = NULL,
  sc = FALSE, sc.tag = NULL, sc.min.frags = NULL, sc.dir = NULL, sc.ext = NULL,
  sc.whitelist = NULL,
  threads = NULL, title = NULL, continue = FALSE,
  verbose = 1, timeout = 0, env = character(), stderr.file = "",
  bin = getOption("quaqc.bin")) {

  if (is.null(bin)) stop("Please specify the location of the quaqc binary")

  run_quaqc <- function(x) {
    res <- try(suppressWarnings(
      system2(path.expand(bin), args = shQuote(x), stdout = TRUE, stderr = stderr.file,
        env = env, timeout = timeout)), silent = TRUE)
    if (!is.null(attr(res, "status")) && attr(res, "status") > 0) {
      stop("quaqc encountered an error while running, see stderr")
    } else if (is(res, "try-error")) {
      stop("Failed to execute quaqc program, make sure `bin` is correct")
    }
    res
  }

  if (missing(bam.files)) {
    help <- run_quaqc("-h")
    message(paste(help, collapse = "\n"))
    return(invisible(help))
  }

  args <- as.character(bam.files)

  # BED/GRanges args

  if (!is.null(peaks)) {
    if (is.character(peaks)) {
      args <- c("--peaks", normalizePath(path.expand(peaks), mustWork = TRUE)[1], args)
    } else if (is(peaks, "GRanges")) {
      peaks.tmp <- write_granges_bed(peaks, "peaks")
      on.exit(unlink(peaks.tmp), add = TRUE)
      args <- c("--peaks", peaks.tmp, args)
    } else {
      stop("Expected a filename or GRanges object for peaks")
    }
  }
  if (!is.null(tss)) {
    if (is.character(tss)) {
      args <- c("--tss", normalizePath(path.expand(tss), mustWork = TRUE)[1], args)
    } else if (is(tss, "GRanges")) {
      tss.tmp <- write_granges_bed(tss, "tss")
      on.exit(unlink(tss.tmp), add = TRUE)
      args <- c("--tss", tss.tmp, args)
    } else {
      stop("Expected a filename or GRanges object for tss")
    }
  }
  if (!is.null(target.list)) {
    if (is.character(target.list)) {
      args <- c("--target-list", normalizePath(path.expand(target.list), mustWork = TRUE)[1], args)
    } else if (is(target.list, "GRanges")) {
      target.list.tmp <- write_granges_bed(target.list, "target.list")
      on.exit(unlink(target.list.tmp), add = TRUE)
      args <- c("--target-list", target.list.tmp, args)
    } else {
      stop("Expected a filename or GRanges object for target.list")
    }
  }
  if (!is.null(blacklist)) {
    if (is.character(blacklist)) {
      args <- c("--blacklist", normalizePath(path.expand(blacklist), mustWork = TRUE)[1], args)
    } else if (is(blacklist, "GRanges")) {
      blacklist.tmp <- write_granges_bed(blacklist, "blacklist")
      on.exit(unlink(blacklist.tmp), add = TRUE)
      args <- c("--blacklist", blacklist.tmp, args)
    } else {
      stop("Expected a filename or GRanges object for blacklist")
    }
  }

  # Logical args

  if (use.secondary) args <- c("--use-secondary", args)
  if (use.nomate) args <- c("--use-nomate", args)
  if (use.dups) args <- c("--use-dups", args)
  if (use.chimeric) args <- c("--use-chimeric", args)
  if (use.dovetails) args <- c("--use-dovetails", args)
  if (no.se) args <- c("--no-se", args)
  if (use.all) args <- c("--use-all", args)
  if (tss.tn5) args <- c("--tss-tn5", args)
  if (omit.gc) args <- c("--omit-gc", args)
  if (omit.depth) args <- c("--omit-depth", args)
  if (fast) args <- c("--fast", args)
  if (lenient) args <- c("--lenient", args)
  if (strict) args <- c("--strict", args)
  if (nfr) args <- c("--nfr", args)
  if (nbr) args <- c("--nbr", args)
  if (footprint) args <- c("--footprint", args)
  if (chip) args <- c("--chip", args)
  if (no.output) args <- c("--no-output", args)
  if (keep) args <- c("--keep", args)
  if (continue) args <- c("--continue", args)
  if (bedgraph) args <- c("--bedGraph", args)
  if (bedgraph.tn5) args <- c("--bedGraph-tn5", args)
  if (bed) args <- c("--bed", args)
  if (bed.ins) args <- c("--bed-ins", args)
  if (bed.tn5) args <- c("--bed-tn5", args)
  if (quant.ins) args <- c("--quant-ins", args)
  if (quant.tn5) args <- c("--quant-tn5", args)
  if (quant.pn) args <- c("--quant-pn", args)
  if (call.peaks) args <- c("--call-peaks", args)
  if (peaks.qscore) args <- c("--peaks-qscore", args)

  # Character args

  if (!is.null(mitochondria)) args <- c("--mitochondria", seq_list(mitochondria), args)
  if (!is.null(plastids)) args <- c("--plastids", seq_list(plastids), args)
  if (!is.null(target.names)) args <- c("--target-names", paste0(target.names, collapse = ","), args)
  if (!is.null(rg.names)) args <- c("--rg-names", paste0(rg.names, collapse = ","), args)
  if (!is.null(rg.list)) args <- c("--rg-list", normalizePath(path.expand(rg.list), mustWork = TRUE)[1], args)
  if (!is.null(rg.tag)) args <- c("--rg-tag", as.character(rg.tag)[1], args)
  if (!is.null(output.dir)) args <- c("--output-dir", normalizePath(path.expand(output.dir), mustWork = TRUE)[1], args)
  if (!is.null(output.ext)) args <- c("--output-ext", output.ext[1], args)
  if (!is.null(keep.dir)) args <- c("--keep-dir", normalizePath(path.expand(keep.dir), mustWork = TRUE)[1], args)
  if (!is.null(keep.ext)) args <- c("--keep-ext", keep.ext[1], args)
  if (!is.null(bedgraph.dir)) args <- c("--bedGraph-dir", normalizePath(path.expand(bedgraph.dir), mustWork = TRUE)[1], args)
  if (!is.null(bedgraph.ext)) args <- c("--bedGraph-ext", bedgraph.ext[1], args)
  if (!is.null(bed.dir)) args <- c("--bed-dir", normalizePath(path.expand(bed.dir), mustWork = TRUE)[1], args)
  if (!is.null(bed.ext)) args <- c("--bed-ext", bed.ext[1], args)
  if (!is.null(quant)) args <- c("--quant", path.expand(as.character(quant)[1]), args)
  if (!is.null(summary)) args <- c("--summary", path.expand(as.character(summary)[1]), args)
  if (!is.null(peaks.dir)) args <- c("--peaks-dir", normalizePath(path.expand(peaks.dir), mustWork = TRUE)[1], args)
  if (!is.null(peaks.ext)) args <- c("--peaks-ext", peaks.ext[1], args)
  if (!is.null(qscore.ext)) args <- c("--qscore-ext", qscore.ext[1], args)
  if (!is.null(title)) args <- c("--title", paste0(title, collapse = " "), args)

  isPiped <- FALSE
  if (!is.null(json)) {
    json <- as.character(json)[1]
    if (json == "-" || json == "/dev/stdin") isPiped <- TRUE
    args <- c("--json", json, args)
  }

  # Integer args

  if (!is.null(mapq)) args <- c("--mapq", as.integer(mapq)[1], args)
  if (!is.null(min.qlen)) args <- c("--min-qlen", as.integer(min.qlen)[1], args)
  if (!is.null(min.flen)) args <- c("--min-flen", as.integer(min.flen)[1], args)
  if (!is.null(max.qlen)) args <- c("--max-qlen", as.integer(max.qlen)[1], args)
  if (!is.null(max.flen)) args <- c("--max-flen", as.integer(max.flen)[1], args)
  if (!is.null(max.depth)) args <- c("--max-depth", as.integer(max.depth)[1], args)
  if (!is.null(max.qhist)) args <- c("--max-qhist", as.integer(max.qhist)[1], args)
  if (!is.null(max.fhist)) args <- c("--max-fhist", as.integer(max.fhist)[1], args)
  if (!is.null(tss.size)) args <- c("--tss-size", as.integer(tss.size)[1], args)
  if (!is.null(tss.qlen)) args <- c("--tss-qlen", as.integer(tss.qlen)[1], args)
  if (!is.null(bedgraph.qlen)) args <- c("--bedGraph-qlen", as.integer(bedgraph.qlen)[1], args)
  if (!is.null(peaks.extsize)) args <- c("--peaks-extsize", as.integer(peaks.extsize)[1], args)
  if (!is.null(peaks.llocal)) args <- c("--peaks-llocal", as.integer(peaks.llocal)[1], args)
  if (!is.null(peaks.min.len)) args <- c("--peaks-min-len", as.integer(peaks.min.len)[1], args)
  if (!is.null(peaks.max.gap)) args <- c("--peaks-max-gap", as.integer(peaks.max.gap)[1], args)
  if (!is.null(tn5.fwd)) args <- c("--tn5-fwd", as.integer(tn5.fwd)[1], args)
  if (!is.null(tn5.rev)) args <- c("--tn5-rev", as.integer(tn5.rev)[1], args)
  if (frags) args <- c("--frags", args)
  if (!is.null(frags.tn5)) {
    if (length(frags.tn5) != 2) stop("'frags.tn5' must be of length 2")
    args <- c("--frags-tn5", paste(as.integer(frags.tn5), collapse = ","), args)
  }
  if (frags.out) args <- c("--frags-out", args)
  if (!is.null(frags.out.dir)) args <- c("--frags-out-dir", normalizePath(path.expand(frags.out.dir), mustWork = TRUE)[1], args)
  if (!is.null(frags.out.ext)) args <- c("--frags-out-ext", frags.out.ext[1], args)
  if (mapq.255) args <- c("--mapq-255", args)
  if (quant.frag) args <- c("--quant-frag", args)
  if (bedgraph.rpm) args <- c("--bedGraph-rpm", args)
  if (bedgraph.rpm.peaks) args <- c("--bedGraph-rpm-peaks", args)
  if (bigwig) args <- c("--bigWig", args)
  if (!is.null(bigwig.dir)) args <- c("--bigWig-dir", normalizePath(path.expand(bigwig.dir), mustWork = TRUE)[1], args)
  if (!is.null(bigwig.ext)) args <- c("--bigWig-ext", bigwig.ext[1], args)
  if (!is.null(sc.whitelist)) {
    if (!is.character(sc.whitelist) || !length(sc.whitelist)) {
      stop("'sc.whitelist' must be a filename or a character vector of barcodes")
    }
    if (length(sc.whitelist) == 1 && file.exists(path.expand(sc.whitelist))) {
      sc.whitelist <- normalizePath(path.expand(sc.whitelist))
    } else if (length(sc.whitelist) == 1 && looks_like_path(sc.whitelist)) {
      stop("'sc.whitelist' file not found: ", sc.whitelist)
    } else {
      wl.tmp <- tempfile("whitelist", fileext = ".txt")
      on.exit(unlink(wl.tmp), add = TRUE)
      writeLines(sc.whitelist, wl.tmp)
      sc.whitelist <- wl.tmp
    }
    args <- c("--sc-whitelist", sc.whitelist, args)
  }
  if (!is.null(chrom.sizes)) args <- c("--chrom-sizes", normalizePath(path.expand(chrom.sizes), mustWork = TRUE)[1], args)
  if (sc) args <- c("--sc", args)
  if (!is.null(sc.tag)) args <- c("--sc-tag", as.character(sc.tag)[1], args)
  if (!is.null(sc.min.frags)) args <- c("--sc-min-frags", as.integer(sc.min.frags)[1], args)
  if (!is.null(sc.dir)) args <- c("--sc-dir", normalizePath(path.expand(sc.dir), mustWork = TRUE)[1], args)
  if (!is.null(sc.ext)) args <- c("--sc-ext", sc.ext[1], args)
  if (!is.null(threads)) args <- c("--threads", as.integer(threads)[1], args)

  # Numeric args

  if (!is.null(peaks.qval)) args <- c("--peaks-qval", fmt_num(peaks.qval, "peaks.qval"), args)
  if (!is.null(peaks.gsize)) args <- c("--peaks-gsize", fmt_num(peaks.gsize, "peaks.gsize"), args)
  if (!is.null(peaks.split)) args <- c("--peaks-split", fmt_num(peaks.split, "peaks.split"), args)
  if (!is.null(bedgraph.scale)) args <- c("--bedGraph-scale", fmt_num(bedgraph.scale, "bedgraph.scale"), args)

  # Program args

  if (!is.null(verbose) && verbose >= 1) {
    args <- c(if (verbose >= 2) "-vv" else "-v", args)
  }

  message("quaqc ", paste0(args, collapse = " "))
  res <- run_quaqc(args)

  if (isPiped) {
    parse_quaqc(fromJSON(res, simplifyDataFrame = FALSE))
  } else if (!is.null(json)) {
    f <- gzfile(normalizePath(path.expand(json))[1], "rt")
    on.exit(close(f), add = TRUE)
    parse_quaqc(fromJSON(readLines(f), simplifyDataFrame = FALSE))
  } else {
    invisible(NULL)
  }

}

# Write a GRanges to a temporary BED6 file and return its path.
write_granges_bed <- function(x, prefix) {
  x <- as.data.frame(x)
  strand <- as.character(x$strand)
  strand[strand == "*"] <- "."
  bed <- data.frame(as.character(x$seqnames), as.integer(x$start) - 1L,
    as.integer(x$end), ".", 0L, strand, stringsAsFactors = FALSE)
  f <- tempfile(prefix, fileext = ".bed")
  write.table(bed, f, sep = "\t", row.names = FALSE, col.names = FALSE,
    quote = FALSE)
  f
}

# Comma-join sequence names; quaqc takes " " (not "") to skip the defaults.
seq_list <- function(x) {
  x <- paste0(x, collapse = ",")
  if (nzchar(x)) x else " "
}

# Format a float for quaqc, ignoring options(OutDec) and options(digits).
fmt_num <- function(x, name) {
  x <- as.numeric(x)[1]
  if (!is.finite(x)) stop("'", name, "' must be a finite number")
  sprintf("%.15g", x)
}

# Whether a single sc.whitelist string is a (missing) file rather than a barcode.
looks_like_path <- function(x) {
  grepl("[/\\\\]", x) || grepl("\\.(txt|tsv|csv|gz|bgz|list)$", x, ignore.case = TRUE)
}

# extfun <- function(PKG, FUN, env = parent.frame()) {
#   if (requireNamespace(PKG, quietly = TRUE)) {
#     eval(substitute(FUN), envir = env)
#   } else {
#     stop("The ", PKG, " package must be installed", call. = FALSE)
#   }
# }

