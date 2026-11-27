# A stand-in for the quaqc binary that logs each argument as "[arg]" and
# copies any .bed argument into the log, so tests can see what quaqc receives.
make_stub <- function() {
  dir <- tempfile("stub")
  dir.create(dir)
  bin <- file.path(dir, "quaqc")
  log <- file.path(dir, "argv.txt")
  writeLines(c(
    "#!/bin/sh",
    paste0("out=", shQuote(log)),
    ": > \"$out\"",
    "for a in \"$@\"; do",
    "  printf '[%s]\\n' \"$a\" >> \"$out\"",
    "  case \"$a\" in *.bed) cat \"$a\" >> \"$out\";; esac",
    "done"
  ), bin)
  Sys.chmod(bin, "0755")
  list(bin = bin, log = log)
}
