## Submission

This is an update of quaqcr (1.0.4 to 1.1.0) adding support for the
options and output of version 1.8 of the wrapped `quaqc` program: new
`quaqc()` arguments, parsing of the new report fields, and readers for the
files `quaqc` writes alongside its reports. It remains compatible with
reports and binaries from older `quaqc` releases. See NEWS.md for details.

## Test environments

* local macOS, R release
* GitHub Actions:
  * macOS-latest, R release
  * windows-latest, R release
  * windows-latest, R oldrel-4
  * ubuntu-latest, R devel
  * ubuntu-latest, R release
  * ubuntu-latest, R oldrel-1, oldrel-2, oldrel-3, oldrel-4
  * ubuntu-latest, R 3.6.3 (the declared minimum)
* win-builder, R devel

## R CMD check results

0 errors | 0 warnings | 0 notes

## SystemRequirements

The package wraps the external command-line program `quaqc`
(<https://github.com/bjmt/quaqc>), declared in `SystemRequirements`. The
program is not bundled with the package and must be installed separately by
the user.

* The `quaqc()` example is wrapped in
  `\donttest{ if (nzchar(Sys.which("quaqc"))) { ... } }` so it runs under
  `R CMD check --run-donttest` only on machines where the program is on
  `PATH`.
* The `footprint()` and `pileup()` examples are wrapped in
  `\donttest{ if (nzchar(Sys.which("quaqc")) && file.exists(bam)) { ... } }`
  because, in addition to needing the `quaqc` binary, they require a
  user-supplied BAM file the package cannot bundle. The guard makes the
  example a no-op under `R CMD check --run-donttest` on machines without
  the binary or sample data.
* The test suite uses the same `nzchar(Sys.which("quaqc"))` guard so it
  silently skips when the program is unavailable.

## Downstream dependencies

There are currently no downstream dependencies.
