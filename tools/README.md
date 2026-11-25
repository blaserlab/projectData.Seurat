# Compatibility testing

`projectData.Seurat` depends on interfaces of SeuratObject and BPCells that are
not all documented as stable (see "Compatibility assumptions" in `AGENTS.md`).
The compatibility matrix reruns the whole test suite against a small set of
dependency versions, each in its own library, so a dependency release can be
checked in one command.

## Run it

From the package root:

``` sh
Rscript tools/compat-libs.R            # build missing alternative libraries (slow: compiles BPCells)
Rscript tools/compat-matrix.R          # run every configuration
Rscript tools/compat-matrix.R current seurat5_late   # or some of them
Rscript tools/compat-matrix.R --list
```

`compat-libs.R` puts only the packages that differ (for example SeuratObject and
Seurat 5.x, or BPCells at another tag) into `tools/compat-libs/<name>`; the rest
comes from the normal library path. `compat-matrix.R` runs `testthat::test_local()`
for each configuration in a clean R process with that library first on the path
and prints one line per configuration:

| Status | Meaning |
|---|---|
| `VERIFIED` | no failure, no error, no skipped test other than the Windows-only ones, and the package versions found are the ones the configuration declares |
| `NOT VERIFIED (skips)` | some test did not run (reason printed); nothing is claimed |
| `FAILED` | a test failed or errored |
| `NOT RUN` | the configuration's library has not been built |

The runs set `PROJECTDATA_SEURAT_REQUIRE_STACK=true`: a missing package, or an
integration test that would be skipped on CRAN, fails instead of skipping, and
`PROJECTDATA_SEURAT_EXPECT` (for example `Seurat=5.6.0;SeuratObject=5.3.0`)
makes the run fail if the versions found differ from the declared ones.
Without these variables the suite behaves as before: `NOT_CRAN=true` enables the
tests that install packages; a plain `R CMD check` skips them.

To test a new release, change the versions in `tools/compat-libs.R` and
`tools/compat-matrix.R`, build, run, and record the outcome in the
compatibility table of `README.md` and in `AGENTS.md`.

## Early warning against BPCells main

`bpcells_main` runs the suite against whatever BPCells is installed in the
default library, pinning only Seurat and SeuratObject. In CI the
`bpcells-main` job installs BPCells from its `main` branch and is marked
`continue-on-error`, so a failure does not turn the workflow red; check the job
list (and its step summary, which prints the current `all_matrix_inputs()` and
`MatrixDir` definitions on failure) before each BPCells release. Locally,
install BPCells main into the default library and run
`Rscript tools/compat-matrix.R bpcells_main`. It is left out of the no-argument run; a pass only means main worked that day.

## Reporting an upstream regression

The `canary:` tests in `tests/testthat/test-compat-stack.R` state upstream
behavior without using this package. If one fails after a dependency upgrade,
reproduce it without `projectData.Seurat` (the canary body is a starting point:
write a `BPCells::write_matrix_dir()` matrix, wrap it, call
`BPCells::all_matrix_inputs<-` or `Seurat::NormalizeData()`), record the
versions (`sessionInfo()`, and the `RemoteSha` of BPCells if installed from
GitHub) and report it to the owning project:
https://github.com/bnprks/BPCells/issues, https://github.com/satijalab/seurat-object/issues
or https://github.com/satijalab/seurat/issues.

## GitHub Actions

`.github/workflows/R-CMD-check.yaml` (ordinary checks on Linux, Windows, macOS)
and `.github/workflows/compat-matrix.yaml` (this matrix, on demand and weekly)
use the same scripts. The first run (commit `65920b0`) failed on every job during dependency
installation (before the HDF5 and pandoc steps existed); the current versions
have not run.

## Other validation scripts

* `Rscript tools/example-package-roundtrip.R [archive]`: authors, installs, loads
  and relocates an example data package with public APIs only and prints a
  PASS/FAIL table (exit status 1 on any failure). `PROJECTDATA_SEURAT_LIBS`
  puts an alternative dependency library first, for example
  `tools/compat-libs/seurat5_late`.
* `Rscript tools/scale-test.R [n_cells] [n_genes] [density]`: storage, staging,
  time and peak memory for a generated dataset (default 200,000 x 3,000 at 5%
  density, about 400 MB of BPCells data). Linux only (reads `/proc`).
