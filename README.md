# projectData.Seurat

<!-- badges: start -->
[![R-CMD-check](https://github.com/blaserlab/projectData.Seurat/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/blaserlab/projectData.Seurat/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`projectData.Seurat` lets an R data package ship **Seurat v5 objects whose assay
layers are BPCells on-disk matrices**, and restores them on first access from any
package library, without writing to the installed package, changing the working
directory, or attaching Seurat.

It is an adapter for [projectData](https://github.com/blaserlab/projectData),
which does the general work (registering installed data packages, resolving
names and conflicts, opening resources lazily, caching and retrying). This
package adds the Seurat-specific part: how to *save* such an object into a data
package so it is portable, and how to *restore* it.

## Why it exists

A Seurat object with BPCells storage holds paths to directories on the author's
disk, so `save()` or `saveRDS()` produce a file that is useless elsewhere.
SeuratObject's own `SaveSeuratRds()` / `LoadSeuratRds()` handle many cases, but
for a `data` layer that is a *lazy* normalization of `counts` they record "reopen
this directory as a plain matrix", and the restored `data` layer holds the raw
counts without any warning (observed with SeuratObject 5.4.0, Seurat 6.0.0 and
BPCells 0.3.0; reproduction in `vignette("storage")`). This package inventories
the physical BPCells directories through BPCells' own operation graph, copies
each one once, keeps lazy operations and shared storage as they were, and
verifies the result before committing it. It does not replace `SaveSeuratRds()`
for other uses, and it does not make Seurat's algorithms cheaper.

## When to use it

Use it when the counts are large enough to stay on disk, you want normalization
to stay lazy, and the object will be distributed in an R data package that
users open through projectData. If the object is comfortable in memory, ship it
as an ordinary `.rda` dataset; no adapter is needed.

| Representation | Handling |
|---|---|
| BPCells directory-backed counts (`MatrixDir`) | Supported |
| Lazy BPCells transformations (`NormalizeData()`, `ScaleData()`) | Supported |
| Several layers sharing one directory | Supported (one copy) |
| Several assays | Supported where validated (RNA + ADT) |
| In-memory secondary layers (`dgCMatrix`, `matrix`) | Stored normally inside `object.rds` |
| BPCells HDF5/anndata, BPCells in-memory classes, `DelayedArray`/`HDF5Array`, v3 `Assay` or `SCTAssay` with BPCells, spatial images | **Refused** before anything is written |
| Fully in-memory Seurat object | Use an ordinary `.rda` through projectData |

`save_seurat_object()` requires an object with existing BPCells directory-backed
matrices. It preserves supported lazy transformations and shared backing
directories but does not convert in-memory counts to BPCells. Unlike
`projectData.monocle3`, nothing is copied at open time: the object reads from the
installed directories.

Unsupported storage is refused, never silently materialized or left dangling.
`vignette("storage")` has the complete table and further limitations.

## Installation

Four separate things may need installing. `BPCells` is GitHub-only; it compiles
C++ and needs the HDF5 headers (`libhdf5-dev` on Debian/Ubuntu,
`brew install hdf5 pkg-config` on macOS).

```r
# 1. projectData core (CRAN)
install.packages("projectData")

# 2. The adapter (GitHub)
install.packages("pak")
pak::pak("blaserlab/projectData.Seurat")

# 3. Optional runtime and analysis dependencies (Seurat is only for your own
#    analysis)
install.packages(c("SeuratObject", "Seurat"))
pak::pak("bnprks/BPCells/r@v0.3.1")
```

4. **A data package that uses the adapter** is installed like any package. You
   never call `library(projectData.Seurat)`: its manifest names the adapter and
   projectData loads it on first access.

Installing the adapter alone does not install `SeuratObject` or `BPCells`.
`projectData` (>= 0.1.0) is the only hard dependency. Opening or saving a
resource also needs `SeuratObject` (>= 5.0.0) and `BPCells`; a missing package
gives an actionable error at first access, not at registration. Instead of
pinning versions, the package checks at run time that the interfaces it relies
on exist, and that every layer it restores equals what was saved; otherwise it
stops with an error of class `projectData.Seurat_dependency_error` or
`projectData.Seurat_resource_error`.

The adapter uses the SeuratObject v5 assay (`Assay5`) layer architecture, which
the tested Seurat v5 and v6 releases share; see "Compatibility".

**Alternative: the blaserlab R-universe.** It hosts the adapter and `BPCells`
(built from the `r/` subdirectory), so one call installs both, plus
`SeuratObject` from CRAN. HDF5 headers are still required when packages are
compiled from source (no Linux binary exists for every R version):

``` r
install.packages(
  c("projectData.Seurat", "BPCells", "SeuratObject"),
  repos = c("https://blaserlab.r-universe.dev", "https://cloud.r-project.org")
)
```

This route was verified once, on Linux with R 4.5.2 and an empty library
(everything compiled from source, `projectData` 0.1.0 from CRAN); the 59-check
`tools/example-package-roundtrip.R` scenario then passed against the hosted
source archive. Hosted binaries, macOS and Windows were not tested. See
`tools/release/RELEASE-0.1.0.md`.

## Creating a data package

In the source directory of a data package (the one with `DESCRIPTION`):

``` r
library(SeuratObject)
# `counts` is a genes x cells matrix. Keep the original BPCells directory
# outside the package source; it is copied, never moved.
mat <- BPCells::write_matrix_dir(Matrix::Matrix(counts, sparse = TRUE), "../counts_dir")
seu <- CreateSeuratObject(CreateAssay5Object(counts = mat)) |>
  Seurat::NormalizeData()          # lazy: `data` shares the counts directory

res <- projectData.Seurat::save_seurat_object(seu, "my_seurat", package_dir = ".")
res$backing   # one row per physical store: source, copied path, files, bytes, layers
res$layers    # one row per layer: kind and the stores it uses
```

This writes, without modifying `seu` or its directories:

``` text
data/my_seurat.rda                      placeholder (prints instructions in base R)
inst/extdata/my_seurat/object.rds
inst/extdata/my_seurat/backing.dcf      index of the backing directories
inst/extdata/my_seurat/bpcells/<id>/    each physical matrix, copied once
inst/projectData/manifest.dcf           entry for my_seurat
```

Then document `"my_seurat"` in `R/data.R` (never edited for you) and run
`devtools::document()`. `write_seurat_manifest()` re-reconciles the manifest
with what is on disk (for example after deleting a resource); it is idempotent.
`projectData.Seurat::seurat_storage_report(seu)` shows how many logical layers
read how many physical stores. The full walk-through, including installing and
loading the package, is `vignette("authoring-seurat-data")`.

`overwrite = TRUE` replaces only a resource and placeholder this package can
show it wrote; there is no `force`. Saving is staged, verified and rolled back on
failure.

The `.rda` file is a **placeholder, not the Seurat object**. It lets the dataset
appear in `data(package = "myDataPackage")` and have help (`?my_seurat`).
`data("my_seurat")` loads the placeholder into the global environment without
printing anything; typing `my_seurat` then prints instructions (readable with
base R alone), and the placeholder can mask the real object. If that happens,
`rm(my_seurat)` and use `projectData::data_attach()` or `data_get()`. The
placeholder must be part of the package source: if `.gitignore` excludes
`*.rda`, add `!data/my_seurat.rda`.

## Using a data package

``` r
projectData::data_attach("myDataPackage")
projectData::data_catalog()               # metadata only: nothing is opened
my_seurat                                 # first access restores the object
projectData::data_get("my_seurat", package = "myDataPackage")   # no attaching
```

No `library(projectData.Seurat)` is needed: the manifest names the adapter and
projectData loads it when the object is first used. The restored object reads
its layers lazily from the installed directory, so **the data package must stay
installed while the object is in use**; `data_detach()` does not delete those
files. See `vignette("using-seurat-data")`.

## Documentation and troubleshooting

* `vignette("authoring-seurat-data")`: distribute a disk-backed Seurat object, step by step.
* `vignette("using-seurat-data")`: open, share and troubleshoot such objects.
* `vignette("storage")`: logical layers, physical stores, lazy operations, the
  native-persistence limitation, and what is supported.
* `?save_seurat_object`, `?write_seurat_manifest`, `?seurat_storage_report`,
  `?projectData_loaders`: reference, including condition classes.
* projectData: `vignette("projectData", package = "projectData")` and
  `vignette("adapters", package = "projectData")`.

| Symptom | Cause | What to do |
|---|---|---|
| Error naming `SeuratObject` or `BPCells` as not installed | Opening and saving need them | Install them (BPCells from GitHub), then `projectData::data_retry("<collection>")` |
| `projectData.Seurat_dependency_error`: not compatible | The installed versions lack an interface this package relies on | Use a tested combination (table below) or report it |
| Catalog shows `unavailable-loader` | The adapter package is not installed | Install `projectData.Seurat`, then `data_retry()` |
| "missing backing directory" / "not a BPCells matrix directory" at attach or first access | Damaged or incomplete installation | Reinstall the data package (or restore the files), then `data_attach()` again, or `data_retry()` if already attached |
| `projectData.Seurat_resource_error` mentioning a layer "not restored faithfully" | The installed BPCells restored a layer differently from what was saved | Report it with the versions; the object is refused rather than returned wrong |
| `name` prints instructions instead of an object after `data("name")` | `data()` loaded the `.rda` placeholder (silently), which masks the real object | `rm(name)`, then `data_attach("<package>")` |
| `projectData.Seurat_unsupported_storage` at save | The object holds storage that is refused; the message lists every layer | Use BPCells directory matrices; remove spatial images, HDF5/`DelayedArray` matrices; or use an ordinary `.rda` |
| `projectData.Seurat_package_dir_error` | `package_dir` is not a package source directory, is an installed package, or is not writable | Point `package_dir` at the directory with `DESCRIPTION`; check permissions and disk space |
| `projectData.Seurat_exists` | The name is already saved | `overwrite = TRUE`, or choose another `name` |
| `projectData.Seurat_not_owned` | The existing directory or `.rda` cannot be shown to be written by this package | Choose another `name`, or move the files yourself; nothing was changed |
| `projectData.Seurat_conflict` or `_manifest_error` | The name is used by another loader's entry, or the manifest is invalid | Rename the resource, or fix `inst/projectData/manifest.dcf`, then `write_seurat_manifest()` |
| `projectData.Seurat_verification_error` | The staged copy differed from the original, or a source changed while saving | Nothing was committed; check the source directories and retry |
| A `.projectData.Seurat-stage-*` directory in the package | R was killed during a save | Safe to delete once the package is in the state you want; it may hold the previous files |
| Placeholder missing after a fresh `git clone` | `.gitignore` excludes `*.rda` | Add `!data/<name>.rda`, re-run `write_seurat_manifest()` |

## Compatibility

Status of each configuration, from `tools/compat-matrix.R` (full test suite,
no skipped test, declared versions found) and `R CMD check`:

* **Verified**: tested successfully in that exact configuration.
* **Expected to work**: a technical reason to expect it, but no successful test run.
* **Unsupported**: known not to work, or outside the scope.

| Seurat | SeuratObject | BPCells | R | OS | Status |
|---|---|---|---|---|---|
| 6.0.0 | 5.4.0 | 0.3.0 (main branch, `f2026c3`, 26 commits after the tag) | 4.5.2 | Linux (Ubuntu 22.04) | Verified |
| 6.0.0 | 5.4.0 | 0.3.0 (release tag) | 4.5.2 | Linux | Verified |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.5.2 | Linux | Verified |
| 5.6.0 | 5.3.0 | 0.3.0 (`f2026c3`) | 4.5.2 | Linux | Verified |
| 5.0.0 | 5.0.0 | 0.3.0 (`f2026c3`) | 4.5.2 | Linux | Verified (the oldest SeuratObject the DESCRIPTION allows) |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.3.3 | Linux (Docker, rocker/r-ver, Matrix 1.6.5) | Verified |
| other 5.x Seurat / SeuratObject between the rows above | | 0.3.x | >= 4.1 | Linux | Expected to work |
| any | any | any | 4.1.x - 4.2.x, 4.4.x | any | Expected to work (not run; R 4.3.3 and 4.5.2 are verified, and the package no longer relies on base R >= 4.4 features) |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.6.2 | Linux (GitHub Actions, Ubuntu 26.04) | Verified (`R CMD check`: 945 expectations, 0 failures, 0 skips) |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.5.3 | Linux (GitHub Actions, Ubuntu 26.04) | Verified (945 expectations, 0 failures, 0 skips) |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.6.2 | Windows Server 2022 (GitHub Actions, commit `2ed093f`) | Verified (`R CMD check` Status OK: 858 expectations, 0 failures; 14 platform skips: POSIX permissions and symbolic links) |
| 6.0.0 | 5.4.0 | 0.3.1 | 4.6.2 | macOS 26 arm64 (GitHub Actions, commit `2ed093f`) | Verified (944 expectations, 0 failures, 0 skips) |
| any | any | BPCells with `HDF5`, anndata, in-memory or `DelayedArray` storage | any | any | Unsupported (refused before anything is written) |
| v3/v4 `Assay` with BPCells, `SCTAssay`, spatial images | | | | | Unsupported (refused) |
| any | < 5.0.0 | any | any | any | Unsupported (no v5 assays) |

The five Linux rows on R 4.5.2 were rerun on 2026-11-24 with version 0.0.0.9006
(152 tests, 0 failures, 0 skips; 153 on the oldest stack). The
`tools/example-package-roundtrip.R` scenario (author, install, load in a second
library, read-only, retained object after `data_detach()`; 59 checks) also
passed on Seurat 6.0.0 / BPCells 0.3.0 and 0.3.1 and on Seurat 5.6.0 and 5.0.0.

In the tested range, Seurat 5.0.0 through 6.0.0 and BPCells 0.3.0 through 0.3.1
behave identically for everything the package relies on (lazy `data` and
`scale.data` over the counts directory, `all_matrix_inputs()` semantics, `MatrixDir`
slots); no version-specific code exists. BPCells marks `all_matrix_inputs()` as an
"experimental API": it is the main upstream risk, and is guarded by the run-time
checks above and by the `canary:` tests. Reproduce the matrix with
`tools/README.md`.

## Limitations

* Saving is staged and rolled back on failure, but it is not a filesystem
  transaction: if R is killed during the commit, a hidden
  `.projectData.Seurat-stage-*` directory may remain and may hold the previous files.
* File paths held as plain text in an object (for example in `commands`) are
  not examined or rewritten.
* Integrity has three separate tiers: structural (files, sidecar, sizes, names),
  numerical (all values for layers up to 1e6 entries, otherwise 4 columns;
  `res$layers$values_compared`) and the lazy-operation graph. Checksums of the
  backing files are not computed, so this is not an exhaustive file-integrity
  check.
* Compressed BPCells directories (`compress = TRUE`) are copied byte for byte
  and tested; in-memory BPCells matrices, HDF5, `DelayedArray` and spatial images
  are refused.
* Linux, Windows and macOS each passed full GitHub Actions runs (commit
  `2ed093f`, and all five jobs again at `5ba04d6` and at the release commit
  `d13c1a8`, run 46159291586; one stack: Seurat 6.0.0,
  SeuratObject 5.4.0, BPCells 0.3.1). Other stacks were verified on Linux only,
  and Windows and macOS were not run with R below 4.6.2. On Windows, files held
  open by a retained object may block an overwrite of the same resource in a
  source tree; this is untested.

## Development

``` r
devtools::test()
devtools::check()
```

`NOT_CRAN=true` runs the tests that install packages. To check other
dependency versions, `Rscript tools/compat-libs.R` and
`Rscript tools/compat-matrix.R` (see `tools/README.md`); with
`PROJECTDATA_SEURAT_REQUIRE_STACK=true` a missing package or a skipped
integration test is a failure, so a configuration cannot look verified because
its tests were skipped.
