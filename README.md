# projectData.Seurat

<!-- badges: start -->
<!-- badges: end -->

`projectData.Seurat` is an adapter for [projectData](https://github.com/blaserlab/projectData).
It lets a data package ship **Seurat v5 objects whose assay layers are BPCells
on-disk matrices**, and restores them on first access, from any package library,
without writing to the installed package, changing the working directory, or
attaching Seurat.

Authoring (`save_seurat_object()`, `write_seurat_manifest()`) preserves BPCells
storage semantics: lazily normalized or scaled layers stay lazy, and layers that
share a physical matrix keep sharing one copy.

## Requirements

`projectData` (>= 0.1.0) is the only hard dependency. Opening a resource, and
saving one, also need `SeuratObject` (>= 5.0.0) and `BPCells`; a missing
package gives an actionable error at first access, not at registration. The
`Seurat` package itself is not needed (only the tests use it). Instead of
pinning versions, the package checks at run time that the interfaces it
relies on exist in the installed SeuratObject and BPCells, and that every layer
it restores equals what was saved; if not, it stops with an error naming the
problem (class `projectData.Seurat_dependency_error` or
`projectData.Seurat_resource_error`). BPCells is not on CRAN; install it from
GitHub (`remotes::install_github("bnprks/BPCells/r")`).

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
| any tested | any tested | any tested | any | Windows | Expected to work, **not verified**: the workflow exists but has not been run; Windows path rules are unit-tested on Linux only, and the permission and symbolic-link tests are skipped there |
| any tested | any tested | any tested | any | macOS | Expected to work, **not verified**: not run |
| any | any | BPCells with `HDF5`, anndata, in-memory or `DelayedArray` storage | any | any | Unsupported (refused before anything is written) |
| v3/v4 `Assay` with BPCells, `SCTAssay`, spatial images | | | | | Unsupported (refused) |
| any | < 5.0.0 | any | any | any | Unsupported (no v5 assays) |

In the tested range, Seurat 5.0.0 through 6.0.0 and BPCells 0.3.0 through 0.3.1
behave identically for everything the package relies on (lazy `data` and
`scale.data` over the counts directory, `all_matrix_inputs()` semantics, `MatrixDir`
slots); no version-specific code exists. BPCells marks `all_matrix_inputs()` as an
"experimental API": it is the main upstream risk, and is guarded by the run-time
checks above and by the `canary:` tests. Reproduce the matrix with
`tools/README.md`.

## Consumer example

Install the data package and this adapter, then:

``` r
projectData::data_loader_adapter("projectData.Seurat") # optional: manifests name the adapter
projectData::data_attach("myDataPackage")
projectData::data_catalog()   # resources show as "unopened", storage "disk-backed"
obj <- my_seurat_object       # first access restores it
```

The restored object reads its layers lazily from the installed resource
directory, so **the data package must stay installed while the object is in
use**. `data_detach()` does not delete those files.

## Author example

In a data package source directory (the one with `DESCRIPTION`):

``` r
# `seu` has at least one BPCells directory-backed layer; its counts, a lazily
# normalized `data` layer and `scale.data` may all share one directory.
res <- projectData.Seurat::save_seurat_object(seu, "seu_main")
res$backing   # one row per physical store: source, copied path, files, bytes, layers
res$layers    # one row per layer: kind (bpcells/memory) and the stores it uses
```

This writes, without touching `seu` or its backing files:

``` text
data/seu_main.rda                       placeholder (prints instructions in base R)
inst/extdata/seu_main/object.rds
inst/extdata/seu_main/backing.dcf       index of the backing directories
inst/extdata/seu_main/bpcells/<id>/     each physical matrix, copied once
inst/projectData/manifest.dcf           entry for seu_main
```

Then document `"seu_main"` in `R/data.R` (it is never edited for you), and
`devtools::document()`. To re-register resources that already exist on disk,
or to drop entries whose files were deleted:

``` r
projectData.Seurat::write_seurat_manifest()
```

Nothing is converted: in-memory counts are not moved to disk and nothing is
normalized or scaled. An object with no BPCells directory, or with unsupported
storage (HDF5, `DelayedArray`, spatial images, ...), is refused before anything is
written. `overwrite = TRUE` replaces only a resource and placeholder this
package can show it wrote: a directory that merely contains an `object.rds` or a
`backing.dcf` is refused, and so is anything ambiguous (there is no `force`).

BPCells directories are copied as plain files. Symbolic links and nested
directories **inside** a backing directory are refused (copying would follow
them to files elsewhere), as are BPCells or `DelayedArray` matrices hidden in an
object's `misc`, `tools` or `commands`. The saved resource is checked before it
is committed (structure, values, BPCells operation graphs); layers of up to 1e6
entries are compared completely and larger ones by a sample of columns, which
`res$layers$values_compared` reports. File checksums are not computed.

## Limitations

* Saving is staged and rolled back on failure, but it is not a filesystem
  transaction: if R is killed during the commit, a hidden
  `.projectData.Seurat-stage-*` directory may remain and may hold the previous
  files (see `?save_seurat_object`).
* File paths held as plain text in an object (for example in `commands`) are not
  rewritten or examined.
* Only Linux has been tested (see the compatibility table); Windows and macOS
  are not verified. On Windows, files held open by a retained object may block
  an overwrite of the same resource in a source tree; this is untested.
* BPCells in-memory matrices (and any non-`MatrixDir` BPCells storage) are
  refused, not converted.

## Why not `SaveSeuratRds()`

`SeuratObject::SaveSeuratRds()` stores each layer as a (path, "reopen as a plain
matrix") pair, so a lazy `data` layer comes back as the raw counts, silently, and
a layer sharing a directory with another gets a wrong path. The storage here is
inventoried through BPCells operation graphs instead (see `AGENTS.md`).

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
