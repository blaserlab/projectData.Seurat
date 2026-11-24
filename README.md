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

`projectData` (>= 0.1.0) is the only hard dependency. Opening a resource also
needs `SeuratObject` (>= 5.0.0) and `BPCells`; a missing package gives an
actionable error at first access, not at registration.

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
* Only Linux has been tested; Windows and macOS are untested.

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
