# projectData.Seurat

<!-- badges: start -->
<!-- badges: end -->

`projectData.Seurat` is an adapter for [projectData](https://github.com/blaserlab/projectData).
It lets a data package ship **Seurat v5 objects whose assay layers are BPCells
on-disk matrices**, and restores them on first access, from any package library,
without writing to the installed package, changing the working directory, or
attaching Seurat.

Status: milestone 1 (loader). Authoring helpers (`save_seurat_object()`,
`write_seurat_manifest()`) are not implemented yet; see `AGENTS.md`.

## Requirements

`projectData` (>= 0.1.0) is the only hard dependency. Opening a resource also
needs `SeuratObject` (>= 5.0.0), `BPCells` and `fs`; a missing package gives an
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

## Resource layout and manifest (hand-written until milestone 2)

``` text
inst/extdata/<name>/object.rds        # SeuratObject::SaveSeuratRds(move = TRUE, relative = TRUE)
inst/extdata/<name>/<bpcells dirs>/   # direct children of the resource directory
inst/projectData/manifest.dcf
```

``` dcf
ManifestVersion: 1

Resource: <name>
Loader: projectData.Seurat::seurat
Source: extdata/<name>
Objects: <name>
AdapterPackage: projectData.Seurat
AdapterExport: projectData_loaders
```

## Things worth knowing about SeuratObject's native persistence

These were verified with SeuratObject 5.4.0, BPCells 0.3.0, fs 2.1.0 (details in
`AGENTS.md`):

* `SaveSeuratRds(move = TRUE)` *copies* on-disk layers next to the Rds; the
  originals were byte-identical afterwards.
* `relative = TRUE` paths are resolved against `getwd()` by `LoadSeuratRds()`;
  from another directory it only warns and returns an object **without** its
  disk-backed layers. This loader rewrites the paths in memory, so no `setwd()`
  is needed.
* The layer cache is stored under a key taken from the call text. A
  namespace-qualified call (`SeuratObject::SaveSeuratRds()`) produces a key that
  `LoadSeuratRds()` ignores **silently**. The loader reports this explicitly.
* `options(Seurat.io.rds.strict = TRUE)` does not catch a single missing layer.
  The loader checks every layer itself and errors.

## Development

``` r
devtools::test()
devtools::check()
```
