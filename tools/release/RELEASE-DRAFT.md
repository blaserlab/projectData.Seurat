# Draft release notes (not published)

Proposed tag: `v0.1.0`, to be created only after the Windows and macOS jobs of
`.github/workflows/R-CMD-check.yaml` pass. Until then the package stays at
`0.0.0.9NNN`. (The development convention in this repository is the
`0.0.0.9NNN` series; `0.1.0` is a recommendation, not an automatic bump.)

## projectData.Seurat 0.1.0

An adapter that lets a `projectData` data package ship a Seurat v5 object whose
assay layers are BPCells directory-backed matrices, and open it lazily from the
installed package.

* `save_seurat_object()` copies each physical BPCells directory once, keeps lazy
  layers (`NormalizeData()`, `ScaleData()`) as the same queued operations over
  the shared directory, verifies the staged result before committing, and rolls
  back on failure. The author's originals are never modified.
* `write_seurat_manifest()` registers or reconciles the resource in
  `inst/projectData/manifest.dcf`.
* `projectData_loaders()` exposes the loader to projectData; first access opens the
  object without writing to the installed package or changing the working
  directory.
* `seurat_storage_report()` shows logical layers, physical stores and bytes.
* Scope: BPCells `MatrixDir` (compressed or not) and in-memory R matrices as
  layers. HDF5, DelayedArray, spatial images and in-memory BPCells matrices are
  refused before anything is written.

Tested (full suite, no skips): R 4.5.2 on Ubuntu 22.04 with Seurat 6.0.0 /
SeuratObject 5.4.0 / BPCells 0.3.0 (tag and main `f2026c3`) and 0.3.1; Seurat 5.6.0 /
SeuratObject 5.3.0; Seurat 5.0.0 / SeuratObject 5.0.0; R 4.3.3 (Docker) with
BPCells 0.3.1. Not verified: Windows, macOS.

Install:

```r
install.packages("projectData")
remotes::install_github("bnprks/BPCells/r")
remotes::install_github("blaserlab/projectData.Seurat")
```

## R-universe

`tools/release/r-universe-packages.json` is the content of `packages.json` for a
registry repository named `blaserlab.r-universe.dev`. The GitHub repository is
currently private; R-universe builds only public repositories. Whether a universe
resolves the `Remotes` entry for BPCells is unverified, so the file lists BPCells
(from the v0.3.1 tag, subdirectory `r`) explicitly. No R-universe build has
happened.
