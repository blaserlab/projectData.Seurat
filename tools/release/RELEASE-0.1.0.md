# projectData.Seurat 0.1.0: release preparation (draft, nothing published)

Proposed tag: `v0.1.0`, created only after the maintainer approves, on the commit
that contains these changes and after the Actions workflow has passed on that
exact commit. No tag, GitHub release or R-universe change has been made.

## Install (final commands)

```r
install.packages("projectData")                       # 1. core (CRAN)
install.packages("pak")
pak::pak("blaserlab/projectData.Seurat")              # 2. the adapter (GitHub)
install.packages(c("SeuratObject", "Seurat"))         # 3. optional runtime / analysis
pak::pak("bnprks/BPCells/r@v0.3.1")                   #    GitHub only; needs HDF5 headers
```

A data package that uses the adapter is installed like any package. Installing the
adapter alone does not install SeuratObject or BPCells.

Hard dependency: `projectData (>= 0.1.0)` (CRAN). `SeuratObject (>= 5.0.0)` and
`BPCells` are `Suggests` (BPCells also in `Remotes`, pinned to `v0.3.1`): needed to
author and to open an object, not to install, register or validate.

## Draft GitHub release notes

### projectData.Seurat 0.1.0

An adapter that lets a `projectData` data package ship a Seurat v5 object whose
assay layers are BPCells directory-backed matrices, and open it lazily from the
installed package.

* **Integration with projectData.** The loader `projectData.Seurat::seurat` is
  named by the data package's manifest; projectData loads the adapter on first
  access. Users never call `library(projectData.Seurat)`.
* **Portable, disk-backed distribution.** `save_seurat_object()` copies each
  physical BPCells directory once and keeps lazy layers (`NormalizeData()`,
  `ScaleData()`) as the same queued operations over the shared directory.
  Opening reads from the installed directories: nothing is copied or written, and
  the working directory is never changed.
* **Deferred loading.** Registration and validation read no matrix data and need
  neither SeuratObject nor BPCells.
* **Manifest-based registration.** `write_seurat_manifest()` reconciles
  `inst/projectData/manifest.dcf` (adds, updates, removes stale entries,
  preserves other adapters' entries, idempotent).
* **Safe authoring.** Everything unsupported is refused before anything is
  written; saving is staged, verified (structure, sampled values, lazy-operation
  graph) and rolled back on failure; `overwrite = TRUE` replaces only what the
  package can show it wrote; originals are never modified.
* `seurat_storage_report()` shows logical layers, physical stores and bytes.
* Three vignettes (authoring, using, storage).

**Known limitations.** BPCells `MatrixDir` and in-memory R matrices only; HDF5,
anndata, `DelayedArray`, BPCells in-memory matrices, v3/`SCTAssay` BPCells and
spatial images are refused. In-memory counts are not converted. Backing files are
not checksummed. The data package must stay installed while a restored object is
in use. Saving is not a filesystem transaction. BPCells' `all_matrix_inputs()` is
experimental upstream; the loader detects it at run time and fails with a
classed error if it changes. Windows file locking during an overwrite is untested.

## Compatibility summary

The package relies on the SeuratObject v5 assay (`Assay5`) layer architecture,
which the tested Seurat v5 and v6 releases share.

| Configuration | Evidence |
|---|---|
| Ubuntu (R 4.6.2, 4.5.3), macOS 26 arm64 and Windows Server 2022 (R 4.6.2), Seurat 6.0.0, SeuratObject 5.4.0, BPCells 0.3.1, projectData 0.1.0 | GitHub Actions R-CMD-check (`--as-cran`): run 45612239473 at `2ed093f`, run 46070926571 at `5ba04d6`, and run 46159291586 at the release commit `d13c1a8` (all five jobs passed in each). A later docs-only commit recording this run id does not change code. |
| Ubuntu 22.04, R 4.5.2: Seurat 6.0.0 / 5.6.0 / 5.0.0 with BPCells 0.3.0 and 0.3.1 | Local `tools/compat-matrix.R`: full suite, no skips (version 0.0.0.9006; compressed test on the primary stack only) |
| R 4.3.3 (Docker), Seurat 6.0.0, BPCells 0.3.1 | Local, full suite, no skips |
| BPCells `main`; `compat-matrix.yaml` on GitHub | Never completed on GitHub (one run was cancelled) |
| Windows, macOS with other stacks or R < 4.6.2 | Not verified |

## R-universe

Status: **hosted build succeeded; clean-library source install and end-to-end
roundtrip verified on Linux R 4.5.2 (2026-11-28). Other platforms and the hosted
binaries are not tested.**

* Registry: `blaserlab/blaserlab.r-universe.dev` commit `747e513` ("added
  projectData.Seurat"). BPCells was already registered with `"subdir": "r"`, so
  no BPCells entry was added. `tools/release/r-universe-packages.patch` is the
  proposed diff (the applied commit differs only in formatting).
* Hosted build: projectData.Seurat 0.1.0 at `d13c1a8` (the release commit),
  status success (universe build run 46168772528). BPCells hosted: 0.3.1,
  `5f2a5d2`, `RemoteSubdir: r`.
* Clean-library install (empty library, repos: blaserlab universe plus CRAN;
  `projectData.Seurat`, `BPCells`, `SeuratObject`, `Matrix` and dependencies;
  compiled from source, about 22 minutes): `projectData.Seurat` 0.1.0,
  `BPCells` 0.3.1, `SeuratObject` 5.4.0, `projectData` 0.1.0 installed without
  errors.
* End-to-end: `tools/example-package-roundtrip.R` with the hosted source tarball
  and the clean library first on the path (Seurat 6.0.0 for authoring came from
  the normal library): 59 checks, 0 failed.
* Not verified: hosted binaries, macOS or Windows from the universe, and the
  README documents the R-universe route with exactly these limits.

## Release checklist

1. Review and commit the changes (proposed message below), push.
2. Wait for `R-CMD-check` to pass on all five jobs for that commit; record the run
   id in this file and the README table.
3. Optionally dispatch `compat-matrix` (it has never completed on GitHub).
4. Make the repository public; apply `r-universe-packages.patch` to the universe
   repository; confirm the hosted build and a clean-library install.
5. Tag `v0.1.0` and publish the release with the notes above.
6. Afterwards, bump to `0.1.0.9000` and add a NEWS heading.

Proposed commit line for `R/regenerated_git_commands.R`:

```r
gert::git_commit("Prepare 0.1.0: README, DESCRIPTION, NEWS, release notes and R-universe entry")
```
