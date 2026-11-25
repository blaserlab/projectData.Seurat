#' @details
#' A [projectData](https://github.com/blaserlab/projectData) adapter that
#' restores disk-backed Seurat v5 objects (assay layers on BPCells directories)
#' from an installed data package, and lets data package authors save such
#' objects without losing lazy operations or shared storage.
#'
#' * **Authors**: [save_seurat_object()], [write_seurat_manifest()],
#'   and [seurat_storage_report()] to inspect an object before saving.
#' * **Loader** (used by projectData, not called directly):
#'   [projectData_loaders()].
#' * **Users** open objects with `projectData::data_attach()` and
#'   `projectData::data_get()`; this package is never attached.
#'
#' Vignettes: `vignette("authoring-seurat-data", package = "projectData.Seurat")`,
#' `vignette("using-seurat-data", package = "projectData.Seurat")` and
#' `vignette("storage", package = "projectData.Seurat")`.
#'
#' @keywords internal
"_PACKAGE"
