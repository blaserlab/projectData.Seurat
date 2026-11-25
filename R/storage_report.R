#' Report how the layers of a Seurat object map onto physical BPCells storage
#'
#' `seurat_storage_report()` answers one question about an object, either one
#' you are about to save or one restored from a data package: **how many
#' logical assay layers are there, and how many physical BPCells matrices do
#' they actually read from?** In current Seurat, `data` and `scale.data` are
#' usually lazy chains of operations over the same BPCells directory as
#' `counts`, so several layers can share one store (see the "Storage" vignette).
#'
#' It is read-only and cheap. It inspects the BPCells operation graph of each
#' layer (through `BPCells::all_matrix_inputs()`), lists the entries of each
#' backing directory to measure file sizes, and never reads matrix values,
#' evaluates a lazy operation, or writes anything. It does not check whether
#' the object can be saved; [save_seurat_object()] does that and refuses
#' unsupported storage.
#'
#' @section Representations:
#' The `representation` column has one of four values.
#'
#' | Value | Meaning |
#' |---|---|
#' | `"BPCells"` | Reads a BPCells directory with no operation queued other than naming rows and columns |
#' | `"Lazy BPCells"` | Reads a BPCells directory through queued operations (scaling, `log1p`, row selection, ...) that are computed each time values are read |
#' | `"In memory"` | An ordinary R matrix, or BPCells operations over in-memory data only |
#' | `"Unsupported"` | Any other class of matrix (for example `DelayedArray`) or BPCells storage other than a directory (for example HDF5); [save_seurat_object()] refuses these |
#'
#' `operations` counts the BPCells operation nodes above the stores, excluding
#' the dimnames-only wrapper that Seurat puts on every layer.
#'
#' @section Sizes:
#' `files` and `bytes` in `stores` are **measured sizes of the files in each
#' backing directory** at the time of the call. They are unrelated to the
#' logical dimensions of the layers (a lazy `data` layer has the dimensions of
#' a full expression matrix but adds no bytes of its own). `bytes` is `NA` if
#' the directory does not exist (for example after the data package was
#' removed).
#'
#' @param object A Seurat object.
#' @return A list of class `projectData.Seurat_storage_report` with
#'   * `layers`: a data frame with one row per assay layer: `assay`, `layer`,
#'     `representation`, `operations`, `backing` (the store labels the layer
#'     reads, comma-separated; empty for in-memory layers);
#'   * `stores`: a data frame with one row per distinct physical directory:
#'     `store` (a label, the directory name made unique), `path`, `files`,
#'     `bytes`, `layers` (the `assay/layer` entries that read it);
#'   * `n_layers` and `n_stores`.
#'
#'   Printing shows the two tables and a one-line summary. The column names and
#'   the four representation values are part of the documented interface.
#' @examples
#' \dontrun{
#' seurat_storage_report(seu)
#' }
#' @seealso [save_seurat_object()]
#' @export
seurat_storage_report <- function(object) {
  fail <- function(message, class) {
    stop(errorCondition(message, class = c(class, "projectData.Seurat_error"),
                        call = sys.call(-1L)))
  }
  if (!methods::is(object, "Seurat")) {
    fail("`object` must be a Seurat object.", "projectData.Seurat_error")
  }
  assert_stack("report on", fail)

  rows <- list()
  for (assay in SeuratObject::Assays(object)) {
    layers <- assay_layers(object[[assay]])
    for (lyr in names(layers)) {
      m <- layers[[lyr]]
      info <- classify_layer(m)
      ops <- if (methods::is(m, "IterableMatrix")) count_operations(m) else 0L
      rows[[length(rows) + 1L]] <- list(
        assay = assay, layer = lyr, dirs = info$dirs, operations = ops,
        representation = switch(
          info$kind,
          bpcells = if (ops > 0L) "Lazy BPCells" else "BPCells",
          memory = "In memory",
          "Unsupported"
        )
      )
    }
  }

  paths <- unique(unlist(lapply(rows, `[[`, "dirs")))
  labels <- make.unique(basename(paths), sep = "_")
  label_of <- stats::setNames(labels, paths)
  entries <- lapply(paths, function(p) {
    if (dir.exists(p)) store_files(p) else NULL
  })

  layer_df <- data.frame(
    assay = vapply(rows, `[[`, "", "assay"),
    layer = vapply(rows, `[[`, "", "layer"),
    representation = vapply(rows, `[[`, "", "representation"),
    operations = vapply(rows, `[[`, 1L, "operations"),
    backing = vapply(rows, function(r) paste(unname(label_of[r$dirs]), collapse = ", "), ""),
    stringsAsFactors = FALSE
  )
  store_df <- data.frame(
    store = unname(labels), path = unname(paths),
    files = vapply(entries, function(e) if (is.null(e)) NA_integer_ else length(e), 1L),
    bytes = vapply(entries, function(e) if (is.null(e)) NA_real_ else sum(e), 1),
    stringsAsFactors = FALSE
  )
  store_df$layers <- lapply(paths, function(p) {
    paste0(layer_df$assay, "/", layer_df$layer)[vapply(rows, function(r) p %in% r$dirs, NA)]
  })
  structure(
    list(layers = layer_df, stores = store_df,
         n_layers = nrow(layer_df), n_stores = nrow(store_df)),
    class = "projectData.Seurat_storage_report"
  )
}

# Number of BPCells operation nodes above the leaves. RenameDims is the
# dimnames-only wrapper Seurat puts on every layer, so it is not an operation
# in the sense of this report.
count_operations <- function(m) {
  walk <- function(x) {
    if (methods::is(x, "IterableMatrix")) {
      here <- !methods::is(x, "MatrixDir") && !identical(class(x)[1L], "RenameDims")
      return(as.integer(here) + sum(vapply(methods::slotNames(x), function(s) {
        walk(methods::slot(x, s))
      }, 1L)))
    }
    if (is.list(x)) return(sum(vapply(x, walk, 1L)))
    0L
  }
  walk(m)
}

#' @export
print.projectData.Seurat_storage_report <- function(x, ...) {
  shown <- x$layers
  shown$backing[!nzchar(shown$backing)] <- "-"
  print(shown, row.names = FALSE)
  cat("\n")
  stores <- x$stores
  if (nrow(stores)) {
    stores$layers <- vapply(stores$layers, paste, "", collapse = ", ")
    stores$path <- NULL
    print(stores, row.names = FALSE)
    cat("\n")
  }
  cat("Logical layers: ", x$n_layers, "\n", "Physical backing stores: ", x$n_stores, "\n",
      "(files and bytes are measured file sizes of the store directories, not matrix dimensions)\n",
      sep = "")
  invisible(x)
}
