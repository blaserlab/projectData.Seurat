#' Loader declaration for disk-backed Seurat objects
#'
#' `projectData_loaders()` is the adapter export that projectData looks for
#' when a manifest names `AdapterPackage: projectData.Seurat`. It returns one
#' [projectData::data_loader()] with id `projectData.Seurat::seurat`.
#' projectData loads this package's namespace (it does not attach it) the first
#' time a resource that needs the loader is accessed.
#'
#' Each resource is a directory, `extdata/<name>`, written by
#' [save_seurat_object()]:
#'
#' ```
#' object.rds     the Seurat object, saved with saveRDS()
#' backing.dcf    index of the backing directories
#' bpcells/<id>/  one BPCells matrix directory per physical matrix
#' ```
#'
#' The leaves of every layer's BPCells operation graph in `object.rds` carry
#' paths relative to the resource. The loader retargets those leaves to the
#' resource's absolute location with `BPCells::all_matrix_inputs<-`, which
#' restores lazy operation graphs and shared backing exactly. Nothing from the
#' file is evaluated, nothing is written or copied, and the working directory is
#' never involved, so the installed files can be read-only.
#'
#' * `validate` checks the directory structure and path containment only,
#'   including that every directory listed in `backing.dcf` exists and is a
#'   BPCells matrix, so a damaged installation is caught at registration. It
#'   does not read `object.rds` and never opens a matrix.
#' * `open` errors, never returning a partial object, if any backing directory
#'   is missing, unlisted, unreferenced, escaping the resource, or of
#'   unsupported storage.
#'
#' @section What the restored object references:
#' The returned object reads its BPCells layers lazily from the installed
#' resource directory. Those files must stay installed for as long as the
#' object is in use; the loader never deletes or copies them, and
#' `projectData::data_detach()` does not invalidate a retained object.
#'
#' @return A `projectData_loader` object.
#' @seealso [projectData::data_loader()], [projectData::data_loader_adapter()]
#' @export
projectData_loaders <- function() {
  projectData::data_loader(
    id = "projectData.Seurat::seurat",
    open = open_seurat_resource,
    validate = validate_seurat_resource,
    storage = "disk-backed",
    needs_work_dir = FALSE
  )
}

resource_rds <- "object.rds"

# Returns character(0) or the problems found. Looks at directory entries only.
resource_structure_problems <- function(dir) {
  if (!dir.exists(dir)) return("the resource directory does not exist")
  rds <- file.path(dir, resource_rds)
  if (!file.exists(rds) || dir.exists(rds)) {
    return(paste0("the resource has no ", resource_rds))
  }
  entries <- list.files(dir, recursive = TRUE, all.files = TRUE,
                        include.dirs = TRUE, no.. = TRUE)
  escaping <- entries[!is_inside(file.path(dir, entries), dir)]
  if (length(escaping)) {
    return(paste0("entries resolve outside the resource directory: ",
                  paste(escaping, collapse = ", ")))
  }
  sidecar <- read_backing_sidecar(dir)
  if (is.null(sidecar)) {
    return(paste0("the resource has no ", backing_sidecar,
                  "; it was not written by save_seurat_object()"))
  }
  if (!is.null(sidecar$problem)) return(sidecar$problem)
  full <- file.path(dir, sidecar$backing)
  gone <- sidecar$backing[!dir.exists(full)]
  if (length(gone)) {
    return(paste0("missing backing director", if (length(gone) > 1L) "ies" else "y", ": ",
                  paste(gone, collapse = ", ")))
  }
  damaged <- sidecar$backing[!vapply(full, function(d) {
    all(file.exists(file.path(d, c("storage_order", "version"))))
  }, NA)]
  if (length(damaged)) {
    return(paste0("not a BPCells matrix directory: ", paste(damaged, collapse = ", ")))
  }
  character()
}

# validate ---------------------------------------------------------------

validate_seurat_resource <- function(descriptor, root, context) {
  src <- descriptor$source
  if (!is_scalar_string(src)) {
    return("a Seurat resource needs a `Source` directory")
  }
  if (!is_plain_relative(src)) {
    return(paste0("`Source` must be a relative path inside the package: '", src, "'"))
  }
  objs <- descriptor$objects
  if (length(objs) != 1L || !is_scalar_string(objs)) {
    return(paste0("a Seurat resource must declare exactly one object in ",
                  "`Objects`; got ", length(objs)))
  }
  problems <- resource_structure_problems(file.path(root, src))
  if (length(problems)) {
    return(paste0("'", src, "': ", paste(problems, collapse = "; "),
                  ". The installed data package looks damaged or incomplete: reinstall it or ",
                  "restore the missing files, then retry (projectData::data_retry() if ",
                  "the collection is attached, otherwise projectData::data_attach())."))
  }
  TRUE
}

# open -------------------------------------------------------------------

open_seurat_resource <- function(descriptor, paths, context) {
  assert_stack("open", seurat_abort)
  object_name <- descriptor$objects
  if (length(object_name) != 1L || !is_scalar_string(object_name)) {
    seurat_abort(paste0("Resource '", descriptor$resource,
                        "' must declare exactly one object."),
                 "projectData.Seurat_resource_error")
  }
  if (!is_scalar_string(paths$source) || !dir.exists(paths$source)) {
    seurat_abort(paste0("Seurat resource directory does not exist: ",
                        format(paths$source)),
                 "projectData.Seurat_resource_error")
  }
  res_dir <- normalizePath(paths$source, winslash = "/", mustWork = TRUE)
  problems <- resource_structure_problems(res_dir)
  if (length(problems)) {
    seurat_abort(paste0("Cannot open Seurat resource '", descriptor$resource,
                        "': ", paste(problems, collapse = "; "),
                        ". The installed data package looks damaged or incomplete: reinstall it, ",
                        "then call projectData::data_retry()."),
                 "projectData.Seurat_resource_error")
  }
  object <- readRDS(file.path(res_dir, resource_rds))
  if (!methods::is(object, "Seurat")) {
    seurat_abort(paste0("'", resource_rds, "' of resource '", descriptor$resource,
                        "' is not a Seurat object."),
                 "projectData.Seurat_resource_error")
  }
  restored <- rebase_backing(object, res_dir, read_backing_sidecar(res_dir)$backing,
                             descriptor$resource)
  stats::setNames(list(restored), object_name)
}

# Restore: every BPCells leaf of every layer carries a path relative
# to the resource. Retargeting the leaves to the absolute resource location
# restores the whole operation graph, and layers that shared a directory still
# share it. Nothing is evaluated from the file, nothing is written, and no
# working directory is involved.
rebase_backing <- function(object, res_dir, backing, resource) {
  fail <- function(...) {
    seurat_abort(paste0("Cannot open Seurat resource '", resource, "': ", ...),
                 "projectData.Seurat_resource_error")
  }
  used <- character()
  rebase_leaf <- function(leaf) {
    rel <- leaf@dir
    if (!is_scalar_string(rel) || !is_plain_relative(rel)) {
      fail("a layer refers to a backing path that is not a plain relative path: ",
           format(rel)[1L])
    }
    if (!rel %in% backing) {
      fail("a layer refers to '", rel, "', which is not listed in ", backing_sidecar)
    }
    full <- file.path(res_dir, rel)
    if (!dir.exists(full) || !is_inside(full, res_dir)) {
      fail("backing directory '", rel, "' is missing or resolves outside the resource")
    }
    used <<- c(used, rel)
    leaf@dir <- full
    leaf
  }
  restored <- map_bpcells_layers(object, function(m, assay, layer) {
    leaves <- BPCells::all_matrix_inputs(m)
    unsupported <- setdiff(vapply(leaves, function(l) class(l)[1L], ""), supported_leaves)
    if (length(unsupported)) {
      fail("layer ", assay, "/", layer, " is built on unsupported storage (",
           paste(unsupported, collapse = ", "), ")")
    }
    new <- retarget_leaves(m, rebase_leaf)
    leaves <- BPCells::all_matrix_inputs(m)
    expected <- vapply(leaves[vapply(leaves, methods::is, NA, "MatrixDir")],
                       function(l) file.path(res_dir, l@dir), "")
    changed <- check_retargeted(m, new, expected)
    if (length(changed)) {
      fail("layer ", assay, "/", layer, " was not restored faithfully by the installed ",
           "BPCells (", paste(changed, collapse = "; "), ")")
    }
    new
  })
  unreferenced <- setdiff(backing, used)
  if (length(unreferenced)) {
    fail("backing director", if (length(unreferenced) > 1L) "ies" else "y", " ",
         paste(unreferenced, collapse = ", "), " listed in ", backing_sidecar,
         " but not referenced by any layer")
  }
  restored
}
