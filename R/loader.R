#' Loader declaration for disk-backed Seurat objects
#'
#' `projectData_loaders()` is the adapter export that projectData looks for
#' when a manifest names `AdapterPackage: projectData.Seurat`. It returns one
#' [projectData::data_loader()] with id `projectData.Seurat::seurat`.
#' projectData loads this package's namespace (it does not attach it) the first
#' time a resource that needs the loader is accessed.
#'
#' Each resource is a directory, `extdata/<name>`, holding `object.rds` (a
#' Seurat v5 object saved with `SeuratObject::SaveSeuratRds(move = TRUE,
#' relative = TRUE)`) and the BPCells matrix directories its layers refer to,
#' as direct children of the resource directory. The manifest declares exactly
#' one object per resource.
#'
#' * `validate` checks the directory structure and path containment only. It
#'   does not read `object.rds` and never opens a matrix.
#' * `open` reads `object.rds`, checks the layer cache that
#'   `SaveSeuratRds()` stored in it, and **errors** unless every cached layer
#'   directory exists inside the resource. It then restores the object with
#'   `SeuratObject::LoadSeuratRds()` and verifies that every cached layer is
#'   back as a BPCells matrix.
#'
#' @section Why `needs_work_dir` is `FALSE`:
#' `LoadSeuratRds()` resolves the relative layer paths stored by
#' `SaveSeuratRds(relative = TRUE)` against `getwd()`. Called from any other
#' directory it only warns and returns an object without its disk-backed
#' layers. The loader therefore rewrites the layer paths to the absolute
#' location of the resource in memory and hands the result to
#' `LoadSeuratRds()` through a raw connection. Nothing is written, nothing is
#' copied, and the working directory is never changed, so the installed files
#' can be read-only.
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
cache_slot <- "SaveSeuratRds"
cache_columns <- c("layer", "path", "class", "pkg", "fxn", "assay")
# The only restoration function this adapter accepts. LoadSeuratRds() evaluates
# the `fxn` text found in the file, so anything else is refused.
supported_fxn <- "function(x) BPCells::open_matrix_dir(dir = x)"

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
  children <- list.dirs(dir, recursive = FALSE, full.names = TRUE)
  is_matrix_dir <- vapply(children, function(d) {
    all(file.exists(file.path(d, c("storage_order", "version"))))
  }, NA)
  if (!any(is_matrix_dir)) {
    return(paste0("the resource contains no BPCells matrix directory; ",
                  "only disk-backed objects are supported"))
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
    return(paste0("'", src, "': ", paste(problems, collapse = "; ")))
  }
  TRUE
}

# open -------------------------------------------------------------------

open_seurat_resource <- function(descriptor, paths, context) {
  missing <- missing_dependencies()
  if (length(missing)) {
    seurat_abort(
      paste0("Package(s) ", paste0("'", missing, "'", collapse = ", "),
             " required to open Seurat resources are not installed. ",
             "See the projectData.Seurat README for installation."),
      "projectData.Seurat_dependency_error"
    )
  }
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
                        "': ", paste(problems, collapse = "; ")),
                 "projectData.Seurat_resource_error")
  }

  object <- readRDS(file.path(res_dir, resource_rds))
  if (!methods::is(object, "Seurat")) {
    seurat_abort(paste0("'", resource_rds, "' of resource '", descriptor$resource,
                        "' is not a Seurat object."),
                 "projectData.Seurat_resource_error")
  }
  cache <- checked_layer_cache(object, res_dir, descriptor$resource)

  # LoadSeuratRds() resolves cached relative paths against getwd(); pointing
  # them at the resource in memory avoids both a cwd change and a disk write.
  cache$path <- file.path(res_dir, cache$path)
  methods::slot(object, "tools")[[cache_slot]] <- cache
  con <- rawConnection(serialize(object, NULL))
  on.exit(close(con), add = TRUE)
  rm(object)

  load_warnings <- character()
  restored <- withCallingHandlers(
    SeuratObject::LoadSeuratRds(con),
    warning = function(w) {
      load_warnings <<- c(load_warnings, conditionMessage(w))
    }
  )
  verify_layers(restored, cache, descriptor$resource, load_warnings)
  stats::setNames(list(restored), object_name)
}

# Validates the layer cache SaveSeuratRds() stored, and that every layer
# directory it names exists inside the resource. Returns the cache with its
# original relative paths.
checked_layer_cache <- function(object, res_dir, resource) {
  fail <- function(...) {
    seurat_abort(paste0("Cannot open Seurat resource '", resource, "': ", ...),
                 "projectData.Seurat_resource_error")
  }
  tools <- methods::slot(object, "tools")
  cache <- tools[[cache_slot]]
  misnamed <- grep(paste0("[^A-Za-z]", cache_slot, "$"), names(tools), value = TRUE)
  if (is.null(cache) && length(misnamed)) {
    fail("the layer cache is stored under the key '", misnamed[1], "', which ",
         "SeuratObject::LoadSeuratRds() ignores (it would return the object ",
         "without its disk-backed layers and no warning). SaveSeuratRds() must ",
         "be called unqualified, not as SeuratObject::SaveSeuratRds().")
  }
  if (!is.data.frame(cache) || !all(cache_columns %in% names(cache)) ||
      !nrow(cache)) {
    fail("the object has no disk-backed layer cache; it was not written by ",
         "SeuratObject::SaveSeuratRds() from a BPCells-backed object.")
  }
  cache <- cache[, cache_columns, drop = FALSE]
  if (!all(vapply(cache, is.character, NA)) || anyNA(cache) ||
      !all(nzchar(unlist(cache)))) {
    fail("the layer cache has missing or non-character values.")
  }
  unsupported <- unique(cache$fxn[cache$fxn != supported_fxn |
                                    cache$pkg != "BPCells"])
  if (length(unsupported)) {
    fail("unsupported layer storage (only BPCells directory matrices are ",
         "supported): ", paste(unsupported, collapse = "; "))
  }
  if (anyDuplicated(cache[c("assay", "layer")])) {
    fail("the layer cache lists the same assay and layer more than once.")
  }
  assays <- SeuratObject::Assays(object)
  unknown <- setdiff(cache$assay, assays)
  if (length(unknown)) {
    fail("the layer cache refers to assay(s) missing from the object: ",
         paste(unknown, collapse = ", "))
  }
  bad <- cache$path[!is_plain_relative(cache$path) | grepl(",", cache$path, fixed = TRUE)]
  if (length(bad)) {
    fail("layer path(s) are not plain relative paths inside the resource: ",
         paste(bad, collapse = ", "))
  }
  full <- file.path(res_dir, cache$path)
  gone <- !dir.exists(full)
  if (any(gone)) {
    fail("missing layer directory for ",
         paste0(cache$assay[gone], "/", cache$layer[gone], " (", cache$path[gone], ")",
                collapse = ", "))
  }
  if (!all(is_inside(full, res_dir))) {
    fail("layer path(s) resolve outside the resource directory: ",
         paste(cache$path[!is_inside(full, res_dir)], collapse = ", "))
  }
  cache
}

# Every cached layer must be back, as a BPCells matrix. LoadSeuratRds() can
# return an object without them and only warn.
verify_layers <- function(restored, cache, resource, load_warnings) {
  have <- vapply(seq_len(nrow(cache)), function(i) {
    assay <- restored[[cache$assay[i]]]
    cache$layer[i] %in% SeuratObject::Layers(assay) &&
      methods::is(SeuratObject::LayerData(assay, layer = cache$layer[i]),
                  "IterableMatrix")
  }, NA)
  if (!all(have)) {
    seurat_abort(
      paste0("Seurat resource '", resource, "' was not restored completely; ",
             "missing layer(s): ",
             paste0(cache$assay[!have], "/", cache$layer[!have], collapse = ", "),
             if (length(load_warnings)) {
               paste0(". SeuratObject reported: ",
                      paste(unique(load_warnings), collapse = "; "))
             }),
      "projectData.Seurat_restore_error"
    )
  }
  invisible(TRUE)
}
