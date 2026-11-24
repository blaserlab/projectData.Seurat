#' Save a disk-backed Seurat object into a data package source tree
#'
#' `save_seurat_object()` is a **package-authoring** operation. One call writes
#' everything a data package needs to ship a Seurat object whose layers are
#' backed by BPCells directories, so that [projectData::data_attach()] opens it
#' through the `projectData.Seurat::seurat` loader:
#'
#' ```
#' my.datapkg/
#' |-- data/<name>.rda                  placeholder (written here)
#' `-- inst/
#'     |-- extdata/<name>/
#'     |   |-- object.rds               the Seurat object (written here)
#'     |   |-- backing.dcf              index of the backing directories
#'     |   `-- bpcells/<id>/            one copy of each physical matrix
#'     `-- projectData/manifest.dcf     entry for <name> (created or updated)
#' ```
#'
#' Nothing is written to the working directory, `R/data.R` is never edited, and
#' neither `object` nor its backing directories are modified.
#'
#' @section Storage is preserved, never converted:
#' In current Seurat, layers are not separate matrices. `data` is usually a
#' *lazy* BPCells chain (scale, log1p, row selection, ...) over the same
#' directory as `counts`, and `scale.data` can be another chain on top. So the
#' unit of storage is the **physical backing directory**, found through
#' `BPCells::all_matrix_inputs()` (the leaves of each operation graph), not the
#' layer, and a layer's top-level class does not show whether it is on disk.
#'
#' * Every distinct directory is copied **once**, however many layers use it.
#' * The operation graph of each layer is kept: only the directory of each leaf
#'   is retargeted, to a path relative to the resource, with BPCells'
#'   `all_matrix_inputs<-`. Layers that shared a directory still share it.
#' * In-memory layers (R matrices, or BPCells graphs over in-memory leaves) are
#'   stored inside `object.rds` as they are.
#' * No lazy operation is ever evaluated, no matrix is densified or converted,
#'   and nothing is normalized or scaled.
#'
#' `SeuratObject::SaveSeuratRds()` is deliberately **not** used: it records one
#' (path, reopen-as-plain-matrix) pair per layer, so a lazy `data` layer comes
#' back as the raw counts, with no warning (verified; see `AGENTS.md`). The
#' object is written with `saveRDS()`, which is the last step of
#' `SaveSeuratRds()` too.
#'
#' @section What is accepted, and what is refused before writing:
#' At least one layer must be backed by a BPCells `MatrixDir`. Refused, with an
#' error of class `projectData.Seurat_unsupported_storage` listing every
#' offending assay and layer: leaves other than `MatrixDir` and `MatrixMem`
#' (HDF5, anndata, ...), `DelayedArray` and other matrix classes, BPCells
#' matrices inside a v3 `Assay`, spatial images, nested backing directories, and
#' backing directories that do not exist or are not BPCells directories. An
#' object that is not disk-backed at all is refused too; ordinary in-memory
#' objects belong in an ordinary `.rda` dataset. Backing directories inside the
#' resource being replaced are also refused, since replacing it would delete
#' them under the object.
#'
#' @section Verification before committing:
#' The staged resource is checked, and nothing is committed on failure: it passes
#' the loader's `validate`; it contains only `object.rds`, `backing.dcf` and one
#' directory per physical store, with file names and sizes identical to the
#' originals; the originals' file sizes and times are unchanged; it opens
#' through the loader without writing to the resource; and every layer comes
#' back with the same class, dimensions, dimnames, queued operations, sampled
#' values and backing relationships (which store each leaf uses), with
#' in-memory layers, metadata and cells unchanged.
#'
#' @section Overwriting, failure and the manifest:
#' Existing targets are replaced only with `overwrite = TRUE`, and then only a
#' resource directory written in this layout and a placeholder written by this
#' package; a `data/<name>.rda` holding anything else is never replaced. A name
#' used by another loader, or declared as an object by another resource, is an
#' error. The manifest is reconciled as by [write_seurat_manifest()]. New files
#' are created in a hidden `.projectData.Seurat-stage-*` directory in the package
#' root, then renamed into place with the previous files kept aside; if a step
#' fails, the new files are removed and the old ones moved back. This is not a
#' filesystem transaction: a crash of R can leave the staging directory behind
#' (it is safe to delete, and holds the previous files if a rollback failed).
#'
#' @section Documentation:
#' Document the dataset with a roxygen2 block in `R/data.R` ending in the quoted
#' name. This function only tells you when no such topic is found.
#'
#' @param object A Seurat object with at least one BPCells directory-backed layer.
#' @param name A single syntactically valid R name, not starting with a dot. It
#'   names the resource directory, the placeholder, the manifest resource and
#'   the object that [projectData::data_attach()] provides.
#' @param package_dir Root of an existing R package *source* directory.
#' @param overwrite Replace an existing saved dataset and its placeholder?
#' @return Invisibly, a list with `name`, `package`, `directory`, `placeholder`,
#'   `manifest`, `manifest_status`, `replaced`, `removed_stale`, `layers` (one
#'   row per layer: `assay`, `layer`, `kind`, `n_stores`, `stores`) and
#'   `backing` (one row per physical store: `id`, `source`, `path`, `files`,
#'   `bytes`, `layers`).
#' @examples
#' \dontrun{
#' save_seurat_object(seu, "seu_main", package_dir = ".")
#' }
#' @seealso [write_seurat_manifest()], [projectData_loaders()]
#' @export
save_seurat_object <- function(object, name, package_dir = ".", overwrite = FALSE) {
  call <- sys.call()
  fail <- function(..., class = NULL) {
    stop(structure(
      class = c(class, "projectData.Seurat_save_error", "error", "condition"),
      list(message = paste0(...), call = call)
    ))
  }

  # 1. Validate everything before writing anything ----------------------
  missing <- missing_dependencies(c("SeuratObject", "BPCells"))
  if (length(missing)) {
    fail("Package(s) ", paste0("'", missing, "'", collapse = ", "),
         " required to save a Seurat object are not installed.",
         class = "projectData.Seurat_dependency_error")
  }
  if (!methods::is(object, "Seurat")) {
    fail("`object` must be a Seurat object.")
  }
  if (!is_scalar_string(name) || !identical(make.names(name), name) || startsWith(name, ".")) {
    fail("`name` must be a single syntactically valid R object name that does not ",
         "start with a dot; got ", encodeString(format(name)[1L], quote = "'"), ".")
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    fail("`overwrite` must be TRUE or FALSE.")
  }
  root <- check_package_source(package_dir, call = call)
  package <- unname(read.dcf(file.path(root, "DESCRIPTION"), fields = "Package")[1L, 1L])

  target <- check_save_targets(root, name, overwrite, fail)

  inv <- inventory_backing(object)
  if (length(inv$problems)) {
    fail("Cannot save Seurat object '", name, "':\n",
         paste0("  - ", inv$problems, collapse = "\n"),
         "\n\nThe storage model of an object is never changed silently: lazy or ",
         "unsupported representations are refused, not converted. Nothing was written.",
         class = "projectData.Seurat_unsupported_storage")
  }
  dest <- file.path(root, "inst", "extdata", name)
  if (dir.exists(dest)) {
    under_target <- inv$stores$path[is_inside(inv$stores$path, dest)]
    if (length(under_target)) {
      fail("The object is backed by directories inside the resource being replaced (",
           paste(under_target, collapse = ", "), "); replacing it would delete them. ",
           "Nothing was written.", class = "projectData.Seurat_backing_in_target")
    }
  }

  manifest <- manifest_path(root)
  found <- discover_seurat_resources(root)
  found <- rbind(found[found$resource != name, , drop = FALSE], data.frame(
    resource = name, status = "discovered", reason = NA_character_,
    source = paste0("extdata/", name), path = NA_character_,
    placeholder = NA_character_, stringsAsFactors = FALSE
  ))
  plan <- reconcile_manifest(root, manifest, found, write = FALSE)$plan
  own <- plan$report[plan$report$resource == name & plan$report$status == "conflict", ,
                     drop = FALSE]
  if (nrow(own)) {
    fail("Cannot register '", name, "' in the manifest: ", own$detail,
         ". Nothing was written.", class = "projectData.Seurat_conflict")
  }
  tryCatch(
    with_loader_registered(check_unrelated_entries(plan, root)),
    projectData.Seurat_manifest_error = function(e) {
      fail(conditionMessage(e), class = "projectData.Seurat_manifest_error")
    }
  )

  # 2. Stage, verify, then commit ---------------------------------------
  stage <- tempfile(".projectData.Seurat-stage-", tmpdir = root)
  keep_stage <- FALSE
  on.exit(if (!keep_stage) unlink(stage, recursive = TRUE), add = TRUE)
  staged_resource <- file.path(stage, "inst", "extdata", name)
  dir.create(file.path(staged_resource, backing_dir), recursive = TRUE)
  dir.create(file.path(stage, "data"))
  dir.create(file.path(stage, "backup"))

  originals_before <- lapply(inv$stores$path, snapshot_tree)
  copy_stores(inv$stores, staged_resource, fail)

  rel_for <- stats::setNames(inv$stores$rel, inv$stores$path)
  staged <- map_bpcells_layers(object, function(m, assay, layer) {
    retarget_leaves(m, function(leaf) {
      leaf@dir <- rel_for[[normalizePath(leaf@dir, winslash = "/", mustWork = TRUE)]]
      leaf
    })
  })
  staged <- drop_save_cache(staged)
  saveRDS(staged, file.path(staged_resource, resource_rds))
  write_backing_sidecar(file.path(staged_resource, backing_sidecar), inv$stores$rel)

  verify_staged_resource(object, inv, stage, name, fail)
  if (!identical(originals_before, lapply(inv$stores$path, snapshot_tree))) {
    fail("An original backing directory changed while saving; nothing was committed.",
         class = "projectData.Seurat_verification_error")
  }

  staged_placeholder <- file.path(stage, "data", paste0(name, ".rda"))
  write_placeholder(staged_placeholder, name, package)
  info <- inspect_rda(staged_placeholder)
  if (!isTRUE(info$readable) || !is_recognized_placeholder(info, name)) {
    fail("Internal error: the generated placeholder is not recognized; nothing was written.")
  }

  outcome <- commit_staged_resource(
    root = root, stage = stage, name = name, manifest = manifest,
    staged_resource = staged_resource, staged_placeholder = staged_placeholder,
    old_resource = target$resource, old_placeholders = target$placeholders
  )
  if (!is.null(outcome$error)) {
    keep_stage <- !isTRUE(outcome$restored)
    fail("Saving '", name, "' failed while writing to the package: ",
         conditionMessage(outcome$error), "\n",
         if (outcome$restored) {
           "The previous files were restored."
         } else {
           paste0("Restoring the previous files also failed; they are kept in '",
                  file.path(stage, "backup"), "'.")
         })
  }

  report_manifest_changes(outcome$plan, outcome$written, warn = FALSE, except = name)
  report_save(root, name, package, outcome$manifest_status, target$replaced, inv)
  layers <- inv$layers
  layers$stores <- vapply(layers$stores, function(s) {
    paste(inv$stores$id[match(s, inv$stores$path)], collapse = ", ")
  }, "")
  backing <- data.frame(
    id = inv$stores$id, source = inv$stores$path, path = inv$stores$rel,
    files = inv$stores$files, bytes = inv$stores$bytes,
    layers = vapply(inv$stores$layers, paste, "", collapse = ", "), stringsAsFactors = FALSE
  )
  invisible(list(
    name = name,
    package = package,
    directory = file.path(root, "inst", "extdata", name),
    placeholder = file.path(root, "data", paste0(name, ".rda")),
    manifest = manifest,
    manifest_status = outcome$manifest_status,
    replaced = target$replaced,
    removed_stale = outcome$plan$report$resource[outcome$plan$report$status == "removed"],
    layers = layers,
    backing = backing
  ))
}

# File names, sizes and modification times: enough to notice that something
# was written, moved or removed, without reading contents.
snapshot_tree <- function(dir) {
  files <- sort(list.files(dir, recursive = TRUE, all.files = TRUE, no.. = TRUE))
  info <- file.info(file.path(dir, files), extra_cols = FALSE)
  data.frame(file = files, size = info$size, mtime = as.numeric(info$mtime),
             stringsAsFactors = FALSE)
}

# Copies each physical store exactly once. Modes are not copied, so a
# read-only original does not make the staged copy impossible to remove.
copy_stores <- function(stores, staged_resource, fail) {
  for (i in seq_len(nrow(stores))) {
    to <- file.path(staged_resource, stores$rel[i])
    dir.create(to)
    from <- list.files(stores$path[i], all.files = TRUE, no.. = TRUE, full.names = TRUE)
    ok <- file.copy(from, to, recursive = TRUE, copy.mode = FALSE, copy.date = TRUE)
    if (!all(ok)) {
      fail("Copying '", stores$path[i], "' failed; nothing was written.")
    }
  }
  invisible()
}

# Checks the staged resource against the original object; see the roxygen
# section "Verification before committing". Errors (never warns) on any mismatch.
verify_staged_resource <- function(object, inv, stage, name, fail) {
  bad <- function(...) {
    fail("The staged resource for '", name, "' failed verification, so nothing was ",
         "written: ", ..., class = "projectData.Seurat_verification_error")
  }
  resource_dir <- file.path(stage, "inst", "extdata", name)
  descriptor <- list(resource = name, source = paste0("extdata/", name), objects = name)
  verdict <- validate_seurat_resource(descriptor, file.path(stage, "inst"), list())
  if (!isTRUE(verdict)) bad(verdict)

  # Physical layout: exactly the expected files, one directory per store, with
  # the same file names and sizes as the originals (no extra or missing copy).
  present <- list.files(resource_dir, all.files = TRUE, no.. = TRUE)
  if (!setequal(present, c(resource_rds, backing_sidecar, backing_dir))) {
    bad("unexpected content in the resource directory: ", paste(present, collapse = ", "))
  }
  if (!setequal(list.files(file.path(resource_dir, backing_dir)), inv$stores$id)) {
    bad("the backing directories do not match the physical stores of the object")
  }
  for (i in seq_len(nrow(inv$stores))) {
    if (!identical(store_files(file.path(resource_dir, inv$stores$rel[i])),
                   inv$file_sizes[[inv$stores$path[i]]])) {
      bad("backing store '", inv$stores$id[i], "' differs in file names or sizes from ",
          inv$stores$path[i])
    }
  }

  # Portability: opens through the loader, writing nothing into the resource.
  tree_before <- snapshot_tree(resource_dir)
  restored <- open_seurat_resource(
    descriptor, list(root = file.path(stage, "inst"), source = resource_dir, work_dir = NULL),
    list()
  )[[name]]
  if (!identical(tree_before, snapshot_tree(resource_dir))) {
    bad("opening the resource changed files inside it")
  }

  if (!identical(colnames(object), colnames(restored)) ||
      !isTRUE(all.equal(object[[]], restored[[]])) ||
      !identical(SeuratObject::Assays(object), SeuratObject::Assays(restored)) ||
      !identical(SeuratObject::Reductions(object), SeuratObject::Reductions(restored)) ||
      !all(vapply(SeuratObject::Assays(object), function(a) {
        identical(rownames(object[[a]]), rownames(restored[[a]])) &&
          identical(colnames(object[[a]]), colnames(restored[[a]]))
      }, NA))) {
    bad("cells, metadata, assays or reductions differ after restoring")
  }
  used <- character()
  for (assay in SeuratObject::Assays(object)) {
    o_layers <- assay_layers(object[[assay]])
    n_layers <- assay_layers(restored[[assay]])
    if (!identical(names(o_layers), names(n_layers))) {
      bad("layers of assay '", assay, "' differ after restoring")
    }
    for (lyr in names(o_layers)) {
      o <- o_layers[[lyr]]
      n <- n_layers[[lyr]]
      where <- paste0(assay, "/", lyr)
      if (!identical(class(o)[1L], class(n)[1L])) bad(where, ": class changed")
      if (!methods::is(o, "IterableMatrix")) {
        if (!identical(o, n)) bad(where, ": in-memory layer changed")
        next
      }
      if (!identical(dim(o), dim(n)) || !identical(dimnames(o), dimnames(n))) {
        bad(where, ": dimensions or dimnames changed")
      }
      if (!identical(operation_signature(o), operation_signature(n))) {
        bad(where, ": the lazy operation graph changed")
      }
      expected <- file.path(normalizePath(resource_dir, winslash = "/"), backing_dir,
                            inv$stores$id[match(classify_layer(o)$dirs, inv$stores$path)])
      got <- classify_layer(n)$dirs
      if (!identical(unname(got), unname(expected))) {
        bad(where, ": backing relationships changed (different stores or sharing)")
      }
      used <- union(used, got)
      if (!isTRUE(all.equal(sample_values(o), sample_values(n)))) {
        bad(where, ": sampled values differ")
      }
    }
  }
  if (length(used) != nrow(inv$stores)) {
    bad("the restored layers use ", length(used), " physical store(s); expected ",
        nrow(inv$stores))
  }
  invisible(TRUE)
}

report_save <- function(root, name, package, manifest_status, replaced, inv) {
  message(
    if (replaced) "Replaced" else "Saved", " Seurat object '", name, "':\n",
    "  inst/extdata/", name, "/ (", nrow(inv$stores), " backing director",
    if (nrow(inv$stores) == 1L) "y" else "ies", ", ",
    format(sum(inv$stores$bytes), big.mark = ","), " bytes, each copied once)\n",
    "  data/", name, ".rda (placeholder)\n",
    "  inst/projectData/manifest.dcf (", manifest_status, ")"
  )
  r_files <- list.files(file.path(root, "R"), pattern = "\\.[Rr]$", full.names = TRUE)
  documented <- any(vapply(r_files, function(f) {
    any(grepl(paste0("^\\s*[\"'`]", name, "[\"'`]\\s*$"), readLines(f, warn = FALSE)))
  }, NA))
  if (!documented) {
    message("No documentation topic for '", name, "' found in R/. Add a roxygen2 block ",
            "ending in \"", name, "\" (usually in R/data.R) and run devtools::document().")
  }
  invisible()
}
