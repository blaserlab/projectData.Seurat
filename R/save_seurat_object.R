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
#' Nothing is written to the working directory (unless `package_dir` is it),
#' `R/data.R` is never edited, and neither `object` nor its backing directories
#' are modified.
#'
#' @section Side effects:
#' Under `package_dir` only: creates `inst/extdata/<name>/` (backing copies and
#' `object.rds`), `data/<name>.rda` and the manifest entry, creates the
#' `inst/` and `data/` directories if they do not exist, and creates and removes
#' a hidden `.projectData.Seurat-stage-*` directory. With `overwrite = TRUE` it
#' replaces the previous resource and placeholder, and may remove stale manifest
#' entries of this loader. It prints a short message summarizing what was written
#' and whether `R/data.R` lacks a topic for `name`. Calling it again with the
#' same arguments and `overwrite = TRUE` leaves the package in the same state
#' (without `overwrite` it is refused, with class `projectData.Seurat_exists`).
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
#' offending assay and layer: leaves other than `MatrixDir`
#' (HDF5, anndata, BPCells in-memory matrices, ...), `DelayedArray` and other matrix classes, BPCells
#' matrices inside a v3 `Assay`, spatial images, backing directories that do not
#' exist or are not BPCells directories, nested backing directories, and
#' BPCells or `DelayedArray` matrices hidden outside the assay layers (in the
#' `misc`, `tools` or `commands` of the object, or the `misc` of an assay or
#' reduction), which would be stored with the author's paths and dangle after
#' installation. An object that is not disk-backed at all is refused too;
#' ordinary in-memory objects belong in an ordinary `.rda` dataset. Backing
#' directories inside the resource being replaced are also refused, since
#' replacing it would delete them under the object.
#'
#' Not examined: file paths held as plain text anywhere in the object (they
#' cannot be told from other strings), and anything in a slot other than those
#' listed. Such strings are stored as they are and are not rewritten.
#'
#' @section Filesystem containment:
#' The backing directories named by the object are the *external sources being
#' imported*; they are read, never written, moved or deleted. A source
#' directory may itself be reached through a symbolic link (it is judged by its
#' resolved location), but **inside it** only regular files are accepted: any
#' symbolic link (to the inside, the outside, or nowhere) and any nested
#' directory is refused. This is deliberate: copying follows links, so a link
#' would put a file from elsewhere into the resource. Entries are examined when
#' the object is inventoried, again immediately before each copy, and the
#' copies are examined afterwards. A source that contains the package being
#' written to is refused. Destinations are plain `bpcells/<id>` names generated
#' from assay and layer names and must resolve inside the staged resource; all
#' writing happens in a hidden stage directory in the package root. FIFOs and
#' device files cannot be recognized from base R and are not detected.
#'
#' @section Verification before committing:
#' The staged resource is checked, and nothing is committed on failure. Three
#' kinds of check are made, and they are not equally strong:
#'
#' * **Structural**: the loader's `validate` passes; the resource contains only
#'   `object.rds`, `backing.dcf` and one directory per physical store; file
#'   names and **sizes** equal the originals; the originals' file names, sizes
#'   and times are unchanged; the resource opens through the loader without
#'   writing; cells, metadata, assays, reductions, layer names, classes,
#'   dimensions and dimnames are equal.
#' * **Numerical**: values are compared through the restored object. A layer of
#'   at most 1e6 entries is compared completely; a larger one by four columns
#'   spread across it, so a large matrix is never read in full. The result
#'   (`"complete"` or `"sampled (4 of N columns)"`) is returned per layer in
#'   `layers$values_compared`. A sample is not a proof about unsampled columns.
#' * **Operation graph**: the BPCells operation graph of every layer is compared
#'   as plain nested values (every node's class and slots, i.e. operations and
#'   their parameters, dimnames, flags) with the leaf directories left out, plus
#'   the lines of the print method; which physical store every leaf uses is
#'   compared separately, so sharing is covered. This uses generic S4
#'   introspection, not BPCells internals, but it is a comparison of two
#'   representations of the same package version, not a formal equivalence of
#'   computations.
#'
#' File **checksums are not computed** or stored. Hashing every backing matrix
#' on each save and each load would cost a full read of data that is meant to
#' stay on disk, and the copies are made by the operating system's file copy,
#' with sizes verified. Authors who need byte-level assurance can compare trees
#' themselves (for example with `tools::md5sum()`); `R CMD build` and installation
#' do not alter file contents.
#'
#' @section Overwriting, failure and the manifest:
#' Existing targets are replaced only with `overwrite = TRUE`, and only if this
#' package can show that it owns them. A directory that merely contains an
#' `object.rds` or a `backing.dcf` is *not* owned. A resource directory is owned
#' when it is empty, or its content is exactly `object.rds`, `backing.dcf` and
#' `bpcells/<id>/` directories (no symbolic links, nothing else), any manifest
#' entry for the name belongs to this loader and agrees with it (Source
#' `extdata/<name>`, Objects `<name>`), and either
#'
#' * it passes the loader's validation (a complete resource), or
#' * it is damaged but at least two independent pieces of evidence remain: a
#'   structurally valid `backing.dcf`, a manifest entry of this loader, a
#'   recognized placeholder.
#'
#' Anything else (one piece of evidence, a manifest entry owned by another
#' loader or disagreeing with the directory, unexpected content, a symbolic link
#' or file where the directory should be) is an error of class
#' `projectData.Seurat_not_owned` that says why, and nothing is written. A
#' `data/<name>.rda` is replaced only if it holds a placeholder written by this
#' package; one holding anything else is never replaced. There is no `force`
#' option. A name used by another loader, or declared as an object by another
#' resource, is an error. The manifest is reconciled as by
#' [write_seurat_manifest()].
#'
#' New files are created in a hidden `.projectData.Seurat-stage-*` directory in
#' the package root, then renamed into place with the previous files kept in
#' the stage's `backup/` directory; if any step fails, or R is interrupted, the
#' new files are removed and the old ones moved back, and the stage is deleted.
#' If restoring fails too, the stage is **kept** and the error gives the exact
#' location of the backups. Backing files of the author's objects are never
#' deleted; after a successful overwrite the *previous resource* is deleted, so
#' an object still reading from it (only possible from the source tree) stops
#' working. This is not a filesystem transaction: renames are atomic one at a
#' time, but the set of them is not, and the manifest is written last by
#' projectData. If the R process is killed (or the machine loses power) during
#' the commit, the package can be left with the stage directory, and possibly
#' with some old files in `backup/` and some new ones in place. The stage is
#' safe to delete once the package is in the state you want; it holds the
#' previous files when a commit was cut short.
#'
#' @section Documentation:
#' Document the dataset with a roxygen2 block in `R/data.R` ending in the quoted
#' name. This function only tells you when no such topic is found.
#'
#' @section Conditions:
#' Every error has a class, so it can be handled with `tryCatch()`. Besides
#' `"error"`, the classes are:
#'
#' | Class | Raised when |
#' |---|---|
#' | `projectData.Seurat_package_dir_error` | `package_dir` is not an existing package source directory, or is not writable |
#' | `projectData.Seurat_dependency_error` | SeuratObject or BPCells is missing or incompatible |
#' | `projectData.Seurat_unsupported_storage` | the object holds storage that is refused (see above) |
#' | `projectData.Seurat_backing_in_target` | the object's backing lies inside the resource being replaced |
#' | `projectData.Seurat_exists` | the name exists and `overwrite = FALSE` |
#' | `projectData.Seurat_not_owned` | the existing resource or placeholder cannot be shown to be this package's |
#' | `projectData.Seurat_conflict` | the name is used by another loader's manifest entry |
#' | `projectData.Seurat_manifest_error` | the existing manifest is unreadable or invalid |
#' | `projectData.Seurat_verification_error` | the staged copy failed verification, or an original changed while saving |
#'
#' Errors other than `projectData.Seurat_package_dir_error` also inherit
#' `projectData.Seurat_save_error`. They are raised before anything is written,
#' or after the previous state has been restored; if restoring fails too, the
#' message names the directory holding the previous files (see above).
#'
#' @param object A Seurat object with at least one BPCells directory-backed layer.
#' @param name A single syntactically valid R name, not starting with a dot. It
#'   names the resource directory, the placeholder, the manifest resource and
#'   the object that [projectData::data_attach()] provides.
#' @param package_dir Root of an existing R package *source* directory.
#' @param overwrite Replace an existing saved dataset and its placeholder?
#' @return Invisibly, a list with `name`, `package`, `directory`, `placeholder`,
#'   `manifest`, `manifest_status`, `replaced`, `removed_stale`, `layers` (one
#'   row per layer: `assay`, `layer`, `kind`, `n_stores`, `stores`,
#'   `values_compared`) and
#'   `backing` (one row per physical store: `id`, `source`, `path`, `files`,
#'   `bytes`, `layers`).
#' @examples
#' \dontrun{
#' save_seurat_object(seu, "seu_main", package_dir = ".")
#' }
#' @seealso [write_seurat_manifest()], [seurat_storage_report()], [projectData_loaders()];
#'   `vignette("authoring-seurat-data", package = "projectData.Seurat")`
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
  assert_stack("save", function(message, class) fail(message, class = class))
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

  target <- check_save_targets(root, name, overwrite, fail, manifest = manifest_path(root))

  inv <- inventory_backing(object)
  # A store that contains the package being written would be copied into itself.
  around <- inv$stores$path[vapply(inv$stores$path, function(p) is_inside(root, p), NA)]
  if (length(around)) {
    inv$problems <- c(inv$problems, paste0(
      "backing directory contains the package directory being written to: ", around))
  }
  if (length(inv$problems)) {
    fail("Cannot save Seurat object '", name, "':\n",
         paste0("  - ", inv$problems, collapse = "\n"),
         "\n\nThe storage model of an object is never changed silently: unsupported ",
         "representations are refused, not converted. Nothing was written.\n",
         "To fix: keep BPCells directory matrices (see BPCells::write_matrix_dir()) and ",
         "ordinary R matrices, and remove spatial images, HDF5 or ",
         "DelayedArray matrices and BPCells matrices stored in `misc`, `tools` or `commands`. ",
         "A fully in-memory object needs no adapter: ship it as an ordinary .rda dataset. ",
         "See the troubleshooting table in the projectData.Seurat README.",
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
  made <- suppressWarnings(c(
    dir.create(file.path(staged_resource, backing_dir), recursive = TRUE),
    dir.create(file.path(stage, "data")),
    dir.create(file.path(stage, "backup"))
  ))
  if (!all(made)) {
    fail("Cannot write to the package directory '", root, "' (could not create a staging ",
         "directory in it). Check that you have write permission there and that the disk is ",
         "not full. Nothing was written.", class = "projectData.Seurat_package_dir_error")
  }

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

  coverage <- verify_staged_resource(object, inv, stage, name, fail)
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

  # From here until the commit reports back, the stage may hold the only copy
  # of the previous files, so it is kept whatever happens (an interrupt included).
  keep_stage <- TRUE
  outcome <- commit_staged_resource(
    root = root, stage = stage, name = name, manifest = manifest,
    staged_resource = staged_resource, staged_placeholder = staged_placeholder,
    old_resource = target$resource, old_placeholders = target$placeholders
  )
  keep_stage <- !is.null(outcome$error) && !isTRUE(outcome$restored)
  if (!is.null(outcome$error)) {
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
  layers$values_compared <- unname(coverage[paste0(layers$assay, "/", layers$layer)])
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
# Entries are examined again immediately before copying (file.copy() follows
# symbolic links, so a link must never reach it), the destination must resolve
# inside the staged resource, and the copy is examined afterwards.
copy_stores <- function(stores, staged_resource, fail) {
  for (i in seq_len(nrow(stores))) {
    to <- file.path(staged_resource, stores$rel[i])
    if (!is_plain_relative(stores$rel[i]) || !identical(dirname(stores$rel[i]), backing_dir) ||
        !is_inside(to, staged_resource)) {
      fail("Internal error: backing destination '", stores$rel[i],
           "' is outside the staged resource; nothing was written.")
    }
    problems <- store_entry_problems(stores$path[i])
    if (length(problems)) {
      fail("Cannot copy backing directory:\n", paste0("  - ", problems, collapse = "\n"),
           "\nNothing was written.", class = "projectData.Seurat_unsupported_storage")
    }
    dir.create(to)
    from <- list.files(stores$path[i], all.files = TRUE, no.. = TRUE, full.names = TRUE)
    ok <- file.copy(from, to, recursive = FALSE, copy.mode = FALSE, copy.date = TRUE)
    if (!all(ok)) {
      fail("Copying '", stores$path[i], "' failed; nothing was written.")
    }
    problems <- store_entry_problems(to)
    if (length(problems)) {
      fail("The staged copy of '", stores$path[i], "' is not clean (", paste(problems, collapse = "; "),
           "); nothing was written.", class = "projectData.Seurat_verification_error")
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
  coverage <- list()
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
        coverage[[where]] <- "complete (identical)"
        next
      }
      if (!identical(dim(o), dim(n)) || !identical(dimnames(o), dimnames(n))) {
        bad(where, ": dimensions or dimnames changed")
      }
      if (!identical(operation_graph(o), operation_graph(n)) ||
          !identical(operation_signature(o), operation_signature(n))) {
        bad(where, ": the lazy operation graph changed")
      }
      expected <- file.path(normalizePath(resource_dir, winslash = "/"), backing_dir,
                            inv$stores$id[match(classify_layer(o)$dirs, inv$stores$path)])
      got <- classify_layer(n)$dirs
      if (!identical(unname(got), unname(expected))) {
        bad(where, ": backing relationships changed (different stores or sharing)")
      }
      used <- union(used, got)
      vo <- sample_values(o)
      vn <- sample_values(n)
      if (!isTRUE(all.equal(vo, vn, check.attributes = FALSE)) ||
          !identical(dimnames(vo), dimnames(vn))) {
        bad(where, ": compared values differ")
      }
      coverage[[where]] <- attr(vo, "coverage")
    }
  }
  if (length(used) != nrow(inv$stores)) {
    bad("the restored layers use ", length(used), " physical store(s); expected ",
        nrow(inv$stores))
  }
  invisible(unlist(coverage))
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
