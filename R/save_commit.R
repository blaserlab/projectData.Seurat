# Staging commit and target checks, shared in behavior with projectData.monocle3.

# The only renaming primitive of the commit, so that tests can inject failures.
move_path <- function(from, to) {
  suppressWarnings(file.rename(from, to))
}

# Moves the staged files into the package, keeping the previous ones aside
# until the manifest is written. Returns `error = NULL` on success; otherwise
# the error, and whether the previous state was restored.
commit_staged_resource <- function(root, stage, name, manifest, staged_resource,
                                   staged_placeholder, old_resource, old_placeholders) {
  dest_resource <- file.path(root, "inst", "extdata", name)
  dest_placeholder <- file.path(root, "data", paste0(name, ".rda"))
  moved <- list()
  placed <- character()
  made_dirs <- character()

  ensure_dir <- function(dir) {
    missing <- character()
    while (!dir.exists(dir) && nchar(dir) > nchar(root)) {
      missing <- c(dir, missing)
      dir <- dirname(dir)
    }
    if (length(missing)) {
      dir.create(missing[length(missing)], recursive = TRUE)
      made_dirs <<- c(made_dirs, missing)
    }
  }
  move <- function(from, to) {
    if (!isTRUE(move_path(from, to))) {
      stop("could not move '", from, "' to '", to, "'", call. = FALSE)
    }
  }
  restore <- function() {
    for (path in rev(placed)) unlink(path, recursive = TRUE)
    ok <- TRUE
    for (m in rev(moved)) ok <- isTRUE(move_path(m$to, m$from)) && ok
    for (dir in rev(made_dirs)) {
      if (dir.exists(dir) && !length(list.files(dir, all.files = TRUE, no.. = TRUE))) {
        unlink(dir, recursive = TRUE)
      }
    }
    ok
  }

  # An interrupt is handled like an error: the previous files are put back
  # before control leaves, instead of being left in the stage.
  status <- tryCatch({
    ensure_dir(dirname(dest_resource))
    ensure_dir(dirname(dest_placeholder))
    ensure_dir(dirname(manifest))
    for (path in c(old_resource, old_placeholders)) {
      backup <- file.path(stage, "backup", paste0(length(moved) + 1L, "_", basename(path)))
      move(path, backup)
      moved[[length(moved) + 1L]] <- list(from = path, to = backup)
    }
    move(staged_resource, dest_resource)
    placed <- c(placed, dest_resource)
    move(staged_placeholder, dest_placeholder)
    placed <- c(placed, dest_placeholder)
    # Reconciles against what is now on disk, so the new resource is judged by
    # the same discovery as any other.
    reconcile_manifest(root, manifest, require = name)
  }, error = function(e) e, interrupt = function(e) {
    structure(class = c("error", "condition"),
              list(message = "interrupted", call = NULL))
  })

  if (inherits(status, "error")) {
    return(list(error = status, restored = restore()))
  }
  report <- status$plan$report
  list(error = NULL, plan = status$plan, written = status$written,
       manifest_status = report$status[report$resource == name &
                                         report$status %in% c("added", "updated", "unchanged")])
}


# Ownership of an existing resource directory ---------------------------------
#
# Finding a directory that looks like a saved resource (discovery) is not
# permission to replace it. A directory may be replaced only when this package
# can show it wrote it:
#   * empty directory                              replaceable (nothing to lose)
#   * layout valid and loader validation passes    replaceable
#   * damaged, with at least two independent pieces of evidence among
#       S  a structurally valid backing.dcf (format version, bpcells/<id> list)
#       M  a manifest entry of this loader whose Source and Objects agree
#       P  a recognized placeholder for this name
#   * anything else                                refused, with the evidence listed
# Always refused, whatever the evidence: a symbolic link or a file in place of the
# directory, symbolic links inside it, entries other than object.rds, backing.dcf
# and bpcells/<id>/ directories, and a manifest entry for the name that belongs to
# another loader or disagrees with the directory. Nothing is read from object.rds.
resource_ownership <- function(dest, name, manifest, has_placeholder) {
  refuse <- function(reason) list(owned = FALSE, state = "refused", reason = reason)
  if (is_symlink(dest)) {
    return(refuse("it is a symbolic link"))
  }
  if (!dir.exists(dest)) {
    return(refuse("it is not a directory"))
  }
  entries <- list.files(dest, recursive = TRUE, all.files = TRUE, include.dirs = TRUE, no.. = TRUE)
  if (!length(entries)) {
    return(list(owned = TRUE, state = "empty", reason = NA_character_))
  }
  links <- is_symlink(file.path(dest, entries))
  if (any(links)) {
    return(refuse(paste0("it contains symbolic links: ", paste(entries[links], collapse = ", "))))
  }
  top <- list.files(dest, all.files = TRUE, no.. = TRUE)
  stray <- setdiff(top, c(resource_rds, backing_sidecar, backing_dir))
  if (length(stray)) {
    return(refuse(paste0("it contains entries this package does not write: ",
                         paste(stray, collapse = ", "))))
  }
  is_dir <- function(x) dir.exists(file.path(dest, x))
  stores <- if (is_dir(backing_dir)) list.files(file.path(dest, backing_dir), all.files = TRUE, no.. = TRUE)
  if (any(c(is_dir(resource_rds), is_dir(backing_sidecar),
            file.exists(file.path(dest, backing_dir)) && !is_dir(backing_dir))) ||
      !all(grepl("^[A-Za-z0-9_]+$", stores)) ||
      !all(dir.exists(file.path(dest, backing_dir, stores)))) {
    return(refuse("its layout is not that of a saved Seurat resource"))
  }

  loader_id <- projectData_loaders()$id
  entries_m <- tryCatch(read_existing_manifest(manifest), error = function(e) NULL)
  mine <- Filter(function(d) identical(d$resource, name), entries_m %||% list())
  if (length(mine)) {
    d <- mine[[1L]]
    if (!identical(d$loader, loader_id)) {
      return(refuse(paste0("the manifest assigns '", name, "' to loader '", d$loader, "'")))
    }
    if (!identical(d$source, paste0("extdata/", name)) || !identical(d$objects, name)) {
      return(refuse(paste0("its manifest entry does not agree with it (Source '", d$source,
                           "', Objects '", paste(d$objects, collapse = ", "), "')")))
    }
  }
  if (!length(resource_structure_problems(dest))) {
    return(list(owned = TRUE, state = "valid", reason = NA_character_))
  }

  sidecar <- read_backing_sidecar(dest)
  evidence <- c(
    `a valid backing.dcf` = !is.null(sidecar) && is.null(sidecar$problem),
    `a manifest entry of this loader` = length(mine) > 0L,
    `a recognized placeholder` = isTRUE(has_placeholder)
  )
  damage <- paste(resource_structure_problems(dest), collapse = "; ")
  if (sum(evidence) >= 2L) {
    return(list(owned = TRUE, state = "damaged", reason = damage))
  }
  refuse(paste0(
    "it is incomplete (", damage, ") and ownership cannot be established: found ",
    if (any(evidence)) paste(names(evidence)[evidence], collapse = ", ") else "no evidence",
    "; at least two of a valid backing.dcf, a manifest entry of this loader and a ",
    "recognized placeholder are needed"))
}

# Looks at what already exists for `name`; refuses anything that may not be
# replaced, and anything at all when `overwrite` is FALSE.
check_save_targets <- function(root, name, overwrite, fail, manifest = manifest_path(root)) {
  dest <- file.path(root, "inst", "extdata", name)
  has_resource <- file.exists(dest) || is_symlink(dest)
  candidates <- file.path(root, "data", paste0(name, ".", rda_extensions))
  candidates <- candidates[file.exists(candidates)]
  for (path in candidates) {
    info <- inspect_rda(path)
    ok <- isTRUE(info$readable) && identical(info$names, name) && isTRUE(info$single) &&
      is_recognized_placeholder(info, name)
    if (!ok) {
      fail("'data/", basename(path), "' does not hold a Seurat placeholder (it may be a ",
           "real dataset), so it will not be replaced. Choose another `name`, or move that ",
           "file yourself if it is no longer needed.", class = "projectData.Seurat_not_owned")
    }
  }
  if (has_resource) {
    verdict <- resource_ownership(dest, name, manifest, has_placeholder = length(candidates) > 0L)
    if (!verdict$owned) {
      fail("'inst/extdata/", name, "' exists but is not a saved Seurat resource that this ",
           "package can show it owns (", verdict$reason, "), so it will not be replaced. ",
           "Nothing was written. Choose another `name`, or move or delete that directory ",
           "yourself if it is not needed: this package never deletes what it cannot show it wrote.", class = "projectData.Seurat_not_owned")
    }
  }
  if ((has_resource || length(candidates)) && !overwrite) {
    found <- c(if (has_resource) paste0("inst/extdata/", name),
               if (length(candidates)) paste0("data/", basename(candidates)))
    fail("'", name, "' already exists in this package (", paste(found, collapse = ", "),
         "). Use `overwrite = TRUE` to replace it.",
         class = "projectData.Seurat_exists")
  }
  list(resource = if (has_resource) dest, placeholders = candidates,
       replaced = has_resource || length(candidates) > 0L)
}
