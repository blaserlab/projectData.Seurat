# Staging commit and target checks, shared in behavior with projectData.monocle3.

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
    if (!isTRUE(file.rename(from, to))) {
      stop("could not move '", from, "' to '", to, "'", call. = FALSE)
    }
  }
  restore <- function() {
    for (path in rev(placed)) unlink(path, recursive = TRUE)
    ok <- TRUE
    for (m in rev(moved)) ok <- isTRUE(file.rename(m$to, m$from)) && ok
    for (dir in rev(made_dirs)) {
      if (dir.exists(dir) && !length(list.files(dir, all.files = TRUE, no.. = TRUE))) {
        unlink(dir, recursive = TRUE)
      }
    }
    ok
  }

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
  }, error = function(e) e)

  if (inherits(status, "error")) {
    return(list(error = status, restored = restore()))
  }
  report <- status$plan$report
  list(error = NULL, plan = status$plan, written = status$written,
       manifest_status = report$status[report$resource == name &
                                         report$status %in% c("added", "updated", "unchanged")])
}


# Looks at what already exists for `name`; refuses anything that may not be
# replaced, and anything at all when `overwrite` is FALSE.
check_save_targets <- function(root, name, overwrite, fail) {
  dest <- file.path(root, "inst", "extdata", name)
  has_resource <- file.exists(dest)
  if (has_resource) {
    empty_dir <- dir.exists(dest) && !length(list.files(dest, all.files = TRUE, no.. = TRUE))
    if (!dir.exists(dest) || !(empty_dir || looks_like_seurat_save(dest))) {
      fail("'inst/extdata/", name, "' exists but is not a saved Seurat resource, ",
           "so it will not be replaced.", class = "projectData.Seurat_not_owned")
    }
  }
  candidates <- file.path(root, "data", paste0(name, ".", rda_extensions))
  candidates <- candidates[file.exists(candidates)]
  for (path in candidates) {
    info <- inspect_rda(path)
    ok <- isTRUE(info$readable) && identical(info$names, name) && isTRUE(info$single) &&
      is_recognized_placeholder(info, name)
    if (!ok) {
      fail("'data/", basename(path), "' does not hold a Seurat placeholder (it may be a ",
           "real dataset), so it will not be replaced.", class = "projectData.Seurat_not_owned")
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
