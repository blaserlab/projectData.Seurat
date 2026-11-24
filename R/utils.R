is_scalar_string <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
}

seurat_abort <- function(message, class) {
  stop(errorCondition(message, class = c(class, "projectData.Seurat_error"), call = NULL))
}

# Paths in the resource must be plain relative paths: no absolute or
# home-relative forms, no drive letters, no `..` components.
is_plain_relative <- function(paths) {
  !grepl("^(/|\\\\|[A-Za-z]:|~)", paths) &
    !vapply(strsplit(paths, "[/\\\\]"), function(p) any(p == ".."), NA)
}

# Containment is judged on resolved locations, so a symlink that leads out of
# `dir` is rejected. `dir` is resolved too: a symlinked library or resource
# directory is legitimate, but nothing inside it may lead out of it.
is_inside <- function(paths, dir, windows = .Platform$OS.type == "windows") {
  real_dir <- normalizePath(dir, winslash = "/", mustWork = TRUE)
  real <- normalizePath(paths, winslash = "/", mustWork = FALSE)
  prefix <- paste0(sub("/+$", "", real_dir), "/")
  if (windows) {
    startsWith(tolower(real), tolower(prefix))
  } else {
    startsWith(real, prefix)
  }
}

missing_dependencies <- function(pkgs = c("SeuratObject", "BPCells")) {
  pkgs[!vapply(pkgs, requireNamespace, NA, quietly = TRUE)]
}

# TRUE for symbolic links (including dangling ones; on Windows also junctions
# that R can read). Sys.readlink() gives NA, not "", for paths that do not exist.
is_symlink <- function(paths) {
  link <- Sys.readlink(paths)
  !is.na(link) & nzchar(link)
}

# Base R only provides this from 4.4.0; the package supports R >= 4.1.0.
`%||%` <- function(x, y) if (is.null(x)) y else x
