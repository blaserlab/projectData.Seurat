# Builds the alternative dependency libraries used by tools/compat-matrix.R.
#
#   Rscript tools/compat-libs.R                 # every library not yet built
#   Rscript tools/compat-libs.R seurat5_late    # one library
#
# Each library holds only the packages that differ from the default library
# (the "current" configuration); everything else is found on the normal library
# path, so a library is small and quick to rebuild. Sources come from the CRAN
# archive and from GitHub release tags, nothing is installed into the default
# library. A library that already exists is skipped; delete its directory to
# rebuild it. BPCells compiles C++ and needs a working toolchain (and about
# 10 minutes).
#
# Edit `libs` when a dependency is released: the matrix is meant to stay small.

root <- normalizePath(
  if (file.exists("DESCRIPTION")) "." else file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/"
)

cran_archive <- function(pkg, version) {
  sprintf("https://cran.r-project.org/src/contrib/Archive/%s/%s_%s.tar.gz", pkg, pkg, version)
}
github_tag <- function(repo, tag) sprintf("https://github.com/%s/archive/refs/tags/%s.tar.gz", repo, tag)

# Install steps are run in order, each with the library in front of the path.
libs <- list(
  seurat5_late = list(
    list(pkg = "SeuratObject", url = cran_archive("SeuratObject", "5.3.0")),
    list(pkg = "Seurat", url = cran_archive("Seurat", "5.6.0"))
  ),
  seurat5_oldest = list(
    list(pkg = "SeuratObject", url = cran_archive("SeuratObject", "5.0.0")),
    list(pkg = "Seurat", url = cran_archive("Seurat", "5.0.0"))
  ),
  bpcells_030 = list(
    list(pkg = "BPCells", url = github_tag("bnprks/BPCells", "v0.3.0"), subdir = "r")
  ),
  bpcells_031 = list(
    list(pkg = "BPCells", url = github_tag("bnprks/BPCells", "v0.3.1"), subdir = "r")
  )
)

install_step <- function(step, lib) {
  dir <- tempfile("compat-src-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  tarball <- file.path(dir, "src.tar.gz")
  utils::download.file(step$url, tarball, mode = "wb", quiet = TRUE)
  utils::untar(tarball, exdir = dir)
  top <- setdiff(list.dirs(dir, recursive = FALSE), dir)
  # The package directory must be named after the package (GitHub archives are
  # named <repo>-<tag>, with the R package in a subdirectory).
  pkg_dir <- if (is.null(step$subdir)) top[1] else file.path(top[1], step$subdir)
  target <- file.path(dir, step$pkg)
  if (!identical(normalizePath(pkg_dir), normalizePath(target, mustWork = FALSE))) {
    file.rename(pkg_dir, target)
  }
  # Dependencies not installed anywhere on the path are installed into `lib`.
  desc <- read.dcf(file.path(target, "DESCRIPTION"), c("Depends", "Imports", "LinkingTo"))
  deps <- unlist(strsplit(gsub("\\([^)]*\\)|\\s", "", paste(desc[!is.na(desc)], collapse = ",")), ","))
  deps <- setdiff(deps[nzchar(deps)], c("R", rownames(utils::installed.packages(priority = "base"))))
  missing <- deps[!vapply(deps, requireNamespace, NA, quietly = TRUE)]
  if (length(missing)) utils::install.packages(missing, lib = lib)
  utils::install.packages(target, repos = NULL, type = "source", lib = lib)
  stopifnot(requireNamespace(step$pkg, lib.loc = lib, quietly = TRUE))
}

args <- commandArgs(trailingOnly = TRUE)
selected <- if (length(args)) args else names(libs)
unknown <- setdiff(selected, names(libs))
if (length(unknown)) stop("unknown library: ", paste(unknown, collapse = ", "))

for (name in selected) {
  lib <- file.path(root, "tools", "compat-libs", name)
  if (dir.exists(lib) && length(list.files(lib))) {
    message("== ", name, ": exists, skipped")
    next
  }
  message("== ", name)
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  ok <- tryCatch({
    for (step in libs[[name]]) install_step(step, lib)
    TRUE
  }, error = function(e) {
    message("FAILED: ", conditionMessage(e))
    FALSE
  })
  if (!ok) {
    unlink(lib, recursive = TRUE)
    quit(status = 1)
  }
  .libPaths(.libPaths()[-1])
}
