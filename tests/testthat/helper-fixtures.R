# Fixtures. Everything is built in temporary directories; nothing outside them
# is touched. Milestone 1 has no authoring helper, so `write_fixture_resource()`
# uses native SeuratObject persistence directly, on throwaway originals.

skip_if_no_seurat_stack <- function() {
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("BPCells")
  skip_if_not_installed("fs")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("withr")
}

# Dense copy of a small matrix; BPCells warns (once per 8 hours) about
# densifying, which is expected here.
dense <- function(mat) {
  withCallingHandlers(
    as.matrix(mat),
    warning = function(w) {
      if (grepl("dense matrix", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

tree_md5 <- function(dir) {
  files <- list.files(dir, recursive = TRUE, all.files = TRUE)
  stats::setNames(unname(tools::md5sum(file.path(dir, files))), files)
}

# SaveSeuratRds() stores its layer cache under a key derived from the text of
# the call stack, which is unreliable: a qualified call, or one nested in a long
# multi-line call such as a test_that() body, yields a key (for example
# "SeuratObject::SaveSeuratRds") that LoadSeuratRds() silently ignores. The
# fixture therefore renames the key afterwards, as save_seurat_object() must.
save_native <- function(obj, file) {
  suppressWarnings(SeuratObject::SaveSeuratRds(obj, file, move = TRUE, relative = TRUE))
  saved <- readRDS(file)
  tools <- methods::slot(saved, "tools")
  key <- grep("SaveSeuratRds$", names(tools), value = TRUE)
  stopifnot(length(key) == 1L)
  names(tools)[names(tools) == key] <- "SaveSeuratRds"
  methods::slot(saved, "tools") <- tools
  saveRDS(saved, file)
}

as_dgc <- function(m) Matrix::Matrix(m + 0, sparse = TRUE)

fixture_counts <- function(seed, genes, cells) {
  set.seed(seed)
  m <- matrix(rpois(length(genes) * length(cells), 4), length(genes), length(cells),
              dimnames = list(genes, cells))
  m
}

# Writes one Seurat resource directory at `resource_dir`: assay RNA with BPCells
# layers counts and data plus an in-memory layer `memlayer`, and assay ADT with
# one BPCells counts layer. Returns the expected values and the checksums of
# the throwaway originals (to show native saving left them untouched).
write_fixture_resource <- function(resource_dir, seed = 1, prefix = "g",
                                   env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat-originals-", .local_envir = env)
  cells <- paste0(prefix, "_cell", 1:12)
  rna <- fixture_counts(seed, paste0(prefix, "-gene", 1:25), cells)
  adt <- fixture_counts(seed + 1, paste0(prefix, "-adt", 1:4), cells)
  to_dir <- function(m, name) {
    BPCells::write_matrix_dir(as_dgc(m), file.path(sandbox, name), compress = FALSE)
  }
  assay_rna <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = to_dir(rna, "rna_counts")))
  SeuratObject::LayerData(assay_rna, "data") <- to_dir(rna * 2, "rna_data")
  SeuratObject::LayerData(assay_rna, "memlayer") <- as_dgc(rna * 3)
  assay_adt <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = to_dir(adt, "adt_counts")))
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(assay_rna, project = paste0("fx", seed)))
  obj[["ADT"]] <- assay_adt
  obj$group <- rep(c("a", "b"), 6)
  before <- tree_md5(sandbox)

  dir.create(resource_dir, recursive = TRUE, showWarnings = FALSE)
  save_native(obj, file.path(resource_dir, "object.rds"))
  list(rna = rna, adt = adt, cells = cells, originals_unchanged = identical(before, tree_md5(sandbox)))
}

# A resource directory in a fresh temp location, plus what it should contain.
local_fixture_resource <- function(seed = 1, prefix = "g", env = parent.frame()) {
  dir <- file.path(withr::local_tempdir("seurat-resource-", .local_envir = env), "res")
  info <- write_fixture_resource(dir, seed, prefix, env = env)
  c(list(dir = dir), info)
}

# Makes a tree read-only and restores permissions when the test finishes so
# the temp directory can be removed.
local_read_only <- function(dir, env = parent.frame()) {
  paths <- c(dir, list.files(dir, recursive = TRUE, all.files = TRUE,
                             full.names = TRUE, include.dirs = TRUE, no.. = TRUE))
  withr::defer(Sys.chmod(rev(paths), "0755"), envir = env)
  Sys.chmod(paths, "0555")
  invisible(dir)
}

descriptor_for <- function(resource = "res", source = "extdata/res", objects = "obj") {
  list(resource = resource, source = source, objects = objects)
}

# Mimics the `paths` argument projectData passes to open().
paths_for <- function(dir) list(root = dirname(dir), source = dir, work_dir = NULL)

# Starts from no attached collections; restores projectData session state
# (attachments, loaders, config) when the calling test finishes.
local_clean_projectData <- function(env = parent.frame()) {
  old <- projectData::data_config()
  withr::defer({
    suppressWarnings(try(projectData::data_detach(), silent = TRUE))
    loaders <- projectData::data_loaders()
    for (id in loaders$id[!loaders$builtin]) projectData::data_loader_remove(id)
    projectData::data_config(messages = old$messages, on_open = old$on_open)
  }, envir = env)
  if (NROW(projectData::data_collections())) projectData::data_detach()
  projectData::data_config(messages = FALSE, on_open = NULL)
  invisible()
}

local_open_counter <- function(env = parent.frame()) {
  counter <- new.env()
  counter$log <- character()
  projectData::data_config(on_open = function(info) {
    counter$log <- c(counter$log, paste(info$collection, info$resource, sep = "/"))
  })
  counter
}

# Installs a synthetic data package with two Seurat resources (`obj_a`,
# `obj_b`) into a fresh temporary library via R CMD INSTALL, using the
# fixture builder shipped with projectData. Returns lib and expected values.
local_installed_seurat_pkg <- function(pkg = "seuratFixture", env = parent.frame()) {
  skip_on_cran()
  skip_if_no_seurat_stack()
  fx <- new.env()
  sys.source(system.file("examples", "fixtures.R", package = "projectData"), envir = fx)
  lib <- fx$fixture_library()
  withr::defer(unlink(lib, recursive = TRUE, force = TRUE), envir = env)
  expected <- list()
  files <- list()
  for (spec in list(list(name = "obj_a", seed = 11, prefix = "a"),
                    list(name = "obj_b", seed = 22, prefix = "b"))) {
    local({
      s <- spec
      files[[paste0("extdata/", s$name)]] <<- function(path) {
        expected[[s$name]] <<- write_fixture_resource(path, s$seed, s$prefix, env = env)
      }
    })
  }
  manifest <- unlist(lapply(c("obj_a", "obj_b"), function(nm) c(
    "", paste0("Resource: ", nm), "Loader: projectData.Seurat::seurat",
    paste0("Source: extdata/", nm), paste0("Objects: ", nm),
    "AdapterPackage: projectData.Seurat", "AdapterExport: projectData_loaders"
  )))
  fx$fixture_package(lib, pkg, "1.0.0", lazy = FALSE, datasets = list(),
                     files = files, manifest = c("ManifestVersion: 1", manifest))
  list(lib = lib, pkg = pkg, expected = expected)
}

# Authoring fixtures ------------------------------------------------------

# A Seurat object whose storage mirrors a real BPCells workflow:
#   RNA/counts      MatrixDir A
#   RNA/data        lazy log-normalization over A (shares A)
#   RNA/scaled      lazy row-scaling of `data` over A (shares A)
#   RNA/memlayer    in-memory dgCMatrix
#   ADT/counts      MatrixDir B
# i.e. five layers, four of them BPCells, two physical stores. Originals live
# in `sandbox`, which the caller may checksum.
local_lazy_object <- function(seed = 7, env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat-originals-", .local_envir = env)
  cells <- paste0("c", 1:12)
  rna <- fixture_counts(seed, paste0("g-", 1:25), cells)
  adt <- fixture_counts(seed + 1, paste0("a-", 1:4), cells)
  dir_a <- BPCells::write_matrix_dir(as_dgc(rna), file.path(sandbox, "storeA"), compress = FALSE)
  dir_b <- BPCells::write_matrix_dir(as_dgc(adt), file.path(sandbox, "storeB"), compress = FALSE)
  norm <- log1p(BPCells::multiply_cols(dir_a, 1e4 / colSums(rna)))
  scaled <- norm * 0.5 - 1
  assay <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = dir_a))
  SeuratObject::LayerData(assay, "data") <- norm
  SeuratObject::LayerData(assay, "scaled") <- scaled
  SeuratObject::LayerData(assay, "memlayer") <- as_dgc(rna * 3)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(assay, project = "lazy"))
  obj[["ADT"]] <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = dir_b))
  obj$group <- rep(c("a", "b"), 6)
  emb <- matrix(seq_len(12 * 2) / 10, 12, 2, dimnames = list(cells, c("PC_1", "PC_2")))
  obj[["pca"]] <- SeuratObject::CreateDimReducObject(emb, key = "PC_", assay = "RNA")
  list(object = obj, sandbox = sandbox, rna = rna, adt = adt,
       data = dense(norm), scaled = dense(scaled),
       stores = file.path(sandbox, c("storeA", "storeB")))
}

# A disk-backed object with one plain counts layer.
local_plain_object <- function(seed = 3, env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat-plain-", .local_envir = env)
  cells <- paste0("p", 1:12)
  m <- fixture_counts(seed, paste0("h-", 1:40), cells)
  d <- BPCells::write_matrix_dir(as_dgc(m), file.path(sandbox, "plainstore"), compress = FALSE)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(
    suppressWarnings(SeuratObject::CreateAssay5Object(counts = d))))
  list(object = obj, sandbox = sandbox, counts = m)
}

# An empty package source tree that R CMD INSTALL accepts.
local_source_package <- function(name = "authorPkg", env = parent.frame()) {
  root <- file.path(withr::local_tempdir("pkg-src-", .local_envir = env), name)
  dir.create(root)
  writeLines(c(paste("Package:", name), "Title: Author fixture", "Version: 1.0.0",
               "Description: Synthetic fixture.", "License: GPL-3", "Author: fixture",
               "Maintainer: fixture <f@example.com>", "LazyData: false"),
             file.path(root, "DESCRIPTION"))
  writeLines(character(), file.path(root, "NAMESPACE"))
  root
}

install_source_package <- function(src, env = parent.frame()) {
  lib <- withr::local_tempdir("pd-lib-", .local_envir = env)
  out <- system2(file.path(R.home("bin"), "R"),
                 c("CMD", "INSTALL", "--no-test-load", "-l", shQuote(lib), shQuote(src)),
                 stdout = TRUE, stderr = TRUE)
  name <- read.dcf(file.path(src, "DESCRIPTION"), "Package")[[1]]
  if (!file.exists(file.path(lib, name, "DESCRIPTION"))) stop("install failed:\n", paste(out, collapse = "\n"))
  lib
}

# Number of staging directories left in a package source tree.
stage_dirs <- function(root) {
  list.files(root, pattern = "^\\.projectData\\.Seurat-stage-", all.files = TRUE)
}

quiet_save <- function(...) suppressMessages(save_seurat_object(...))

open_res <- function(dir) {
  open_seurat_resource(descriptor_for(objects = "o"), paths_for(dir), list())$o
}
# The layer as a user sees it (with dimnames), through the SeuratObject accessor.
layer <- function(obj, assay, lyr) SeuratObject::LayerData(obj[[assay]], layer = lyr)
dirs_of <- function(m) classify_layer(m)$dirs
