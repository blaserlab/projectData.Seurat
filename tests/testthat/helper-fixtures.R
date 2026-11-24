# Fixtures. Everything is built in temporary directories; nothing outside them
# is touched.

# PROJECTDATA_SEURAT_REQUIRE_STACK=true marks a run as a compatibility run: a
# missing package or a skipped integration test then fails instead of skipping,
# so a configuration cannot look verified because its tests were skipped.
require_stack <- function() {
  isTRUE(as.logical(Sys.getenv("PROJECTDATA_SEURAT_REQUIRE_STACK", "false")))
}

skip_unless_installed <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, NA, quietly = TRUE)]
  if (!length(missing)) return(invisible())
  msg <- paste0("package(s) not installed: ", paste(missing, collapse = ", "))
  if (require_stack()) testthat::fail(msg) else testthat::skip(msg)
}

skip_if_no_seurat_stack <- function() {
  skip_unless_installed(c("SeuratObject", "BPCells", "Matrix", "withr"))
}

# Slow tests that install packages. Skipped on CRAN, and never in a
# compatibility run.
skip_integration <- function() {
  if (!require_stack()) testthat::skip_on_cran()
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
# Seurat's VST (FindVariableFeatures) fits a loess that is degenerate on very
# small matrices ("span too small", then NaN inside BPCells::min_by_row), so
# tests that run it ask for a larger `n_cells` and `n_genes`.
local_plain_object <- function(seed = 3, n_cells = 12, n_genes = 40, env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat-plain-", .local_envir = env)
  cells <- paste0("p", seq_len(n_cells))
  m <- fixture_counts(seed, paste0("h-", seq_len(n_genes)), cells)
  d <- BPCells::write_matrix_dir(as_dgc(m), file.path(sandbox, "plainstore"), compress = FALSE)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(
    suppressWarnings(SeuratObject::CreateAssay5Object(counts = d))))
  list(object = obj, sandbox = sandbox, counts = m)
}

# An empty package source tree that R CMD INSTALL accepts.
local_source_package <- function(name = "authorPkg", env = parent.frame(),
                                 parent = withr::local_tempdir("pkg-src-", .local_envir = env)) {
  dir.create(parent, showWarnings = FALSE, recursive = TRUE)
  root <- file.path(parent, name)
  dir.create(root)
  writeLines(c(paste("Package:", name), "Title: Author fixture", "Version: 1.0.0",
               "Description: Synthetic fixture.", "License: GPL-3", "Author: fixture",
               "Maintainer: fixture <f@example.com>", "LazyData: false"),
             file.path(root, "DESCRIPTION"))
  writeLines(character(), file.path(root, "NAMESPACE"))
  root
}

install_source_package <- function(src, env = parent.frame(),
                                   lib = withr::local_tempdir("pd-lib-", .local_envir = env)) {
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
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

# The lazy object plus the Seurat components a scientist expects to survive:
# cell and feature metadata (several types), non-default identity levels,
# reductions with loadings and stdev, variable features, a Graph, a Neighbor,
# object-level and reduction-level `misc`. Built with public SeuratObject APIs.
local_rich_object <- function(seed = 7, env = parent.frame()) {
  fx <- local_lazy_object(seed, env = env)
  obj <- fx$object
  cells <- colnames(obj)
  feats <- rownames(obj[["RNA"]])
  set.seed(seed + 100)

  obj$score <- seq_along(cells) / 3
  obj$celltype <- factor(rep(c("T", "B", "NK"), 4), levels = c("NK", "T", "B"))
  obj$flag <- rep(c(TRUE, FALSE, NA), 4)
  obj$label <- paste0("cell_", cells)

  for (assay in c("RNA", "ADT")) {
    a <- obj[[assay]]
    f <- rownames(a)
    a[[]] <- data.frame(feature_class = rep(c("x", "y"), length.out = length(f)),
                        feature_score = seq_along(f) * 1.5, row.names = f)
    obj[[assay]] <- a
  }
  SeuratObject::Idents(obj) <- obj$celltype

  emb <- matrix(rnorm(24), 12, 2, dimnames = list(cells, c("PC_1", "PC_2")))
  load <- matrix(rnorm(2 * length(feats)), length(feats), 2, dimnames = list(feats, c("PC_1", "PC_2")))
  obj[["pca"]] <- SeuratObject::CreateDimReducObject(
    emb, loadings = load, stdev = c(2.5, 1.5), key = "PC_", assay = "RNA",
    misc = list(note = "pca misc"))
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    matrix(rnorm(24), 12, 2, dimnames = list(cells, c("UMAP_1", "UMAP_2"))),
    key = "UMAP_", assay = "RNA")
  SeuratObject::VariableFeatures(obj, assay = "RNA") <- feats[c(3, 1, 7)]
  SeuratObject::VariableFeatures(obj, assay = "ADT") <- rownames(obj[["ADT"]])[2:1]

  adj <- Matrix::sparseMatrix(i = c(1, 2, 3, 12), j = c(2, 3, 1, 1), x = c(.5, .25, 1, .125),
                              dims = c(12, 12), dimnames = list(cells, cells))
  g <- SeuratObject::as.Graph(adj)
  SeuratObject::DefaultAssay(g) <- "RNA"
  obj[["RNA_snn"]] <- g
  obj[["nn"]] <- methods::new(
    "Neighbor", nn.idx = matrix(c(1:12, c(2:12, 1)), 12, 2),
    nn.dist = matrix(runif(24), 12, 2), alg.info = list(metric = "euclidean"),
    cell.names = cells)
  SeuratObject::Misc(obj, "run_info") <- list(seed = 4L, when = "today", nested = list(a = 1:3))
  SeuratObject::DefaultAssay(obj) <- "RNA"
  c(list(object = obj), fx[setdiff(names(fx), "object")])
}

# Compares the components that matter scientifically, through public
# accessors. Not identical(): backing paths are expected to differ.
expect_components_preserved <- function(restored, original) {
  expect_s4_class(restored, "Seurat")
  expect_identical(SeuratObject::Cells(restored), SeuratObject::Cells(original))
  expect_identical(SeuratObject::Project(restored), SeuratObject::Project(original))
  expect_identical(SeuratObject::DefaultAssay(restored), SeuratObject::DefaultAssay(original))
  expect_identical(SeuratObject::Assays(restored), SeuratObject::Assays(original))
  expect_identical(dim(restored), dim(original))
  expect_equal(restored[[]], original[[]])
  expect_identical(levels(restored$celltype), levels(original$celltype))
  expect_identical(SeuratObject::Idents(restored), SeuratObject::Idents(original))
  expect_identical(SeuratObject::Misc(restored), SeuratObject::Misc(original))

  for (assay in SeuratObject::Assays(original)) {
    expect_identical(class(restored[[assay]]), class(original[[assay]]))
    expect_identical(SeuratObject::Layers(restored[[assay]]), SeuratObject::Layers(original[[assay]]))
    expect_identical(rownames(restored[[assay]]), rownames(original[[assay]]))
    expect_equal(restored[[assay]][[]], original[[assay]][[]])
    expect_identical(SeuratObject::VariableFeatures(restored, assay = assay),
                     SeuratObject::VariableFeatures(original, assay = assay))
    expect_identical(SeuratObject::Key(restored[[assay]]), SeuratObject::Key(original[[assay]]))
  }

  expect_identical(SeuratObject::Reductions(restored), SeuratObject::Reductions(original))
  for (r in SeuratObject::Reductions(original)) {
    a <- restored[[r]]
    b <- original[[r]]
    expect_identical(class(a), class(b))
    expect_equal(SeuratObject::Embeddings(a), SeuratObject::Embeddings(b))
    expect_equal(SeuratObject::Loadings(a), SeuratObject::Loadings(b))
    expect_equal(SeuratObject::Stdev(a), SeuratObject::Stdev(b))
    expect_identical(SeuratObject::Key(a), SeuratObject::Key(b))
    expect_identical(SeuratObject::DefaultAssay(a), SeuratObject::DefaultAssay(b))
    expect_identical(SeuratObject::Misc(a), SeuratObject::Misc(b))
  }

  expect_identical(SeuratObject::Graphs(restored), SeuratObject::Graphs(original))
  for (g in SeuratObject::Graphs(original)) {
    expect_s4_class(restored[[g]], "Graph")
    expect_equal(as.matrix(restored[[g]]), as.matrix(original[[g]]))
    expect_identical(SeuratObject::DefaultAssay(restored[[g]]), SeuratObject::DefaultAssay(original[[g]]))
  }
  expect_identical(SeuratObject::Neighbors(restored), SeuratObject::Neighbors(original))
  for (n in SeuratObject::Neighbors(original)) {
    for (s in c("nn.idx", "nn.dist", "alg.info", "cell.names")) {
      expect_equal(methods::slot(restored[[n]], s), methods::slot(original[[n]], s))
    }
  }
}

# A state is "untouched" when every file, and the directory layout, is the same
# and no stage was left behind.
tree_state <- function(pkg) {
  list(md5 = tree_md5(pkg),
       dirs = list.files(pkg, recursive = TRUE, all.files = TRUE, include.dirs = TRUE),
       links = Sys.readlink(list.files(pkg, recursive = TRUE, all.files = TRUE,
                                       include.dirs = TRUE, full.names = TRUE)))
}
expect_untouched <- function(pkg, state) {
  expect_identical(tree_state(pkg), state)
  expect_length(stage_dirs(pkg), 0)
}

# A saved lazy-object resource (author originals live in a temp sandbox).
saved_resource <- function(env = parent.frame()) {
  fx <- local_lazy_object(env = env)
  pkg <- local_source_package(env = env)
  res <- quiet_save(fx$object, "lazyobj", pkg)
  list(dir = res$directory, fx = fx)
}
