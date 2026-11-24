# Fixtures and helpers for the compatibility tests (test-compat-*.R).

# A small but real Seurat workflow on BPCells storage:
#   RNA: counts (MatrixDir) -> NormalizeData (lazy) -> FindVariableFeatures ->
#        ScaleData -> RunPCA -> FindNeighbors; plus an in-memory layer
#   ADT: counts (a second MatrixDir) -> NormalizeData
#   cell and feature metadata, a manually added UMAP, graphs
# Backing directories have a space in their names on purpose.
local_workflow_object <- function(seed = 5, env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat workflow ", .local_envir = env)
  cells <- paste0("w", 1:80)
  rna <- fixture_counts(seed, paste0("r-", 1:300), cells)
  adt <- fixture_counts(seed + 1, paste0("a-", 1:6), cells)
  d_rna <- BPCells::write_matrix_dir(as_dgc(rna), file.path(sandbox, "rna store"), compress = FALSE)
  d_adt <- BPCells::write_matrix_dir(as_dgc(adt), file.path(sandbox, "adt store"), compress = FALSE)
  obj <- suppressWarnings(suppressMessages({
    o <- SeuratObject::CreateSeuratObject(SeuratObject::CreateAssay5Object(counts = d_rna))
    o[["ADT"]] <- SeuratObject::CreateAssay5Object(counts = d_adt)
    o$batch <- rep(c("x", "y"), 40)
    SeuratObject::DefaultAssay(o) <- "RNA"
    o <- Seurat::NormalizeData(o, assay = "RNA", verbose = FALSE)
    o <- Seurat::FindVariableFeatures(o, assay = "RNA", nfeatures = 50, verbose = FALSE)
    o <- Seurat::ScaleData(o, assay = "RNA", features = SeuratObject::VariableFeatures(o),
                           verbose = FALSE)
    o <- Seurat::RunPCA(o, assay = "RNA", features = SeuratObject::VariableFeatures(o),
                        npcs = 5, approx = FALSE, verbose = FALSE)
    o <- Seurat::FindNeighbors(o, reduction = "pca", dims = 1:5, verbose = FALSE)
    o <- Seurat::NormalizeData(o, assay = "ADT", verbose = FALSE)
    a <- o[["RNA"]]
    SeuratObject::LayerData(a, "memlayer") <- as_dgc(rna * 3)
    o[["RNA"]] <- a
    o
  }))
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    matrix(seq_len(160) / 10, 80, 2, dimnames = list(cells, c("UMAP_1", "UMAP_2"))),
    key = "UMAP_", assay = "RNA")
  list(object = obj, sandbox = sandbox,
       stores = file.path(sandbox, c("rna store", "adt store")))
}

# Every layer as a plain dense matrix (with dimnames), keyed "assay/layer".
# Complete values: only use on small objects.
layer_values <- function(obj) {
  out <- list()
  for (assay in SeuratObject::Assays(obj)) {
    for (lyr in SeuratObject::Layers(obj[[assay]])) {
      out[[paste0(assay, "/", lyr)]] <- dense(layer(obj, assay, lyr))
    }
  }
  out
}

# Everything about the storage of each layer that does not depend on where it
# lives: kind of storage, the operation graph, and which stores it reads (as an
# index into the object's own list of distinct stores).
layer_storage <- function(obj) {
  out <- list()
  stores <- character()
  for (assay in SeuratObject::Assays(obj)) {
    for (lyr in SeuratObject::Layers(obj[[assay]])) {
      m <- layer(obj, assay, lyr)
      info <- classify_layer(m)
      stores <- union(stores, info$dirs)
      out[[paste0(assay, "/", lyr)]] <- list(
        kind = info$kind, class = class(m)[1L],
        graph = if (methods::is(m, "IterableMatrix")) operation_graph(m),
        stores = match(info$dirs, stores))
    }
  }
  list(layers = out, n_stores = length(stores), stores = stores)
}

# Total bytes of the BPCells directories an object reads from.
store_bytes <- function(stores) sum(vapply(stores, function(d) sum(store_files(d)), 1))

expect_layers_preserved <- function(restored, original) {
  expect_identical(names(layer_values(restored)), names(layer_values(original)))
  expect_equal(layer_values(restored), layer_values(original))
  a <- layer_storage(restored)
  b <- layer_storage(original)
  expect_identical(a$layers, b$layers)
  expect_identical(a$n_stores, b$n_stores)
}

# For tests that load the installed package in a separate R process.
adapter_for_child <- function() {
  if (!requireNamespace("projectData.Seurat", quietly = TRUE)) {
    skip("projectData.Seurat cannot be loaded")
  }
  # Under devtools::test() the package is a source tree loaded by pkgload; a
  # child process must load it the same way. Under R CMD check it is installed.
  if (requireNamespace("pkgload", quietly = TRUE) && pkgload::is_dev_package("projectData.Seurat")) {
    return(list(kind = "source", path = find.package("projectData.Seurat")))
  }
  list(kind = "installed")
}

# Code run in a fresh R process: attaches the installed data package from `lib`,
# opens `objname` and reports on it. Returns plain R values only.
child_probe <- function(lib, pkg, objname, adapter, run_seurat = TRUE) {
  if (identical(adapter$kind, "source")) pkgload::load_all(adapter$path, quiet = TRUE)
  cwd0 <- getwd()
  tmp0 <- list.files(tempdir(), recursive = TRUE, all.files = TRUE)
  projectData::data_config(messages = FALSE)
  projectData::data_loader_add(projectData.Seurat::projectData_loaders())
  projectData::data_attach(pkg, lib.loc = lib)
  cat0 <- projectData::data_catalog()
  cat0 <- cat0[cat0$object == objname, c("state", "storage")]
  obj <- projectData::data_get(objname)
  leaf_dirs <- function(m) {
    vapply(BPCells::all_matrix_inputs(m), function(l) if (methods::is(l, "MatrixDir")) l@dir else NA_character_, "")
  }
  layers <- list()
  for (assay in SeuratObject::Assays(obj)) {
    for (lyr in SeuratObject::Layers(obj[[assay]])) {
      m <- SeuratObject::LayerData(obj[[assay]], layer = lyr)
      layers[[paste0(assay, "/", lyr)]] <- list(
        dirs = if (methods::is(m, "IterableMatrix")) leaf_dirs(m),
        lazy = methods::is(m, "IterableMatrix"))
    }
  }
  out <- list(
    state_before = cat0, class = class(obj)[1L], layers = layers,
    cwd_unchanged = identical(getwd(), cwd0),
    tempdir_unchanged = identical(list.files(tempdir(), recursive = TRUE, all.files = TRUE), tmp0),
    collections = projectData::data_collections()
  )
  vals <- list()
  for (assay in SeuratObject::Assays(obj)) {
    for (lyr in SeuratObject::Layers(obj[[assay]])) {
      m <- SeuratObject::LayerData(obj[[assay]], layer = lyr)
      vals[[paste0(assay, "/", lyr)]] <- suppressWarnings(as.matrix(m))
    }
  }
  out$values <- vals
  if (run_seurat) {
    # Ordinary Seurat functions on the restored object, without redoing the
    # original analysis (no new BPCells matrix is written).
    snn <- suppressWarnings(suppressMessages(
      Seurat::FindNeighbors(obj, reduction = "pca", dims = 1:5, verbose = FALSE)))
    out$snn <- as.matrix(snn[["RNA_snn"]])
    renorm <- suppressWarnings(suppressMessages(Seurat::NormalizeData(obj, assay = "RNA", verbose = FALSE)))
    out$renorm <- suppressWarnings(as.matrix(SeuratObject::LayerData(renorm[["RNA"]], layer = "data")))
    out$fetch <- SeuratObject::FetchData(obj, vars = c("batch", "rna_r-1", "PC_1"))
    out$subset <- suppressWarnings(as.matrix(
      SeuratObject::LayerData(subset(obj, cells = SeuratObject::Cells(obj)[1:20])[["RNA"]], layer = "data")))
  }
  out
}

run_child <- function(lib, pkg, objname, adapter, wd = withr::local_tempdir("child-cwd-"),
                      run_seurat = TRUE) {
  callr::r(child_probe, args = list(lib, pkg, objname, adapter, run_seurat),
           libpath = c(lib, .libPaths()), wd = wd,
           env = c(callr::rcmd_safe_env(), NOT_CRAN = "true"), show = FALSE)
}

expect_components_preserved_workflow <- function(restored, original) {
  expect_identical(SeuratObject::Cells(restored), SeuratObject::Cells(original))
  expect_equal(restored[[]], original[[]])
  expect_identical(SeuratObject::Assays(restored), SeuratObject::Assays(original))
  expect_identical(SeuratObject::Reductions(restored), SeuratObject::Reductions(original))
  for (r in SeuratObject::Reductions(original)) {
    expect_equal(SeuratObject::Embeddings(restored[[r]]), SeuratObject::Embeddings(original[[r]]))
    expect_equal(SeuratObject::Loadings(restored[[r]]), SeuratObject::Loadings(original[[r]]))
    expect_equal(SeuratObject::Stdev(restored[[r]]), SeuratObject::Stdev(original[[r]]))
  }
  expect_identical(SeuratObject::Graphs(restored), SeuratObject::Graphs(original))
  for (g in SeuratObject::Graphs(original)) {
    expect_equal(as.matrix(restored[[g]]), as.matrix(original[[g]]))
  }
  expect_identical(SeuratObject::VariableFeatures(restored, assay = "RNA"),
                   SeuratObject::VariableFeatures(original, assay = "RNA"))
  expect_equal(restored[["RNA"]][[]], original[["RNA"]][[]])
}
