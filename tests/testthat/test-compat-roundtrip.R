# Round trip of a real Seurat workflow through save_seurat_object() and the
# loader. Not identical(): Seurat v5 and v6 represent objects differently, so
# the comparison is on what the adapter promises: values, lazy operations,
# which layers share which physical store, and storage kind.

test_that("a real multi-assay workflow round-trips with complete values, graphs and sharing", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  fx <- local_workflow_object()
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "workflow", pkg)
  restored <- open_res(res$directory)

  expect_layers_preserved(restored, fx$object)
  expect_components_preserved_workflow(restored, fx$object)

  storage <- layer_storage(restored)
  # Exactly the physical matrices the original had: RNA and ADT counts. The
  # lazy `data` layers and the scale.data layer read from them; nothing was
  # copied again or turned into an in-memory matrix.
  expect_equal(storage$n_stores, 2)
  expect_equal(nrow(res$backing), 2)
  expect_equal(store_bytes(storage$stores), store_bytes(fx$stores))
  expect_true(all(startsWith(storage$stores, normalizePath(res$directory, winslash = "/"))))
  kinds_before <- vapply(layer_storage(fx$object)$layers, `[[`, "", "kind")
  kinds_after <- vapply(storage$layers, `[[`, "", "kind")
  expect_identical(kinds_after, kinds_before)
  expect_identical(kinds_after[["RNA/memlayer"]], "memory")
  expect_identical(kinds_after[["RNA/data"]], "bpcells")
  expect_false(any(vapply(storage$layers, function(l) identical(l$class, "PackedMatrixMem_double"), NA)))
})

test_that("the restored workflow object works with ordinary Seurat functions", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  fx <- local_workflow_object()
  res <- quiet_save(fx$object, "workflow", local_source_package())
  restored <- open_res(res$directory)
  quietly <- function(x) suppressWarnings(suppressMessages(x))

  # Neighbors computed from the saved embeddings equal those from the original.
  expect_equal(
    as.matrix(quietly(Seurat::FindNeighbors(restored, reduction = "pca", dims = 1:5, verbose = FALSE))[["RNA_snn"]]),
    as.matrix(quietly(Seurat::FindNeighbors(fx$object, reduction = "pca", dims = 1:5, verbose = FALSE))[["RNA_snn"]]))

  # Normalizing the restored counts again reproduces the stored lazy layer.
  again <- quietly(Seurat::NormalizeData(restored, assay = "RNA", verbose = FALSE))
  expect_equal(dense(layer(again, "RNA", "data")), dense(layer(restored, "RNA", "data")))

  # Selecting cells stays lazy and gives the same values as on the original.
  cells <- SeuratObject::Cells(restored)[c(3, 9, 40, 41)]
  sub_r <- quietly(subset(restored, cells = cells))
  sub_o <- quietly(subset(fx$object, cells = cells))
  for (l in c("counts", "data")) {
    expect_s4_class(layer(sub_r, "RNA", l), "IterableMatrix")
    expect_equal(dense(layer(sub_r, "RNA", l)), dense(layer(sub_o, "RNA", l)))
  }
  expect_equal(SeuratObject::FetchData(restored, vars = c("batch", "rna_r-1", "PC_1", "adt_a-2")),
               SeuratObject::FetchData(fx$object, vars = c("batch", "rna_r-1", "PC_1", "adt_a-2")))

  # A second PCA on the restored scaled data gives the same components.
  pca <- quietly(Seurat::RunPCA(restored, assay = "RNA", features = SeuratObject::VariableFeatures(restored),
                                npcs = 5, approx = FALSE, reduction.name = "pca2", verbose = FALSE))
  expect_equal(abs(SeuratObject::Embeddings(pca[["pca2"]])), abs(SeuratObject::Embeddings(fx$object[["pca"]])),
               ignore_attr = TRUE, tolerance = 1e-6)
})

test_that("saving and opening do not materialize layers or copy matrices", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  fx <- local_workflow_object()
  bytes_before <- store_bytes(fx$stores)
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "workflow", pkg)

  installed <- file.path(res$directory, "bpcells")
  expect_equal(store_bytes(list.dirs(installed, recursive = FALSE)), bytes_before)
  expect_length(list.dirs(installed, recursive = FALSE), 2)

  # Opening reads and writes nothing in the resource and in the temp directory.
  state <- tree_md5(res$directory)
  tmp <- list.files(tempdir(), recursive = TRUE, all.files = TRUE)
  restored <- open_res(res$directory)
  expect_identical(tree_md5(res$directory), state)
  expect_identical(list.files(tempdir(), recursive = TRUE, all.files = TRUE), tmp)

  # A lazy layer reads a few columns without the rest being loaded: asking for
  # one column of a layer returns just that column.
  expect_equal(dim(dense(layer(restored, "RNA", "data")[, 5, drop = FALSE])), c(300, 1))
})
