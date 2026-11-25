# BPCells directories written with compress = TRUE are copied byte for byte and
# must behave like uncompressed ones: same values, lazy operations kept, one
# physical store for layers that share it.

raw_layer <- function(obj, lyr) methods::slot(obj[["RNA"]], "layers")[[lyr]]

local_compressed_object <- function(env = parent.frame()) {
  sandbox <- withr::local_tempdir("seurat-compressed-", .local_envir = env)
  cells <- paste0("c", 1:12)
  rna <- fixture_counts(11, paste0("g-", 1:25), cells)
  d <- BPCells::write_matrix_dir(as_dgc(rna), file.path(sandbox, "zstore"), compress = TRUE)
  norm <- log1p(BPCells::multiply_cols(d, 1e4 / colSums(rna)))
  assay <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = d))
  SeuratObject::LayerData(assay, "data") <- norm
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(assay))
  list(object = obj, sandbox = sandbox, rna = rna, data = dense(norm), store = file.path(sandbox, "zstore"))
}

test_that("a compressed backing directory round-trips with values and lazy operations intact", {
  skip_if_no_seurat_stack()
  fx <- local_compressed_object()
  expect_true(BPCells::all_matrix_inputs(raw_layer(fx$object, "counts"))[[1]]@compressed)
  before <- tree_md5(fx$store)
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "zobj", pkg)

  expect_identical(tree_md5(fx$store), before)
  restored <- open_res(res$directory)
  expect_equal(unname(dense(layer(restored, "RNA", "counts"))), unname(fx$rna), tolerance = 0)
  expect_equal(unname(dense(layer(restored, "RNA", "data"))), unname(fx$data), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(unname(dense(layer(restored, "RNA", "data"))), unname(fx$rna))))

  leaves <- unlist(lapply(c("counts", "data"), function(l) BPCells::all_matrix_inputs(raw_layer(restored, l))))
  expect_true(all(vapply(leaves, function(x) x@compressed, logical(1))))
  expect_length(unique(vapply(leaves, function(x) x@dir, character(1))), 1)
  expect_identical(length(list.dirs(file.path(res$directory, "bpcells"), recursive = FALSE)), 1L)
  store <- list.dirs(file.path(res$directory, "bpcells"), recursive = FALSE)
  expect_identical(tree_md5(store), tree_md5(fx$store))
})
