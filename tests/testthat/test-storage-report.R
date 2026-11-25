test_that("the report counts logical layers and physical stores of the lazy fixture", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  rep <- seurat_storage_report(fx$object)

  expect_s3_class(rep, "projectData.Seurat_storage_report")
  expect_named(rep$layers, c("assay", "layer", "representation", "operations", "backing"))
  expect_named(rep$stores, c("store", "path", "files", "bytes", "layers"))
  expect_equal(rep$n_layers, 5L)
  expect_equal(rep$n_stores, 2L)
  expect_equal(nrow(rep$layers), rep$n_layers)
  expect_equal(nrow(rep$stores), rep$n_stores)

  by_layer <- function(a, l) rep$layers[rep$layers$assay == a & rep$layers$layer == l, ]
  expect_equal(by_layer("RNA", "counts")$representation, "BPCells")
  expect_equal(by_layer("RNA", "counts")$operations, 0L)
  expect_equal(by_layer("RNA", "data")$representation, "Lazy BPCells")
  expect_gt(by_layer("RNA", "data")$operations, 0L)
  expect_equal(by_layer("RNA", "scaled")$representation, "Lazy BPCells")
  expect_equal(by_layer("RNA", "memlayer")$representation, "In memory")
  expect_equal(by_layer("RNA", "memlayer")$backing, "")
  expect_equal(by_layer("ADT", "counts")$representation, "BPCells")

  # counts, data and scaled read one store; ADT reads the other
  expect_length(unique(rep$layers$backing[rep$layers$assay == "RNA" &
                                            rep$layers$layer %in% c("counts", "data", "scaled")]), 1L)
  expect_false(identical(by_layer("RNA", "counts")$backing, by_layer("ADT", "counts")$backing))
  shared <- rep$stores[rep$stores$store == by_layer("RNA", "counts")$backing, ]
  expect_setequal(shared$layers[[1]], c("RNA/counts", "RNA/data", "RNA/scaled"))
})

test_that("reported sizes are measured file sizes and match the directories", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  rep <- seurat_storage_report(fx$object)
  expected <- vapply(fx$stores, function(d) sum(store_files(d)), 1)
  got <- stats::setNames(rep$stores$bytes, basename(rep$stores$path))
  expect_equal(got[basename(fx$stores)], stats::setNames(expected, basename(fx$stores)))
  expect_true(all(rep$stores$files > 0))
})

test_that("reporting reads no values, writes nothing and leaves the object unchanged", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  before_files <- tree_md5(fx$sandbox)
  before_object <- fx$object
  tmp_before <- list.files(tempdir(), recursive = TRUE)
  cwd <- getwd()

  seurat_storage_report(fx$object)

  expect_identical(fx$object, before_object)
  expect_identical(tree_md5(fx$sandbox), before_files)
  expect_identical(list.files(tempdir(), recursive = TRUE), tmp_before)
  expect_identical(getwd(), cwd)
})

test_that("a missing backing directory gives NA sizes, not an error", {
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  unlink(file.path(fx$sandbox, "plainstore"), recursive = TRUE)
  rep <- seurat_storage_report(fx$object)
  expect_equal(rep$n_stores, 1L)
  expect_true(is.na(rep$stores$bytes))
})

test_that("an in-memory object reports zero stores and unsupported layers are labelled", {
  skip_if_no_seurat_stack()
  m <- fixture_counts(2, paste0("g", 1:10), paste0("c", 1:6))
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(as_dgc(m)))
  rep <- seurat_storage_report(obj)
  expect_equal(rep$n_stores, 0L)
  expect_true(all(rep$layers$representation == "In memory"))

  skip_unless_installed("DelayedArray")
  a <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = as_dgc(m)))
  methods::slot(a, "layers")$counts <- DelayedArray::DelayedArray(m)
  obj[["DA"]] <- a
  expect_equal(seurat_storage_report(obj)$layers$representation[
    seurat_storage_report(obj)$layers$assay == "DA"], "Unsupported")
})

test_that("the report works on an object restored from a resource and points inside it", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "res", pkg)
  restored <- open_res(file.path(pkg, "inst", "extdata", "res"))
  rep <- seurat_storage_report(restored)
  expect_equal(rep$n_layers, 5L)
  expect_equal(rep$n_stores, 2L)
  expect_true(all(is_inside(rep$stores$path, file.path(pkg, "inst", "extdata", "res"))))
  expect_setequal(rep$stores$store, c("RNA_counts", "ADT_counts"))
})

test_that("a real NormalizeData result is reported as lazy over the counts store", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  fx <- local_plain_object()
  obj <- suppressWarnings(Seurat::NormalizeData(fx$object, verbose = FALSE))
  rep <- seurat_storage_report(obj)
  expect_equal(rep$layers$representation[rep$layers$layer == "counts"], "BPCells")
  expect_equal(rep$layers$representation[rep$layers$layer == "data"], "Lazy BPCells")
  expect_equal(rep$n_stores, 1L)
})

test_that("printing shows the summary and a non-Seurat argument is an error", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  out <- utils::capture.output(print(seurat_storage_report(fx$object)))
  expect_true(any(grepl("Logical layers: 5", out, fixed = TRUE)))
  expect_true(any(grepl("Physical backing stores: 2", out, fixed = TRUE)))
  expect_error(seurat_storage_report(1), "must be a Seurat object", class = "projectData.Seurat_error")
})

test_that("a missing dependency is reported with installation instructions", {
  testthat::local_mocked_bindings(missing_dependencies = function(...) "BPCells")
  err <- expect_error(
    assert_stack("open", seurat_abort), class = "projectData.Seurat_dependency_error"
  )
  expect_match(conditionMessage(err), "install_github", fixed = TRUE)
  expect_match(conditionMessage(err), "data_retry", fixed = TRUE)
})
