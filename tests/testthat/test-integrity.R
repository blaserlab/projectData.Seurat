# What the pre-commit verification does and does not establish, and regression
# tests for the defining storage guarantee: layers sharing one physical BPCells
# matrix keep sharing one copy, and their lazy operations survive.
#
# Three tiers, deliberately kept apart (see ?save_seurat_object):
#   structural       files, sidecar, manifest, store identity and file sizes
#   numerical        values: all of them for small layers, a sample for large ones
#   operation graph  the queued BPCells operations and their parameters
# File checksums are not computed (see AGENTS.md).

# Operation graph ---------------------------------------------------------------

test_that("operation_graph() sees parameters that the printed signature abbreviates", {
  skip_if_no_seurat_stack()
  b <- withr::local_tempdir()
  m <- fixture_counts(3, paste0("g", 1:30), paste0("c", 1:10))
  d <- BPCells::write_matrix_dir(as_dgc(m), file.path(b, "s"), compress = FALSE)
  scale <- 1e4 / colSums(m)
  other <- scale
  other[5] <- other[5] * 2 # the print method shows only the first, second and last
  a1 <- log1p(BPCells::multiply_cols(d, scale))
  a2 <- log1p(BPCells::multiply_cols(d, other))
  expect_identical(operation_signature(a1), operation_signature(a2))
  expect_false(identical(operation_graph(a1), operation_graph(a2)))
  # Different operation or different constant.
  expect_false(identical(operation_graph(a1), operation_graph(a1 * 2)))
  expect_false(identical(operation_graph(a1 * 2), operation_graph(a1 * 3)))
})

test_that("operation_graph() ignores where leaves live and nothing else", {
  skip_if_no_seurat_stack()
  b <- withr::local_tempdir()
  m <- fixture_counts(3, paste0("g", 1:30), paste0("c", 1:10))
  d1 <- BPCells::write_matrix_dir(as_dgc(m), file.path(b, "one"), compress = FALSE)
  d2 <- BPCells::write_matrix_dir(as_dgc(m), file.path(b, "two"), compress = FALSE)
  expect_identical(operation_graph(log1p(d1)), operation_graph(log1p(d2)))
  expect_false(identical(operation_graph(log1p(d1)), operation_graph(d1)))
})

test_that("verification rejects a restored graph or values that differ", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  # check_retargeted() (the loader's own check) would also trip over this; it is
  # disabled so that the staged verification is exercised on its own.
  local_mocked_bindings(operation_graph = function(m) list(random = stats::runif(1)),
                        check_retargeted = function(...) character())
  expect_error(quiet_save(fx$object, "x", pkg), "lazy operation graph changed",
               class = "projectData.Seurat_verification_error")
  expect_identical(tree_md5(pkg), snap)
  expect_length(stage_dirs(pkg), 0)
})

test_that("verification rejects values that differ after restoring", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  real <- sample_values
  calls <- 0L
  local_mocked_bindings(sample_values = function(m, ...) {
    calls <<- calls + 1L
    out <- real(m, ...)
    if (calls %% 2L == 0L) out[1, 1] <- out[1, 1] + 1
    out
  })
  expect_error(quiet_save(fx$object, "x", pkg), "compared values differ",
               class = "projectData.Seurat_verification_error")
  expect_identical(tree_md5(pkg), snap)
})

# Numerical coverage is reported, not implied -------------------------------

test_that("small layers are compared completely, large ones by sample, and the result says which", {
  skip_if_no_seurat_stack()
  m <- as_dgc(fixture_counts(2, paste0("g", 1:20), paste0("c", 1:30)))
  d <- BPCells::write_matrix_dir(m, file.path(withr::local_tempdir(), "s"), compress = FALSE)
  full <- sample_values(d)
  expect_identical(attr(full, "coverage"), "complete")
  expect_equal(ncol(full), 30)
  part <- sample_values(d, full_max = 100)
  expect_identical(attr(part, "coverage"), "sampled (4 of 30 columns)")
  expect_equal(ncol(part), 4)

  fx <- local_lazy_object()
  res <- quiet_save(fx$object, "lazyobj", local_source_package())
  expect_true(all(res$layers$values_compared[res$layers$kind == "bpcells"] == "complete"))
  expect_identical(res$layers$values_compared[res$layers$layer == "memlayer"], "complete (identical)")
  expect_false(anyNA(res$layers$values_compared))
})

test_that("the report says 'sampled' once a layer exceeds the full-comparison size", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  real <- sample_values
  local_mocked_bindings(sample_values = function(m, n = 4L, full_max = 1e6) real(m, n = n, full_max = 10))
  res <- quiet_save(fx$object, "lazyobj", local_source_package())
  expect_true(all(grepl("^sampled \\(4 of 12 columns\\)$",
                        res$layers$values_compared[res$layers$kind == "bpcells"])))
})

# Storage guarantees -------------------------------------------------------------

test_that("counts stay unchanged, normalized layers stay lazy and distinct, scaled stays lazy, one store is shared", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  originals <- tree_md5(fx$sandbox)
  res <- quiet_save(fx$object, "lazyobj", pkg)
  obj <- open_res(res$directory)

  counts <- dense(layer(obj, "RNA", "counts"))
  data <- dense(layer(obj, "RNA", "data"))
  scaled <- dense(layer(obj, "RNA", "scaled"))
  expect_equal(counts, fx$rna)
  expect_equal(data, fx$data)
  expect_equal(scaled, fx$scaled)
  # Numerically distinct: a layer that silently became the counts would fail here.
  expect_false(isTRUE(all.equal(data, counts, check.attributes = FALSE)))
  expect_false(isTRUE(all.equal(scaled, data, check.attributes = FALSE)))
  expect_true(all(data >= 0) && max(data) < max(counts))

  # Lazy: still BPCells operation graphs with their operations queued.
  for (l in c("data", "scaled")) expect_s4_class(layer(obj, "RNA", l), "IterableMatrix")
  expect_true(any(grepl("log1p", operation_signature(layer(obj, "RNA", "data")))))
  expect_gt(length(operation_signature(layer(obj, "RNA", "scaled"))),
            length(operation_signature(layer(obj, "RNA", "data"))))
  expect_false(methods::is(layer(obj, "RNA", "data"), "dgCMatrix"))

  # Shared, not duplicated: three RNA layers, one store; two stores overall.
  rna_dirs <- unique(unlist(lapply(c("counts", "data", "scaled"), \(l) dirs_of(layer(obj, "RNA", l)))))
  expect_length(rna_dirs, 1)
  expect_equal(nrow(res$backing), 2)
  expect_length(list.dirs(file.path(res$directory, "bpcells"), recursive = FALSE), 2)

  # The restored object reads from the resource, not from the author's files.
  resource <- normalizePath(res$directory, winslash = "/")
  all_dirs <- unlist(lapply(list(c("RNA", "counts"), c("RNA", "data"), c("RNA", "scaled"),
                                 c("ADT", "counts")), \(x) dirs_of(layer(obj, x[1], x[2]))))
  expect_true(all(startsWith(all_dirs, resource)))
  expect_false(any(startsWith(all_dirs, normalizePath(fx$sandbox, winslash = "/"))))

  # Nothing of the author's was modified or moved.
  expect_identical(tree_md5(fx$sandbox), originals)
})

test_that("opening copies nothing: no new files anywhere, and the resource is unchanged", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  res <- quiet_save(fx$object, "lazyobj", local_source_package())
  listing <- function() sort(list.files(tempdir(), recursive = TRUE, all.files = TRUE, include.dirs = TRUE))
  before <- list(temp = listing(), resource = tree_md5(res$directory),
                 sizes = snapshot_tree(res$directory))
  obj <- open_res(res$directory)
  expect_equal(dense(layer(obj, "RNA", "data")), fx$data)
  expect_identical(listing(), before$temp)
  expect_identical(tree_md5(res$directory), before$resource)
  expect_identical(snapshot_tree(res$directory), before$sizes)
})

test_that("serialization materializes nothing: the object file is small next to the matrix it points to", {
  skip_if_no_seurat_stack()
  base <- withr::local_tempdir("big-")
  m <- fixture_counts(8, paste0("g", 1:1000), paste0("c", 1:300))
  d <- BPCells::write_matrix_dir(as_dgc(m), file.path(base, "store"), compress = FALSE)
  assay <- suppressWarnings(SeuratObject::CreateAssay5Object(counts = d))
  SeuratObject::LayerData(assay, "data") <- log1p(BPCells::multiply_cols(d, 1e4 / colSums(m)))
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(assay))
  res <- quiet_save(obj, "big", local_source_package())
  rds <- file.size(file.path(res$directory, "object.rds"))
  expect_lt(rds, 0.1 * sum(res$backing$bytes))
  expect_equal(nrow(res$backing), 1)
  back <- open_res(res$directory)
  expect_s4_class(layer(back, "RNA", "data"), "IterableMatrix")
  expect_true(any(grepl("log1p", operation_signature(layer(back, "RNA", "data")))))
  # A column of the lazy layer is correct without reading the whole matrix.
  expect_equal(dense(layer(back, "RNA", "data")[, 7]), dense(layer(obj, "RNA", "data")[, 7]))
})

test_that("a real Seurat workflow keeps data and scale.data lazy over the one shared store", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  p <- local_plain_object(seed = 5, n_cells = 80, n_genes = 300)
  obj <- suppressWarnings(suppressMessages({
    o <- Seurat::NormalizeData(p$object, verbose = FALSE)
    Seurat::ScaleData(o, features = rownames(o)[1:30], verbose = FALSE)
  }))
  res <- quiet_save(obj, "workflow", local_source_package())
  back <- open_res(res$directory)
  expect_equal(nrow(res$backing), 1)
  for (l in c("counts", "data", "scale.data")) {
    expect_s4_class(layer(back, "RNA", l), "IterableMatrix")
    expect_identical(operation_graph(layer(back, "RNA", l)), operation_graph(layer(obj, "RNA", l)))
  }
  data <- dense(layer(back, "RNA", "data"))
  expect_false(isTRUE(all.equal(data, p$counts, check.attributes = FALSE)))
  expect_equal(data, dense(layer(obj, "RNA", "data")))
  expect_equal(dense(layer(back, "RNA", "scale.data")), dense(layer(obj, "RNA", "scale.data")))
})
