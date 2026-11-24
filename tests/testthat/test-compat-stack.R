# Compatibility with the installed SeuratObject and BPCells.
#
# Two kinds of tests. "contract" tests check that the adapter notices when an
# upstream interface it relies on is missing or behaves differently (and fails
# with a message naming it). "canary" tests state, without using the adapter,
# the upstream behavior the design depends on, so that a dependency upgrade that
# changes it fails here first, with a clear name, instead of corrupting a
# resource. A canary failure that reproduces without projectData.Seurat is an
# upstream matter; see tools/README.md for how to report one.

test_that("a compatibility run uses the stack it declares", {
  expected <- Sys.getenv("PROJECTDATA_SEURAT_EXPECT", "")
  if (!nzchar(expected)) {
    if (require_stack()) fail("PROJECTDATA_SEURAT_EXPECT is not set in a compatibility run")
    skip("PROJECTDATA_SEURAT_EXPECT is not set (no stack declared)")
  }
  pairs <- strsplit(strsplit(expected, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  for (p in pairs) {
    actual <- if (identical(p[1], "R")) {
      paste(R.version$major, R.version$minor, sep = ".")
    } else {
      skip_unless_installed(p[1])
      as.character(utils::packageVersion(p[1]))
    }
    expect_true(startsWith(actual, p[2]),
                info = paste0(p[1], ": expected ", p[2], "*, found ", actual))
  }
})

# Contract ------------------------------------------------------------------

test_that("the installed SeuratObject and BPCells satisfy the adapter's contract", {
  skip_if_no_seurat_stack()
  expect_identical(stack_contract_problems(), character())
  expect_invisible(assert_stack("open", seurat_abort))
})

test_that("a BPCells without the matrix-input API is reported by name", {
  skip_if_no_seurat_stack()
  local_mocked_bindings(ns_exports = function(pkg) {
    if (pkg == "BPCells") "write_matrix_dir" else getNamespaceExports(pkg)
  })
  problems <- stack_contract_problems()
  expect_match(problems, "does not export all_matrix_inputs, all_matrix_inputs<-", all = FALSE)
  expect_error(assert_stack("open", seurat_abort), "not compatible.*all_matrix_inputs",
               class = "projectData.Seurat_dependency_error")
})

test_that("a changed MatrixDir class is reported", {
  skip_if_no_seurat_stack()
  real <- class_slots
  local_mocked_bindings(class_slots = function(cls, pkg) {
    s <- real(cls, pkg)
    if (cls == "MatrixDir") s[setdiff(names(s), "dir")] else s
  })
  expect_match(stack_contract_problems(), "no character slot 'dir'", all = FALSE)
  local_mocked_bindings(class_slots = function(cls, pkg) {
    s <- real(cls, pkg)
    if (cls == "MatrixDir") { s["dir"] <- "list"; s } else s
  })
  expect_match(stack_contract_problems(), "no character slot 'dir'", all = FALSE)
})

test_that("a SeuratObject without assay layers or the expected Seurat slots is reported", {
  skip_if_no_seurat_stack()
  real <- class_slots
  local_mocked_bindings(class_slots = function(cls, pkg) {
    s <- real(cls, pkg)
    switch(cls, StdAssay = s[setdiff(names(s), "layers")], Seurat = s[setdiff(names(s), "commands")], s)
  })
  problems <- stack_contract_problems()
  expect_match(problems, "'StdAssay' has no slot 'layers'", all = FALSE)
  expect_match(problems, "lacks slot\\(s\\) commands", all = FALSE)
})

test_that("both authoring and opening refuse an incompatible stack before doing anything", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  local_mocked_bindings(stack_contract_problems = function() "BPCells 9.9.9 does not export all_matrix_inputs")
  expect_error(open_res(r$dir), "BPCells 9.9.9", class = "projectData.Seurat_dependency_error")
  fx <- local_lazy_object()
  expect_error(quiet_save(fx$object, "x", pkg), "BPCells 9.9.9", class = "projectData.Seurat_dependency_error")
  expect_identical(tree_md5(pkg), snap)
  expect_length(stage_dirs(pkg), 0)
})

test_that("check_retargeted() detects changed classes, operations, storage and directories", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  m <- layer(fx$object, "RNA", "data")
  leaves <- BPCells::all_matrix_inputs(m)
  dirs <- vapply(leaves, function(l) l@dir, "")
  same <- retarget_leaves(m, function(l) l)
  expect_identical(check_retargeted(m, same, dirs), character())

  expect_match(check_retargeted(m, m * 2, dirs), "queued BPCells operations changed", all = FALSE)
  materialized <- suppressWarnings(BPCells::write_matrix_memory(m))
  expect_match(check_retargeted(m, materialized, dirs), "storage changed from bpcells to unsupported", all = FALSE)
  expect_match(check_retargeted(m, same, "elsewhere"), "not set as requested", all = FALSE)
  expect_match(check_retargeted(m, m[1:5, ], dirs), "dimensions changed", all = FALSE)
})

test_that("a BPCells that does not retarget faithfully makes open() fail, naming the layer", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  # Simulates `all_matrix_inputs<-` dropping the lazy operations.
  local_mocked_bindings(retarget_leaves = function(m, fn) {
    for (l in BPCells::all_matrix_inputs(m)) if (methods::is(l, "MatrixDir")) fn(l)
    BPCells::all_matrix_inputs(m)[[1]]
  })
  expect_error(open_res(r$dir), "layer RNA/counts was not restored faithfully",
               class = "projectData.Seurat_resource_error")
})

# Canaries: upstream behavior the design depends on ---------------------------

test_that("canary: BPCells leaves are reported, shared directories are shared, and retargeting keeps the graph", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  counts <- layer(fx$object, "RNA", "counts")
  scaled <- layer(fx$object, "RNA", "scaled")

  expect_identical(vapply(BPCells::all_matrix_inputs(counts), function(l) class(l)[1], ""), "MatrixDir")
  expect_identical(classify_layer(scaled)$kind, "bpcells")
  expect_identical(dirs_of(scaled), dirs_of(counts))

  copy <- file.path(withr::local_tempdir(), "copy")
  file.copy(fx$stores[1], dirname(copy), recursive = TRUE)
  file.rename(file.path(dirname(copy), "storeA"), copy)
  moved <- retarget_leaves(scaled, function(l) { l@dir <- copy; l })
  expect_identical(dirs_of(moved), normalizePath(copy, winslash = "/"))
  expect_identical(operation_graph(moved), operation_graph(scaled))
  expect_equal(dense(moved), fx$scaled)
  # The original object still points at the original directory.
  expect_identical(dirs_of(scaled), dirs_of(counts))

  # A graph with a retargeted leaf survives serialization unchanged.
  rds <- file.path(withr::local_tempdir(), "m.rds")
  saveRDS(moved, rds)
  expect_equal(dense(readRDS(rds)), fx$scaled)
})

test_that("canary: assay layers are set by slot and keep their order and kind", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  obj <- map_bpcells_layers(fx$object, function(m, assay, lyr) m)
  expect_identical(SeuratObject::Layers(obj[["RNA"]]), SeuratObject::Layers(fx$object[["RNA"]]))
  expect_identical(SeuratObject::Layers(obj[["RNA"]]), c("counts", "data", "scaled", "memlayer"))
  expect_s4_class(methods::slot(obj[["RNA"]], "layers")[["memlayer"]], "dgCMatrix")
})

test_that("canary: NormalizeData keeps BPCells counts lazy over the same store", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  p <- local_plain_object(seed = 5, n_cells = 80, n_genes = 300)
  obj <- suppressWarnings(suppressMessages(Seurat::NormalizeData(p$object, verbose = FALSE)))
  data <- layer(obj, "RNA", "data")
  expect_s4_class(data, "IterableMatrix")
  expect_identical(classify_layer(data)$kind, "bpcells")
  expect_identical(dirs_of(data), dirs_of(layer(obj, "RNA", "counts")))
  expect_match(operation_signature(data), "log1p", all = FALSE)
})

test_that("canary: ScaleData on BPCells yields storage the adapter supports", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  p <- local_plain_object(seed = 5, n_cells = 80, n_genes = 300)
  obj <- suppressWarnings(suppressMessages({
    o <- Seurat::NormalizeData(p$object, verbose = FALSE)
    Seurat::ScaleData(o, features = rownames(o)[1:30], verbose = FALSE)
  }))
  scaled <- layer(obj, "RNA", "scale.data")
  info <- classify_layer(scaled)
  # Lazy over the shared store, or an ordinary in-memory matrix, depending on the
  # Seurat version; both are preserved, anything else is not supported.
  expect_true(info$kind %in% c("bpcells", "memory"))
  if (identical(info$kind, "bpcells")) {
    expect_identical(dirs_of(scaled), dirs_of(layer(obj, "RNA", "counts")))
  }
})
