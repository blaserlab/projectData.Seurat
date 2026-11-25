test_that("a lazily normalized object keeps its physical stores: one copy per store, not per layer", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  originals <- tree_md5(fx$sandbox)

  res <- quiet_save(fx$object, "lazyobj", pkg)

  # Five layers, four of them BPCells (counts, data, scaled share store A; ADT
  # counts is store B): exactly two physical stores exist, not four.
  expect_equal(sum(res$layers$kind == "bpcells"), 4)
  expect_equal(nrow(res$backing), 2)
  on_disk <- list.files(file.path(res$directory, "bpcells"))
  expect_setequal(on_disk, c("RNA_counts", "ADT_counts"))
  expect_setequal(strsplit(res$backing$layers[res$backing$id == "RNA_counts"], ", ")[[1]],
                  c("RNA/counts", "RNA/data", "RNA/scaled"))
  expect_equal(res$layers$n_stores[res$layers$layer == "memlayer"], 0)

  # Identities and sizes: each staged store has the file names and byte sizes
  # of the original, and the totals add up with nothing extra.
  for (i in seq_len(nrow(res$backing))) {
    expect_identical(store_files(file.path(res$directory, res$backing$path[i])),
                     store_files(res$backing$source[i]))
  }
  expect_setequal(res$backing$source, normalizePath(fx$stores, winslash = "/"))
  copied <- list.files(file.path(res$directory, "bpcells"), recursive = TRUE, full.names = TRUE)
  original_files <- list.files(fx$stores, recursive = TRUE, full.names = TRUE)
  expect_equal(sum(file.size(copied)), sum(file.size(original_files)))
  expect_equal(sum(res$backing$bytes), sum(file.size(original_files)))
  # Copying per layer would have cost the shared store three times over.
  per_layer <- vapply(strsplit(res$layers$stores, ", "), function(ids) {
    sum(res$backing$bytes[res$backing$id %in% ids])
  }, 1)
  expect_gt(sum(per_layer), sum(file.size(copied)))

  # Whole resource is exactly: object.rds, backing.dcf, bpcells/.
  expect_setequal(list.files(res$directory), c("object.rds", "backing.dcf", "bpcells"))

  # The originals are byte-identical.
  expect_identical(tree_md5(fx$sandbox), originals)
})

test_that("lazy operation graphs and sharing survive; values are the lazy values, not the counts", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "lazyobj", pkg)
  obj <- open_res(res$directory)

  for (l in c("counts", "data", "scaled")) {
    expect_s4_class(layer(obj, "RNA", l), "IterableMatrix")
    expect_identical(class(layer(obj, "RNA", l))[1], class(layer(fx$object, "RNA", l))[1])
    expect_identical(operation_signature(layer(obj, "RNA", l)),
                     operation_signature(layer(fx$object, "RNA", l)))
  }
  expect_true(any(grepl("log1p", operation_signature(layer(obj, "RNA", "data")))))
  expect_true(any(grepl("Shift|Scale", operation_signature(layer(obj, "RNA", "scaled")))))

  shared <- unique(c(dirs_of(layer(obj, "RNA", "counts")), dirs_of(layer(obj, "RNA", "data")),
                     dirs_of(layer(obj, "RNA", "scaled"))))
  expect_length(shared, 1)
  expect_match(shared, "bpcells/RNA_counts$")
  expect_false(identical(dirs_of(layer(obj, "ADT", "counts")), shared))

  expect_equal(dense(layer(obj, "RNA", "counts")), fx$rna)
  expect_equal(dense(layer(obj, "RNA", "data")), fx$data)
  expect_equal(dense(layer(obj, "RNA", "scaled")), fx$scaled)
  expect_equal(dense(layer(obj, "ADT", "counts")), fx$adt)
  # The in-memory layer stays in memory, identical.
  expect_identical(layer(obj, "RNA", "memlayer"), layer(fx$object, "RNA", "memlayer"))
  expect_false(methods::is(layer(obj, "RNA", "memlayer"), "IterableMatrix"))
  expect_identical(SeuratObject::Layers(obj[["RNA"]]), SeuratObject::Layers(fx$object[["RNA"]]))
  expect_identical(unname(obj$group), unname(fx$object$group))
  expect_identical(SeuratObject::Reductions(obj), "pca")
})

test_that("the saved resource does not depend on the original backing files", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "lazyobj", pkg)
  unlink(fx$stores, recursive = TRUE)
  obj <- open_res(res$directory)
  expect_equal(dense(layer(obj, "RNA", "data")), fx$data)
})

test_that("saving never modifies the caller's object or its references", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  before <- fx$object
  dirs_before <- lapply(c("counts", "data", "scaled"), \(l) dirs_of(layer(fx$object, "RNA", l)))
  quiet_save(fx$object, "lazyobj", pkg)
  expect_identical(fx$object, before)
  expect_identical(lapply(c("counts", "data", "scaled"), \(l) dirs_of(layer(fx$object, "RNA", l))),
                   dirs_before)
  expect_true(all(dir.exists(fx$stores)))
})

test_that("native SaveSeuratRds() cannot represent a lazy layer (why it is not used)", {
  skip_if_no_seurat_stack()
  skip_unless_installed("fs")
  if (!"move" %in% names(formals(SeuratObject::SaveSeuratRds))) {
    # SeuratObject 5.0.0 has no `move` argument: the native function cannot move
    # on-disk layers into the saved directory at all in that version, so the
    # lazy-layer behavior below cannot even be exercised.
    expect_false("move" %in% names(formals(SeuratObject::SaveSeuratRds)))
    return(invisible())
  }
  fx <- local_lazy_object()
  dest <- withr::local_tempdir()
  save_native(fx$object, file.path(dest, "object.rds"))
  withr::local_dir(dest)
  restored <- suppressWarnings(SeuratObject::LoadSeuratRds("object.rds"))
  data <- dense(suppressWarnings(layer(restored, "RNA", "data")))
  # What matters: the lazy values are not restored. Observed on Linux (SeuratObject
  # 5.4.0, BPCells 0.3.0): the layer comes back as the raw counts. On the macOS CI
  # runner it came back empty ("Layer 'data' is empty"); the cause was not
  # investigated, so only the common outcome is asserted.
  expect_false(isTRUE(all.equal(data, fx$data)))
  if (length(data)) expect_equal(data, fx$rna)
})

test_that("a real Seurat workflow (NormalizeData, ScaleData) round-trips with one store", {
  skip_if_no_seurat_stack()
  skip_unless_installed("Seurat")
  p <- local_plain_object(seed = 5, n_cells = 80, n_genes = 300)
  obj <- suppressWarnings(suppressMessages({
    o <- Seurat::NormalizeData(p$object, verbose = FALSE)
    o <- Seurat::FindVariableFeatures(o, nfeatures = 10, verbose = FALSE)
    Seurat::ScaleData(o, verbose = FALSE)
  }))
  expect_setequal(SeuratObject::Layers(obj[["RNA"]]), c("counts", "data", "scale.data"))
  pkg <- local_source_package()
  res <- quiet_save(obj, "workflow", pkg)
  expect_equal(nrow(res$backing), 1)
  expect_equal(sum(res$layers$kind == "bpcells"), 3)
  back <- open_res(res$directory)
  for (l in c("counts", "data", "scale.data")) {
    expect_equal(dense(layer(back, "RNA", l)), dense(layer(obj, "RNA", l)))
    expect_identical(operation_signature(layer(back, "RNA", l)),
                     operation_signature(layer(obj, "RNA", l)))
  }
})

# Rejections: always before anything is written -------------------------------

expect_nothing_written <- function(pkg, snapshot) {
  expect_identical(tree_md5(pkg), snapshot)
  expect_length(stage_dirs(pkg), 0)
}

test_that("invalid input is refused with nothing written", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  expect_error(quiet_save(1:3, "x", pkg), "must be a Seurat object", class = "projectData.Seurat_save_error")
  for (bad in list(".x", "a b", "1x", "", NA, c("a", "b"), 3)) {
    expect_error(quiet_save(fx$object, bad, pkg), "`name`", class = "projectData.Seurat_save_error")
  }
  expect_error(quiet_save(fx$object, "x", pkg, overwrite = NA), "overwrite")
  expect_error(quiet_save(fx$object, "x", file.path(pkg, "nope")), class = "projectData.Seurat_package_dir_error")
  expect_error(quiet_save(fx$object, "x", withr::local_tempdir()), class = "projectData.Seurat_package_dir_error")
  expect_nothing_written(pkg, snap)
})

test_that("an object with no BPCells directory is refused, not converted", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  m <- as_dgc(fixture_counts(1, paste0("g-", 1:5), paste0("c", 1:4)))
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(m))
  expect_error(quiet_save(obj, "mem", pkg), "no layer is backed by a BPCells directory",
               class = "projectData.Seurat_unsupported_storage")
  expect_nothing_written(pkg, snap)
})

test_that("unsupported or missing backing is refused, listing every offender", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  # A BPCells wrapper around an R matrix is not known to be self-contained.
  wrapped <- methods::as(as_dgc(fx$rna), "IterableMatrix")
  obj <- fx$object
  a <- obj[["RNA"]]
  ly <- methods::slot(a, "layers")
  ly[["wrapped"]] <- wrapped
  methods::slot(a, "layers") <- ly
  methods::slot(obj, "assays")[["RNA"]] <- a
  expect_error(quiet_save(obj, "bad", pkg), "RNA' / layer 'wrapped'.*unsupported storage",
               class = "projectData.Seurat_unsupported_storage")

  unlink(fx$stores[2], recursive = TRUE)
  err <- expect_error(quiet_save(fx$object, "bad", pkg), class = "projectData.Seurat_unsupported_storage")
  expect_match(conditionMessage(err), "does not exist")
  expect_nothing_written(pkg, snap)
})

test_that("missing dependencies give an actionable error before anything is written", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  local_mocked_bindings(missing_dependencies = function(...) "BPCells")
  expect_error(quiet_save(fx$object, "x", pkg), "'BPCells'.*not installed",
               class = "projectData.Seurat_dependency_error")
  expect_nothing_written(pkg, snap)
})

test_that("an object backed by the resource being replaced is refused", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "lazyobj", pkg)
  reopened <- open_res(res$directory)
  snap <- tree_md5(pkg)
  expect_error(quiet_save(reopened, "lazyobj", pkg, overwrite = TRUE),
               "inside the resource being replaced", class = "projectData.Seurat_backing_in_target")
  expect_nothing_written(pkg, snap)
  # Saving the reopened object under another name copies, and does not move, its stores.
  res2 <- quiet_save(reopened, "copy", pkg)
  expect_identical(tree_md5(res$directory), tree_md5(file.path(pkg, "inst/extdata/lazyobj")))
  expect_equal(nrow(res2$backing), 2)
})

# Overwrite --------------------------------------------------------------

test_that("existing targets need overwrite = TRUE, and overwrite replaces only owned files", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  p <- local_plain_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "thing", pkg)
  snap <- tree_md5(pkg)
  expect_error(quiet_save(p$object, "thing", pkg), "already exists", class = "projectData.Seurat_exists")
  expect_nothing_written(pkg, snap)

  res <- quiet_save(p$object, "thing", pkg, overwrite = TRUE)
  expect_true(res$replaced)
  expect_identical(res$manifest_status, "unchanged")
  expect_equal(nrow(res$backing), 1)
  expect_setequal(list.files(file.path(res$directory, "bpcells")), "RNA_counts")
  # No leftovers from the previous resource, and no stage.
  expect_length(stage_dirs(pkg), 0)
  expect_equal(dense(layer(open_res(res$directory), "RNA", "counts")), p$counts)
})

test_that("overwrite never replaces files it does not own", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "data"))
  real <- data.frame(x = 1:3)
  save(real, file = file.path(pkg, "data", "thing.rda"))
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "thing", pkg, overwrite = TRUE), "does not hold a Seurat placeholder",
               class = "projectData.Seurat_not_owned")
  expect_nothing_written(pkg, snap)

  unlink(file.path(pkg, "data", "thing.rda"))
  dir.create(file.path(pkg, "inst/extdata"), recursive = TRUE)
  writeLines("mine", file.path(pkg, "inst/extdata/thing"))
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "thing", pkg, overwrite = TRUE), "not a saved Seurat resource",
               class = "projectData.Seurat_not_owned")
  expect_nothing_written(pkg, snap)
})

# Verification and rollback ---------------------------------------------------

test_that("a staged copy that differs from the original is not committed", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  real_copy <- copy_stores
  local_mocked_bindings(copy_stores = function(stores, staged_resource, fail) {
    real_copy(stores, staged_resource, fail)
    val <- file.path(staged_resource, stores$rel[1], "val")
    writeBin(raw(0), val)
  })
  expect_error(quiet_save(fx$object, "x", pkg), "differs in file names or sizes",
               class = "projectData.Seurat_verification_error")
  expect_nothing_written(pkg, snap)
})

test_that("a redundant extra copy in the staged resource is detected", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  real_copy <- copy_stores
  local_mocked_bindings(copy_stores = function(stores, staged_resource, fail) {
    real_copy(stores, staged_resource, fail)
    dup <- file.path(staged_resource, backing_dir, "dup")
    dir.create(dup)
    file.copy(list.files(file.path(staged_resource, stores$rel[1]), full.names = TRUE), dup)
  })
  expect_error(quiet_save(fx$object, "x", pkg), "do not match the physical stores",
               class = "projectData.Seurat_verification_error")
  expect_nothing_written(pkg, snap)
})

test_that("a change to an original during saving aborts before commit", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  real_copy <- copy_stores
  local_mocked_bindings(copy_stores = function(stores, staged_resource, fail) {
    real_copy(stores, staged_resource, fail)
    cat("x", file = file.path(stores$path[1], "touched"))
  })
  expect_error(quiet_save(fx$object, "x", pkg), "original backing directory changed",
               class = "projectData.Seurat_verification_error")
  expect_nothing_written(pkg, snap)
})

test_that("a failure while committing restores a fresh package exactly", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  dirs <- list.dirs(pkg)
  real <- reconcile_manifest
  local_mocked_bindings(reconcile_manifest = function(root, manifest, ..., write = TRUE) {
    if (write) stop("simulated manifest failure")
    real(root, manifest, ..., write = write)
  })
  expect_error(quiet_save(fx$object, "x", pkg), "simulated manifest failure.*previous files were restored")
  expect_nothing_written(pkg, snap)
  expect_identical(list.dirs(pkg), dirs)
})

test_that("a failure while overwriting restores the previous resource, placeholder and manifest", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  p <- local_plain_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "thing", pkg)
  snap <- tree_md5(pkg)
  real <- reconcile_manifest
  local_mocked_bindings(reconcile_manifest = function(root, manifest, ..., write = TRUE) {
    if (write) stop("simulated manifest failure")
    real(root, manifest, ..., write = write)
  })
  expect_error(quiet_save(p$object, "thing", pkg, overwrite = TRUE), "previous files were restored")
  expect_nothing_written(pkg, snap)
  expect_true(all(dir.exists(p$sandbox)))
  expect_true(dir.exists(file.path(p$sandbox, "plainstore")))
})
