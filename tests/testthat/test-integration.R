# End-to-end tests against a synthetic data package installed with
# R CMD INSTALL into a disposable library. The adapter is registered through
# projectData's own mechanism; these tests never attach projectData.Seurat.

attach_fixture <- function(inst, lib = inst$lib, ...) {
  projectData::data_loader_add(projectData_loaders())
  projectData::data_attach(inst$pkg, lib.loc = lib, ...)
}

values <- function(obj, assay = "RNA", layer = "counts") {
  dense(SeuratObject::LayerData(obj[[assay]], layer = layer))
}

test_that("registration and catalog never open a resource", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  counter <- local_open_counter()
  attach_fixture(inst)

  cat <- projectData::data_catalog()
  rows <- cat[cat$object %in% c("obj_a", "obj_b"), ]
  expect_equal(nrow(rows), 2)
  expect_true(all(rows$state == "unopened"))
  expect_true(all(rows$storage == "disk-backed"))
  expect_true(all(rows$loader == "projectData.Seurat::seurat"))
  expect_length(counter$log, 0)
})

test_that("first access restores lazily, once, with correct values and independence", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  counter <- local_open_counter()
  attach_fixture(inst)
  search_before <- search()

  a <- get("obj_a", envir = as.environment("projectData:data"))
  expect_identical(counter$log, paste0(inst$pkg, "/obj_a"))
  expect_s4_class(a, "Seurat")
  expect_identical(search(), search_before)
  expect_false("package:Seurat" %in% search())

  b <- projectData::data_get("obj_b")
  expect_identical(counter$log, paste0(inst$pkg, "/", c("obj_a", "obj_b")))
  expect_equal(values(a), inst$expected$obj_a$rna)
  expect_equal(values(b), inst$expected$obj_b$rna)
  expect_equal(values(b, "ADT"), inst$expected$obj_b$adt)
  expect_false(identical(colnames(a), colnames(b)))

  # A second access is served from the cache.
  expect_identical(projectData::data_get("obj_a"), a)
  expect_length(counter$log, 2)
})

test_that("a read-only installation opens from an unrelated working directory", {
  skip_on_os("windows")
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  installed <- file.path(inst$lib, inst$pkg)
  before <- tree_md5(installed)
  local_read_only(installed)
  cwd <- withr::local_tempdir("elsewhere-")
  withr::local_dir(cwd)
  attach_fixture(inst)

  obj <- projectData::data_get("obj_a")

  expect_equal(values(obj), inst$expected$obj_a$rna)
  expect_identical(normalizePath(getwd()), normalizePath(cwd))
  expect_length(list.files(cwd, all.files = TRUE, no.. = TRUE), 0)
  expect_identical(tree_md5(installed), before)
})

test_that("a missing layer fails the resource and data_retry() recovers it", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  attach_fixture(inst)
  layer_dir <- file.path(inst$lib, inst$pkg, "extdata", "obj_a", "rna_data")
  backup <- file.path(withr::local_tempdir(), "rna_data")
  file.rename(layer_dir, backup)

  expect_error(projectData::data_get("obj_a"), "RNA/data")
  cat <- projectData::data_catalog()
  expect_equal(cat$state[cat$object == "obj_a"], "failed")

  file.rename(backup, layer_dir)
  projectData::data_retry(inst$pkg, "obj_a")
  obj <- projectData::data_get("obj_a")
  expect_equal(values(obj, layer = "data"), inst$expected$obj_a$rna * 2)
})

test_that("a retained object survives data_detach()", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  attach_fixture(inst)
  obj <- projectData::data_get("obj_a")
  projectData::data_detach()
  expect_equal(values(obj), inst$expected$obj_a$rna)
  expect_true(dir.exists(file.path(inst$lib, inst$pkg, "extdata", "obj_a", "rna_counts")))
})

test_that("a library copied to another path still opens", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  lib2 <- withr::local_tempdir("relocated-lib-")
  file.copy(file.path(inst$lib, inst$pkg), lib2, recursive = TRUE)
  unlink(file.path(inst$lib, inst$pkg), recursive = TRUE)
  attach_fixture(inst, lib = lib2)

  obj <- projectData::data_get("obj_b")

  expect_equal(values(obj), inst$expected$obj_b$rna)
  # The object points at the new location, not the build-time path.
  mat <- SeuratObject::LayerData(obj[["RNA"]], layer = "counts")
  expect_match(paste(utils::capture.output(print(mat)), collapse = "\n"),
               normalizePath(lib2), fixed = TRUE)
})

test_that("a symlinked library opens", {
  skip_on_os("windows")
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  link <- file.path(withr::local_tempdir("linkparent-"), "lib-link")
  file.symlink(inst$lib, link)
  attach_fixture(inst, lib = link)

  obj <- projectData::data_get("obj_a")

  expect_equal(values(obj), inst$expected$obj_a$rna)
})

test_that("an adapter that is not registered is resolved from the manifest", {
  inst <- local_installed_seurat_pkg()
  local_clean_projectData()
  skip_if_not(nzchar(system.file(package = "projectData.Seurat")),
              "projectData.Seurat is not installed in a library path")
  projectData::data_attach(inst$pkg, lib.loc = inst$lib)
  obj <- projectData::data_get("obj_a")
  expect_s4_class(obj, "Seurat")
})
