# Author with save_seurat_object(), install the data package into a disposable
# library with R CMD INSTALL, and consume it through projectData.

# Builds and installs a package with a lazy multi-assay object and a plain one.
local_authored_install <- function(env = parent.frame()) {
  skip_integration()
  skip_if_no_seurat_stack()
  fx <- local_lazy_object(env = env)
  plain <- local_plain_object(env = env)
  src <- local_source_package("authoredData", env = env)
  quiet_save(fx$object, "lazyobj", src)
  quiet_save(plain$object, "plainobj", src)
  lib <- install_source_package(src, env = env)
  list(fx = fx, plain = plain, src = src, lib = lib, pkg = "authoredData")
}

attach_authored <- function(inst, lib = inst$lib) {
  projectData::data_loader_add(projectData_loaders())
  projectData::data_attach(inst$pkg, lib.loc = lib)
}

test_that("authored resources register, open lazily and keep lazy storage semantics", {
  inst <- local_authored_install()
  local_clean_projectData()
  counter <- local_open_counter()
  attach_authored(inst)
  cat <- projectData::data_catalog()
  rows <- cat[cat$object %in% c("lazyobj", "plainobj"), ]
  expect_true(all(rows$state == "unopened"))
  expect_true(all(rows$storage == "disk-backed"))
  expect_length(counter$log, 0)

  obj <- projectData::data_get("lazyobj")
  expect_s4_class(obj, "Seurat")
  expect_equal(dense(layer(obj, "RNA", "counts")), inst$fx$rna)
  expect_equal(dense(layer(obj, "RNA", "data")), inst$fx$data)
  expect_equal(dense(layer(obj, "RNA", "scaled")), inst$fx$scaled)
  expect_equal(dense(layer(obj, "ADT", "counts")), inst$fx$adt)
  expect_true(any(grepl("log1p", operation_signature(layer(obj, "RNA", "data")))))
  expect_length(unique(unlist(lapply(c("counts", "data", "scaled"), \(l) dirs_of(layer(obj, "RNA", l))))), 1)

  plain <- projectData::data_get("plainobj")
  expect_equal(dense(layer(plain, "RNA", "counts")), inst$plain$counts)

  # The installed tree holds one store per physical matrix: 2 + 1, not 3 + 1 + 1.
  stores <- list.dirs(file.path(inst$lib, inst$pkg, "extdata"), recursive = TRUE)
  stores <- stores[basename(dirname(stores)) == "bpcells"]
  expect_length(stores, 3)
})

test_that("the installed resource is independent of the author's original files", {
  inst <- local_authored_install()
  local_clean_projectData()
  unlink(c(inst$fx$stores, file.path(inst$plain$sandbox, "plainstore")), recursive = TRUE)
  attach_authored(inst)
  obj <- projectData::data_get("lazyobj")
  expect_equal(dense(layer(obj, "RNA", "data")), inst$fx$data)
})

test_that("a read-only installation opens from an unrelated working directory, writing nothing", {
  skip_on_os("windows")
  inst <- local_authored_install()
  local_clean_projectData()
  installed <- file.path(inst$lib, inst$pkg)
  before <- tree_md5(installed)
  local_read_only(installed)
  cwd <- withr::local_tempdir("elsewhere-")
  withr::local_dir(cwd)
  attach_authored(inst)
  obj <- projectData::data_get("lazyobj")
  expect_equal(dense(layer(obj, "RNA", "scaled")), inst$fx$scaled)
  expect_identical(normalizePath(getwd()), normalizePath(cwd))
  expect_length(list.files(cwd, all.files = TRUE, no.. = TRUE), 0)
  expect_identical(tree_md5(installed), before)
})

test_that("a relocated library opens and the object references the new location", {
  inst <- local_authored_install()
  local_clean_projectData()
  lib2 <- withr::local_tempdir("relocated-lib-")
  file.copy(file.path(inst$lib, inst$pkg), lib2, recursive = TRUE)
  unlink(file.path(inst$lib, inst$pkg), recursive = TRUE)
  attach_authored(inst, lib = lib2)
  obj <- projectData::data_get("lazyobj")
  expect_equal(dense(layer(obj, "RNA", "data")), inst$fx$data)
  expect_true(all(startsWith(dirs_of(layer(obj, "RNA", "data")), normalizePath(lib2, winslash = "/"))))
})

test_that("a symlinked library opens", {
  skip_on_os("windows")
  inst <- local_authored_install()
  local_clean_projectData()
  link <- file.path(withr::local_tempdir("linkparent-"), "lib-link")
  file.symlink(inst$lib, link)
  attach_authored(inst, lib = link)
  obj <- projectData::data_get("plainobj")
  expect_equal(dense(layer(obj, "RNA", "counts")), inst$plain$counts)
})

test_that("a retained object survives data_detach(); files stay installed", {
  inst <- local_authored_install()
  local_clean_projectData()
  attach_authored(inst)
  obj <- projectData::data_get("lazyobj")
  projectData::data_detach()
  expect_equal(dense(layer(obj, "RNA", "data")), inst$fx$data)
  expect_true(dir.exists(file.path(inst$lib, inst$pkg, "extdata", "lazyobj", "bpcells", "RNA_counts")))
})

test_that("a damaged installation fails the resource with the missing store, and data_retry() recovers", {
  inst <- local_authored_install()
  local_clean_projectData()
  attach_authored(inst)
  store <- file.path(inst$lib, inst$pkg, "extdata", "lazyobj", "bpcells", "ADT_counts")
  backup <- file.path(withr::local_tempdir(), "ADT_counts")
  file.rename(store, backup)
  expect_error(projectData::data_get("lazyobj"), "missing backing directory: bpcells/ADT_counts")
  expect_equal(projectData::data_catalog()$state[projectData::data_catalog()$object == "lazyobj"], "failed")
  file.rename(backup, store)
  projectData::data_retry(inst$pkg, "lazyobj")
  expect_equal(dense(layer(projectData::data_get("lazyobj"), "ADT", "counts")), inst$fx$adt)
})

test_that("the installed placeholder loads with data() and is not the object", {
  inst <- local_authored_install()
  env <- new.env()
  suppressWarnings(utils::data("lazyobj", package = inst$pkg, lib.loc = inst$lib, envir = env))
  expect_s3_class(env$lazyobj, "projectData_Seurat_placeholder")
})

test_that("with no registered loader, the adapter is resolved from the manifest", {
  inst <- local_authored_install()
  local_clean_projectData()
  skip_if_not(nzchar(system.file(package = "projectData.Seurat")),
              "projectData.Seurat is not installed in a library path")
  projectData::data_attach(inst$pkg, lib.loc = inst$lib)
  expect_s4_class(projectData::data_get("plainobj"), "Seurat")
})
