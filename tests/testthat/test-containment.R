# Filesystem containment of external BPCells backing directories: what may be
# copied into a resource, and that nothing can be written outside it.

object_at <- function(store, seed = 2) {
  m <- fixture_counts(seed, paste0("g-", 1:20), paste0("c", 1:8))
  d <- BPCells::write_matrix_dir(as_dgc(m), store, compress = FALSE)
  list(object = suppressWarnings(SeuratObject::CreateSeuratObject(
         suppressWarnings(SeuratObject::CreateAssay5Object(counts = d)))),
       counts = m, store = store)
}

skip_if_no_symlinks <- function() {
  skip_on_os("windows")
  probe <- withr::local_tempdir()
  ok <- suppressWarnings(file.symlink(probe, file.path(probe, "l")))
  skip_if_not(ok, "this file system cannot create symbolic links")
}

local_store_fixture <- function(env = parent.frame()) {
  sandbox <- withr::local_tempdir("containment-", .local_envir = env)
  fx <- object_at(file.path(sandbox, "store"))
  outside <- file.path(sandbox, "outside")
  dir.create(outside)
  writeLines("do not copy me", file.path(outside, "secret.txt"))
  c(fx, list(sandbox = sandbox, outside = outside, pkg = local_source_package(env = env)))
}

expect_refused_cleanly <- function(fx, pattern, name = "thing") {
  snap <- tree_md5(fx$pkg)
  originals <- tree_md5(fx$sandbox)
  err <- expect_error(quiet_save(fx$object, name, fx$pkg), pattern,
                      class = "projectData.Seurat_unsupported_storage")
  expect_identical(tree_md5(fx$pkg), snap)
  expect_length(stage_dirs(fx$pkg), 0)
  expect_false(dir.exists(file.path(fx$pkg, "inst")))
  expect_identical(tree_md5(fx$sandbox), originals)
  invisible(err)
}

test_that("a plain BPCells directory is accepted, and paths with spaces and unusual characters work", {
  skip_if_no_seurat_stack()
  base <- withr::local_tempdir("containment-")
  store <- file.path(base, "my store (v1) #1 & caf\u00e9 [x]")
  fx <- object_at(store)
  pkg <- local_source_package()
  originals <- tree_md5(base)
  res <- quiet_save(fx$object, "thing", pkg)
  expect_equal(nrow(res$backing), 1)
  expect_identical(res$backing$source, normalizePath(store, winslash = "/"))
  expect_equal(dense(layer(open_res(res$directory), "RNA", "counts")), fx$counts)
  expect_identical(tree_md5(base), originals)
  expect_length(stage_dirs(pkg), 0)
})

test_that("a backing directory reached through a symbolic link is copied as regular files", {
  skip_if_no_seurat_stack()
  skip_if_no_symlinks()
  base <- withr::local_tempdir("containment-")
  fx <- object_at(file.path(base, "real"))
  link <- file.path(base, "link")
  file.symlink(fx$store, link)
  # Rebuild the object on the linked path: its leaf `dir` is the link itself.
  m <- BPCells::open_matrix_dir(link)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(
    suppressWarnings(SeuratObject::CreateAssay5Object(counts = m))))
  pkg <- local_source_package()
  res <- quiet_save(obj, "thing", pkg)
  expect_identical(res$backing$source, normalizePath(fx$store, winslash = "/"))
  expect_false(any(is_symlink(list.files(res$directory, recursive = TRUE, full.names = TRUE,
                                         include.dirs = TRUE, all.files = TRUE))))
})

test_that("symbolic links inside a backing directory are refused before anything is written", {
  skip_if_no_seurat_stack()
  skip_if_no_symlinks()

  # Pointing outside: file.copy() would have copied what it points to.
  fx <- local_store_fixture()
  file.symlink(file.path(fx$outside, "secret.txt"), file.path(fx$store, "leak"))
  err <- expect_refused_cleanly(fx, "'leak' is a symbolic link that leaves the directory")
  expect_match(conditionMessage(err), "Nothing was written")

  fx <- local_store_fixture()
  file.symlink(fx$outside, file.path(fx$store, "leakdir"))
  expect_refused_cleanly(fx, "'leakdir' is a symbolic link that leaves the directory")

  # Internal: refused too, so that a store is always plain files.
  fx <- local_store_fixture()
  file.symlink(file.path(fx$store, "val"), file.path(fx$store, "alias"))
  expect_refused_cleanly(fx, "'alias' is a symbolic link")

  # Relative target that climbs out with `..`.
  fx <- local_store_fixture()
  file.symlink("../outside/secret.txt", file.path(fx$store, "climb"))
  expect_refused_cleanly(fx, "'climb' is a symbolic link")

  # Dangling.
  fx <- local_store_fixture()
  file.symlink(file.path(fx$sandbox, "no-such-file"), file.path(fx$store, "dangling"))
  expect_refused_cleanly(fx, "'dangling' is a dangling symbolic link")
})

test_that("nested directories and every offender are reported together", {
  skip_if_no_seurat_stack()
  fx <- local_store_fixture()
  dir.create(file.path(fx$store, "nested"))
  writeLines("x", file.path(fx$store, "nested", "file"))
  dir.create(file.path(fx$store, ".hidden_dir"))
  err <- expect_refused_cleanly(fx, "'nested' is a nested directory")
  expect_match(conditionMessage(err), "'.hidden_dir' is a nested directory", fixed = TRUE)
})

test_that("a link added after inspection is caught immediately before copying", {
  skip_if_no_seurat_stack()
  skip_if_no_symlinks()
  fx <- local_store_fixture()
  real <- inventory_backing
  local_mocked_bindings(inventory_backing = function(object) {
    inv <- real(object)
    file.symlink(fx$outside, file.path(inv$stores$path[1], "late"))
    inv
  })
  snap <- tree_md5(fx$pkg)
  expect_error(quiet_save(fx$object, "thing", fx$pkg), "'late' is a symbolic link",
               class = "projectData.Seurat_unsupported_storage")
  expect_identical(tree_md5(fx$pkg), snap)
  expect_length(stage_dirs(fx$pkg), 0)
  expect_true(file.exists(file.path(fx$outside, "secret.txt")))
})

test_that("a link that appears in the staged copy fails verification, not the commit", {
  skip_if_no_seurat_stack()
  skip_if_no_symlinks()
  fx <- local_store_fixture()
  real <- store_entry_problems
  calls <- 0L
  # Examinations: inventory, just before copying, then the staged copy (third).
  local_mocked_bindings(store_entry_problems = function(path) {
    calls <<- calls + 1L
    if (calls == 3L) return("backing directory (staged): injected problem")
    real(path)
  })
  snap <- tree_md5(fx$pkg)
  expect_error(quiet_save(fx$object, "thing", fx$pkg), "staged copy.*not clean",
               class = "projectData.Seurat_verification_error")
  expect_identical(tree_md5(fx$pkg), snap)
  expect_length(stage_dirs(fx$pkg), 0)
})

test_that("a backing directory that contains the package being written is refused", {
  skip_if_no_seurat_stack()
  base <- withr::local_tempdir("containment-")
  fx <- object_at(file.path(base, "store"))
  pkg <- file.path(fx$store, "inside_pkg")
  dir.create(pkg)
  file.copy(file.path(local_source_package(), "DESCRIPTION"), pkg)
  writeLines(character(), file.path(pkg, "NAMESPACE"))
  err <- expect_error(quiet_save(fx$object, "thing", pkg),
                      class = "projectData.Seurat_unsupported_storage")
  expect_match(conditionMessage(err), "contains the package directory")
  expect_false(dir.exists(file.path(pkg, "inst")))
  expect_length(stage_dirs(pkg), 0)
})

test_that("destinations that leave the staged resource are refused", {
  skip_if_no_seurat_stack()
  fx <- local_store_fixture()
  inv <- inventory_backing(fx$object)
  staged <- file.path(withr::local_tempdir(), "resource")
  dir.create(file.path(staged, backing_dir), recursive = TRUE)
  fail <- function(..., class = NULL) stop(paste0(...), call. = FALSE)
  escape <- file.path(dirname(staged), "escaped")
  for (rel in c("../escaped", "bpcells/../../escaped", "/tmp/escaped", "bpcells/a/b", "escaped")) {
    stores <- inv$stores
    stores$rel <- rel
    expect_error(copy_stores(stores, staged, fail), "outside the staged resource")
  }
  expect_false(file.exists(escape))
  expect_false(file.exists("/tmp/escaped"))
  expect_length(list.files(file.path(staged, backing_dir)), 0)
})

test_that("store_entry_problems describes each kind of offender and passes clean stores", {
  skip_if_no_seurat_stack()
  skip_if_no_symlinks()
  fx <- local_store_fixture()
  expect_length(store_entry_problems(fx$store), 0)
  file.symlink(file.path(fx$store, "val"), file.path(fx$store, "a"))
  file.symlink(fx$outside, file.path(fx$store, "b"))
  file.symlink(file.path(fx$sandbox, "none"), file.path(fx$store, "c"))
  dir.create(file.path(fx$store, "d"))
  problems <- store_entry_problems(fx$store)
  expect_length(problems, 4)
  expect_match(problems[1], "'a' is a symbolic link;")
  expect_match(problems[2], "'b' is a symbolic link that leaves")
  expect_match(problems[3], "'c' is a dangling")
  expect_match(problems[4], "'d' is a nested directory")
})
