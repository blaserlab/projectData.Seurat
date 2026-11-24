test_that("projectData_loaders() declares the seurat loader", {
  loader <- projectData_loaders()
  expect_s3_class(loader, "projectData_loader")
  expect_identical(loader$id, "projectData.Seurat::seurat")
  expect_identical(loader$storage, "disk-backed")
  expect_false(loader$needs_work_dir)
  expect_null(loader$discover)
  expect_true(is.function(loader$open))
  expect_true(is.function(loader$validate))
})

saved_resource <- function(env = parent.frame()) {
  fx <- local_lazy_object(env = env)
  pkg <- local_source_package(env = env)
  res <- quiet_save(fx$object, "lazyobj", pkg)
  list(dir = res$directory, fx = fx)
}

v <- function(r, ...) {
  validate_seurat_resource(descriptor_for(source = "lazyobj", ...), dirname(r$dir), list())
}

# validate ---------------------------------------------------------------

test_that("validate accepts a complete resource without reading the object", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  expect_true(v(r))
  writeLines("not an rds", file.path(r$dir, "object.rds"))
  expect_true(v(r))
})

test_that("validate rejects malformed descriptors and resources with a message", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  root <- dirname(r$dir)
  chk <- function(...) validate_seurat_resource(descriptor_for(...), root, list())
  expect_match(chk(source = NULL), "needs a `Source`")
  expect_match(chk(source = "../res"), "relative path")
  expect_match(chk(source = "/abs/res"), "relative path")
  expect_match(chk(source = "lazyobj", objects = c("a", "b")), "exactly one object")
  expect_match(chk(source = "lazyobj", objects = character()), "exactly one object")
  expect_match(chk(source = "nope"), "does not exist")
  file.remove(file.path(r$dir, "object.rds"))
  expect_match(v(r), "no object.rds")
})

test_that("a resource without backing.dcf is refused", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  file.remove(file.path(r$dir, "backing.dcf"))
  expect_match(v(r), "not written by save_seurat_object")
})

test_that("validate detects a missing or damaged backing store without reading the object", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  unlink(file.path(r$dir, "bpcells/ADT_counts/storage_order"))
  expect_match(v(r), "not a BPCells matrix directory")
  unlink(file.path(r$dir, "bpcells/ADT_counts"), recursive = TRUE)
  expect_match(v(r), "missing backing directory: bpcells/ADT_counts")
})

test_that("a malformed backing index is refused", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  sidecar <- file.path(r$dir, "backing.dcf")
  for (bad in list(c("FormatVersion: 9", "Backing: bpcells/RNA_counts"),
                   c("FormatVersion: 1", "Backing: ../elsewhere"),
                   c("FormatVersion: 1", "Backing: /abs"),
                   c("FormatVersion: 1", "Backing: bpcells/RNA_counts, bpcells/RNA_counts"),
                   "garbage")) {
    writeLines(bad, sidecar)
    expect_type(v(r), "character")
  }
})

test_that("validate rejects symlinks that leave the resource", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  r <- saved_resource()
  outside <- withr::local_tempdir()
  file.copy(file.path(r$dir, "bpcells/ADT_counts"), outside, recursive = TRUE)
  unlink(file.path(r$dir, "bpcells/ADT_counts"), recursive = TRUE)
  file.symlink(file.path(outside, "ADT_counts"), file.path(r$dir, "bpcells/ADT_counts"))
  expect_match(v(r), "outside the resource")
})

test_that("a symlinked resource directory is acceptable", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  r <- saved_resource()
  root <- withr::local_tempdir()
  file.symlink(r$dir, file.path(root, "linked"))
  expect_true(validate_seurat_resource(descriptor_for(source = "linked"), root, list()))
})

# open -------------------------------------------------------------------

test_that("open returns a named list with the restored object and every layer", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  out <- open_seurat_resource(descriptor_for(objects = "myobj"), paths_for(r$dir), list())
  expect_named(out, "myobj")
  expect_s4_class(out$myobj, "Seurat")
  expect_setequal(SeuratObject::Layers(out$myobj[["RNA"]]),
                  c("counts", "data", "scaled", "memlayer"))
})

test_that("open works from an unrelated cwd, in a read-only tree, writing nothing", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  r <- saved_resource()
  cwd <- withr::local_tempdir("elsewhere-")
  withr::local_dir(cwd)
  before <- tree_md5(r$dir)
  local_read_only(r$dir)
  obj <- open_res(r$dir)
  expect_identical(normalizePath(getwd()), normalizePath(cwd))
  expect_length(list.files(cwd, all.files = TRUE, no.. = TRUE), 0)
  expect_identical(tree_md5(r$dir), before)
  expect_equal(dense(layer(obj, "RNA", "counts")), r$fx$rna)
})

test_that("opening changes no options, cwd or search path", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  opts <- options(); search_before <- search(); cwd <- getwd()
  open_res(r$dir)
  expect_identical(options(), opts)
  expect_identical(search(), search_before)
  expect_identical(getwd(), cwd)
})

test_that("a missing backing directory is an error, not a partial object", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  unlink(file.path(r$dir, "bpcells/ADT_counts"), recursive = TRUE)
  expect_error(open_res(r$dir), "missing backing directory: bpcells/ADT_counts",
               class = "projectData.Seurat_resource_error")
})

test_that("open errors on tampered references", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  rds <- file.path(r$dir, "object.rds")
  original <- readRDS(rds)
  retarget_all <- function(to) {
    saveRDS(map_bpcells_layers(original, function(m, assay, layer) {
      retarget_leaves(m, function(l) { l@dir <- to; l })
    }), rds)
  }
  retarget_all("../outside")
  expect_error(open_res(r$dir), "plain relative path", class = "projectData.Seurat_resource_error")
  retarget_all("bpcells/unlisted")
  expect_error(open_res(r$dir), "not listed in backing.dcf", class = "projectData.Seurat_resource_error")
  retarget_all("bpcells/RNA_counts")
  expect_error(open_res(r$dir), "not referenced by any layer", class = "projectData.Seurat_resource_error")
  saveRDS(original, rds)
  expect_s4_class(open_res(r$dir), "Seurat")
})

test_that("an object.rds that is not a Seurat object is refused", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  saveRDS(1:3, file.path(r$dir, "object.rds"))
  expect_error(open_res(r$dir), "not a Seurat object", class = "projectData.Seurat_resource_error")
})

test_that("missing optional dependencies give an actionable error", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  local_mocked_bindings(missing_dependencies = function(...) "BPCells")
  expect_error(open_res(r$dir), "'BPCells'.*not installed", class = "projectData.Seurat_dependency_error")
})
