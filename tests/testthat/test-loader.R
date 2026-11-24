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

# validate ---------------------------------------------------------------

test_that("validate accepts a complete resource without reading the object", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  root <- dirname(fx$dir)
  expect_true(validate_seurat_resource(descriptor_for(source = "res"), root, list()))
  # An unreadable object.rds is not noticed by validate: it only checks structure.
  writeLines("not an rds", file.path(fx$dir, "object.rds"))
  expect_true(validate_seurat_resource(descriptor_for(source = "res"), root, list()))
})

test_that("validate rejects malformed descriptors and resources with a message", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  root <- dirname(fx$dir)
  v <- function(...) validate_seurat_resource(descriptor_for(...), root, list())

  expect_match(v(source = NULL), "needs a `Source`")
  expect_match(v(source = "../res"), "relative path")
  expect_match(v(source = "/abs/res"), "relative path")
  expect_match(v(source = "res", objects = c("a", "b")), "exactly one object")
  expect_match(v(source = "res", objects = character()), "exactly one object")
  expect_match(v(source = "nope"), "does not exist")

  file.remove(file.path(fx$dir, "object.rds"))
  expect_match(v(source = "res"), "no object.rds")
})

test_that("validate rejects a resource with no BPCells directory", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  root <- dirname(fx$dir)
  for (d in list.dirs(fx$dir, recursive = FALSE)) unlink(d, recursive = TRUE)
  expect_match(validate_seurat_resource(descriptor_for(source = "res"), root, list()),
               "no BPCells matrix directory")
})

test_that("validate rejects symlinks that leave the resource", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  root <- dirname(fx$dir)
  outside <- withr::local_tempdir()
  writeLines("secret", file.path(outside, "f"))
  file.symlink(outside, file.path(fx$dir, "escape"))
  expect_match(validate_seurat_resource(descriptor_for(source = "res"), root, list()),
               "outside the resource")
})

test_that("a symlinked resource directory is acceptable", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  root <- withr::local_tempdir()
  file.symlink(fx$dir, file.path(root, "linked"))
  expect_true(validate_seurat_resource(descriptor_for(source = "linked"), root, list()))
})

# open -------------------------------------------------------------------

test_that("open returns a named list with the restored object and every layer", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  out <- open_seurat_resource(descriptor_for(objects = "myobj"), paths_for(fx$dir), list())

  expect_named(out, "myobj")
  obj <- out$myobj
  expect_s4_class(obj, "Seurat")
  expect_setequal(SeuratObject::Assays(obj), c("RNA", "ADT"))
  expect_setequal(SeuratObject::Layers(obj[["RNA"]]), c("counts", "data", "memlayer"))
  expect_identical(SeuratObject::Layers(obj[["ADT"]]), "counts")
  expect_s4_class(SeuratObject::LayerData(obj[["RNA"]], layer = "counts"), "IterableMatrix")
  expect_s4_class(SeuratObject::LayerData(obj[["ADT"]], layer = "counts"), "IterableMatrix")
  # The in-memory layer stays in memory.
  expect_false(methods::is(SeuratObject::LayerData(obj[["RNA"]], layer = "memlayer"),
                           "IterableMatrix"))
  expect_identical(unname(obj$group), rep(c("a", "b"), 6))
})

test_that("restored values match the originals", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  obj <- open_seurat_resource(descriptor_for(), paths_for(fx$dir), list())$obj
  expect_equal(dense(SeuratObject::LayerData(obj[["RNA"]], layer = "counts")), fx$rna)
  expect_equal(dense(SeuratObject::LayerData(obj[["RNA"]], layer = "data")), fx$rna * 2)
  expect_equal(dense(SeuratObject::LayerData(obj[["ADT"]], layer = "counts")), fx$adt)
  expect_equal(as.matrix(SeuratObject::LayerData(obj[["RNA"]], layer = "memlayer")),
               fx$rna * 3)
})

test_that("native saving left the throwaway originals byte-identical", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  expect_true(fx$originals_unchanged)
})

test_that("open works from an unrelated cwd, in a read-only tree, writing nothing", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  cwd <- withr::local_tempdir("elsewhere-")
  withr::local_dir(cwd)
  before <- tree_md5(fx$dir)
  local_read_only(fx$dir)
  expect_true(file.access(fx$dir, 2) != 0 || Sys.info()[["user"]] == "root")

  obj <- open_seurat_resource(descriptor_for(), paths_for(fx$dir), list())$obj

  expect_identical(normalizePath(getwd()), normalizePath(cwd))
  expect_length(list.files(cwd, all.files = TRUE, no.. = TRUE), 0)
  expect_identical(tree_md5(fx$dir), before)
  expect_equal(dense(SeuratObject::LayerData(obj[["RNA"]], layer = "counts")), fx$rna)
})

test_that("open does not change global options", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  opts <- options()
  open_seurat_resource(descriptor_for(), paths_for(fx$dir), list())
  expect_identical(options(), opts)
})

test_that("a missing layer directory is an error, not a partial object", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  unlink(file.path(fx$dir, "rna_data"), recursive = TRUE)
  # validate cannot see this (other matrix directories remain) ...
  expect_true(validate_seurat_resource(descriptor_for(source = "res"), dirname(fx$dir), list()))
  # ... open must refuse, naming the layer.
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "missing layer directory for RNA/data", class = "projectData.Seurat_resource_error")
})

test_that("every missing layer is reported", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  unlink(file.path(fx$dir, c("rna_data", "adt_counts")), recursive = TRUE)
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "RNA/data.*ADT/counts")
})

# Rewrites the layer cache stored in object.rds, to simulate a tampered file.
tamper_cache <- function(dir, fn) {
  rds <- file.path(dir, "object.rds")
  obj <- readRDS(rds)
  cache <- methods::slot(obj, "tools")$SaveSeuratRds
  methods::slot(obj, "tools")$SaveSeuratRds <- fn(cache)
  saveRDS(obj, rds)
}

test_that("cached paths that escape the resource are refused", {
  skip_if_no_seurat_stack()
  for (bad in c("../elsewhere", "/etc", "~/x", "C:/x")) {
    fx <- local_fixture_resource()
    tamper_cache(fx$dir, function(cache) { cache$path[1] <- bad; cache })
    expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
                 "plain relative paths", class = "projectData.Seurat_resource_error")
  }
})

test_that("a symlinked layer directory that leaves the resource is refused", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  outside <- withr::local_tempdir()
  file.copy(file.path(fx$dir, "rna_data"), outside, recursive = TRUE)
  unlink(file.path(fx$dir, "rna_data"), recursive = TRUE)
  file.symlink(file.path(outside, "rna_data"), file.path(fx$dir, "rna_data"))
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "outside the resource", class = "projectData.Seurat_resource_error")
})

test_that("unsupported layer storage is refused rather than evaluated", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  marker <- file.path(withr::local_tempdir(), "evaluated")
  tamper_cache(fx$dir, function(cache) {
    cache$fxn[1] <- sprintf("function(x) { file.create('%s'); BPCells::open_matrix_dir(x) }", marker)
    cache
  })
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "unsupported layer storage", class = "projectData.Seurat_resource_error")
  expect_false(file.exists(marker))
})

test_that("objects without a layer cache or that are not Seurat are refused", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  tamper_cache(fx$dir, function(cache) NULL)
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "no disk-backed layer cache", class = "projectData.Seurat_resource_error")

  saveRDS(1:3, file.path(fx$dir, "object.rds"))
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "not a Seurat object", class = "projectData.Seurat_resource_error")
})

test_that("a cache referring to an unknown assay is refused", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  tamper_cache(fx$dir, function(cache) { cache$assay[1] <- "NOPE"; cache })
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "assay\\(s\\) missing", class = "projectData.Seurat_resource_error")
})

test_that("verification catches a restore that silently drops a layer", {
  skip_if_no_seurat_stack()
  cache <- data.frame(layer = "counts", path = "x", class = "c", pkg = "BPCells",
                      fxn = supported_fxn, assay = "RNA")
  empty <- suppressWarnings(SeuratObject::CreateSeuratObject(
    methods::as(matrix(1:4, 2, dimnames = list(c("a", "b"), c("c1", "c2"))), "dgCMatrix")
  ))
  expect_error(verify_layers(empty, cache, "res", "Cannot find any of the layer files"),
               "RNA/counts.*Cannot find any", class = "projectData.Seurat_restore_error")
})

test_that("missing optional dependencies give an actionable error", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  local_mocked_bindings(missing_dependencies = function(...) "BPCells")
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "'BPCells'.*not installed", class = "projectData.Seurat_dependency_error")
})

test_that("a cache saved under a namespace-qualified key is diagnosed", {
  skip_if_no_seurat_stack()
  fx <- local_fixture_resource()
  rds <- file.path(fx$dir, "object.rds")
  obj <- readRDS(rds)
  tools <- methods::slot(obj, "tools")
  names(tools)[names(tools) == "SaveSeuratRds"] <- "SeuratObject::SaveSeuratRds"
  methods::slot(obj, "tools") <- tools
  saveRDS(obj, rds)
  expect_error(open_seurat_resource(descriptor_for(), paths_for(fx$dir), list()),
               "SeuratObject::SaveSeuratRds.*ignores", class = "projectData.Seurat_resource_error")
})

# Format 2 (written by save_seurat_object()) ---------------------------------

saved_resource <- function(env = parent.frame()) {
  fx <- local_lazy_object(env = env)
  pkg <- local_source_package(env = env)
  res <- quiet_save(fx$object, "lazyobj", pkg)
  list(dir = res$directory, fx = fx)
}

test_that("validate detects a missing or damaged backing store without reading the object", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  root <- dirname(r$dir)
  d <- descriptor_for(source = "lazyobj")
  expect_true(validate_seurat_resource(d, root, list()))
  writeLines("not an rds", file.path(r$dir, "object.rds"))
  expect_true(validate_seurat_resource(d, root, list()))

  unlink(file.path(r$dir, "bpcells/ADT_counts/storage_order"))
  expect_match(validate_seurat_resource(d, root, list()), "not a BPCells matrix directory")
  unlink(file.path(r$dir, "bpcells/ADT_counts"), recursive = TRUE)
  expect_match(validate_seurat_resource(d, root, list()), "missing backing directory: bpcells/ADT_counts")
})

test_that("a malformed backing index is refused", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  root <- dirname(r$dir)
  d <- descriptor_for(source = "lazyobj")
  sidecar <- file.path(r$dir, "backing.dcf")
  for (bad in list(c("FormatVersion: 9", "Backing: bpcells/RNA_counts"),
                   c("FormatVersion: 2", "Backing: ../elsewhere"),
                   c("FormatVersion: 2", "Backing: /abs"),
                   c("FormatVersion: 2", "Backing: bpcells/RNA_counts, bpcells/RNA_counts"),
                   "garbage")) {
    writeLines(bad, sidecar)
    expect_type(validate_seurat_resource(d, root, list()), "character")
  }
})

test_that("open of a format-2 resource errors on tampered references", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  rds <- file.path(r$dir, "object.rds")
  original <- readRDS(rds)
  retarget_all <- function(to) {
    obj <- map_bpcells_layers(original, function(m, assay, layer) {
      retarget_leaves(m, function(l) { l@dir <- to; l })
    })
    saveRDS(obj, rds)
  }
  retarget_all("../outside")
  expect_error(open_seurat_resource(descriptor_for(), paths_for(r$dir), list()),
               "plain relative path", class = "projectData.Seurat_resource_error")
  retarget_all("bpcells/unlisted")
  expect_error(open_seurat_resource(descriptor_for(), paths_for(r$dir), list()),
               "not listed in backing.dcf", class = "projectData.Seurat_resource_error")
  retarget_all("bpcells/RNA_counts")
  # ADT_counts is listed but no layer uses it now.
  expect_error(open_seurat_resource(descriptor_for(), paths_for(r$dir), list()),
               "not referenced by any layer", class = "projectData.Seurat_resource_error")
  saveRDS(original, rds)
  expect_s4_class(open_seurat_resource(descriptor_for(), paths_for(r$dir), list())$obj, "Seurat")
})

test_that("a symlinked backing directory leaving the resource is refused by validate", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  r <- saved_resource()
  outside <- withr::local_tempdir()
  file.copy(file.path(r$dir, "bpcells/ADT_counts"), outside, recursive = TRUE)
  unlink(file.path(r$dir, "bpcells/ADT_counts"), recursive = TRUE)
  file.symlink(file.path(outside, "ADT_counts"), file.path(r$dir, "bpcells/ADT_counts"))
  expect_match(validate_seurat_resource(descriptor_for(source = "lazyobj"), dirname(r$dir), list()),
               "outside the resource")
})

test_that("opening a format-2 resource changes no options, cwd or search path", {
  skip_if_no_seurat_stack()
  r <- saved_resource()
  opts <- options()
  search_before <- search()
  cwd <- getwd()
  open_seurat_resource(descriptor_for(), paths_for(r$dir), list())
  expect_identical(options(), opts)
  expect_identical(search(), search_before)
  expect_identical(getwd(), cwd)
})
