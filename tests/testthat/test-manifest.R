# Manifest reconciliation and placeholders.

manifest_file <- function(pkg) file.path(pkg, "inst/projectData/manifest.dcf")
read_entries <- function(pkg) {
  m <- read.dcf(manifest_file(pkg))
  as.data.frame(m[-1, , drop = FALSE], stringsAsFactors = FALSE)
}

# An unrelated resource owned by another loader, with extra fields.
add_foreign_entry <- function(pkg, resource = "other") {
  dir.create(file.path(pkg, "inst/extdata"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(1:3, file.path(pkg, "inst/extdata", paste0(resource, ".rds")))
  dir.create(file.path(pkg, "inst/projectData"), recursive = TRUE, showWarnings = FALSE)
  writeLines(c("ManifestVersion: 1", "", paste0("Resource: ", resource), "Loader: projectData::rds",
               paste0("Source: extdata/", resource, ".rds"), paste0("Objects: ", resource),
               "Title: Hand-written title", "Options: a=b"),
             manifest_file(pkg))
}

test_that("the manifest entry has the documented shape", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  e <- read_entries(pkg)
  expect_identical(e$Resource, "lazyobj")
  expect_identical(e$Loader, "projectData.Seurat::seurat")
  expect_identical(e$Source, "extdata/lazyobj")
  expect_identical(e$Objects, "lazyobj")
  expect_identical(e$AdapterPackage, "projectData.Seurat")
  expect_identical(e$RecordedClass, "Seurat")
})

test_that("saving preserves entries and fields of other adapters", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  add_foreign_entry(pkg)
  quiet_save(fx$object, "lazyobj", pkg)
  e <- read_entries(pkg)
  expect_setequal(e$Resource, c("other", "lazyobj"))
  other <- e[e$Resource == "other", ]
  expect_identical(other$Loader, "projectData::rds")
  expect_identical(other$Title, "Hand-written title")
  expect_identical(other$Options, "a=b")
})

test_that("conflicts with another adapter are refused and nothing is written", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  add_foreign_entry(pkg, "lazyobj")
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "lazyobj", pkg), "already assigned to loader 'projectData::rds'",
               class = "projectData.Seurat_conflict")
  expect_identical(tree_md5(pkg), snap)

  # An object name declared by a different resource.
  unlink(manifest_file(pkg))
  add_foreign_entry(pkg, "something")
  txt <- sub("Objects: something", "Objects: lazyobj", readLines(manifest_file(pkg)))
  writeLines(txt, manifest_file(pkg))
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "lazyobj", pkg), "already declared by resource 'something'",
               class = "projectData.Seurat_conflict")
  expect_identical(tree_md5(pkg), snap)
  expect_length(stage_dirs(pkg), 0)
})

test_that("an unusable existing manifest stops the save untouched", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst/projectData"), recursive = TRUE)
  writeLines(c("ManifestVersion: 7", "", "Resource: a"), manifest_file(pkg))
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "lazyobj", pkg), "unsupported ManifestVersion",
               class = "projectData.Seurat_manifest_error")
  expect_identical(tree_md5(pkg), snap)
})

test_that("an invalid entry of another adapter blocks the save and is not repaired", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  add_foreign_entry(pkg)
  unlink(file.path(pkg, "inst/extdata/other.rds"))
  snap <- tree_md5(pkg)
  expect_error(quiet_save(fx$object, "lazyobj", pkg), class = "projectData.Seurat_manifest_error")
  expect_identical(tree_md5(pkg), snap)
})

test_that("write_seurat_manifest() is idempotent and silent when nothing changes", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  unlink(manifest_file(pkg))
  expect_message(out <- write_seurat_manifest(pkg), "manifest updated")
  expect_identical(out$status, "added")
  expect_true(attr(out, "written"))
  before <- tree_md5(pkg)
  mtime <- file.mtime(manifest_file(pkg))
  expect_no_message(expect_no_warning(out2 <- write_seurat_manifest(pkg)))
  expect_identical(out2$status, "unchanged")
  expect_false(attr(out2, "written"))
  expect_identical(tree_md5(pkg), before)
  expect_identical(file.mtime(manifest_file(pkg)), mtime)
})

test_that("a hand-written Title survives reconciliation without a rewrite", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  cat("Title: My title\n", file = manifest_file(pkg), append = TRUE)
  before <- tree_md5(pkg)
  out <- write_seurat_manifest(pkg)
  expect_identical(out$status, "unchanged")
  expect_identical(tree_md5(pkg), before)
  expect_identical(read_entries(pkg)$Title, "My title")
})

test_that("stale owned entries are removed; data, placeholders and other adapters are not", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  p <- local_plain_object()
  pkg <- local_source_package()
  add_foreign_entry(pkg)
  quiet_save(fx$object, "gone", pkg)
  quiet_save(p$object, "kept", pkg)
  unlink(file.path(pkg, "inst/extdata/gone"), recursive = TRUE)
  placeholder <- tree_md5(file.path(pkg, "data"))

  expect_message(out <- write_seurat_manifest(pkg), "Removed stale: gone")
  expect_identical(out$status[out$resource == "gone"], "removed")
  expect_setequal(read_entries(pkg)$Resource, c("other", "kept"))
  expect_true(file.exists(file.path(pkg, "data/gone.rda")))
  expect_identical(tree_md5(file.path(pkg, "data")), placeholder)
  expect_true(dir.exists(file.path(pkg, "inst/extdata/kept/bpcells")))
})

test_that("an entry whose placeholder is gone is removed as stale; the resource stays", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  unlink(file.path(pkg, "data/lazyobj.rda"))
  suppressMessages(out <- write_seurat_manifest(pkg))
  expect_identical(out$status, "removed")
  expect_match(out$detail, "no placeholder")
  expect_false(file.exists(manifest_file(pkg)))
  expect_true(dir.exists(file.path(pkg, "inst/extdata/lazyobj")))
})

test_that("a data file that is not a placeholder is never registered or touched", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  unlink(manifest_file(pkg))
  real <- data.frame(x = 1)
  save(real, file = file.path(pkg, "data/lazyobj.rda"))
  data_md5 <- tree_md5(file.path(pkg, "data"))
  expect_warning(out <- write_seurat_manifest(pkg), class = "projectData.Seurat_skipped")
  expect_identical(out$status, "skipped")
  expect_false(file.exists(manifest_file(pkg)))
  expect_identical(tree_md5(file.path(pkg, "data")), data_md5)
})

test_that("a damaged resource that is registered fails reconciliation instead of being hidden", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  unlink(file.path(pkg, "inst/extdata/lazyobj/bpcells/ADT_counts"), recursive = TRUE)
  before <- tree_md5(pkg)
  expect_error(suppressWarnings(write_seurat_manifest(pkg)), class = "projectData.Seurat_manifest_error")
  expect_identical(tree_md5(pkg), before)
})

test_that("conflicting resources found on disk are reported, not taken over", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  add_foreign_entry(pkg, "lazyobj")
  expect_warning(out <- write_seurat_manifest(pkg), class = "projectData.Seurat_conflict")
  expect_identical(out$status, "conflict")
  expect_identical(read_entries(pkg)$Loader, "projectData::rds")
})

# Placeholders ----------------------------------------------------------------

test_that("the placeholder explains itself with base R printing alone", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "lazyobj", pkg)
  file <- file.path(pkg, "data/lazyobj.rda")
  # Forward slashes: a Windows path with backslashes is not valid inside the -e string.
  cmd_file <- normalizePath(file, winslash = "/")
  out <- system2(file.path(R.home("bin"), "Rscript"),
                 c("--vanilla", "-e", shQuote(sprintf("load('%s'); print(lazyobj)", cmd_file))),
                 stdout = TRUE, stderr = TRUE)
  text <- paste(out, collapse = "\n")
  expect_match(text, "not the actual Seurat object", fixed = TRUE)
  expect_match(text, "rm(lazyobj)", fixed = TRUE)
  expect_match(text, 'projectData::data_attach(\\"authorPkg\\")', fixed = TRUE)
  expect_match(text, "projectData.Seurat", fixed = TRUE)
  expect_match(text, "masks|mask", perl = TRUE)
  env <- new.env()
  load(file, envir = env)
  expect_s3_class(env$lazyobj, "projectData_Seurat_placeholder")
  expect_false(methods::is(env$lazyobj, "Seurat"))
})

test_that("placeholders are recognized structurally and nothing else is", {
  d <- withr::local_tempdir()
  f <- function(x, name = "obj", ...) {
    file <- file.path(d, "x.rda")
    e <- new.env(); assign(name, x, e)
    save(list = name, envir = e, file = file, ...)
    inspect_rda(file)
  }
  good <- make_placeholder("obj", "pkg")
  expect_true(is_recognized_placeholder(f(good), "obj"))
  expect_true(is_recognized_placeholder(f(good, version = 3), "obj"))
  expect_false(is_recognized_placeholder(f(good), "other"))
  # The wrong class, a plain string, a data frame, a bare character vector.
  expect_false(is_recognized_placeholder(f(structure(unclass(good), class = "x")), "obj"))
  expect_false(is_recognized_placeholder(f("This is a placeholder object."), "obj"))
  expect_false(is_recognized_placeholder(f(data.frame(a = 1)), "obj"))
  expect_false(is_recognized_placeholder(f(c(a = "b")), "obj"))
  expect_false(is_recognized_placeholder(f(structure(unclass(good), object_name = "zzz",
                                                      class = placeholder_class)), "obj"))
  writeLines("not an rda", file.path(d, "junk.rda"))
  expect_false(inspect_rda(file.path(d, "junk.rda"))$readable)
})
