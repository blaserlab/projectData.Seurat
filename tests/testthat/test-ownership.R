# Overwrite authorization: finding a resource-like directory is not permission
# to replace it. See resource_ownership() in R/save_commit.R.

# A package with one saved resource "thing" (resource, placeholder, manifest).
local_saved_package <- function(env = parent.frame()) {
  old <- local_plain_object(seed = 11, env = env)
  pkg <- local_source_package(env = env)
  quiet_save(old$object, "thing", pkg)
  list(pkg = pkg, dir = file.path(pkg, "inst/extdata/thing"),
       rda = file.path(pkg, "data/thing.rda"), manifest = manifest_path(pkg),
       old = old, new = local_plain_object(seed = 12, env = env))
}

expect_refused <- function(s, ..., overwrite = TRUE, regexp = NULL) {
  state <- tree_state(s$pkg)
  expect_error(quiet_save(s$new$object, "thing", s$pkg, overwrite = overwrite),
               regexp, class = "projectData.Seurat_not_owned")
  expect_untouched(s$pkg, state)
}

test_that("a valid adapter-created resource with its placeholder and manifest entry is replaced", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  own <- resource_ownership(s$dir, "thing", s$manifest, has_placeholder = TRUE)
  expect_true(own$owned)
  expect_identical(own$state, "valid")

  res <- quiet_save(s$new$object, "thing", s$pkg, overwrite = TRUE)
  expect_true(res$replaced)
  expect_equal(dense(layer(open_res(res$directory), "RNA", "counts")), s$new$counts)
  expect_length(stage_dirs(s$pkg), 0)
})

test_that("a valid resource missing its manifest entry and placeholder is still owned (the layout is ours)", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  unlink(c(s$rda, s$manifest))
  res <- quiet_save(s$new$object, "thing", s$pkg, overwrite = TRUE)
  expect_true(res$replaced)
})

test_that("a directory with only an unrelated object.rds is never replaced", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst/extdata/thing"), recursive = TRUE)
  saveRDS(list(mine = 1), file.path(pkg, "inst/extdata/thing/object.rds"))
  s <- list(pkg = pkg, new = local_plain_object())
  expect_refused(s, regexp = "ownership cannot be established")
  expect_refused(s, overwrite = FALSE, regexp = "ownership cannot be established")
})

test_that("a directory with only an unrelated backing.dcf is never replaced", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst/extdata/thing"), recursive = TRUE)
  writeLines(c("Package: somebody", "Version: 1"), file.path(pkg, "inst/extdata/thing/backing.dcf"))
  s <- list(pkg = pkg, new = local_plain_object())
  expect_refused(s, regexp = "ownership cannot be established")

  # Even a sidecar that imitates ours is a single piece of evidence.
  writeLines(c("FormatVersion: 1", "Backing: bpcells/x"), file.path(pkg, "inst/extdata/thing/backing.dcf"))
  expect_refused(s, regexp = "at least two")
})

test_that("a directory with unrelated content, extra entries or links is never replaced", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  writeLines("notes", file.path(s$dir, "NOTES.txt"))
  expect_refused(s, regexp = "entries this package does not write: NOTES.txt")
  unlink(file.path(s$dir, "NOTES.txt"))

  dir.create(file.path(s$dir, "unrelated"))
  expect_refused(s, regexp = "unrelated")
  unlink(file.path(s$dir, "unrelated"), recursive = TRUE)

  # A file where a directory is expected.
  writeLines("x", file.path(s$dir, "bpcells", "stray_file"))
  expect_refused(s, regexp = "layout")
  unlink(file.path(s$dir, "bpcells", "stray_file"))

  skip_on_os("windows")
  outside <- withr::local_tempdir()
  writeLines("keep", file.path(outside, "keep.txt"))
  file.symlink(outside, file.path(s$dir, "bpcells", "linked"))
  expect_refused(s, regexp = "symbolic link")
  expect_true(file.exists(file.path(outside, "keep.txt")))
  unlink(file.path(s$dir, "bpcells", "linked"))

  # The resource directory itself a link to somewhere else.
  moved <- file.path(withr::local_tempdir(), "elsewhere")
  file.rename(s$dir, moved)
  file.symlink(moved, s$dir)
  expect_refused(s, regexp = "symbolic link")
  expect_true(file.exists(file.path(moved, "object.rds")))
})

test_that("a regular file in place of the resource directory is never replaced", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst/extdata"), recursive = TRUE)
  writeLines("mine", file.path(pkg, "inst/extdata/thing"))
  expect_refused(list(pkg = pkg, new = local_plain_object()), regexp = "not a saved Seurat resource")
})

test_that("a resource owned by another loader in the manifest is never replaced", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  # Same directory, but the manifest says another loader owns the name.
  writeLines(c("ManifestVersion: 1", "", "Resource: thing", "Loader: projectData::rds",
               "Source: extdata/thing/object.rds", "Objects: thing"), s$manifest)
  expect_refused(s, regexp = "assigns 'thing' to loader 'projectData::rds'")
})

test_that("a manifest entry that disagrees with the directory is ambiguous, not owned", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  writeLines(c("ManifestVersion: 1", "", "Resource: thing", "Loader: projectData.Seurat::seurat",
               "Source: extdata/somewhere_else", "Objects: thing"), s$manifest)
  expect_refused(s, regexp = "does not agree")
})

test_that("a legitimate resource with damage is recoverable when independent evidence remains", {
  skip_if_no_seurat_stack()
  # Missing backing directory: sidecar, manifest entry and placeholder all present.
  s <- local_saved_package()
  unlink(file.path(s$dir, "bpcells"), recursive = TRUE)
  own <- resource_ownership(s$dir, "thing", s$manifest, has_placeholder = TRUE)
  expect_true(own$owned)
  expect_identical(own$state, "damaged")
  # Not without overwrite: that is the ordinary "already exists".
  state <- tree_state(s$pkg)
  expect_error(quiet_save(s$new$object, "thing", s$pkg), class = "projectData.Seurat_exists")
  expect_untouched(s$pkg, state)
  res <- quiet_save(s$new$object, "thing", s$pkg, overwrite = TRUE)
  expect_true(res$replaced)
  expect_equal(dense(layer(open_res(res$directory), "RNA", "counts")), s$new$counts)

  # Damaged sidecar: manifest entry and placeholder are the two pieces of evidence.
  s <- local_saved_package()
  writeLines("garbage", file.path(s$dir, "backing.dcf"))
  expect_true(quiet_save(s$new$object, "thing", s$pkg, overwrite = TRUE)$replaced)

  # Missing object.rds, same.
  s <- local_saved_package()
  unlink(file.path(s$dir, "object.rds"))
  expect_true(quiet_save(s$new$object, "thing", s$pkg, overwrite = TRUE)$replaced)
})

test_that("a damaged resource with too little evidence is refused, not deleted", {
  skip_if_no_seurat_stack()
  # Valid sidecar only: manifest and placeholder are gone.
  s <- local_saved_package()
  unlink(c(s$rda, s$manifest))
  unlink(file.path(s$dir, "bpcells"), recursive = TRUE)
  expect_refused(s, regexp = "ownership cannot be established")

  # Manifest entry only.
  s <- local_saved_package()
  unlink(c(s$rda, file.path(s$dir, "backing.dcf")))
  expect_refused(s, regexp = "at least two")

  # Placeholder only.
  s <- local_saved_package()
  unlink(c(s$manifest, file.path(s$dir, "backing.dcf")))
  expect_refused(s, regexp = "at least two")
})

test_that("a placeholder of the wrong class is never replaced, with or without a valid resource", {
  skip_if_no_seurat_stack()
  for (make in list(
    function() structure(c(a = "x"), class = "someone_elses_class"),
    function() c(a = "x"),
    function() structure(c(a = "x"), class = "projectData_Seurat_placeholder"), # no object_name/package
    function() data.frame(x = 1:3)
  )) {
    s <- local_saved_package()
    thing <- make()
    save(thing, file = s$rda, version = 2)
    expect_refused(s, regexp = "does not hold a Seurat placeholder")
  }
  # A placeholder for another name stored under this name.
  s <- local_saved_package()
  other <- make_placeholder("other", "authorPkg")
  names(other) <- names(other)
  thing <- other
  save(thing, file = s$rda, version = 2)
  expect_refused(s, regexp = "does not hold a Seurat placeholder")
})

test_that("an unreadable placeholder is refused", {
  skip_if_no_seurat_stack()
  s <- local_saved_package()
  writeLines("not an rda", s$rda)
  expect_refused(s, regexp = "does not hold a Seurat placeholder")
})

test_that("discovery still lists look-alike directories, but they are never replaceable", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst/extdata/thing"), recursive = TRUE)
  saveRDS(1, file.path(pkg, "inst/extdata/thing/object.rds"))
  expect_true(looks_like_seurat_save(file.path(pkg, "inst/extdata/thing")))
  expect_false(resource_ownership(file.path(pkg, "inst/extdata/thing"), "thing",
                                  manifest_path(pkg), FALSE)$owned)
})
