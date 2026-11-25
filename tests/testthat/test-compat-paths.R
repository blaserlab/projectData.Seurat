# Path rules that differ by platform, tested on every platform by passing the
# platform in. The Windows branch is exercised on Linux and macOS here, but
# only a run on Windows verifies it end to end (see the README compatibility table).

test_that("containment ignores case on Windows and respects it elsewhere", {
  # Resolved up front: the children below do not exist, so is_inside() cannot
  # resolve them, and tempdir() is a symlink on macOS and an 8.3 short name on Windows.
  dir <- normalizePath(withr::local_tempdir("Case Dir "), winslash = "/")
  inside <- file.path(dir, "child", "file.txt")
  shouted <- file.path(toupper(dir), "child", "file.txt")
  expect_true(is_inside(inside, dir, windows = TRUE))
  expect_true(is_inside(inside, dir, windows = FALSE))
  expect_true(is_inside(shouted, dir, windows = TRUE))
  expect_false(is_inside(shouted, dir, windows = FALSE))
  expect_false(is_inside(dirname(dir), dir, windows = TRUE))
  # A sibling that merely shares a prefix is not inside.
  sibling <- paste0(dir, "-other")
  expect_false(is_inside(file.path(sibling, "x"), dir, windows = TRUE))
  expect_false(is_inside(file.path(sibling, "x"), dir, windows = FALSE))
})

test_that("resource paths are plain relative paths on every platform's spelling", {
  expect_true(all(is_plain_relative(c("bpcells/RNA_counts", "extdata/my data/\u00fc", "a b/c"))))
  expect_false(any(is_plain_relative(c(
    "/abs/path", "C:/lib/pkg", "c:\\lib\\pkg", "\\\\server\\share\\x", "~/x",
    "bpcells/../../out", "bpcells\\..\\out", ".."))))
})

test_that("the null-coalescing helper works without base R 4.4", {
  expect_identical(NULL %||% 1, 1)
  expect_identical(2 %||% 1, 2)
})

test_that("resources with spaces and non-ASCII names round-trip in process", {
  skip_if_no_seurat_stack()
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "the session is not UTF-8")
  fx <- local_lazy_object()
  parent <- file.path(withr::local_tempdir("pk\u00e9 dir "), "src \u00fc tree")
  # Package names may not contain spaces, but the directories above it can.
  pkg <- local_source_package("oddPkg", parent = parent)
  res <- quiet_save(fx$object, "obj", pkg)
  restored <- open_res(res$directory)
  expect_equal(dense(layer(restored, "RNA", "data")), fx$data)
  expect_true(all(startsWith(dirs_of(layer(restored, "RNA", "data")),
                             normalizePath(res$directory, winslash = "/"))))
})
