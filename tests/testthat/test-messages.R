# Error messages must say what happened and what to do next. These tests pin
# the actionable part of the text and the condition classes.

test_that("a wrong package_dir says where to point it", {
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  err <- expect_error(quiet_save(fx$object, "x", file.path(tempdir(), "no-such-dir")),
                      class = "projectData.Seurat_package_dir_error")
  expect_match(conditionMessage(err), "root of the data package source", fixed = TRUE)
  err <- expect_error(quiet_save(fx$object, "x", fx$sandbox),
                      class = "projectData.Seurat_package_dir_error")
  expect_match(conditionMessage(err), "Set `package_dir`", fixed = TRUE)
  expect_error(write_seurat_manifest(fx$sandbox), class = "projectData.Seurat_package_dir_error")
})

test_that("unsupported storage tells the author how to fix it and nothing is written", {
  skip_if_no_seurat_stack()
  pkg <- local_source_package()
  snap <- tree_md5(pkg)
  obj <- suppressWarnings(SeuratObject::CreateSeuratObject(
    as_dgc(fixture_counts(1, paste0("g-", 1:5), paste0("c", 1:4)))))
  err <- expect_error(quiet_save(obj, "x", pkg), class = "projectData.Seurat_unsupported_storage")
  expect_match(conditionMessage(err), "write_matrix_dir", fixed = TRUE)
  expect_match(conditionMessage(err), "ordinary .rda dataset", fixed = TRUE)
  expect_identical(tree_md5(pkg), snap)
})

test_that("refusing an unowned resource or dataset says what to do", {
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  pkg <- local_source_package()
  dir.create(file.path(pkg, "inst", "extdata", "mine"), recursive = TRUE)
  writeLines("not ours", file.path(pkg, "inst", "extdata", "mine", "notes.txt"))
  err <- expect_error(quiet_save(fx$object, "mine", pkg, overwrite = TRUE),
                      class = "projectData.Seurat_not_owned")
  expect_match(conditionMessage(err), "Choose another `name`", fixed = TRUE)
  expect_match(conditionMessage(err), "Nothing was written", fixed = TRUE)

  dir.create(file.path(pkg, "data"))
  real <- mtcars
  save(real, file = file.path(pkg, "data", "real.rda"))
  err <- expect_error(quiet_save(fx$object, "real", pkg, overwrite = TRUE),
                      class = "projectData.Seurat_not_owned")
  expect_match(conditionMessage(err), "Choose another `name`", fixed = TRUE)
})

test_that("an unwritable package directory gives a permission message and leaves no stage", {
  skip_on_os("windows")
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  pkg <- local_source_package()
  local_read_only(pkg)
  skip_if(file.access(pkg, 2L) == 0L, "directory stays writable (running as root?)")
  err <- expect_error(quiet_save(fx$object, "x", pkg), class = "projectData.Seurat_package_dir_error")
  expect_match(conditionMessage(err), "write permission", fixed = TRUE)
  expect_length(stage_dirs(pkg), 0L)
})

test_that("a damaged installed resource says to reinstall and retry", {
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  pkg <- local_source_package()
  quiet_save(fx$object, "res", pkg)
  dir <- file.path(pkg, "inst", "extdata", "res")
  unlink(file.path(dir, "bpcells"), recursive = TRUE)

  msg <- validate_seurat_resource(descriptor_for(source = "extdata/res", objects = "res"),
                                  file.path(pkg, "inst"), list())
  expect_match(msg, "missing backing director", fixed = FALSE)
  expect_match(msg, "reinstall it", fixed = TRUE)
  expect_match(msg, "restore the missing files", fixed = TRUE)
  expect_match(msg, "data_attach", fixed = TRUE)

  err <- expect_error(open_seurat_resource(descriptor_for(objects = "res"), paths_for(dir), list()),
                      class = "projectData.Seurat_resource_error")
  expect_match(conditionMessage(err), "reinstall it", fixed = TRUE)
})

test_that("manifest warnings say how to proceed", {
  plan <- list(report = data.frame(resource = "a", status = "skipped", detail = "no placeholder",
                                   stringsAsFactors = FALSE))
  w <- expect_warning(report_manifest_changes(plan, written = FALSE),
                      class = "projectData.Seurat_skipped")
  expect_match(conditionMessage(w), "overwrite = TRUE", fixed = TRUE)
  plan$report$status <- "conflict"
  w <- expect_warning(report_manifest_changes(plan, written = FALSE),
                      class = "projectData.Seurat_conflict")
  expect_match(conditionMessage(w), "write_seurat_manifest()", fixed = TRUE)
})
