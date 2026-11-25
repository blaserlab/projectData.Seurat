# The public interface is documented in the vignettes and README; these tests
# pin its signatures, return values and visibility so a change is deliberate.

test_that("the exported functions are exactly the documented ones", {
  expect_setequal(getNamespaceExports("projectData.Seurat"),
                  c("projectData_loaders", "save_seurat_object", "write_seurat_manifest",
                    "seurat_storage_report"))
})

test_that("signatures and defaults are those of projectData.monocle3's equivalents", {
  expect_identical(formals(save_seurat_object) |> names(),
                   c("object", "name", "package_dir", "overwrite"))
  expect_identical(formals(save_seurat_object)$package_dir, ".")
  expect_identical(formals(save_seurat_object)$overwrite, FALSE)
  expect_identical(formals(write_seurat_manifest) |> names(), "package_dir")
  expect_identical(formals(write_seurat_manifest)$package_dir, ".")
  expect_identical(formals(seurat_storage_report) |> names(), "object")
  expect_identical(formals(projectData_loaders) |> names(), NULL)
})

test_that("the loader is the documented version-1 declaration", {
  skip_if_no_seurat_stack()
  loader <- projectData_loaders()
  expect_s3_class(loader, "projectData_loader")
  expect_identical(loader$id, "projectData.Seurat::seurat")
  expect_identical(loader$storage, "disk-backed")
  expect_false(loader$needs_work_dir)
})

test_that("authoring functions return invisibly the documented structure, and are idempotent", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()

  out <- withVisible(suppressMessages(save_seurat_object(fx$object, "res", pkg)))
  expect_false(out$visible)
  expect_named(out$value, c("name", "package", "directory", "placeholder", "manifest",
                            "manifest_status", "replaced", "removed_stale", "layers", "backing"))
  expect_named(out$value$layers, c("assay", "layer", "kind", "stores", "n_stores", "values_compared"))
  expect_named(out$value$backing, c("id", "source", "path", "files", "bytes", "layers"))
  expect_identical(out$value$manifest_status, "added")

  # re-saving needs overwrite = TRUE, and then leaves the manifest unchanged
  expect_error(quiet_save(fx$object, "res", pkg), class = "projectData.Seurat_exists")
  again <- quiet_save(fx$object, "res", pkg, overwrite = TRUE)
  expect_true(again$replaced)
  expect_identical(again$manifest_status, "unchanged")

  # write_seurat_manifest(): invisible, data frame, second call changes nothing
  manifest <- file.path(pkg, "inst", "projectData", "manifest.dcf")
  before <- tools::md5sum(manifest)
  rep <- withVisible(write_seurat_manifest(pkg))
  expect_false(rep$visible)
  expect_s3_class(rep$value, "data.frame")
  expect_named(rep$value, c("resource", "status", "detail"), ignore.order = TRUE)
  expect_identical(unname(tools::md5sum(manifest)), unname(before))
  expect_false(attr(rep$value, "written"))
})

test_that("resource names are restricted to syntactic, non-dot-leading names", {
  skip_if_no_seurat_stack()
  fx <- local_plain_object()
  pkg <- local_source_package()
  for (bad in c(".hidden", "has space", "1abc", "a-b", "")) {
    expect_error(quiet_save(fx$object, bad, pkg), class = "projectData.Seurat_save_error")
  }
  expect_length(list.files(file.path(pkg, "inst"), recursive = TRUE), 0L)
})
