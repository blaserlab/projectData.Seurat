# Components of a Seurat object other than the assay layers survive saving and
# restoring. Comparisons use public accessors, never identical() on the object,
# because backing paths are expected to change.

test_that("metadata, identities, reductions, graphs, neighbors and misc survive an in-process round trip", {
  skip_if_no_seurat_stack()
  fx <- local_rich_object()
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "rich", pkg)
  restored <- open_res(res$directory)
  expect_components_preserved(restored, fx$object)

  # The fixture really has the components the comparison is about.
  expect_setequal(SeuratObject::Reductions(restored), c("pca", "umap"))
  expect_equal(dim(SeuratObject::Loadings(restored[["pca"]])), c(25, 2))
  expect_identical(levels(SeuratObject::Idents(restored)), c("NK", "T", "B"))
  expect_identical(restored$flag, fx$object$flag)
  expect_identical(SeuratObject::Graphs(restored), "RNA_snn")
  expect_identical(SeuratObject::Neighbors(restored), "nn")
  expect_identical(SeuratObject::VariableFeatures(restored, assay = "RNA"), c("g-3", "g-1", "g-7"))
  expect_identical(SeuratObject::Layers(restored[["RNA"]]), c("counts", "data", "scaled", "memlayer"))
})

test_that("the round trip is a no-op for the caller's object", {
  skip_if_no_seurat_stack()
  fx <- local_rich_object()
  pkg <- local_source_package()
  before <- fx$object
  quiet_save(fx$object, "rich", pkg)
  expect_identical(fx$object, before)
})

test_that("an installed data package restores every component through data_get()", {
  skip_integration()
  skip_if_no_seurat_stack()
  fx <- local_rich_object()
  src <- local_source_package("richData")
  quiet_save(fx$object, "rich", src)
  lib <- install_source_package(src)
  local_clean_projectData()
  projectData::data_loader_add(projectData_loaders())
  projectData::data_attach("richData", lib.loc = lib)

  restored <- projectData::data_get("rich")
  expect_components_preserved(restored, fx$object)

  # The numbers behind the layers too, and where they now live.
  expect_equal(dense(layer(restored, "RNA", "counts")), fx$rna)
  expect_equal(dense(layer(restored, "RNA", "data")), fx$data)
  expect_equal(dense(layer(restored, "RNA", "scaled")), fx$scaled)
  expect_equal(dense(layer(restored, "ADT", "counts")), fx$adt)
  installed <- normalizePath(file.path(lib, "richData", "extdata", "rich"), winslash = "/")
  for (l in c("counts", "data", "scaled")) {
    expect_true(all(startsWith(dirs_of(layer(restored, "RNA", l)), installed)))
  }
  expect_true(startsWith(dirs_of(layer(restored, "ADT", "counts")), installed))
})

# External dependency audit -----------------------------------------------------
# Outside the assay layers, only matrices placed in `misc`/`tools`/`commands`
# (object, assay, reduction) and spatial images can reference files that this
# format does not carry. Detected and refused; everything else is plain R data.

local_object_with_misc <- function(value, where = c("object", "assay", "reduction"), env = parent.frame()) {
  where <- match.arg(where)
  fx <- local_rich_object(env = env)
  obj <- fx$object
  switch(where,
    object = SeuratObject::Misc(obj, "extra") <- value,
    assay = {
      a <- obj[["RNA"]]
      methods::slot(a, "misc") <- list(extra = value)
      obj[["RNA"]] <- a
    },
    reduction = {
      r <- obj[["pca"]]
      methods::slot(r, "misc") <- list(extra = value)
      obj[["pca"]] <- r
    })
  c(list(object = obj), fx[setdiff(names(fx), "object")])
}

test_that("a BPCells matrix hidden in misc is refused, wherever it is", {
  skip_if_no_seurat_stack()
  for (where in c("object", "assay", "reduction")) {
    base <- withr::local_tempdir()
    hidden <- BPCells::write_matrix_dir(as_dgc(fixture_counts(1, paste0("z", 1:3), paste0("k", 1:3))),
                                        file.path(base, "hidden"), compress = FALSE)
    fx <- local_object_with_misc(list(m = hidden), where)
    pkg <- local_source_package()
    snap <- tree_md5(pkg)
    expect_error(quiet_save(fx$object, "x", pkg), "a BPCells matrix \\(on disk\\) outside the assay layers",
                 class = "projectData.Seurat_unsupported_storage")
    expect_identical(tree_md5(pkg), snap)
    expect_length(stage_dirs(pkg), 0)
  }
})

test_that("a DelayedArray hidden in misc is refused", {
  skip_if_no_seurat_stack()
  skip_unless_installed("DelayedArray")
  fx <- local_object_with_misc(list(m = DelayedArray::DelayedArray(matrix(1:4, 2))), "object")
  pkg <- local_source_package()
  expect_error(quiet_save(fx$object, "x", pkg), "DelayedArray",
               class = "projectData.Seurat_unsupported_storage")
  expect_length(stage_dirs(pkg), 0)
})

test_that("plain data in misc, including in-memory matrices and strings that look like paths, is kept", {
  skip_if_no_seurat_stack()
  fx <- local_object_with_misc(list(path = "/some/where/else.h5", m = matrix(1:4, 2),
                                    sp = as_dgc(diag(3)), nested = list(list(1, "a"))), "object")
  pkg <- local_source_package()
  res <- quiet_save(fx$object, "x", pkg)
  restored <- open_res(res$directory)
  expect_identical(SeuratObject::Misc(restored, "extra"), SeuratObject::Misc(fx$object, "extra"))
})

test_that("spatial images are refused", {
  skip_if_no_seurat_stack()
  fx <- local_rich_object()
  obj <- fx$object
  methods::slot(obj, "images") <- list(slice1 = list())
  skip_if(!length(SeuratObject::Images(obj)), "this SeuratObject does not list a placeholder image")
  pkg <- local_source_package()
  expect_error(quiet_save(obj, "x", pkg), "spatial image", class = "projectData.Seurat_unsupported_storage")
  expect_length(stage_dirs(pkg), 0)
})

test_that("hidden_reference_problems() is bounded and reads no values", {
  skip_if_no_seurat_stack()
  fx <- local_rich_object()
  deep <- Reduce(function(acc, i) list(acc), 1:50, init = "leaf")
  SeuratObject::Misc(fx$object, "deep") <- deep
  expect_identical(hidden_reference_problems(fx$object), character())
  expect_identical(hidden_reference_problems(fx$object, max_nodes = 3L), character())
})
