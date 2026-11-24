# Author a data package, install it into two separate libraries, and load each in
# a fresh R process (so no namespace or projectData cache can hide a dependency
# on the first install or on the authoring directory). Source and library
# directories have spaces and, where the locale allows, non-ASCII characters.

local_compat_install <- function(env = parent.frame()) {
  skip_integration()
  skip_if_no_seurat_stack()
  skip_unless_installed(c("Seurat", "callr"))
  adapter <- adapter_for_child()
  fx <- local_workflow_object(env = env)
  plain <- local_plain_object(seed = 11, n_cells = 20, n_genes = 30, env = env)
  odd <- if (isTRUE(l10n_info()[["UTF-8"]])) "dir \u00fc\u00e9 " else "dir "
  base <- withr::local_tempdir(odd, .local_envir = env)
  src <- local_source_package("compatData", env = env, parent = file.path(base, "source tree"))
  quiet_save(fx$object, "workflow", src)
  quiet_save(plain$object, "plainobj", src)
  lib_a <- install_source_package(src, env = env, lib = file.path(base, "library A"))
  # Library B gets a newer version of the same package.
  desc <- readLines(file.path(src, "DESCRIPTION"))
  writeLines(sub("^Version: .*", "Version: 1.0.1", desc), file.path(src, "DESCRIPTION"))
  lib_b <- install_source_package(src, env = env, lib = file.path(base, "library B"))
  # Expected results are taken now, while the author's originals still exist.
  quietly <- function(x) suppressWarnings(suppressMessages(x))
  expected <- list(
    values = layer_values(fx$object),
    snn = as.matrix(quietly(Seurat::FindNeighbors(
      fx$object, reduction = "pca", dims = 1:5, verbose = FALSE))[["RNA_snn"]]),
    batch = fx$object$batch,
    r1 = unname(SeuratObject::FetchData(fx$object, "rna_r-1")[[1]]))
  list(fx = fx, plain = plain, src = src, lib_a = lib_a, lib_b = lib_b, adapter = adapter,
       expected = expected)
}

# After the install, nothing of the author's may be needed.
remove_authoring_files <- function(inst) {
  unlink(c(inst$src, inst$fx$stores, file.path(inst$plain$sandbox, "plainstore")), recursive = TRUE)
  expect_false(dir.exists(inst$src))
  expect_false(any(dir.exists(inst$fx$stores)))
}

expect_probe_matches <- function(probe, inst, lib) {
  expect_identical(probe$class, "Seurat")
  expect_identical(probe$state_before$state, "unopened")
  expect_identical(probe$state_before$storage, "disk-backed")
  expect_true(probe$cwd_unchanged)
  expect_true(probe$tempdir_unchanged)

  # Complete values of every layer equal the original's.
  expect_equal(probe$values, inst$expected$values)

  # Every backing directory is inside this library's copy of the resource, once.
  installed <- normalizePath(file.path(lib, "compatData", "extdata", "workflow"), winslash = "/")
  dirs <- lapply(probe$layers, `[[`, "dirs")
  all_dirs <- unique(unlist(dirs))
  expect_true(all(startsWith(normalizePath(all_dirs, winslash = "/"), installed)))
  expect_length(all_dirs, 2)
  # Shared physical backing: the layers derived from counts read the same directory as counts.
  expect_identical(dirs[["RNA/data"]], dirs[["RNA/counts"]])
  expect_identical(dirs[["RNA/scale.data"]], dirs[["RNA/counts"]])
  expect_true(probe$layers[["RNA/data"]]$lazy)
  expect_false(probe$layers[["RNA/memlayer"]]$lazy)
}

expect_seurat_functions_work <- function(probe, inst) {
  expect_equal(probe$snn, inst$expected$snn)
  expect_equal(probe$renorm, probe$values[["RNA/data"]])
  expect_equal(unname(probe$fetch$batch), unname(inst$expected$batch))
  expect_equal(unname(probe$fetch[["rna_r-1"]]), inst$expected$r1)
  expect_equal(probe$subset, probe$values[["RNA/data"]][, 1:20])
}

test_that("an installed data package loads in a fresh session with complete values, lazy graphs and shared backing", {
  inst <- local_compat_install()
  remove_authoring_files(inst)
  probe <- run_child(inst$lib_a, "compatData", "workflow", inst$adapter)
  expect_probe_matches(probe, inst, inst$lib_a)
  expect_seurat_functions_work(probe, inst)
})

test_that("the same package installed in a second library loads independently from that library", {
  inst <- local_compat_install()
  remove_authoring_files(inst)
  from_b <- run_child(inst$lib_b, "compatData", "workflow", inst$adapter)
  expect_probe_matches(from_b, inst, inst$lib_b)
  expect_equal(from_b$collections$version[from_b$collections$package == "compatData"], "1.0.1")
  # Removing library A changes nothing for B.
  unlink(inst$lib_a, recursive = TRUE)
  again <- run_child(inst$lib_b, "compatData", "workflow", inst$adapter, run_seurat = FALSE)
  expect_equal(again$values, from_b$values)
  expect_false(any(grepl("library A", unlist(lapply(again$layers, `[[`, "dirs")), fixed = TRUE)))
})

test_that("both installed copies are independent and each reports its own version", {
  inst <- local_compat_install()
  remove_authoring_files(inst)
  a <- run_child(inst$lib_a, "compatData", "workflow", inst$adapter, run_seurat = FALSE)
  b <- run_child(inst$lib_b, "compatData", "workflow", inst$adapter, run_seurat = FALSE)
  expect_equal(a$collections$version[a$collections$package == "compatData"], "1.0.0")
  expect_equal(b$collections$version[b$collections$package == "compatData"], "1.0.1")
  expect_equal(a$values, b$values)
  expect_length(intersect(unlist(lapply(a$layers, `[[`, "dirs")),
                          unlist(lapply(b$layers, `[[`, "dirs"))), 0)
})

test_that("re-attaching from another library in one session rebinds to the new library", {
  inst <- local_compat_install()
  remove_authoring_files(inst)
  switch_libs <- function(lib_a, lib_b, adapter) {
    if (identical(adapter$kind, "source")) pkgload::load_all(adapter$path, quiet = TRUE)
    projectData::data_config(messages = FALSE)
    projectData::data_loader_add(projectData.Seurat::projectData_loaders())
    leaf <- function(o) {
      m <- SeuratObject::LayerData(o[["RNA"]], layer = "counts")
      BPCells::all_matrix_inputs(m)[[1]]@dir
    }
    projectData::data_attach("compatData", lib.loc = lib_a)
    first <- leaf(projectData::data_get("workflow"))
    projectData::data_detach()
    projectData::data_attach("compatData", lib.loc = lib_b)
    second <- leaf(projectData::data_get("workflow"))
    list(first = first, second = second)
  }
  r <- callr::r(switch_libs, args = list(inst$lib_a, inst$lib_b, inst$adapter),
                libpath = .libPaths(), env = c(callr::rcmd_safe_env(), NOT_CRAN = "true"))
  expect_true(startsWith(normalizePath(r$first, winslash = "/"), normalizePath(inst$lib_a, winslash = "/")))
  expect_true(startsWith(normalizePath(r$second, winslash = "/"), normalizePath(inst$lib_b, winslash = "/")))
})

test_that("a read-only installation loads from an unrelated working directory and is not modified", {
  skip_on_os("windows")
  inst <- local_compat_install()
  remove_authoring_files(inst)
  installed <- file.path(inst$lib_a, "compatData")
  before <- tree_md5(installed)
  local_read_only(installed)
  cwd <- withr::local_tempdir("elsewhere-")
  probe <- run_child(inst$lib_a, "compatData", "workflow", inst$adapter, wd = cwd)
  expect_probe_matches(probe, inst, inst$lib_a)
  expect_seurat_functions_work(probe, inst)
  expect_identical(tree_md5(installed), before)
  expect_length(list.files(cwd, all.files = TRUE, no.. = TRUE), 0)
})

test_that("a symlinked library loads", {
  skip_on_os("windows")
  inst <- local_compat_install()
  remove_authoring_files(inst)
  link <- file.path(withr::local_tempdir("linkparent "), "lib link")
  skip_if_not(file.symlink(inst$lib_a, link), "this file system cannot create symbolic links")
  probe <- run_child(link, "compatData", "workflow", inst$adapter, run_seurat = FALSE)
  expect_equal(probe$values, inst$expected$values)
})

test_that("two resources in one package do not interfere", {
  inst <- local_compat_install()
  remove_authoring_files(inst)
  both <- function(lib, adapter) {
    if (identical(adapter$kind, "source")) pkgload::load_all(adapter$path, quiet = TRUE)
    projectData::data_config(messages = FALSE)
    projectData::data_loader_add(projectData.Seurat::projectData_loaders())
    projectData::data_attach("compatData", lib.loc = lib)
    plain <- projectData::data_get("plainobj")
    wf <- projectData::data_get("workflow")
    retained <- plain
    projectData::data_detach()
    leaf <- function(o) BPCells::all_matrix_inputs(SeuratObject::LayerData(o[["RNA"]], layer = "counts"))[[1]]@dir
    list(plain = leaf(plain), wf = leaf(wf),
         plain_values = suppressWarnings(as.matrix(SeuratObject::LayerData(retained[["RNA"]], layer = "counts"))),
         wf_values = suppressWarnings(as.matrix(SeuratObject::LayerData(wf[["RNA"]], layer = "counts"))))
  }
  r <- callr::r(both, args = list(inst$lib_a, inst$adapter), libpath = c(inst$lib_a, .libPaths()),
                env = c(callr::rcmd_safe_env(), NOT_CRAN = "true"))
  expect_false(identical(r$plain, r$wf))
  expect_equal(r$plain_values, inst$plain$counts)
  expect_equal(r$wf_values, inst$expected$values[["RNA/counts"]])
})
