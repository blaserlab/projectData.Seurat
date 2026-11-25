# End-to-end validation with a throwaway example data package, using public APIs
# only. Nothing is written outside a temporary directory, and every stage that
# reads installed data runs in its own R process.
#
#   Rscript tools/example-package-roundtrip.R [path/to/projectData.Seurat_x.y.z.tar.gz]
#
# Without an archive the adapter is built from this source tree. The adapter is
# installed into a fresh library (so it does not depend on the development
# library), the example package is authored, installed into library A, the
# authoring tree and the BPCells originals are deleted, the object is loaded and
# compared with values captured from the original, library A is copied to B and
# removed, and the checks run again from B (read-only, unrelated cwd).
# Exit status 0 only if every check passes. Prerequisites that are not in the
# fresh library (projectData, SeuratObject, Seurat, BPCells, Matrix, callr) come
# from the current library path.

root <- normalizePath(
  if (file.exists("DESCRIPTION")) "." else file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/"
)
args <- commandArgs(trailingOnly = TRUE)
# Alternative dependency libraries (a path list) go in front of the default ones.
extra_libs <- Sys.getenv("PROJECTDATA_SEURAT_LIBS")
if (nzchar(extra_libs)) .libPaths(c(strsplit(extra_libs, .Platform$path.sep, fixed = TRUE)[[1]], .libPaths()))

work <- file.path(tempfile("roundtrip-"), "a dir with spaces")
dir.create(work, recursive = TRUE)
lib_adapter <- file.path(work, "lib-adapter")
lib_a <- file.path(work, "lib-A")
lib_b <- file.path(work, "lib-B")
invisible(lapply(c(lib_adapter, lib_a, lib_b), dir.create))
base_libs <- .libPaths()

tarball <- if (length(args)) normalizePath(args[1]) else {
  out <- file.path(work, "build")
  dir.create(out)
  old <- setwd(out)
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "build", "--no-build-vignettes", shQuote(root)), stdout = FALSE, stderr = FALSE)
  stopifnot(status == 0)
  setwd(old)
  list.files(out, "\\.tar\\.gz$", full.names = TRUE)
}
stopifnot(file.exists(tarball))

results <- list()
check <- function(stage, what, ok) {
  results[[length(results) + 1]] <<- data.frame(stage = stage, check = what, ok = isTRUE(ok))
  invisible(ok)
}

install_into <- function(pkg, lib) {
  status <- system2(
    file.path(R.home("bin"), "R"), c("CMD", "INSTALL", paste0("--library=", shQuote(lib)), shQuote(pkg)),
    stdout = FALSE, stderr = FALSE, env = paste0("R_LIBS=", paste(base_libs, collapse = .Platform$path.sep))
  )
  status == 0
}

check("install", "adapter installs into a fresh library from the archive", install_into(tarball, lib_adapter))

# --- authoring ---------------------------------------------------------------
originals <- file.path(work, "originals")
pkg_src <- file.path(work, "exampleSeuratData")
dir.create(originals)
expected_file <- file.path(work, "expected.rds")

authoring <- callr::r(
  function(lib_adapter, originals, pkg_src, expected_file, example_script) {
    source(example_script)
    suppressPackageStartupMessages({ requireNamespace("projectData.Seurat"); requireNamespace("Seurat") })
    obj <- demo_object(originals, n_genes = 300, n_cells = 100, seed = 5821)
    suppressWarnings({
      obj <- Seurat::FindVariableFeatures(obj, verbose = FALSE)
      obj <- Seurat::ScaleData(obj, verbose = FALSE)
      obj <- Seurat::RunPCA(obj, npcs = 5, verbose = FALSE)
    })
    obj$celltype <- factor(rep(c("T", "B", "NK", "Mono"), length.out = ncol(obj)))
    SeuratObject::Idents(obj) <- obj$celltype

    dense <- function(m) suppressWarnings(as.matrix(as(m, "dgCMatrix")))
    lyr <- function(a, l) dense(SeuratObject::LayerData(obj[[a]], layer = l))
    ops_before <- projectData.Seurat::seurat_storage_report(obj)
    expected <- list(
      counts = lyr("RNA", "counts"), data = lyr("RNA", "data"), scale = lyr("RNA", "scale.data"),
      adt = lyr("ADT", "counts"),
      pca = SeuratObject::Embeddings(obj, "pca"), meta = obj[[]], idents = SeuratObject::Idents(obj),
      varfeat = SeuratObject::VariableFeatures(obj), dim = dim(obj),
      report_layers = ops_before$layers[, c("assay", "layer", "representation", "operations")],
      n_stores = ops_before$n_stores, n_layers = ops_before$n_layers,
      store_bytes = sum(ops_before$stores$bytes)
    )
    saveRDS(expected, expected_file)

    skeleton <- demo_package_skeleton(dirname(pkg_src), basename(pkg_src))
    res <- projectData.Seurat::save_seurat_object(obj, "example_seurat", package_dir = skeleton)
    manifest <- projectData.Seurat::write_seurat_manifest(skeleton)
    writeLines(c(
      "#' Example Seurat object", "#'", "#' @format A Seurat object, BPCells-backed.", "#' @source Synthetic.",
      "\"example_seurat\""
    ), file.path(skeleton, "R", "data.R"))
    dir.create(file.path(skeleton, "man"))
    writeLines(c(
      "\\name{example_seurat}", "\\alias{example_seurat}", "\\docType{data}", "\\title{Example Seurat object}",
      "\\format{A Seurat object.}", "\\description{Access it with \\code{projectData::data_attach()}.}", "\\keyword{datasets}"
    ), file.path(skeleton, "man", "example_seurat.Rd"))
    list(
      manifest_status = manifest$status, manifest_written = attr(manifest, "written"), save_status = res$manifest_status, placeholder = file.exists(res$placeholder),
      resource_files = list.files(file.path(skeleton, "inst", "extdata", "example_seurat"), recursive = TRUE),
      originals_after = unname(tools::md5sum(list.files(originals, recursive = TRUE, full.names = TRUE))),
      search = search()
    )
  },
  list(lib_adapter, originals, pkg_src, expected_file, file.path(root, "inst", "examples", "demo-package.R")),
  libpath = c(lib_adapter, base_libs), show = FALSE
)
check("author", "save registered the resource in the manifest", !identical(authoring$save_status, "unchanged") && length(authoring$save_status) == 1)
check("author", "write_seurat_manifest() is a no-op after save", identical(authoring$manifest_status, "unchanged") && !isTRUE(authoring$manifest_written))
check("author", "placeholder .rda written", authoring$placeholder)
check("author", "manifest exists", file.exists(file.path(pkg_src, "inst", "projectData", "manifest.dcf")))
check("author", "originals still present", length(authoring$originals_after) > 0)

check("install", "data package installs into library A", install_into(pkg_src, lib_a))
original_md5 <- authoring$originals_after
unlink(c(originals, pkg_src), recursive = TRUE)
check("install", "authoring tree and originals deleted", !dir.exists(originals) && !dir.exists(pkg_src))

# --- consumption -------------------------------------------------------------
consume <- function(lib, adapter_lib, expected_file, cwd) {
  setwd(cwd)
  before_search <- search()
  before_ns <- loadedNamespaces()
  expected <- readRDS(expected_file)
  out <- list()
  add <- function(what, ok) out[[length(out) + 1]] <<- data.frame(check = what, ok = isTRUE(ok))
  tree <- function() {
    files <- list.files(file.path(lib, "exampleSeuratData"), recursive = TRUE, all.files = TRUE, full.names = TRUE)
    unname(tools::md5sum(files))
  }
  tree_before <- tree()
  cwd_before <- getwd()

  projectData::data_config(messages = FALSE)
  projectData::data_attach("exampleSeuratData", lib.loc = lib)
  cat1 <- as.data.frame(projectData::data_catalog())
  add("catalog lists the resource before opening, unopened", identical(cat1$state, "unopened"))
  add("adapter not loaded by attach", !"projectData.Seurat" %in% loadedNamespaces() || "projectData.Seurat" %in% before_ns)
  obj <- projectData::data_get("example_seurat", collection = "exampleSeuratData")
  cat2 <- as.data.frame(projectData::data_catalog())
  add("catalog ready and disk-backed after access", identical(cat2$state, "ready") && identical(cat2$storage, "disk-backed"))
  add("returned a Seurat object", inherits(obj, "Seurat"))
  add("Seurat and BPCells not attached to the search path", !any(c("package:Seurat", "package:BPCells", "package:SeuratObject", "package:projectData.Seurat") %in% search()))
  add("projectData.Seurat not attached", !"package:projectData.Seurat" %in% search())

  dense <- function(m) suppressWarnings(as.matrix(as(m, "dgCMatrix")))
  lyr <- function(a, l) dense(SeuratObject::LayerData(obj[[a]], layer = l))
  add("counts identical to the original", identical(unname(lyr("RNA", "counts")), unname(expected$counts)))
  add("lazy data equal to the original normalized values", isTRUE(all.equal(lyr("RNA", "data"), expected$data, tolerance = 1e-12)))
  add("lazy scale.data equal to the original", isTRUE(all.equal(lyr("RNA", "scale.data"), expected$scale, tolerance = 1e-12)))
  add("normalized values differ from counts (operations kept)", !isTRUE(all.equal(lyr("RNA", "data"), lyr("RNA", "counts"))))
  add("ADT counts identical", identical(unname(lyr("ADT", "counts")), unname(expected$adt)))
  add("dimensions equal", identical(dim(obj), expected$dim))
  add("cell metadata equal", isTRUE(all.equal(obj[[]], expected$meta)))
  add("PCA embeddings equal", isTRUE(all.equal(SeuratObject::Embeddings(obj, "pca"), expected$pca)))
  add("identities equal", identical(SeuratObject::Idents(obj), expected$idents))
  add("variable features equal", identical(SeuratObject::VariableFeatures(obj), expected$varfeat))

  rep_ <- projectData.Seurat::seurat_storage_report(obj)
  add("same number of logical layers", rep_$n_layers == expected$n_layers)
  add("same number of physical stores (no extra matrices)", rep_$n_stores == expected$n_stores)
  add("same layer representations and operation counts", isTRUE(all.equal(rep_$layers[, c("assay", "layer", "representation", "operations")], expected$report_layers, check.attributes = FALSE)))
  add("stored bytes equal the originals' bytes", sum(rep_$stores$bytes) == expected$store_bytes)
  add("all stores read from inside the installed package", all(startsWith(normalizePath(rep_$stores$path, winslash = "/"), normalizePath(file.path(lib, "exampleSeuratData"), winslash = "/"))))
  add("no reference to the authoring or originals directories", !any(grepl("/originals/|/exampleSeuratData-src", rep_$stores$path)))

  projectData::data_detach()
  add("retained object usable after data_detach()", isTRUE(all.equal(lyr("RNA", "data")[1:5, 1:5], expected$data[1:5, 1:5], tolerance = 1e-12)))
  add("cwd unchanged", identical(getwd(), cwd_before))
  add("installed files unchanged (md5)", identical(tree(), tree_before))
  do.call(rbind, out)
}

run_consume <- function(stage, lib) {
  cwd <- file.path(work, paste0("cwd-", stage))
  dir.create(cwd)
  res <- callr::r(consume, list(lib, lib_adapter, expected_file, cwd),
                  libpath = c(lib, lib_adapter, base_libs), show = FALSE)
  for (i in seq_len(nrow(res))) check(stage, res$check[i], res$ok[i])
}

run_consume("library A", lib_a)

# Relocation: copy the installed library, remove the original, make it read-only.
file.copy(file.path(lib_a, "exampleSeuratData"), lib_b, recursive = TRUE)
unlink(lib_a, recursive = TRUE)
check("relocate", "library A removed and copy present in B", !dir.exists(lib_a) && dir.exists(file.path(lib_b, "exampleSeuratData")))
if (.Platform$OS.type == "unix") {
  Sys.chmod(list.dirs(file.path(lib_b, "exampleSeuratData")), "0555")
  Sys.chmod(list.files(file.path(lib_b, "exampleSeuratData"), recursive = TRUE, full.names = TRUE), "0444")
}
run_consume("library B (relocated, read-only)", lib_b)
if (.Platform$OS.type == "unix") {
  Sys.chmod(list.dirs(file.path(lib_b, "exampleSeuratData")), "0755")
}

res <- do.call(rbind, results)
print(res, row.names = FALSE)
cat(sprintf("\n%d checks, %d failed\n", nrow(res), sum(!res$ok)))
cat("R", as.character(getRversion()), "|",
    paste(sapply(c("projectData", "SeuratObject", "Seurat", "BPCells", "Matrix"),
                 function(p) paste(p, as.character(packageVersion(p)))), collapse = " | "), "\n")
unlink(dirname(work), recursive = TRUE, force = TRUE)
quit(status = if (any(!res$ok)) 1L else 0L)
