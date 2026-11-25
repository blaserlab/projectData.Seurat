# Moderate-scale storage and resource test on a generated dataset.
#
#   Rscript tools/scale-test.R [n_cells] [n_genes] [density]
#
# Defaults: 200000 cells x 3000 genes at 5% density (about 30 million non-zero
# counts). Writes only under a temporary directory, which is removed at the end.
# Each stage runs in its own R process so that the peak resident memory
# (VmHWM in /proc, Linux only) belongs to that stage. Timings and memory are
# single measurements on one, possibly busy, machine: they are order-of-magnitude
# indications, not benchmarks.
#
# Stages: 1 build (BPCells counts on disk, lazy NormalizeData, lazy ScaleData on
# the variable features, small ADT assay) | 2 save with save_seurat_object(),
# sampling the size of the package directory to see temporary staging expansion
# | 3 install the data package and open it through projectData | 4 read one
# column block of each layer from the opened object.

args <- commandArgs(trailingOnly = TRUE)
n_cells <- if (length(args) >= 1) as.integer(args[1]) else 200000L
n_genes <- if (length(args) >= 2) as.integer(args[2]) else 3000L
density <- if (length(args) >= 3) as.numeric(args[3]) else 0.05

root <- normalizePath(
  if (file.exists("DESCRIPTION")) "." else file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/"
)
work <- tempfile("scale-test-")
dir.create(work)
base_libs <- .libPaths()
lib_adapter <- file.path(work, "lib-adapter")
dir.create(lib_adapter)
stopifnot(system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", paste0("--library=", shQuote(lib_adapter)), shQuote(root)),
                  stdout = FALSE, stderr = FALSE) == 0)
libs <- c(lib_adapter, base_libs)

mb <- function(x) round(x / 2^20, 1)
dir_bytes <- function(d) sum(file.size(list.files(d, recursive = TRUE, all.files = TRUE, full.names = TRUE)))
peak_rss_mb <- function() {
  l <- readLines("/proc/self/status")
  as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", l[grepl("^VmHWM", l)])) / 1024
}

# --- 1 build ---------------------------------------------------------------
originals <- file.path(work, "originals")
dir.create(originals)
obj_file <- file.path(work, "object.rds")

build <- callr::r(function(originals, obj_file, n_cells, n_genes, density, peak_rss_mb) {
  set.seed(6417)
  cells <- sprintf("c%07d", seq_len(n_cells))
  genes <- paste0("g", seq_len(n_genes))
  chunk <- 20000L
  starts <- seq(1L, n_cells, by = chunk)
  mats <- lapply(starts, function(s) {
    nc <- min(chunk, n_cells - s + 1L)
    k <- as.integer(nc * n_genes * density)
    Matrix::sparseMatrix(
      i = sample.int(n_genes, k, replace = TRUE), j = sample.int(nc, k, replace = TRUE),
      x = as.numeric(stats::rpois(k, 2) + 1), dims = c(n_genes, nc)
    )
  })
  counts <- do.call(cbind, mats)
  dimnames(counts) <- list(genes, cells)
  rm(mats)
  adt <- Matrix::Matrix(matrix(stats::rpois(10 * n_cells, 20), 10, n_cells, dimnames = list(paste0("adt", 1:10), cells)), sparse = TRUE)
  on_disk <- function(m, name) BPCells::write_matrix_dir(m, file.path(originals, name), compress = FALSE)
  t_write <- system.time(rna <- on_disk(counts, "rna_counts"))[["elapsed"]]
  rm(counts)
  adt <- on_disk(adt, "adt_counts")
  suppressWarnings({
    obj <- SeuratObject::CreateSeuratObject(SeuratObject::CreateAssay5Object(counts = rna))
    obj[["ADT"]] <- SeuratObject::CreateAssay5Object(counts = adt)
    SeuratObject::DefaultAssay(obj) <- "RNA"
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = 500, verbose = FALSE)
    obj <- Seurat::ScaleData(obj, features = SeuratObject::VariableFeatures(obj), verbose = FALSE)
  })
  obj$sample <- factor(sample(paste0("s", 1:8), n_cells, replace = TRUE))
  obj$celltype <- factor(sample(c("T", "B", "NK", "Mono"), n_cells, replace = TRUE))
  saveRDS(obj, obj_file)
  list(peak_rss_mb = peak_rss_mb(), t_write = t_write)
}, list(originals, obj_file, n_cells, n_genes, density, peak_rss_mb), libpath = libs, show = FALSE)

# --- 2 save ----------------------------------------------------------------
skeleton <- callr::r(function(parent, name) {
  source(file.path(find.package("projectData.Seurat"), "examples", "demo-package.R"))
  demo_package_skeleton(parent, name)
}, list(work, "scaleSeuratData"), libpath = libs, show = FALSE)

bg <- callr::r_bg(function(obj_file, skeleton, peak_rss_mb) {
  t_read <- system.time(obj <- readRDS(obj_file))[["elapsed"]]
  rss_after_read <- peak_rss_mb()
  report <- projectData.Seurat::seurat_storage_report(obj)
  t_save <- system.time(res <- suppressMessages(projectData.Seurat::save_seurat_object(obj, "scale_seurat", package_dir = skeleton)))[["elapsed"]]
  list(t_read = t_read, rss_after_read = rss_after_read, t_save = t_save, peak_rss_mb = peak_rss_mb(),
       report = report, layers = res$layers)
}, list(obj_file, skeleton, peak_rss_mb), libpath = libs)

peak_pkg_bytes <- 0
while (bg$is_alive()) {
  peak_pkg_bytes <- max(peak_pkg_bytes, suppressWarnings(dir_bytes(skeleton)), na.rm = TRUE)
  Sys.sleep(0.25)
}
saved <- bg$get_result()
resource_dir <- file.path(skeleton, "inst", "extdata", "scale_seurat")
final_pkg_bytes <- dir_bytes(skeleton)

# --- 3 install, open -------------------------------------------------------
lib_a <- file.path(work, "lib")
dir.create(lib_a)
writeLines(c("#' Scale test object", "#'", "#' @format A Seurat object.", "\"scale_seurat\""), file.path(skeleton, "R", "data.R"))
t_install <- system.time(
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", paste0("--library=", shQuote(lib_a)), shQuote(skeleton)), stdout = FALSE, stderr = FALSE,
                    env = paste0("R_LIBS=", paste(libs, collapse = .Platform$path.sep)))
)[["elapsed"]]
stopifnot(status == 0)

opened <- callr::r(function(lib_a, peak_rss_mb) {
  projectData::data_config(messages = FALSE)
  projectData::data_attach("scaleSeuratData", lib.loc = lib_a)
  rss0 <- peak_rss_mb()
  t_open <- system.time(obj <- projectData::data_get("scale_seurat", collection = "scaleSeuratData"))[["elapsed"]]
  rss_open <- peak_rss_mb()
  report <- projectData.Seurat::seurat_storage_report(obj)
  # one block of 1000 cells from every layer
  t_block <- system.time(for (a in SeuratObject::Assays(obj)) for (l in SeuratObject::Layers(obj[[a]])) {
    m <- SeuratObject::LayerData(obj[[a]], layer = l)[, 1:1000]
    invisible(Matrix::colSums(as(m, "dgCMatrix")))
  })[["elapsed"]]
  list(t_open = t_open, rss_before_open = rss0, rss_after_open = rss_open, rss_after_block = peak_rss_mb(),
       t_block = t_block, report = report, dim = dim(obj))
}, list(lib_a, peak_rss_mb), libpath = c(lib_a, libs), show = FALSE)

installed_bytes <- dir_bytes(file.path(lib_a, "scaleSeuratData"))
orig_stores <- saved$report$stores
dense_gb <- n_cells * n_genes * 8 / 2^30

cat("\n== Scale test ==\n")
cat(sprintf("cells x genes (RNA): %d x %d, density %.3f; dense double equivalent of the RNA counts: %.1f GB\n", n_cells, n_genes, density, dense_gb))
cat(sprintf("logical layers: %d; physical stores before save: %d; after open: %d\n", saved$report$n_layers, saved$report$n_stores, opened$report$n_stores))
cat("\nOriginal stores (bytes in MB):\n")
print(transform(orig_stores[, c("store", "files", "bytes", "layers")], MB = mb(bytes))[, c("store", "files", "MB", "layers")], row.names = FALSE)
cat("\nOpened object's layers:\n")
print(opened$report$layers[, c("assay", "layer", "representation", "operations")], row.names = FALSE)
cat(sprintf("\nStore bytes before save: %s MB | resource bpcells/ after save: %s MB | object.rds: %s MB | installed package: %s MB\n",
            mb(sum(orig_stores$bytes)), mb(dir_bytes(file.path(resource_dir, "bpcells"))), mb(file.size(file.path(resource_dir, "object.rds"))), mb(installed_bytes)))
cat(sprintf("Package directory: peak during save %s MB, final %s MB (staging overhead = peak - final: %s MB)\n", mb(peak_pkg_bytes), mb(final_pkg_bytes), mb(peak_pkg_bytes - final_pkg_bytes)))
cat(sprintf("Elapsed: write_matrix_dir (RNA) %.0f s | readRDS of the source object %.1f s | save_seurat_object %.1f s | R CMD INSTALL %.1f s | open (first access) %.1f s | read 1000 cells from every layer %.1f s\n",
            build$t_write, saved$t_read, saved$t_save, t_install, opened$t_open, opened$t_block))
cat(sprintf("Peak RSS (MB): build %.0f | after readRDS in the save process %.0f | save process peak %.0f | opening process before/after open/after block reads %.0f / %.0f / %.0f\n",
            build$peak_rss_mb, saved$rss_after_read, saved$peak_rss_mb, opened$rss_before_open, opened$rss_after_open, opened$rss_after_block))
cat("\nVerification coverage reported by the save:\n")
print(saved$layers[, intersect(c("assay", "layer", "representation", "values_compared"), names(saved$layers))], row.names = FALSE)
cat("\nR", as.character(getRversion()), "|",
    paste(sapply(c("projectData", "SeuratObject", "Seurat", "BPCells", "Matrix"),
                 function(p) paste(p, as.character(packageVersion(p)))), collapse = " | "),
    "| projectData.Seurat", read.dcf(file.path(root, "DESCRIPTION"), "Version"), "\n")
unlink(work, recursive = TRUE, force = TRUE)
