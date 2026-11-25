# Helpers for the vignettes: build a tiny disk-backed Seurat object, and a
# throwaway data package installed into a temporary library. Nothing is written
# outside the directories you pass in. Sourced by the vignettes with
# source(system.file("examples", "demo-package.R", package = "projectData.Seurat")).

# A small synthetic object: RNA counts on disk with a lazily normalized `data`
# layer, and ADT counts in a second directory. `dir` receives the BPCells
# directories (the originals, which are never modified).
demo_object <- function(dir, n_genes = 200, n_cells = 60, seed = 7403) {
  set.seed(seed)
  cells <- paste0("cell", seq_len(n_cells))
  rna <- matrix(rpois(n_genes * n_cells, 3), n_genes, n_cells,
                dimnames = list(paste0("gene", seq_len(n_genes)), cells))
  adt <- matrix(rpois(5 * n_cells, 20), 5, n_cells,
                dimnames = list(paste0("adt", 1:5), cells))
  # write_matrix_dir() returns the matrix as read back from the new directory
  on_disk <- function(m, name) {
    BPCells::write_matrix_dir(Matrix::Matrix(m + 0, sparse = TRUE),
                              file.path(dir, name), compress = FALSE)
  }
  suppressWarnings({
    obj <- SeuratObject::CreateSeuratObject(
      SeuratObject::CreateAssay5Object(counts = on_disk(rna, "rna_counts")))
    obj[["ADT"]] <- SeuratObject::CreateAssay5Object(counts = on_disk(adt, "adt_counts"))
    SeuratObject::DefaultAssay(obj) <- "RNA"
    Seurat::NormalizeData(obj, verbose = FALSE)
  })
}

# A source package skeleton that R CMD INSTALL accepts.
demo_package_skeleton <- function(parent, name) {
  root <- file.path(parent, name)
  dir.create(root, recursive = TRUE)
  writeLines(c(
    paste("Package:", name),
    "Title: Demonstration Data Package",
    "Version: 0.1.0",
    "Authors@R: person('Ada', 'Author', email = 'ada@example.com', role = c('aut', 'cre'))",
    "Description: A tiny synthetic data package for the projectData.Seurat vignettes.",
    "License: MIT + file LICENSE",
    "Suggests: projectData.Seurat",
    "Encoding: UTF-8"
  ), file.path(root, "DESCRIPTION"))
  writeLines(c(paste("YEAR:", format(Sys.Date(), "%Y")), "COPYRIGHT HOLDER: Ada Author"),
             file.path(root, "LICENSE"))
  dir.create(file.path(root, "R"))
  writeLines(character(), file.path(root, "NAMESPACE"))
  root
}

# Builds `name` with one saved dataset called `dataset`, and installs it into
# `lib`. Returns the source directory.
demo_data_package <- function(workdir, lib, name = "demoSeuratData", dataset = "demo_seurat") {
  stopifnot(dir.exists(workdir), dir.exists(lib))
  originals <- file.path(workdir, paste0(name, "-originals"))
  dir.create(originals)
  root <- demo_package_skeleton(workdir, name)
  suppressMessages(projectData.Seurat::save_seurat_object(
    demo_object(originals), dataset, package_dir = root))
  writeLines(c(
    "#' Demonstration Seurat object",
    "#'",
    "#' @format A Seurat object with BPCells-backed counts.",
    "#' @source Synthetic.",
    paste0("\"", dataset, "\"")
  ), file.path(root, "R", "data.R"))
  dir.create(file.path(root, "man"))
  writeLines(c(
    paste0("\\name{", dataset, "}"), paste0("\\alias{", dataset, "}"),
    paste0("\\docType{data}"), "\\title{Demonstration Seurat object}",
    "\\format{A Seurat object with BPCells-backed counts.}",
    "\\description{Access it with \\code{projectData::data_attach()}.}",
    "\\keyword{datasets}"
  ), file.path(root, "man", paste0(dataset, ".Rd")))
  utils::install.packages(root, lib = lib, repos = NULL, type = "source", quiet = TRUE)
  root
}
