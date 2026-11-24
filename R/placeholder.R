# The `data/<name>.rda` placeholder written for every saved Seurat object.
#
# Its instructions must be legible with base R printing alone, for someone who
# has neither projectData nor this package installed. So the object is a plain
# character vector with one element per instruction and no S3 print method; the
# class and the `object_name` and `package` attributes only let tools (see
# `placeholder_recognizers()`) identify it.

placeholder_class <- "projectData_Seurat_placeholder"

make_placeholder <- function(name, package) {
  structure(
    c(
      dataset = name,
      package = package,
      status = "This object is a placeholder, not the actual Seurat object.",
      storage = "The real dataset is stored separately as a disk-backed (BPCells) Seurat object.",
      step_1 = sprintf("Remove this placeholder from the global environment: rm(%s)", name),
      step_2 = sprintf("Attach the data package: projectData::data_attach(\"%s\")", package),
      step_3 = sprintf("Use the real dataset: %s", name),
      note = "data() does not print the real object, and loading it can mask an attached one.",
      requires = "Required packages: projectData, projectData.Seurat, SeuratObject, BPCells",
      install = "Install if missing: remotes::install_github(\"blaserlab/projectData.Seurat\")"
    ),
    class = placeholder_class,
    object_name = name,
    package = package
  )
}

# Version 2 serialization keeps the file free of encoding and R-version
# requirements; the content is plain ASCII.
write_placeholder <- function(path, name, package) {
  env <- new.env(parent = emptyenv())
  assign(name, make_placeholder(name, package), envir = env)
  save(list = name, envir = env, file = path, version = 2)
  invisible(path)
}
