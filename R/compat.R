# Assumptions about SeuratObject and BPCells, checked at run time.
#
# The adapter uses these upstream interfaces:
#
#   BPCells::all_matrix_inputs(), `all_matrix_inputs<-`   exported, documented,
#       marked "experimental API; potentially subject to revisions" upstream
#   MatrixDir@dir, MatrixDir class and its S4 operation graph  S4 slots, not a
#       documented API: relied on to read and to set the backing directory
#   SeuratObject Assays(), Reductions(), Images()          exported and documented
#   Seurat / StdAssay slots (assays, tools, misc, commands, meta.data, layers)
#       S4 slots, not a documented API: layers are set by slot<- to keep order
#
# Rather than pinning versions, the presence of each of these is detected, and
# every restored layer is compared with what was saved (check_retargeted()), so
# an upstream change surfaces as an error naming the missing piece, never as a
# silently different object.

ns_exports <- function(pkg) getNamespaceExports(pkg)

class_slots <- function(cls, pkg) {
  def <- tryCatch(methods::getClass(cls, where = asNamespace(pkg)), error = function(e) NULL)
  if (is.null(def)) return(NULL)
  vapply(def@slots, function(x) as.character(x)[1L], "")
}

# Returns the ways the installed SeuratObject and BPCells differ from what this
# package relies on; character(0) when none. Reads no data and writes nothing.
stack_contract_problems <- function() {
  problems <- character()
  version <- function(pkg) as.character(utils::packageVersion(pkg))

  bp_missing <- setdiff(c("all_matrix_inputs", "all_matrix_inputs<-"), ns_exports("BPCells"))
  if (length(bp_missing)) {
    problems <- c(problems, paste0("BPCells ", version("BPCells"), " does not export ",
                                   paste0(bp_missing, collapse = ", ")))
  }
  slots <- class_slots("MatrixDir", "BPCells")
  if (is.null(slots)) {
    problems <- c(problems, paste0("BPCells ", version("BPCells"), " does not define the class 'MatrixDir'"))
  } else if (!identical(unname(slots["dir"]), "character")) {
    problems <- c(problems, paste0("BPCells ", version("BPCells"),
                                   ": class 'MatrixDir' has no character slot 'dir'"))
  }
  for (cls in "IterableMatrix") {
    if (is.null(class_slots(cls, "BPCells"))) {
      problems <- c(problems, paste0("BPCells ", version("BPCells"),
                                     " does not define the class '", cls, "'"))
    }
  }

  so_missing <- setdiff(c("Assays", "Reductions", "Images"), ns_exports("SeuratObject"))
  if (length(so_missing)) {
    problems <- c(problems, paste0("SeuratObject ", version("SeuratObject"), " does not export ",
                                   paste0(so_missing, collapse = ", ")))
  }
  seurat <- class_slots("Seurat", "SeuratObject")
  need <- c("assays", "meta.data", "tools", "misc", "commands")
  if (is.null(seurat) || length(setdiff(need, names(seurat)))) {
    problems <- c(problems, paste0(
      "SeuratObject ", version("SeuratObject"), ": class 'Seurat' lacks slot(s) ",
      paste0(setdiff(need, names(seurat)), collapse = ", ")))
  }
  std <- class_slots("StdAssay", "SeuratObject")
  if (is.null(std) || !"layers" %in% names(std)) {
    problems <- c(problems, paste0(
      "SeuratObject ", version("SeuratObject"),
      ": class 'StdAssay' has no slot 'layers', so assay layers cannot be located"))
  }
  problems
}

# Aborts with class projectData.Seurat_dependency_error if a package is missing
# or its interfaces are not those this package relies on. `abort(message, class)`
# lets the caller choose the condition type.
assert_stack <- function(what, abort) {
  missing <- missing_dependencies()
  if (length(missing)) {
    abort(paste0("Package(s) ", paste0("'", missing, "'", collapse = ", "),
                 " required to ", what, " Seurat resources are not installed. ",
                 "Install SeuratObject with install.packages(\"SeuratObject\") and BPCells ",
                 "with remotes::install_github(\"bnprks/BPCells/r\")",
                 if (identical(what, "open")) {
                   ", then call projectData::data_retry(<collection>) to open the resource again."
                 } else {
                   "."
                 }),
          "projectData.Seurat_dependency_error")
  }
  problems <- stack_contract_problems()
  if (length(problems)) {
    abort(paste0("The installed SeuratObject/BPCells are not compatible with this version ",
                 "of projectData.Seurat (to ", what, " Seurat resources):\n",
                 paste0("  - ", problems, collapse = "\n"),
                 "\nUse a combination from the compatibility table in the projectData.Seurat README, ",
                 "or report this at https://github.com/blaserlab/projectData.Seurat/issues."),
          "projectData.Seurat_dependency_error")
  }
  invisible(TRUE)
}

# Compares a layer before and after its MatrixDir leaves were retargeted. The
# operation graph, the kind of storage and the shape must be unchanged; the
# only difference allowed is the directory of each MatrixDir leaf, which must be
# exactly `expected` (in leaf order). Returns character(0) or the differences.
# No matrix data is read.
check_retargeted <- function(before, after, expected) {
  problems <- character()
  if (!identical(class(after), class(before))) {
    problems <- c(problems, paste0("its class changed from '", class(before)[1L], "' to '",
                                   class(after)[1L], "'"))
  }
  if (!identical(dim(after), dim(before))) problems <- c(problems, "its dimensions changed")
  if (!identical(dimnames(after), dimnames(before))) problems <- c(problems, "its dimnames changed")
  kind <- function(m) classify_layer(m)$kind
  if (!identical(kind(after), kind(before))) {
    problems <- c(problems, paste0("its storage changed from ", kind(before), " to ", kind(after)))
  }
  leaves <- BPCells::all_matrix_inputs(after)
  if (length(leaves) != length(BPCells::all_matrix_inputs(before))) {
    problems <- c(problems, "the number of matrix inputs changed")
  } else {
    dirs <- unlist(lapply(leaves, function(l) if (methods::is(l, "MatrixDir")) l@dir))
    if (!identical(as.character(dirs), as.character(expected))) {
      problems <- c(problems, "its backing directories were not set as requested")
    }
  }
  if (!identical(operation_graph(after), operation_graph(before))) {
    problems <- c(problems, "its queued BPCells operations changed")
  }
  problems
}
