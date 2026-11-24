# Storage inventory and retargeting of BPCells backing.
#
# Why this exists: a Seurat layer is not necessarily its own matrix. With
# BPCells, `data` is typically a *lazy* chain of operations (scale, log1p, row
# selection, ...) over the same on-disk directory as `counts`, and `scale.data`
# can be another chain over it. SeuratObject::SaveSeuratRds() records one
# (path, restore function) pair per layer and restores each layer by reopening
# that path as a plain matrix, so it silently turns such a layer into the raw
# counts. Here, the physical stores are inventoried through
# BPCells::all_matrix_inputs() (the leaves of each operation graph), copied once
# each, and the leaves are retargeted with `all_matrix_inputs<-`, which keeps the
# operation graph and the sharing between layers.

backing_dir <- "bpcells"
backing_sidecar <- "backing.dcf"
backing_format <- "1"
supported_leaves <- c("MatrixDir", "MatrixMem")

# Layers of an assay as a named list, whatever the assay class.
assay_layers <- function(assay) {
  if (methods::is(assay, "StdAssay")) {
    return(methods::slot(assay, "layers"))
  }
  if (identical(class(assay)[1L], "Assay")) {
    slots <- c("counts", "data", "scale.data")
    return(stats::setNames(lapply(slots, function(s) methods::slot(assay, s)), slots))
  }
  NULL
}

is_memory_matrix <- function(m) {
  (methods::is(m, "Matrix") || is.matrix(m)) && !methods::is(m, "DelayedArray")
}

# Classifies one layer without reading any values.
#   kind "bpcells": an IterableMatrix whose leaves are all supported; `dirs` are
#                   the normalized directories of its MatrixDir leaves
#   kind "memory":  an R matrix, or a BPCells graph over in-memory leaves only
#   kind "unsupported": anything else; `reason` says why
classify_layer <- function(m) {
  if (methods::is(m, "IterableMatrix")) {
    leaves <- tryCatch(BPCells::all_matrix_inputs(m), error = function(e) NULL)
    cls <- vapply(leaves %||% list(), function(l) class(l)[1L], "")
    if (is.null(leaves) || !length(cls)) {
      return(list(kind = "unsupported", reason = "its BPCells inputs cannot be inspected"))
    }
    bad <- setdiff(unique(cls), supported_leaves)
    if (length(bad)) {
      return(list(kind = "unsupported", reason = paste0(
        "a BPCells matrix of class '", class(m)[1L], "' built on unsupported storage (",
        paste(bad, collapse = ", "), "); only MatrixDir (on-disk) and MatrixMem ",
        "(in-memory) are supported")))
    }
    dirs <- vapply(leaves[cls == "MatrixDir"], function(l) l@dir, "")
    return(list(kind = if (length(dirs)) "bpcells" else "memory",
                dirs = normalizePath(dirs, winslash = "/", mustWork = FALSE),
                raw_dirs = dirs, n_leaves = length(leaves)))
  }
  if (is_memory_matrix(m)) {
    return(list(kind = "memory", dirs = character(), raw_dirs = character(), n_leaves = 0L))
  }
  list(kind = "unsupported", reason = paste0(
    "a '", class(m)[1L], "' matrix; only R matrices and BPCells matrices are supported"))
}

store_files <- function(path) {
  files <- list.files(path, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  sizes <- file.size(file.path(path, files))
  stats::setNames(as.numeric(sizes), files)
}

safe_id <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)

# Complete inventory of the physical backing of `object`. Returns
#   layers   one row per layer: assay, layer, kind, n_stores, stores (list)
#   stores   one row per distinct physical directory (identified by its resolved
#            path): id, path, rel, files, bytes, layers (who uses it)
#   problems character vector of reasons the object cannot be saved
inventory_backing <- function(object) {
  problems <- character()
  rows <- list()
  for (assay in SeuratObject::Assays(object)) {
    layers <- assay_layers(object[[assay]])
    if (is.null(layers)) {
      problems <- c(problems, paste0("assay '", assay, "' is of class '",
                                     class(object[[assay]])[1L], "', which is not supported"))
      next
    }
    for (lyr in names(layers)) {
      info <- classify_layer(layers[[lyr]])
      where <- paste0("assay '", assay, "' / layer '", lyr, "'")
      if (identical(info$kind, "unsupported")) {
        problems <- c(problems, paste0(where, ": ", info$reason))
        next
      }
      if (identical(class(object[[assay]])[1L], "Assay") && identical(info$kind, "bpcells")) {
        problems <- c(problems, paste0(where, ": BPCells matrix in a v3 Assay is not supported"))
        next
      }
      rows[[length(rows) + 1L]] <- list(assay = assay, layer = lyr, kind = info$kind,
                                        dirs = info$dirs, n_leaves = info$n_leaves)
    }
  }
  if (length(SeuratObject::Images(object))) {
    problems <- c(problems, paste0("the object has spatial image(s) (",
                                   paste(SeuratObject::Images(object), collapse = ", "),
                                   "), whose file dependencies are not supported"))
  }

  all_dirs <- unique(unlist(lapply(rows, `[[`, "dirs")))
  if (!length(all_dirs) && !length(problems)) {
    problems <- "no layer is backed by a BPCells directory (MatrixDir); nothing in the object is disk-backed"
  }
  gone <- all_dirs[!dir.exists(all_dirs)]
  if (length(gone)) {
    problems <- c(problems, paste0("backing directory does not exist: ", gone))
  }
  all_dirs <- setdiff(all_dirs, gone)
  not_matrix <- all_dirs[!vapply(all_dirs, function(d) {
    all(file.exists(file.path(d, c("storage_order", "version"))))
  }, NA)]
  if (length(not_matrix)) {
    problems <- c(problems, paste0("not a BPCells matrix directory: ", not_matrix))
  }
  nested <- vapply(all_dirs, function(d) {
    any(vapply(setdiff(all_dirs, d), function(o) is_inside(d, o), NA))
  }, NA)
  if (any(nested)) {
    problems <- c(problems, paste0("backing directory lies inside another backing directory: ",
                                   paste(all_dirs[nested], collapse = ", ")))
  }

  layer_df <- data.frame(
    assay = vapply(rows, `[[`, "", "assay"), layer = vapply(rows, `[[`, "", "layer"),
    kind = vapply(rows, `[[`, "", "kind"), stringsAsFactors = FALSE
  )
  layer_df$stores <- lapply(rows, function(r) unique(r$dirs))
  layer_df$n_stores <- lengths(layer_df$stores)

  ids <- character()
  for (d in all_dirs) {
    first <- which(vapply(rows, function(r) d %in% r$dirs, NA))[1L]
    base <- safe_id(paste(rows[[first]]$assay, rows[[first]]$layer, sep = "_"))
    id <- base
    k <- 1L
    while (id %in% ids) {
      k <- k + 1L
      id <- paste0(base, "_", k)
    }
    ids <- c(ids, id)
  }
  stats <- lapply(all_dirs, store_files)
  stores <- data.frame(
    id = ids, path = all_dirs, rel = if (length(ids)) file.path(backing_dir, ids) else character(),
    files = vapply(stats, length, 1L), bytes = vapply(stats, sum, 1), stringsAsFactors = FALSE
  )
  stores$layers <- lapply(all_dirs, function(d) {
    paste0(layer_df$assay, "/", layer_df$layer)[vapply(layer_df$stores, function(s) d %in% s, NA)]
  })
  list(layers = layer_df, stores = stores, file_sizes = stats::setNames(stats, all_dirs),
       problems = problems)
}

# Applies `fn(matrix, assay, layer)` to every BPCells layer of a standard assay
# and returns the modified object. Direct slot assignment keeps the layer order
# and names, and does not go through LayerData<-, which can reorder layers.
map_bpcells_layers <- function(object, fn) {
  for (assay in SeuratObject::Assays(object)) {
    a <- object[[assay]]
    if (!methods::is(a, "StdAssay")) next
    layers <- methods::slot(a, "layers")
    for (lyr in names(layers)) {
      if (methods::is(layers[[lyr]], "IterableMatrix")) {
        layers[[lyr]] <- fn(layers[[lyr]], assay, lyr)
      }
    }
    methods::slot(a, "layers") <- layers
    methods::slot(object, "assays")[[assay]] <- a
  }
  object
}

# Replaces the MatrixDir leaves of a BPCells matrix by `fn(leaf)`; the operation
# graph above them is untouched.
retarget_leaves <- function(m, fn) {
  leaves <- BPCells::all_matrix_inputs(m)
  leaves <- lapply(leaves, function(l) if (methods::is(l, "MatrixDir")) fn(l) else l)
  BPCells::`all_matrix_inputs<-`(m, value = leaves)
}

# The cache SaveSeuratRds() leaves in `tools` (also under a namespace-qualified
# key) is not used by this format and would mislead a reader, so it is removed
# from the staged copy only.
drop_save_cache <- function(object) {
  tools <- methods::slot(object, "tools")
  tools <- tools[!grepl("SaveSeuratRds$", names(tools))]
  methods::slot(object, "tools") <- tools
  object
}

write_backing_sidecar <- function(path, rels) {
  write.dcf(list(FormatVersion = backing_format, Backing = paste(rels, collapse = ", ")),
            file = path)
}

# NULL if there is no sidecar (not written by save_seurat_object()); otherwise
# list(backing = <relative dirs>) or list(problem = <message>).
read_backing_sidecar <- function(dir) {
  path <- file.path(dir, backing_sidecar)
  if (!file.exists(path)) return(NULL)
  m <- tryCatch(read.dcf(path), error = function(e) NULL)
  if (is.null(m) || nrow(m) != 1L || !all(c("FormatVersion", "Backing") %in% colnames(m))) {
    return(list(problem = paste0(backing_sidecar, " is not a valid backing index")))
  }
  if (!identical(unname(m[1L, "FormatVersion"]), backing_format)) {
    return(list(problem = paste0("unsupported resource format version '",
                                 m[1L, "FormatVersion"], "' (supported: ", backing_format, ")")))
  }
  rels <- trimws(strsplit(m[1L, "Backing"], ",", fixed = TRUE)[[1L]])
  ok <- length(rels) && all(nzchar(rels)) && all(is_plain_relative(rels)) &&
    all(dirname(rels) == backing_dir) && !anyDuplicated(rels)
  if (!isTRUE(ok)) {
    return(list(problem = paste0(backing_sidecar, " lists backing paths that are not ",
                                 "distinct '", backing_dir, "/<id>' directories")))
  }
  list(backing = rels)
}

# Signature of a BPCells operation graph that does not depend on where the
# leaves live: the queued-operation lines of its print method, with directory
# paths removed.
operation_signature <- function(m) {
  lines <- withCallingHandlers(
    utils::capture.output(print(m)),
    warning = function(w) invokeRestart("muffleWarning")
  )
  lines <- grep("^[0-9]+\\. ", lines, value = TRUE)
  sub("(directory) .*$", "\\1", lines)
}

# A few columns of a matrix, densified.
sample_values <- function(m, n = 4L) {
  cols <- unique(round(seq(1, ncol(m), length.out = min(n, ncol(m)))))
  withCallingHandlers(
    as.matrix(m[, cols, drop = FALSE]),
    warning = function(w) {
      if (grepl("dense matrix", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    }
  )
}
