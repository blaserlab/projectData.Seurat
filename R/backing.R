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
# BPCells in-memory matrices (classes such as PackedMatrixMem_double or
# Iterable_dgCMatrix_wrapper) are deliberately not supported: only on-disk
# MatrixDir leaves and ordinary R matrices are.
supported_leaves <- "MatrixDir"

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
        paste(bad, collapse = ", "), "); only on-disk MatrixDir matrices and ",
        "ordinary R matrices are supported")))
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

# Entries of a BPCells matrix directory that may not be copied. A matrix
# directory is flat: regular files only. Symbolic links are refused outright,
# whether they point inside, outside or nowhere, because copying follows them
# and would put files from elsewhere into the resource (verified: file.copy()
# of a directory containing links copies what they point to). The directory
# itself may be reached through a link; it is judged by its resolved location.
# Base R cannot tell a regular file from a FIFO or device node, so those are
# not detected (a documented limitation).
store_entry_problems <- function(path) {
  entries <- list.files(path, all.files = TRUE, no.. = TRUE, include.dirs = TRUE)
  problems <- character()
  for (e in entries) {
    full <- file.path(path, e)
    if (is_symlink(full)) {
      kind <- if (!file.exists(full)) {
        "a dangling symbolic link"
      } else if (!is_inside(full, path)) {
        "a symbolic link that leaves the directory"
      } else {
        "a symbolic link"
      }
      problems <- c(problems, paste0("'", e, "' is ", kind))
    } else if (dir.exists(full)) {
      problems <- c(problems, paste0("'", e, "' is a nested directory"))
    }
  }
  if (length(problems)) {
    problems <- paste0("backing directory ", path, ": ", problems,
                       "; a BPCells matrix directory must contain regular files only")
  }
  problems
}

# Matrices (or other external references) hidden outside the assay layers:
# object-level `misc`, `tools` and `commands`, the `misc` of assays and
# reductions, and list columns of the cell metadata. BPCells matrices on disk,
# on unsupported storage, or DelayedArrays there would be serialized with the
# author's paths and dangle after installation, and nothing here restores them.
# Plain data (numbers, strings, in-memory matrices) is fine. The walk is
# bounded and reads no matrix values. Not examined: file paths held as plain
# strings (in commands, misc, ...), which cannot be told from other text.
hidden_reference_problems <- function(object, max_nodes = 5000L, max_depth = 8L) {
  found <- character()
  nodes <- 0L
  walk <- function(x, where, depth) {
    nodes <<- nodes + 1L
    if (nodes > max_nodes || depth > max_depth) return(invisible())
    if (methods::is(x, "IterableMatrix")) {
      info <- classify_layer(x)
      if (!identical(info$kind, "memory")) {
        found <<- c(found, paste0(where, ": a BPCells matrix (",
                                  if (identical(info$kind, "bpcells")) "on disk" else "unsupported storage",
                                  ") outside the assay layers"))
      }
    } else if (methods::is(x, "DelayedArray")) {
      found <<- c(found, paste0(where, ": a DelayedArray, which can reference external files"))
    } else if (methods::is(x, "Matrix") || is.atomic(x) || is.function(x) || is.environment(x)) {
      NULL
    } else if (is.list(x)) {
      for (i in seq_along(x)) {
        walk(x[[i]], paste0(where, "$", names(x)[i] %||% paste0("[[", i, "]]")), depth + 1L)
      }
    } else if (isS4(x)) {
      for (s in methods::slotNames(x)) {
        walk(methods::slot(x, s), paste0(where, "@", s), depth + 1L)
      }
    }
    invisible()
  }
  get_slot <- function(x, s) tryCatch(methods::slot(x, s), error = function(e) NULL)
  tools <- get_slot(object, "tools")
  tools <- tools[!grepl("SaveSeuratRds$", names(tools))]
  walk(get_slot(object, "misc"), "object@misc", 0L)
  walk(tools, "object@tools", 0L)
  walk(get_slot(object, "commands"), "object@commands", 0L)
  meta <- get_slot(object, "meta.data")
  if (is.data.frame(meta)) {
    for (col in names(meta)[!vapply(meta, is.atomic, NA)]) {
      walk(meta[[col]], paste0("meta.data$", col), 0L)
    }
  }
  for (a in SeuratObject::Assays(object)) {
    walk(get_slot(object[[a]], "misc"), paste0("assay '", a, "' misc"), 0L)
  }
  for (r in SeuratObject::Reductions(object)) {
    walk(get_slot(object[[r]], "misc"), paste0("reduction '", r, "' misc"), 0L)
  }
  found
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
  for (d in setdiff(all_dirs, not_matrix)) {
    problems <- c(problems, store_entry_problems(d))
  }
  problems <- c(problems, hidden_reference_problems(object))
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

# The operation graph of a BPCells matrix as plain nested values: for every
# node its class and all slots (parameters, scale and shift vectors, dims,
# dimnames, flags), with the directory of each MatrixDir leaf left out, so graphs
# that differ only in where the leaves live compare equal. Only generic S4
# introspection is used, no BPCells internals. Compared with identical(). Where
# each leaf lives is checked separately (store identity), so sharing is covered.
operation_graph <- function(m) {
  walk <- function(x) {
    if (methods::is(x, "IterableMatrix")) {
      slots <- methods::slotNames(x)
      if (methods::is(x, "MatrixDir")) slots <- setdiff(slots, "dir")
      list(class = class(x)[1L],
           slots = stats::setNames(lapply(slots, function(s) walk(methods::slot(x, s))), slots))
    } else if (is.list(x)) {
      lapply(x, walk)
    } else {
      x
    }
  }
  walk(m)
}

# Values of a layer used to compare the original with the restored one: all of
# them when the matrix is small (at most `full_max` entries), otherwise a few
# columns spread across it, so a large matrix is never read in full.
# `attr(, "coverage")` says which.
sample_values <- function(m, n = 4L, full_max = 1e6) {
  complete <- as.numeric(nrow(m)) * ncol(m) <= full_max
  cols <- if (complete) {
    seq_len(ncol(m))
  } else {
    unique(round(seq(1, ncol(m), length.out = min(n, ncol(m)))))
  }
  out <- withCallingHandlers(
    as.matrix(m[, cols, drop = FALSE]),
    warning = function(w) {
      if (grepl("dense matrix", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    }
  )
  attr(out, "coverage") <- if (complete) "complete" else
    paste0("sampled (", length(cols), " of ", ncol(m), " columns)")
  out
}
