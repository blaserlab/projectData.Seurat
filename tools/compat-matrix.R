# Runs the test suite once per entry of the compatibility matrix, each in a
# clean R process with its own library path, and prints what was verified.
#
#   Rscript tools/compat-matrix.R            # every configuration
#   Rscript tools/compat-matrix.R current seurat5_late
#   Rscript tools/compat-matrix.R --list
#
# Alternative libraries are built by tools/compat-libs.R into
# tools/compat-libs/<name>. A configuration whose library is missing is reported
# as NOT RUN. The suite runs with PROJECTDATA_SEURAT_REQUIRE_STACK=true, so a
# missing package or a skipped integration test is a failure, and with
# PROJECTDATA_SEURAT_EXPECT, so the packages found must be the ones declared.
# A configuration with a failure or error is FAILED; one with any skip other than
# the platform skips below is NOT VERIFIED. Platform skips (POSIX permissions and
# symbolic links tests skipped on Windows) are always printed.
#
# Exit status is 0 only if every requested configuration is VERIFIED.

root <- normalizePath(
  if (file.exists("DESCRIPTION")) "." else file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  winslash = "/"
)

# `libs`: library directories put in front of the default path (relative to
# `root`); `expect`: version prefixes the run must find.
configs <- list(
  # Whatever is in the default library; BPCells here is a development snapshot
  # of its main branch when installed from GitHub (see the RemoteSha printed).
  current = list(
    libs = character(),
    expect = c(Seurat = "6.0", SeuratObject = "5.4", BPCells = "0.3")
  ),
  seurat5_late = list(
    libs = "tools/compat-libs/seurat5_late",
    expect = c(Seurat = "5.6.0", SeuratObject = "5.3.0", BPCells = "0.3.0")
  ),
  # BPCells' main branch, whatever version it is: only Seurat is pinned. Used as
  # an allowed-failure early warning in CI (see compat-matrix.yaml).
  bpcells_main = list(
    libs = character(),
    expect = c(Seurat = "6.0", SeuratObject = "5.4")
  ),
  bpcells_030 = list(
    libs = "tools/compat-libs/bpcells_030",
    expect = c(Seurat = "6.0", SeuratObject = "5.4", BPCells = "0.3.0")
  ),
  bpcells_031 = list(
    libs = "tools/compat-libs/bpcells_031",
    expect = c(Seurat = "6.0", SeuratObject = "5.4", BPCells = "0.3.1")
  ),
  seurat5_oldest = list(
    libs = "tools/compat-libs/seurat5_oldest",
    expect = c(Seurat = "5.0.0", SeuratObject = "5.0.0", BPCells = "0.3.0")
  )
)

# Skips that legitimately differ by platform (these tests are written for
# POSIX permissions and symbolic links).
platform_skips <- "On Windows"

args <- commandArgs(trailingOnly = TRUE)
if ("--list" %in% args) {
  print(names(configs))
  quit(status = 0)
}
# bpcells_main is an early warning, run only when named.
selected <- if (length(args)) args else setdiff(names(configs), "bpcells_main")
unknown <- setdiff(selected, names(configs))
if (length(unknown)) stop("unknown configuration(s): ", paste(unknown, collapse = ", "))

run_config <- function(name) {
  cfg <- configs[[name]]
  libs <- file.path(root, cfg$libs)
  absent <- libs[!dir.exists(libs)]
  if (length(absent)) {
    return(list(name = name, status = "NOT RUN", note = paste("missing library:", absent[1])))
  }
  expect <- paste0(names(cfg$expect), "=", cfg$expect, collapse = ";")
  res <- callr::r(
    function(root) {
      versions <- vapply(c("Seurat", "SeuratObject", "BPCells", "projectData", "Matrix"),
                         function(p) as.character(utils::packageVersion(p)), "")
      # BPCells installed from a git branch rather than a tag has a RemoteSha.
      versions[["BPCells"]] <- paste0(
        versions[["BPCells"]],
        if (!is.null(sha <- utils::packageDescription("BPCells")$RemoteSha)) paste0(" @", substr(sha, 1, 7)))
      r <- testthat::test_local(root, reporter = "silent", stop_on_failure = FALSE,
                                stop_on_warning = FALSE)
      df <- as.data.frame(r)
      skips <- unlist(lapply(r, function(f) {
        unlist(lapply(f$results, function(x) {
          if (inherits(x, "expectation_skip")) conditionMessage(x)
        }))
      }))
      problems <- unlist(lapply(r, function(f) {
        unlist(lapply(f$results, function(x) {
          if (inherits(x, c("expectation_failure", "expectation_error"))) {
            paste0(f$test, ": ", substr(gsub("\\s+", " ", conditionMessage(x)), 1, 300))
          }
        }))
      }))
      list(problems = problems, versions = versions, r = paste(R.version$major, R.version$minor, sep = "."),
           os = utils::sessionInfo()$running, tests = nrow(df), expectations = sum(df$nb),
           failed = sum(df$failed), errors = sum(df$error), skipped = sum(df$skipped),
           skips = skips,
           bad = df[df$failed > 0 | df$error, c("file", "test")])
    },
    args = list(root),
    libpath = c(libs, .libPaths()),
    env = c(callr::rcmd_safe_env(), NOT_CRAN = "true",
            PROJECTDATA_SEURAT_REQUIRE_STACK = "true", PROJECTDATA_SEURAT_EXPECT = expect),
    show = FALSE, spinner = FALSE
  )
  unexpected <- res$skips[!grepl(platform_skips, res$skips, fixed = TRUE)]
  status <- if (res$failed > 0 || res$errors > 0) {
    "FAILED"
  } else if (res$skipped > 0 && length(unexpected) > 0) {
    "NOT VERIFIED (skips)"
  } else {
    "VERIFIED"
  }
  c(list(name = name, status = status), res)
}

results <- lapply(selected, function(n) {
  message("== ", n)
  tryCatch(run_config(n), error = function(e) list(name = n, status = "ERROR", note = conditionMessage(e)))
})

for (r in results) {
  cat(sprintf("%-16s %-22s", r$name, r$status))
  if (!is.null(r$versions)) {
    cat(sprintf("R %s  Seurat %s  SeuratObject %s  BPCells %s  %d tests, %d expectations, %d failed, %d errors, %d skipped\n",
                r$r, r$versions[["Seurat"]], r$versions[["SeuratObject"]], r$versions[["BPCells"]],
                r$tests, r$expectations, r$failed, r$errors, r$skipped))
    if (length(r$problems)) cat(paste0("   - ", r$problems), sep = "\n")
    if (length(r$skips)) cat("   skips:", paste(unique(r$skips), collapse = " | "), "\n")
  } else {
    cat(r$note, "\n")
  }
}
quit(status = as.integer(!all(vapply(results, function(r) identical(r$status, "VERIFIED"), NA))))
