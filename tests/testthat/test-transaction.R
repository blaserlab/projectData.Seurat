# The save transaction: inspect -> stage (copy, serialize) -> verify ->
# placeholder -> commit (back up, place, reconcile manifest). A failure at any
# step must leave the package exactly as it was, with no stage left behind, and
# never touch the author's original backing files.
# Limits: this is not an atomic filesystem transaction; see ?save_seurat_object.

local_overwrite_case <- function(env = parent.frame()) {
  old <- local_lazy_object(seed = 21, env = env)
  new <- local_plain_object(seed = 22, env = env)
  pkg <- local_source_package(env = env)
  res <- quiet_save(old$object, "thing", pkg)
  list(pkg = pkg, old = old, new = new, dir = res$directory,
       state = tree_state(pkg), resource = tree_md5(res$directory), originals = tree_md5(c(old$sandbox)),
       new_originals = tree_md5(new$sandbox))
}

expect_failed_and_unchanged <- function(case, expr_error = ".", overwrite = TRUE) {
  expect_error(quiet_save(case$new$object, "thing", case$pkg, overwrite = overwrite), expr_error)
  expect_untouched(case$pkg, case$state)
  expect_identical(tree_md5(case$new$sandbox), case$new_originals)
  expect_identical(tree_md5(case$old$sandbox), case$originals)
}

test_that("a failure at each stage before the commit leaves an existing resource untouched", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  real_copy <- copy_stores
  real_inventory <- inventory_backing

  # Inspection.
  local_mocked_bindings(inventory_backing = function(object) stop("injected: inspection"))
  expect_failed_and_unchanged(case, "injected: inspection")
  local_mocked_bindings(inventory_backing = real_inventory)

  # Copying: a partial copy exists in the stage when it fails.
  local_mocked_bindings(copy_stores = function(stores, staged_resource, fail) {
    real_copy(stores, staged_resource, fail)
    stop("injected: copy")
  })
  expect_failed_and_unchanged(case, "injected: copy")
  local_mocked_bindings(copy_stores = real_copy)

  # Serialization.
  local_mocked_bindings(write_backing_sidecar = function(...) stop("injected: sidecar"))
  expect_failed_and_unchanged(case, "injected: sidecar")
  local_mocked_bindings(drop_save_cache = function(object) stop("injected: serialization"))
  expect_failed_and_unchanged(case, "injected: serialization")
})

test_that("failures in staged verification and placeholder generation leave an existing resource untouched", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  local_mocked_bindings(verify_staged_resource = function(...) stop("injected: verification"))
  expect_failed_and_unchanged(case, "injected: verification")
  local_mocked_bindings(verify_staged_resource = function(...) invisible(character()))
  local_mocked_bindings(write_placeholder = function(...) stop("injected: placeholder"))
  expect_failed_and_unchanged(case, "injected: placeholder")
  # A placeholder that is written but not recognized.
  local_mocked_bindings(write_placeholder = function(path, name, package) {
    x <- 1
    save(x, file = path)
  })
  expect_failed_and_unchanged(case, "placeholder is not recognized")
})

test_that("a failure at any move of the commit restores the previous resource, placeholder and manifest", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  real_move <- move_path
  # Moves in order: old resource aside, old placeholder aside, new resource in,
  # new placeholder in. (Restoring moves come after and use the real mover.)
  for (fail_at in 1:4) {
    calls <- 0L
    local_mocked_bindings(move_path = function(from, to) {
      calls <<- calls + 1L
      if (calls == fail_at) return(FALSE)
      real_move(from, to)
    })
    expect_failed_and_unchanged(case, "could not move.*previous files were restored")
  }
})

test_that("a failure writing the manifest restores the previous state", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  real <- reconcile_manifest
  local_mocked_bindings(reconcile_manifest = function(root, manifest, ..., write = TRUE) {
    if (write) stop("injected: manifest")
    real(root, manifest, ..., write = write)
  })
  expect_failed_and_unchanged(case, "injected: manifest.*previous files were restored")
})

test_that("an interrupt during the commit restores the previous files instead of discarding them", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  real <- reconcile_manifest
  local_mocked_bindings(reconcile_manifest = function(root, manifest, ..., write = TRUE) {
    if (write) signalCondition(structure(class = c("interrupt", "condition"), list()))
    real(root, manifest, ..., write = write)
  })
  expect_failed_and_unchanged(case, "interrupted.*previous files were restored")
})

test_that("if the rollback itself fails, the backups are kept and their location is reported", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  real_move <- move_path
  calls <- 0L
  # The commit fails when placing the new placeholder (move 4); every move after
  # that, i.e. the restoring ones, fails too.
  local_mocked_bindings(move_path = function(from, to) {
    calls <<- calls + 1L
    if (calls >= 4L) return(FALSE)
    real_move(from, to)
  })
  err <- expect_error(quiet_save(case$new$object, "thing", case$pkg, overwrite = TRUE),
                      "also failed; they are kept in")
  stage <- stage_dirs(case$pkg)
  expect_length(stage, 1)
  backup <- file.path(case$pkg, stage, "backup")
  # The message may mix separators on Windows; compare the location, not the spelling.
  expect_match(gsub("\\", "/", conditionMessage(err), fixed = TRUE),
               normalizePath(backup, winslash = "/"), fixed = TRUE)
  # The previous resource, intact, is in the backup directory.
  kept <- list.files(backup, full.names = TRUE)
  kept_dir <- kept[dir.exists(kept)]
  expect_length(kept_dir, 1)
  expect_identical(tree_md5(kept_dir), case$resource)
  expect_setequal(list.files(kept_dir), c("object.rds", "backing.dcf", "bpcells"))
  expect_true(file.exists(file.path(kept_dir, "object.rds")))
  expect_identical(tree_md5(case$old$sandbox), case$originals)
})

test_that("a failed overwrite does not disturb an object still reading the previous resource", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  live <- open_res(case$dir)
  real <- reconcile_manifest
  local_mocked_bindings(reconcile_manifest = function(root, manifest, ..., write = TRUE) {
    if (write) stop("injected: manifest")
    real(root, manifest, ..., write = write)
  })
  expect_failed_and_unchanged(case, "injected")
  expect_equal(dense(layer(live, "RNA", "data")), case$old$data)
})

test_that("a failed fresh save leaves a package with no resource, placeholder, manifest or new directories", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  state <- tree_state(pkg)
  real_move <- move_path
  for (fail_at in 1:2) {
    calls <- 0L
    local_mocked_bindings(move_path = function(from, to) {
      calls <<- calls + 1L
      if (calls == fail_at) return(FALSE)
      real_move(from, to)
    })
    expect_error(quiet_save(fx$object, "fresh", pkg), "previous files were restored")
    expect_untouched(pkg, state)
    expect_false(dir.exists(file.path(pkg, "inst")))
    expect_false(dir.exists(file.path(pkg, "data")))
  }
})

test_that("an unexpected error at any step still removes the stage", {
  skip_if_no_seurat_stack()
  fx <- local_lazy_object()
  pkg <- local_source_package()
  state <- tree_state(pkg)
  local_mocked_bindings(verify_staged_resource = function(...) stop("injected"))
  expect_error(quiet_save(fx$object, "x", pkg), "injected")
  expect_untouched(pkg, state)
})

test_that("a successful overwrite removes the previous resource and leaves no stage or backup", {
  skip_if_no_seurat_stack()
  case <- local_overwrite_case()
  res <- quiet_save(case$new$object, "thing", case$pkg, overwrite = TRUE)
  expect_length(stage_dirs(case$pkg), 0)
  expect_setequal(list.files(file.path(res$directory, "bpcells")), "RNA_counts")
  # The author's originals of both objects are untouched.
  expect_identical(tree_md5(case$old$sandbox), case$originals)
  expect_identical(tree_md5(case$new$sandbox), case$new_originals)
})
