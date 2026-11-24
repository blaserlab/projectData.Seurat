# projectData.Seurat 0.0.0.9004

Hardening release; no change to the resource layout or the public API.

* Overwrite authorization is separate from discovery: a directory is replaced
  only when it is empty, a complete resource written in this layout, or a damaged
  one with two independent pieces of evidence (valid `backing.dcf`, manifest
  entry of this loader, recognized placeholder). Unrelated `object.rds` or
  `backing.dcf`, symbolic links, extra entries and manifest entries that belong
  to another loader or disagree are refused with `projectData.Seurat_not_owned`.
* Backing directories: symbolic links (internal, escaping, dangling) and nested
  directories are refused before anything is written (`file.copy()` followed
  them), re-checked just before copying and on the copy; sources containing the
  package are refused; destinations must stay inside the staged resource.
* BPCells or `DelayedArray` matrices hidden in `misc`, `tools` or `commands` are
  refused instead of being stored with dangling paths.
* Verification compares BPCells operation graphs as nested values (parameters
  included), compares small layers completely, and reports per layer how values
  were compared (`layers$values_compared`).
* An interrupt during the commit now restores the previous files; the stage is
  kept whenever the commit has not reported back.
* Tests: ownership, containment, component preservation (metadata, identities,
  reductions with loadings, variable features, Graph, Neighbor, misc), integrity,
  and fault injection for each step of the save transaction. A fixture that made
  `FindVariableFeatures()` fail on a tiny matrix was enlarged.

# projectData.Seurat 0.0.0.9003

* One resource layout only (`object.rds`, `backing.dcf`, `bpcells/<id>/`). The
  earlier `SaveSeuratRds()`-based loader path is removed, along with its
  dependency on `fs`: it could not represent lazy layers.

# projectData.Seurat 0.0.0.9002

* `save_seurat_object()` and `write_seurat_manifest()`. Storage is inventoried
  through BPCells' operation graphs: each physical backing directory is copied
  once, lazy operations and shared backing are preserved, nothing is converted.
  The saved resource is verified before it is committed, with staging, backup
  and rollback.

# projectData.Seurat 0.0.0.9001

* `projectData_loaders()`: the `projectData.Seurat::seurat` loader.
