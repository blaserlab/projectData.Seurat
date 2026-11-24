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
