# projectData.Seurat 0.0.0.9002

* Milestone 2: `save_seurat_object()` and `write_seurat_manifest()`. Storage is
  inventoried through BPCells' operation graphs: each physical backing directory
  is copied once, lazy operations and shared backing are preserved, nothing is
  converted. The saved resource is verified (layout, sizes, reopening, operation
  graphs, sampled values, sharing) before it is committed, with staging, backup
  and rollback.
* The loader opens the new format 2 (`backing.dcf`); `validate` now detects a
  missing backing directory at registration. Format 1 is still read.

# projectData.Seurat 0.0.0.9001

* Milestone 1: `projectData_loaders()` exports the `projectData.Seurat::seurat`
  loader (disk-backed, no work directory) for Seurat v5 objects with BPCells
  directory-backed layers. Opening errors on any missing layer.
