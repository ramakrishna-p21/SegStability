# SegStability 0.99.1

* Require R >= 4.7.0, the R version of Bioconductor 3.25, the first release
  targeted by this package.
* The `segmentationExample` dataset now uses Bioconductor containers: a
  `SimpleList` of `DataFrame` tables. Cell states are keyed `DataFrame`s with
  `cell_id` and `state` columns, held in a plain named list, instead of named
  character vectors. The scientific content is unchanged. Code that indexed
  the earlier plain-list tables or named state vectors needs updating.
* Add the `?segStabilityGlossary` help topic with plain-language definitions of
  the package's terms.
* Rewrite the vignette around spatial plots of one molecule universe under two
  segmentations, the correspondence graph, state stability and directional
  support. It runs a genuine MoleculeExperiment import when that package is
  installed and builds the same set directly otherwise.
* Principal examples use `segmentationExample`; the validation summary is read
  as literal text and converted once to a `DataFrame`.

* Represent alternative segmentations of one molecule universe with exact IDs,
  complete cell censuses, and explicit assigned, unassigned, and ambiguous
  statuses.
* Describe shared-molecule correspondence, categorical cell-state stability,
  directional support sensitivity, optional topology and geometry, and
  agreement among segmentation runs.
* Support explicit MoleculeExperiment molecule import and keyed
  SpatialFeatureExperiment geometry sidecars when those packages are installed.
* Retrieve a stored partition with `set[["name"]]`, read its keyed assignments
  with `assignmentData(set, "name")`, and inspect stored coordinate declarations
  with `summary(set)$coordinate_info` or
  `summary(comparison)$coordinate_info`.
* Add a small, source-checked ovrlpy/Xenium validation summary and optional
  development-time replay scripts; no real-data acquisition runs during package
  installation, examples, tests, vignettes, or checks.
