# SegStability

SegStability compares alternative cell segmentations of the same
molecule-resolved spatial transcriptomics experiment. It counts how exact
molecule identities move between cells and describes how those changes affect
categorical cell-state conclusions.

## Why use it?

Two boundary sets can assign different cells to a molecule, leave it
unassigned, or mark it ambiguous. SegStability keeps those outcomes separate.
Its weighted correspondence graph uses a complete cell census for each
segmentation, including empty cells, and independent assigned-molecule
denominators.

## Installation

Version 0.99.1 is under Bioconductor review and is not yet available through
Bioconductor's package repository. It requires R 4.7.0 or later with the
matching Bioconductor release (3.25, currently the development release). With
those installed, the public source repository can be installed with:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("S4Vectors", "BiocStyle"))
remotes::install_github("ramakrishna-p21/SegStability", build_vignettes = TRUE)
```

`BiocStyle` installs the vignette-building packages `knitr` and `rmarkdown`.
The container adapters are optional. To reproduce the genuine-container
workflow in the vignette, also install MoleculeExperiment:

```r
BiocManager::install("MoleculeExperiment")
```

## Works with Bioconductor containers

Molecules and cell tables are S4Vectors `DataFrame`s. Two optional adapters
read from Bioconductor containers. Neither guesses IDs from row order.

* `fromMoleculeExperiment()` imports retained molecule IDs from a genuine
  [MoleculeExperiment](https://bioconductor.org/packages/MoleculeExperiment)
  object. The container is only the molecule source. You supply the
  assignments, complete cell census and any ambiguity evidence separately.
* `geometryFromSpatialFeatureExperiment()` reads keyed polygons from a
  [SpatialFeatureExperiment](https://bioconductor.org/packages/SpatialFeatureExperiment).
  It needs an explicit geometry-to-cell map and the cell census. It does not
  use molecule assignments.

The [vignette](vignettes/SegStability.Rmd) runs the MoleculeExperiment workflow
end to end, with plots, when that optional package is installed.

## A small example

The bundled `segmentationExample` is a `SimpleList` of `DataFrame`s describing
24 synthetic molecules and two segmentations. No biological interpretation is
attached to its coordinates or labels. This example needs no optional package.

```r
library(SegStability)
data("segmentationExample", package = "SegStability")
d <- segmentationExample
a <- d$assignments

first <- SegmentationPartition(d$molecules, "first", d$cells$first,
    a$first$molecule_id, a$first$status, a$first$cell_id,
    ambiguity = d$ambiguity$first)
second <- SegmentationPartition(d$molecules, "second", d$cells$second,
    a$second$molecule_id, a$second$status, a$second$cell_id)
ss <- SegmentationSet(d$molecules, list(first = first, second = second),
    specimen_id = "synthetic-example")

cmp <- compareSegmentations(ss, "first", "second")
componentSummary(cmp)[, c("component_id", "component_class")]
stateStability(cmp, d$states)$global
```

Retrieve a stored partition with `ss[["first"]]` and its keyed assignments with
`assignmentData(ss, "first")`. Terms such as *cell census*, *dominance* and
*unresolved state* are defined in `?segStabilityGlossary`.

## Further analyses

`supportSensitivity()` reports which original shared-molecule edges remain at
directional support thresholds, while keeping the original denominators.
Optional `anchorTopology()` and `compareGeometry()` use qualified spatial
inputs; `replicateAgreement()` compares stochastic segmentation runs on a
shared molecule universe.

These results describe sensitivity. They do not estimate segmentation
accuracy, recover lost molecule IDs, or select a biologically correct
segmentation.

A [small validation record](inst/extdata/validation/ovrlpy_validation_summary.csv)
and [development-time preparation](inst/scripts/prepare_ovrlpy_validation.py)
and [replay](inst/scripts/reproduce_ovrlpy_validation.R) scripts document a
qualified vendor/Baysor Xenium application. The large public source files are
not bundled.

## Documentation and support

The [vignette](vignettes/SegStability.Rmd) develops the workflow and explains
the output tables. Installed help is available through `?SegStability` and
`?compareSegmentations`. Report bugs and enhancement requests in
[GitHub Issues](https://github.com/ramakrishna-p21/SegStability/issues).
For general usage questions, use the
[Bioconductor Support Site](https://support.bioconductor.org/) and include
`SegStability` as a tag once the package is listed there.

For citation details, run `citation("SegStability")` after installation.
