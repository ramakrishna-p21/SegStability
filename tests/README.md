# SegStability test guide

The suite checks how alternative cell boundaries affect conclusions drawn from
the same molecules. A graph can conserve total mass while assigning it to the
wrong cells. The tests therefore check conservation alongside independent
calculations from small matrices, molecule pairs and reference fixtures.

From this directory, run `Rscript --vanilla testthat.R` with SegStability
installed. The harness runs the local tests against the installed namespace.
Install the suggested packages for full coverage. Optional cases may skip when
their dependencies are absent. Check the reported skips before interpreting a run.

## Scientific contracts

- **Identity and assignment.** Opaque keys survive permutations, exact
  64-bit matching and serialization. Tests distinguish assigned, unassigned
  and ambiguous molecules and retain every declared cell, including empty
  cells. [Identity examples](testthat/test-id-exactness.R)
- **Correspondence.** Shared molecules determine edge weights. Each side's
  complete assigned population supplies its denominators. Tests preserve ties,
  connected components and isolates. [Graph checks](testthat/test-compareSegmentations.R)
- **Cell states and support.** Missing labels leave mass unresolved.
  Conditional stability uses resolved mass and total stability uses assigned
  mass. Directional thresholds preserve the original census and graph.
  [State examples](testthat/test-state-independent-check.R) ·
  [Support inputs and invariants](testthat/test-supportSensitivity.R) ·
  [Hand calculations](testthat/test-support-independent-check.R) ·
  [Exact summary, cell and component tables](testthat/test-support-materialization.R)
- **Geometry and topology.** Validation reports distinguish failed checks
  from unavailable evidence. Geometry comparisons enforce prerequisites and
  retain supplied shapes. Anchor tests check reciprocal dominance separately
  from component membership. [Validation reports](testthat/test-validation-geometry.R) ·
  [Comparison prerequisites](testthat/test-geometry-validation.R) ·
  [Anchor checks](testthat/test-anchorTopology.R)
- **Replicate agreement.** Runs align by molecule ID. Independent pair
  enumeration checks agreement under changes to run-local cell labels.
  [Replicate reference](testthat/test-replicate-independent-check.R)

Constructor, validity and integrity tests challenge malformed records, broken
bindings and unknown provenance. Integration tests exercise real containers
and separate tests cover missing dependencies.
[Interoperability](testthat/test-interoperability.R) ·
[Optional dependencies](testthat/test-adapter-optional.R)

Terms used here are defined in the package glossary, `?segStabilityGlossary`.
