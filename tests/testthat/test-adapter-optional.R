test_that("core construction works and missing adapters report their dependencies", {
    if (!requireNamespace("MoleculeExperiment", quietly = TRUE)) {
        expect_error(fromMoleculeExperiment(NULL), "Optional package MoleculeExperiment")
    }
    if (!requireNamespace("SpatialFeatureExperiment", quietly = TRUE)) {
        expect_error(geometryFromSpatialFeatureExperiment(NULL),
            "Optional package SpatialFeatureExperiment")
    }
    expect_s4_class(manualAdapterSet(adapterTables()), "SegmentationSet")
})
