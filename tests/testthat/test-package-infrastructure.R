test_that("The namespace exports exactly the documented public API", {
    expect_true(isNamespaceLoaded("SegStability"))
    exports <- getNamespaceExports("SegStability")
    public <- exports[!startsWith(exports, ".__")]
    expect_identical(sort(public), sort(c("SegmentationPartition", "cellCensus",
        "assignmentData", "assignmentStatus", "ambiguityData", "provenance", "runMetadata",
        "show", "SegmentationSet", "segmentationNames", "segmentationInfo",
        "moleculeData", "featureData", "summary", "compareSegmentations",
        "correspondenceEdges", "cellSummary", "componentSummary",
        "assignmentSummary", "validateSegmentation", "validateSegmentationSet",
        "validateCoordinates", "validateGeometry", "validateProvenance",
        "stateStability", "supportSensitivity", "anchorTopology",
        "compareGeometry", "replicateAgreement", "fromMoleculeExperiment",
        "geometryFromSpatialFeatureExperiment")))
    expect_identical(
        as.character(utils::packageVersion("SegStability")), "0.99.1"
    )
})

test_that("the package loads with a minimal namespace because show() is imported explicitly", {
    imports <- getNamespaceImports("SegStability")
    expect_true("show" %in% names(imports$methods))
})

test_that("set[[name]] is registered for exact retrieval and cannot be used to replace a partition", {
    method <- methods::getMethod("[[", "SegmentationSet")
    expect_identical(names(formals(method)), c("x", "i", "j", "..."))
    expect_false(methods::existsMethod("[[<-", "SegmentationSet"))
})
