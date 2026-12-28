# Assisted-by: OpenAI Codex
test_that("anchorTopology exposes the documented arguments and defaults", {
    expect_identical(names(formals(anchorTopology)),
                     c("comparison", "geometry", "window", "coordinate_info"))
    expect_null(formals(anchorTopology)$coordinate_info)
    expect_false("asSpatialExperiment" %in% getNamespaceExports("SegStability"))
})

test_that("topology validates the exact rectangle without bounds repair", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture()
    g <- topologyGeometry(cmp)
    bad <- list(NULL, c(0, 10, 0, 10), c(xmin = 0, xmax = 10, ymin = 0),
        c(xmin = 0, xmax = 10, ymin = 0, ymin = 10),
        c(xmin = 10, xmax = 0, ymin = 0, ymax = 10),
        c(xmin = 0, xmax = 10, ymin = 1, ymax = 1),
        c(xmin = 0, xmax = Inf, ymin = 0, ymax = 10),
        c(xmin = 0, xmax = NA, ymin = 0, ymax = 10),
        structure(topologyWindow(), class = "bbox"),
        structure(topologyWindow(), dim = c(2L, 2L)), as.list(topologyWindow()))
    lapply(bad, function(w) {
        expect_error(anchorTopology(cmp, g, w, topologyInfo()), "window")
        NULL
    })
    expect_error(anchorTopology(cmp, g, coordinate_info = topologyInfo()), "window")
    w <- topologyWindow()[c(4, 1, 3, 2)]
    expect_identical(anchorTopology(cmp, g, w, topologyInfo())$window, w)
    expect_identical(anchorTopology(cmp, g, as.integer(topologyWindow()) |>
        setNames(names(topologyWindow())), topologyInfo())$anchors$anchor_topology,
        c("one_to_one_like", "one_to_one_like"))
})

test_that("topology output keeps complete censuses, graphs and order, and survives saving and reloading", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(matrix(c(3, 0, 0, 0), 2))
    g <- topologyGeometry(cmp)
    r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_s4_class(r, "SimpleList")
    expect_identical(names(r), c("anchors", "cells", "edges", "validation", "window"))
    expect_identical(names(r$cells), segmentationNames(cmp))
    expect_s4_class(r$anchors, "DataFrame")
    expect_s4_class(r$edges, "Hits")
    lapply(1:2, function(i) {
        original <- cellSummary(cmp, segmentationNames(cmp)[i])
        expect_identical(r$cells[[i]][, colnames(original)], original)
        expect_identical(r$cells[[i]]$selection_stratum,
                         c("interior_anchor", "zero_correspondence"))
        NULL
    })
    expect_identical(S4Vectors::from(r$edges), S4Vectors::from(correspondenceEdges(cmp)))
    expect_identical(S4Vectors::nLnode(r$edges), 2L)
    shuffled <- lapply(g, function(x) x[2:1, ])
    expect_identical(anchorTopology(cmp, shuffled, topologyWindow(), topologyInfo())$anchors,
                     r$anchors)
    expect_identical(anchorTopology(cmp, shuffled, topologyWindow(), topologyInfo())$cells, r$cells)
    file <- tempfile(fileext = ".rds")
    on.exit(unlink(file))
    saveRDS(r, file)
    expect_identical(readRDS(file), r)
    expectTopologyInputsUnchanged(cmp, g, anchorTopology(cmp, g, topologyWindow(), topologyInfo()))
    lapply(list(matrix(0, 0, 0), matrix(0, 2, 0), matrix(0, 2, 2)), function(m) {
        empty <- runTopology(m)
        expect_identical(nrow(empty$anchors), 0L)
        expect_identical(length(empty$edges), 0L)
        expect_identical(nrow(empty$cells[[1]]), nrow(m))
        expect_identical(nrow(empty$cells[[2]]), ncol(m))
        expect_type(empty$anchors$anchor_topology, "character")
        NULL
    })
})

test_that("spatial analysis requires explicit coordinate declarations and the optional sf package", {
    cmp <- comparisonFixture()
    local_mocked_bindings(.geometryAvailable = function() FALSE)
    expect_error(anchorTopology(cmp, list(left = NULL, right = NULL),
                               topologyWindow(), topologyInfo()), "sf")
})

test_that("shared coordinate declarations are required but are not treated as proof of the source", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture()
    g <- topologyGeometry(cmp)
    expect_error(anchorTopology(cmp, g, topologyWindow()), "prerequisite")
    lapply(names(topologyInfo()), function(field) {
        info <- topologyInfo()
        info[[field]] <- NULL
        expect_error(anchorTopology(cmp, g, topologyWindow(), info), "prerequisite")
        NULL
    })
    info <- topologyInfo()
    info$specimen_id <- "other"
    expect_error(anchorTopology(cmp, g, topologyWindow(), info), "prerequisite")
    cmp@coordinate_info <- topologyInfo()
    expect_identical(anchorTopology(cmp, g, topologyWindow())$anchors$anchor_topology,
                     c("one_to_one_like", "one_to_one_like"))
    info <- topologyInfo()
    info$units <- "pixels"
    expect_error(anchorTopology(cmp, g, topologyWindow(), info), "prerequisite")
    r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_identical(validationRow(r$validation$coordinates,
        "topology.registration_evidence")$status, "UNKNOWN")
    bad <- cmp
    S4Vectors::mcols(bad@edges)$unique_dominant_1 <- rep(FALSE, length(bad@edges))
    expect_error(anchorTopology(bad, g, topologyWindow(), topologyInfo()), "prerequisite")
})
