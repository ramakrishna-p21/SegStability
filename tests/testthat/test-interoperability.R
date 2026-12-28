# Assisted-by: OpenAI Codex
test_that("Adapter functions expose the documented arguments and defaults", {
    expect_true(is.function(fromMoleculeExperiment))
    expect_identical(names(formals(fromMoleculeExperiment)), c("object", "assay",
        "sample_id", "name", "specimen_id", "cells", "assignments", "molecule_id_col",
        "coordinate_cols", "universe", "ambiguity", "coordinate_info", "run_metadata",
        "provenance", "metadata"))
    expect_true(is.function(geometryFromSpatialFeatureExperiment))
    expect_identical(names(formals(geometryFromSpatialFeatureExperiment)), c("object",
        "type", "sample_id", "geometry_kind", "cell_map", "cells", "coordinate_info",
        "reference"))
})

test_that("plain data frames are accepted by the constructors with the same meaning", {
    t <- adapterTables()
    manual <- manualAdapterSet(t)
    t$molecules <- as.data.frame(t$molecules)
    t$cells <- as.data.frame(t$cells)
    expect_identical(manualAdapterSet(t), manual)
})

test_that("MoleculeExperiment import matches manual construction for every supported ID type", {
    lapply(c("character", "integer", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        t <- adapterTables(kind)
        me <- moleculeExperimentFixture(t)
        before <- serialize(me, NULL)
        args <- importMoleculeFixture(me, t)
        expect_identical(names(args), c("molecules", "segmentations", "specimen_id",
            "coordinate_info", "provenance", "metadata"))
        set <- do.call(SegmentationSet, as.list(args))
        expect_identical(set, manualAdapterSet(t))
        expect_identical(moleculeData(set)$molecule_id, t$molecules$molecule_id)
        expect_identical(cellCensus(args$segmentations[[1L]]), t$cells)
        expect_identical(assignmentStatus(args$segmentations[[1L]]),
            c("assigned", "unassigned", "ambiguous"))
        expect_identical(serialize(me, NULL), before)
        path <- tempfile(fileext = ".rds")
        saveRDS(set, path)
        expect_identical(readRDS(path), set)
        unlink(path)
        NULL
    })
})

test_that("MoleculeExperiment ingestion preserves ambiguity and supplied metadata", {
    t <- adapterTables()
    ambiguity <- S4Vectors::SimpleList(evidence = S4Vectors::DataFrame(
        molecule_id = t$molecules$molecule_id[3L], candidate_count = 2L,
        candidate_ids_known = TRUE), candidates = S4Vectors::DataFrame(
        molecule_id = rep(t$molecules$molecule_id[3L], 2L), cell_id = t$cells$cell_id[2:3]))
    run <- S4Vectors::SimpleList(seed = 7L)
    prov <- S4Vectors::SimpleList(software = "explicit", software_version = "1")
    meta <- S4Vectors::SimpleList(note = "opaque")
    args <- importMoleculeFixture(ambiguity = ambiguity, run_metadata = run,
        provenance = prov, metadata = meta)
    expect_identical(do.call(SegmentationSet, as.list(args)),
        manualAdapterSet(t, ambiguity, run, prov, meta))
    lapply(list(2L, NA_integer_), function(count) {
        ambiguity$evidence$candidate_count <- count
        ambiguity$evidence$candidate_ids_known <- FALSE
        ambiguity$candidates <- ambiguity$candidates[FALSE, ]
        args <- importMoleculeFixture(ambiguity = ambiguity)
        expect_identical(do.call(SegmentationSet, as.list(args)), manualAdapterSet(t, ambiguity))
        NULL
    })
})

test_that("MoleculeExperiment import requires original IDs and assignment information", {
    me <- moleculeExperimentFixture()
    expect_error(importMoleculeFixture(me, molecule_id_col = "lost_id"), "molecule.*ID|molecule_id")
    expect_error(importMoleculeFixture(me, assay = "absent"), "assay|Assay")
    expect_error(importMoleculeFixture(me, sample_id = "absent"), "sample")
    expect_error(importMoleculeFixture(me, assignments = NULL), "assignments")
    expect_error(importMoleculeFixture(me, cells = NULL), "cells|census")
    expect_error(importMoleculeFixture(me, specimen_id = ""), "specimen")
    t <- adapterTables()
    t$assignments$status[1L] <- "low_confidence"
    expect_error(importMoleculeFixture(me, t), "status|Status")
    t <- adapterTables()
    t$assignments$cell_id[1L] <- t$cells$cell_id[1L]
    expect_error(importMoleculeFixture(me, t), "unresolved|ambiguous|missing")
})

test_that("MoleculeExperiment aligns an explicitly supplied universe without guessing", {
    t <- adapterTables()
    u <- t$molecules[c(3L, 1L, 2L), ]
    out <- importMoleculeFixture(universe = u)
    t$molecules <- u
    expect_identical(do.call(SegmentationSet, as.list(out)), manualAdapterSet(t))
    u$feature_id[1L] <- "conflict"
    expect_error(importMoleculeFixture(universe = u), "feature")
    u <- t$molecules
    u$x[1L] <- 99
    expect_error(importMoleculeFixture(universe = u), "coordinate")
    expect_error(importMoleculeFixture(universe = u[-1L, ]), "universe|missing|extra")
})

test_that("MoleculeExperiment rejects unsafe ID classes and malformed coordinate mapping", {
    lapply(list(c(1, 2, 3), factor(c("1", "2", "3")), c(TRUE, FALSE, TRUE)), function(bad) {
        t <- adapterTables()
        t$molecules$molecule_id <- bad
        expect_error(importMoleculeFixture(moleculeExperimentFixture(t), t), "ID|representation")
        NULL
    })
    t <- adapterTables()
    t$molecules$x[1L] <- Inf
    expect_error(importMoleculeFixture(moleculeExperimentFixture(t), t), "finite|coordinate")
    expect_error(importMoleculeFixture(coordinate_cols = c(x = "x_location")), "coordinate")
    expect_error(importMoleculeFixture(coordinate_info = S4Vectors::SimpleList(
        specimen_id = "other")), "specimen|conflict")
    out <- importMoleculeFixture(coordinate_cols = NULL)
    expect_false(any(c("x", "y", "z") %in% names(out$molecules)))
})

test_that("geometry taken from a SpatialFeatureExperiment keeps its keys and exact cell IDs", {
    lapply(c("character", "integer", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        sfe <- spatialFeatureExperimentFixture(kind)
        before <- serialize(sfe, NULL)
        original <- SpatialFeatureExperiment::colGeometry(sfe, "cellSeg", sample_id = "roi")
        out <- importGeometryFixture(sfe, kind)
        expect_identical(names(out), c("geometry", "coordinate_info", "validation"))
        expect_identical(out$geometry$cell_id, adapterIds(kind)[1:2])
        expect_identical(sf::st_geometry(out$geometry), sf::st_geometry(original))
        expect_identical(sf::st_crs(out$geometry), sf::st_crs(original))
        expect_true(any(out$validation$status == "UNKNOWN"))
        expect_false(any(out$validation$status == "FAIL" & out$validation$severity == "error"))
        expect_identical(serialize(sfe, NULL), before)
        NULL
    })
})

test_that("SpatialFeatureExperiment reports invalid geometry and rejects identity/mapping defects", {
    out <- importGeometryFixture(spatialFeatureExperimentFixture(invalid = TRUE))
    expect_true(any(out$validation$status == "FAIL"))
    expect_identical(nrow(out$geometry), 2L)
    expect_error(importGeometryFixture(geometry_kind = "row"), "geometry_kind")
    expect_error(importGeometryFixture(type = "absent"), "geometry|type|name|Name")
    expect_error(importGeometryFixture(cell_map = S4Vectors::DataFrame(
        geometry_id = "source-A", cell_id = "001")), "map|key|missing")
    expect_error(importGeometryFixture(cell_map = S4Vectors::DataFrame(
        geometry_id = c("source-A", "source-A"), cell_id = c("001", " 1 "))), "Duplicate|duplicate")
    expect_error(importGeometryFixture(cell_map = S4Vectors::DataFrame(
        geometry_id = c("source-A", "source-B"), cell_id = c(1, 2))), "ID|representation")
})

test_that("unsupported objects and absent packages fail informatively", {
    expect_error(fromMoleculeExperiment(NULL), "MoleculeExperiment")
    expect_error(geometryFromSpatialFeatureExperiment(NULL), "SpatialFeatureExperiment")
})

test_that("MoleculeExperiment import retains ancillary tables and rejects conflicting specimens and IDs", {
    t <- adapterTables()
    t$molecules$specimen_id <- rep("other", 3L)
    expect_error(importMoleculeFixture(moleculeExperimentFixture(t), t), "specimen")
    t <- adapterTables()
    t$molecules$note <- c(" Keep ", "KEEP", "keep")
    out <- importMoleculeFixture(moleculeExperimentFixture(t), t)
    expect_identical(out$molecules$note, t$molecules$note)
    expect_identical(do.call(SegmentationSet, as.list(out)), manualAdapterSet(t))
    t$assignments$molecule_id[1L] <- "\u00e9"
    expect_error(importMoleculeFixture(moleculeExperimentFixture(t), t), "mismatch|missing|extra")
})

test_that("MoleculeExperiment import retains z coordinates and typed empty tables", {
    t <- adapterTables()
    t$molecules$z_location <- c(7, 8, 9)
    args <- importMoleculeFixture(moleculeExperimentFixture(t), t, coordinate_cols =
        c(x = "x_location", y = "y_location", z = "z_location"))
    expect_identical(args$molecules$z, t$molecules$z_location)
    lapply(c("character", "integer", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        t <- adapterTables(kind)
        t$molecules <- t$molecules[FALSE, ]
        t$assignments <- t$assignments[FALSE, ]
        leaf <- S4Vectors::DataFrame(molecule_id = adapterIds(kind)[FALSE],
            x_location = numeric(), y_location = numeric())
        skip_if_not_installed("MoleculeExperiment")
        me <- MoleculeExperiment::MoleculeExperiment(
            molecules = list(detected = list(roi = list(g = leaf))))
        args <- importMoleculeFixture(me, t)
        expect_identical(do.call(SegmentationSet, as.list(args)), manualAdapterSet(t))
        expect_identical(nrow(cellCensus(args$segmentations[[1L]])), 3L)
        NULL
    })
})

test_that("annotation geometry uses the stated keys, with no fallback to guessing", {
    sfe <- spatialFeatureExperimentFixture()
    g <- SpatialFeatureExperiment::colGeometry(sfe, "cellSeg", sample_id = "roi")
    SpatialFeatureExperiment::annotGeometry(sfe, "cells", sample_id = "roi",
        translate = FALSE) <- g
    out <- importGeometryFixture(sfe, type = "cells", geometry_kind = "annot")
    expect_identical(sf::st_geometry(out$geometry), sf::st_geometry(g))
    expect_identical(out$geometry$cell_id, adapterIds()[1:2])
    expect_error(importGeometryFixture(sfe, type = "cells", geometry_kind = "col"),
        "geometry|name|Name|type")
})

test_that("SpatialFeatureExperiment preserves CRS and refuses conflicting coordinate declarations", {
    sfe <- spatialFeatureExperimentFixture()
    g <- SpatialFeatureExperiment::colGeometry(sfe, "cellSeg", sample_id = "roi")
    sf::st_crs(g) <- 3857
    SpatialFeatureExperiment::colGeometry(sfe, "projected", sample_id = "roi",
        translate = FALSE) <- g
    out <- importGeometryFixture(sfe, type = "projected", coordinate_info =
        S4Vectors::SimpleList(units = "metre", specimen_id = "specimen", crs = "EPSG:3857"))
    expect_identical(sf::st_crs(out$geometry), sf::st_crs(g))
    expect_identical(sf::st_geometry(out$geometry), sf::st_geometry(g))
    expect_error(importGeometryFixture(sfe, type = "projected", coordinate_info =
        S4Vectors::SimpleList(units = "metre", specimen_id = "specimen", crs = "EPSG:4326")),
        "CRS|crs|conflict")
    reference <- manualAdapterSet(adapterTables())
    expect_error(importGeometryFixture(sfe, reference = reference, coordinate_info =
        S4Vectors::SimpleList(units = "micron", specimen_id = "other")), "conflict")
})

test_that("MoleculeExperiment rejects heterogeneous tables instead of coercing or silently dropping records", {
    skip_if_not_installed("MoleculeExperiment")
    leaf <- S4Vectors::DataFrame(molecule_id = "a", x_location = 1, y_location = 2)
    other <- leaf
    other$molecule_id <- 1L
    me <- MoleculeExperiment::MoleculeExperiment(
        molecules = list(detected = list(roi = list(g = leaf, h = other))))
    expect_error(importMoleculeFixture(me), "famil")
    other <- leaf
    other$molecule_id <- "b"
    other$extra <- "metadata"
    me <- MoleculeExperiment::MoleculeExperiment(
        molecules = list(detected = list(roi = list(g = leaf, h = other))))
    expect_error(importMoleculeFixture(me), "schema")
    other <- leaf
    me <- MoleculeExperiment::MoleculeExperiment(
        molecules = list(detected = list(roi = list(g = leaf, h = other))))
    expect_error(importMoleculeFixture(me), "Duplicate")
})

test_that("character IDs beyond the signed 64-bit range pass through MoleculeExperiment unchanged", {
    t <- adapterTables()
    ids <- c("9223372036854775809", "9223372036854775810", "0009223372036854775809")
    t$molecules$molecule_id <- ids
    t$cells$cell_id <- ids
    t$assignments$molecule_id <- ids[c(3L, 1L, 2L)]
    t$assignments$cell_id <- ids[c(NA_integer_, 1L, NA_integer_)]
    out <- importMoleculeFixture(moleculeExperimentFixture(t), t)
    expect_identical(do.call(SegmentationSet, as.list(out)), manualAdapterSet(t))
    expect_identical(out$molecules$molecule_id, ids)
})

test_that("Molecule import rejects cell and spot containers, and geometry requires names", {
    sfe <- spatialFeatureExperimentFixture()
    spatial <- methods::as(sfe, "SpatialExperiment")
    expect_error(importMoleculeFixture(spatial), "Expected a MoleculeExperiment")
    expect_error(importMoleculeFixture(sfe), "Expected a MoleculeExperiment")
    expect_error(importGeometryFixture(spatial), "Expected a SpatialFeatureExperiment")
    colnames(sfe) <- NULL
    expect_error(importGeometryFixture(sfe), "explicit source column keys")
})
