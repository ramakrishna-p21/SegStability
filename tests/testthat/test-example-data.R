# Assisted-by: OpenAI Codex

exampleSet <- function(d) {
    a <- d$assignments
    first <- SegmentationPartition(d$molecules, "first", d$cells$first,
        a$first$molecule_id, a$first$status, a$first$cell_id,
        ambiguity = d$ambiguity$first)
    second <- SegmentationPartition(d$molecules, "second", d$cells$second,
        a$second$molecule_id, a$second$status, a$second$cell_id)
    SegmentationSet(d$molecules, list(first = first, second = second),
                    specimen_id = "synthetic-example")
}

test_that("example dataset is built from Bioconductor containers", {
    data("segmentationExample", package = "SegStability")
    d <- segmentationExample
    expect_s4_class(d, "SimpleList")
    expect_identical(names(d), c("molecules", "cells", "assignments",
                                 "ambiguity", "states"))
    expect_s4_class(d$molecules, "DFrame")
    expect_identical(names(d$molecules),
                     c("molecule_id", "feature_id", "x", "y"))
    expect_identical(vapply(as.list(d$molecules), typeof, ""),
                     c(molecule_id = "character", feature_id = "character",
                       x = "double", y = "double"))
    tables <- d[c("cells", "assignments")]
    expect_true(all(vapply(tables, is, NA, "SimpleList")))
    expect_true(all(vapply(tables, function(x)
        identical(names(x), c("first", "second")), NA)))
    expect_true(all(vapply(unlist(lapply(tables, as.list)), is, NA, "DFrame")))
    expect_s4_class(d$ambiguity, "SimpleList")
    expect_identical(names(d$ambiguity), c("first", "second"))
    expect_null(d$ambiguity$second)
    expect_s4_class(d$ambiguity$first$evidence, "DFrame")
    expect_s4_class(d$ambiguity$first$candidates, "DFrame")
    expect_identical(typeof(d$states), "list")
    expect_false(isS4(d$states))
    expect_identical(names(d$states), c("first", "second"))
    expect_true(all(vapply(d$states, is, NA, "DFrame")))
    expect_identical(names(d$states$first), c("cell_id", "state"))
})

test_that("example dataset preserves the original scientific values", {
    data("segmentationExample", package = "SegStability")
    d <- segmentationExample
    expect_identical(nrow(d$molecules), 24L)
    expect_identical(d$molecules$molecule_id, sprintf("m%02d", 1:24))
    expect_identical(d$molecules$feature_id,
                     rep(c("gA", "gB", "gC"), length.out = 24L))
    expect_identical(vapply(as.list(d$cells), nrow, integer(1)),
                     c(first = 6L, second = 7L))
    expect_true(all(c("a0", "b0") %in%
        c(d$cells$first$cell_id, d$cells$second$cell_id)))
    expect_identical(d$assignments$first$status[22:24],
                     c("unassigned", "ambiguous", "unassigned"))
    expect_identical(d$assignments$first$cell_id[22:24],
                     rep(NA_character_, 3L))
    expect_identical(table(d$assignments$second$status)[["assigned"]], 22L)
    expect_identical(d$ambiguity$first$evidence$candidate_count, 2L)
    expect_true(d$ambiguity$first$evidence$candidate_ids_known)
    expect_identical(d$ambiguity$first$candidates$cell_id, c("a1", "a2"))
    # State tables are keyed by the complete census, in census order.
    expect_identical(d$states$first$cell_id, d$cells$first$cell_id)
    expect_identical(d$states$second$cell_id, d$cells$second$cell_id)
    expect_identical(d$states$first$state[6L], NA_character_)
    expect_identical(sum(is.na(d$states$second$state)), 2L)
})

test_that("example dataset reproduces the documented comparison", {
    data("segmentationExample", package = "SegStability")
    d <- segmentationExample
    cmp <- compareSegmentations(exampleSet(d), "first", "second")
    expect_identical(sum(S4Vectors::mcols(correspondenceEdges(cmp))$weight),
                     20)
    expect_identical(sum(cellSummary(cmp, "first")$assigned_mass), 21)
    expect_identical(sum(cellSummary(cmp, "second")$assigned_mass), 22)
    expect_setequal(as.character(componentSummary(cmp)$component_class),
                    c("one_to_one", "split", "merge", "unmatched"))
    states <- stateStability(cmp, d$states)
    expect_identical(states$global$matched_mass, 20)
    expect_identical(states$global$resolved_mass, 18)
    expect_identical(states$global$same_state_mass, 15)
    expect_identical(states$global$different_state_mass, 3)
    expect_identical(states$global$unresolved_label_mass, 2)
})

test_that("a MoleculeExperiment import equals direct construction", {
    skip_if_not_installed("MoleculeExperiment")
    data("segmentationExample", package = "SegStability")
    d <- segmentationExample
    m <- d$molecules
    me <- MoleculeExperiment::MoleculeExperiment(
        molecules = list(detected = list(
            roi = as.list(S4Vectors::split(m, m$feature_id)))))
    import <- function(name, ambiguity = NULL, specimen = "synthetic-example") {
        fromMoleculeExperiment(me, assay = "detected", sample_id = "roi",
            name = name, specimen_id = specimen, universe = m,
            coordinate_cols = c(x = "x", y = "y"), cells = d$cells[[name]],
            assignments = d$assignments[[name]], ambiguity = ambiguity)
    }
    first <- import("first", d$ambiguity$first)
    second <- import("second")
    context <- c("molecules", "specimen_id", "coordinate_info", "provenance",
                 "metadata")
    expect_identical(first[context], second[context])
    args <- as.list(first)
    args$segmentations <- S4Vectors::SimpleList(
        first = first$segmentations[["first"]],
        second = second$segmentations[["second"]])
    imported <- do.call(SegmentationSet, args)
    direct <- exampleSet(d)
    expect_identical(S4Vectors::mcols(correspondenceEdges(
        compareSegmentations(imported, "first", "second"))),
        S4Vectors::mcols(correspondenceEdges(
            compareSegmentations(direct, "first", "second"))))
    expect_identical(
        stateStability(compareSegmentations(imported, "first", "second"),
                       d$states)$global,
        stateStability(compareSegmentations(direct, "first", "second"),
                       d$states)$global)
    # A conflicting specimen is visible to the shared-context guard.
    other <- import("second", specimen = "other-specimen")
    expect_false(identical(first[context], other[context]))
})
