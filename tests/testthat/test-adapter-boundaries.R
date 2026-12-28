# Assisted-by: OpenAI Codex
test_that("an empty coordinate declaration stays unknown instead of being guessed", {
    expect_silent(SegStability:::.adapterSpecimen(S4Vectors::SimpleList(), "roi"))
    expect_error(SegStability:::.adapterSpecimen(
        S4Vectors::SimpleList(specimen_id = "other"), "roi"), "conflict")
})

test_that("table ingestion preserves exact ID payloads and rejects lossy conversion", {
    lapply(c("character", "integer", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        ids <- adapterIds(kind)
        tab <- data.frame(molecule_id = ids, feature_id = rep("g", 3L))
        expect_identical(SegStability:::.ingestionTable(tab, "table")$molecule_id, ids)
        NULL
    })
    tab <- data.frame(a = 1L, b = 2L)
    names(tab) <- c("id", "id")
    expect_error(SegStability:::.ingestionTable(tab, "table"), "duplicate")
})

test_that("geometry and source adapters never run the comparison functions", {
    source <- lapply(c("fromMoleculeExperiment", "geometryFromSpatialFeatureExperiment"),
        function(name) paste(deparse(get(name, asNamespace("SegStability"))), collapse = "\n"))
    forbidden <- c("compareSegmentations", "stateStability", "supportSensitivity",
        "anchorTopology", "compareGeometry", "replicateAgreement")
    lapply(forbidden, function(name) {
        expect_false(any(grepl(paste0(name, "\\("), source)))
        NULL
    })
})

test_that("plain tables keep large-integer (LLint) IDs, including missing cell entries", {
    ids <- adapterIds("LLint")
    molecules <- structure(list(molecule_id = ids, feature_id = rep("g", 3L)),
        class = "data.frame", row.names = c(NA_integer_, -3L))
    cells <- structure(list(cell_id = ids), class = "data.frame",
        row.names = c(NA_integer_, -3L))
    p <- SegmentationPartition(molecules, "native", cells, ids,
        c("assigned", "unassigned", "ambiguous"),
        subsetAdapterIds(ids, c(1L, NA_integer_, NA_integer_)))
    expect_identical(cellCensus(p)$cell_id, ids)
    ss <- SegmentationSet(molecules, list(native = p), "roi")
    expect_identical(moleculeData(ss)$molecule_id, ids)
})

test_that("stored specimen declarations are checked, never inferred", {
    check <- SegStability:::.adapterSourceSpecimen
    expect_silent(check(S4Vectors::DataFrame(specimen_id = c("roi", NA_character_)), "roi"))
    expect_silent(check(S4Vectors::DataFrame(note = "opaque"), "roi"))
    expect_error(check(S4Vectors::DataFrame(specimen_id = "other"), "roi"), "specimen")
    expect_error(check(S4Vectors::DataFrame(specimen_id = 1), "roi"), "specimen")
})

test_that("linking to a supplied universe preserves every supported ID type", {
    lapply(c("character", "integer", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        source <- adapterTables(kind)$molecules
        u <- source[c(3L, 1L, 2L), ]
        expect_identical(SegStability:::.meUniverse(source, u), u)
        extra <- source
        extra$molecule_id <- source$molecule_id[c(1L, 1L, 3L)]
        expect_error(SegStability:::.meUniverse(extra, u), "Duplicate")
        u$feature_id[1L] <- "conflicting feature"
        expect_error(SegStability:::.meUniverse(source, u), "feature")
        NULL
    })
})
