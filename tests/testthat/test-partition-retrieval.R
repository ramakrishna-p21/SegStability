# Assisted-by: OpenAI Codex
test_that("a saved set returns its partitions by exact name", {
    x <- setFixture()
    before <- serialize(x, NULL)
    p <- x[["native"]]
    expect_identical(p, x@segmentations$native)
    expect_identical(p@name, "native")
    expect_identical(cellCensus(p)$cell_id, c("c1", "c0", "unused"))
    expect_identical(assignmentStatus(p), c("assigned", "unassigned", "ambiguous"))
    expect_identical(provenance(p), provenance(x@segmentations$native))
    expect_identical(runMetadata(p), runMetadata(x@segmentations$native))
    expect_identical(ambiguityData(p), ambiguityData(x@segmentations$native))
    expect_identical(p@universe_fingerprint, x@universe_fingerprint)
    file <- tempfile()
    on.exit(unlink(file))
    saveRDS(x, file)
    expect_identical(readRDS(file)[["native"]], p)
    p@cells$cell_id[1L] <- "changed"
    expect_identical(serialize(x, NULL), before)
    expect_error(x[["native"]] <- p)
    expect_error(x["native"])
    expect_error(as.list(x))
})

test_that("partition retrieval rejects selectors outside exact names", {
    x <- setFixture()
    lapply(list("nat", "missing", "", character(), NA_character_,
                         c("native", "other"), 1L, 1, NULL, TRUE,
                         matrix("native")), function(selector) {
        expect_error(x[[selector]], "segmentation")
        NULL
    })
    expect_error(x[[]], "segmentation")
    expect_error(x[["native", 1L]], "argument")
    expect_error(x[["native", exact = FALSE]], "exact")
    expect_error(x[["native", exact = NA]], "exact")
    expect_error(x[["native", extra = TRUE]], "argument")
    expect_identical(x[["native", exact = TRUE]], x[["native"]])
})

test_that("retrieved partitions keep their original cell ID types and pass integrity checks", {
    kinds <- c("integer", "character", "LLint", "integer64")
    if (!requireNamespace("bit64", quietly = TRUE)) kinds <- kinds[1:3]
    lapply(kinds, function(kind) {
        ids <- idLabFixture(kind)$x
        p <- partitionFixture(cells = S4Vectors::DataFrame(cell_id = ids),
            cell_id = ids[c(1L, 1L, 1L)], status = rep("assigned", 3L))
        x <- SegmentationSet(moleculeFixture(), list(native = p), "specimen")
        expectIdLabExact(cellCensus(x[["native"]])$cell_id, ids)
        expect_identical(x[["native"]], p)
        NULL
    })
    x <- setFixture()
    x@segmentations$native@universe_fingerprint <- paste(rep("0", 64L), collapse = "")
    expect_error(x[["native"]], "binding")
    x <- setFixture()
    x@segmentations$native@cell_index[1L] <- 2L
    expect_error(x[["native"]], "fingerprint")
})
