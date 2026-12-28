# Assisted-by: OpenAI Codex
test_that("assignmentData rebuilds the typed assignment table without changing the stored partition", {
    kinds <- c("integer", "character", "LLint", "integer64")
    if (!requireNamespace("bit64", quietly = TRUE)) kinds <- kinds[1:3]
    pairs <- expand.grid(ckind = kinds, mkind = kinds, stringsAsFactors = FALSE)
    Map(function(mkind, ckind) {
        mid <- idLabFixture(mkind)$x
        cid <- idLabFixture(ckind)$x
        n <- length(mid)
        m <- S4Vectors::DataFrame(molecule_id = mid,
            feature_id = rep("g", n))
        status <- rep(c("assigned", "unassigned", "ambiguous"), length.out = n)
        # Typed missing values without LLint missing subscripts/replacement.
        missing <- switch(ckind, integer = NA_integer_, character = NA_character_,
            LLint = S4Vectors::as.LLint(NA_character_),
            integer64 = bit64::as.integer64(NA_character_))
        pool <- c(cid, missing)
        index <- rep(length(pool), n)
        index[status == "assigned"] <- rep(c(1L, 2L), length.out = sum(status == "assigned"))
        expected <- pool[index]
        order <- rev(seq_len(n))
        p <- SegmentationPartition(m, "native", S4Vectors::DataFrame(cell_id = cid),
            mid[order], status[order], expected[order])
        x <- SegmentationSet(m, list(native = p), "specimen")
        before <- serialize(x, NULL)
        result <- assignmentData(x, "native")
        expect_s4_class(result, "DataFrame")
        expect_identical(colnames(result), c("molecule_id", "status", "cell_id"))
        expect_identical(nrow(result), n)
        expectIdLabExact(result$molecule_id, mid)
        expect_identical(result$status, status)
        expectIdLabExact(result$cell_id, expected)
        f <- tempfile()
        saveRDS(x, f)
        expect_identical(assignmentData(readRDS(f), "native"), result)
        unlink(f)
        result$status[] <- "unassigned"
        result$molecule_id <- NULL
        expect_identical(serialize(x, NULL), before)
        NULL
    }, pairs$mkind, pairs$ckind)
})

test_that("assignmentData preserves ambiguity evidence and zero populations", {
    x <- setFixture(segmentations = list(native = partitionFixture(ambiguity = ambiguityFixture())))
    before <- ambiguityData(x[["native"]])
    expect_identical(assignmentData(x, "native")$cell_id, c("c1", NA_character_, NA_character_))
    expect_identical(ambiguityData(x[["native"]]), before)
    kinds <- c("integer", "character", "LLint", "integer64")
    if (!requireNamespace("bit64", quietly = TRUE)) kinds <- kinds[1:3]
    lapply(kinds, function(kind) {
        ids <- idLabFixture(kind)$x[integer()]
        lapply(c(0L, 2L), function(n) {
            m <- S4Vectors::DataFrame(molecule_id = seq_len(n), feature_id = rep("g", n))
            p <- SegmentationPartition(m, "empty", S4Vectors::DataFrame(cell_id = ids),
                seq_len(n), rep("unassigned", n))
            x <- SegmentationSet(m, list(empty = p), "specimen")
            r <- assignmentData(x, "empty")
            expect_identical(nrow(r), n)
            expect_identical(class(r$cell_id), class(ids))
            expect_true(all(is.na(r$cell_id)))
            expect_identical(r$status, rep("unassigned", n))
            NULL
        })
        NULL
    })
})

test_that("assignmentData rejects invalid selectors and corrupt binding", {
    x <- setFixture()
    expect_error(assignmentData(x), "segmentation")
    expect_error(assignmentData(x, structure("native", class = "custom")), "segmentation")
    expect_error(assignmentData(x, matrix("native")), "segmentation")
    lapply(list("nat", "absent", "", character(), NA_character_, 1L,
                   c("native", "other")), function(s) {
        expect_error(assignmentData(x, s), "segmentation")
        NULL
    })
    x@segmentations$native@universe_fingerprint <- paste(rep("0", 64L), collapse = "")
    expect_error(assignmentData(x, "native"), "binding")
    x <- setFixture()
    x@segmentations$native@cell_index[1L] <- 2L
    expect_error(assignmentData(x, "native"), "fingerprint")
    x <- setFixture()
    x@molecules$molecule_id[1L] <- "changed"
    expect_error(assignmentData(x, "native"), "fingerprint")
})
