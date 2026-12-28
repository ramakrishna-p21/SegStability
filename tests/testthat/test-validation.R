# Assisted-by: OpenAI Codex
test_that("reports have the exact schema and strict error policy", {
    p <- partitionFixture()
    before <- serialize(p, NULL)
    r <- validateSegmentation(p, strict = TRUE)
    expect_s4_class(r, "DataFrame")
    expect_identical(colnames(r), c("check", "status", "severity", "message"))
    expect_true(all(vapply(as.list(r), is.character, logical(1))))
    expect_false(validationDefect(r))
    expect_identical(validationRow(r, "integrity.assignment")$status, "PASS")
    expect_identical(validationRow(r, "universe.verification")$status, "UNKNOWN")
    expect_identical(validationRow(validateSegmentation(p, check_integrity = FALSE),
                                   "integrity.assignment")$status, "UNKNOWN")
    expect_identical(r, validateSegmentation(p))
    expect_identical(serialize(p, NULL), before)
    expect_identical(unserialize(serialize(r, NULL)), r)
    p@status[1L] <- 9L
    expect_true(validationDefect(validateSegmentation(p)))
    expect_error(validateSegmentation(p, strict = TRUE), "Validation failed")
    expect_true(validationDefect(validateSegmentation(list())))
})

test_that("partition diagnostics catch corruption and preserve scientific states", {
    p <- partitionFixture(ambiguity = ambiguityFixture())
    changes <- list(function(x) { x@cells$cell_id[2L] <- "c1"; x },
        function(x) { x@cell_index[3L] <- 1L; x },
        function(x) { x@ambiguity$evidence$candidate_count <- 8L; x },
        function(x) { x@ambiguity$candidates <- S4Vectors::Hits(3L, 9L, 3L, 9L); x },
        function(x) { x@assignment_fingerprint <- strrep("a", 64); x })
    lapply(changes, function(change) {
        bad <- change(p)
        before <- serialize(bad, NULL)
        expect_true(validationDefect(validateSegmentation(bad)))
        expect_identical(serialize(bad, NULL), before)
        NULL
    })
    expect_false(validationDefect(validateSegmentation(p)))
    expect_identical(validationRow(validateSegmentation(partitionFixture()),
                                   "ambiguity.completeness")$status, "UNKNOWN")
    m <- moleculeFixture()[integer(), ]
    empty <- SegmentationPartition(m, "empty",
        S4Vectors::DataFrame(cell_id = character()), character(), character())
    expect_false(validationDefect(validateSegmentation(empty)))
})

test_that("set integrity verifies universe once and binds every partition", {
    x <- setFixture()
    before <- serialize(x, NULL)
    r <- validateSegmentationSet(x, strict = TRUE)
    expect_false(validationDefect(r))
    expect_identical(validationRow(r, "integrity.universe")$status, "PASS")
    expect_identical(serialize(x, NULL), before)
    bad <- x
    bad@molecules$molecule_id[1L] <- "same-size-wrong-universe"
    expect_true(validationDefect(validateSegmentationSet(bad)))
    expect_false(validationDefect(validateSegmentationSet(bad,
                                                          check_integrity = FALSE)))
    lapply(list(function(x) { names(x@segmentations) <- c("a", "a"); x },
        function(x) { x@molecules$feature_index[1L] <- 99L; x },
        function(x) { x@specimen_id <- NA_character_; x },
        function(x) { x@segmentations[[1L]]@status <- 9L; x }), function(change) {
        expect_true(validationDefect(validateSegmentationSet(change(x))))
        NULL
    })
})

test_that("coordinate measurements accept finite doubles and align only by ID", {
    d <- S4Vectors::DataFrame(molecule_id = c("m1", "m2", "m3"),
        x = c(0.25, 2.5, -1.5), y = c(2, 4, 6))
    before <- serialize(d, NULL)
    expect_false(validationDefect(validateCoordinates(d, strict = TRUE)))
    expect_identical(validationRow(validateCoordinates(NULL),
                                   "coordinates.presence")$status, "NOT_APPLICABLE")
    lapply(list(NA_real_, NaN, Inf, "bad", TRUE), function(v) {
        bad <- d
        bad$x <- rep(v, 3)
        expect_true(validationDefect(validateCoordinates(bad)))
        NULL
    })
    expect_true(validationDefect(validateCoordinates(d[, c("molecule_id", "x")])))
    bad <- d
    bad$molecule_id[2L] <- "m1"
    expect_true(validationDefect(validateCoordinates(bad)))
    m <- moleculeFixture()
    m$x <- d$x
    m$y <- d$y
    p <- SegmentationPartition(m, "s", S4Vectors::DataFrame(cell_id = "a"),
        m$molecule_id, rep("assigned", 3), rep("a", 3))
    ref <- SegmentationSet(m, list(s = p), "specimen")
    expect_false(validationDefect(validateCoordinates(d[c(3L, 1L, 2L), ],
                                                       reference = ref)))
    bad <- d
    bad$x[1L] <- 9
    expect_true(validationDefect(validateCoordinates(bad, reference = ref)))
    expect_identical(serialize(d, NULL), before)
})

test_that("provenance completeness remains distinct from authenticity", {
    p <- partitionFixture()
    r <- validateProvenance(p, strict = TRUE)
    expect_false(validationDefect(r))
    expect_true(any(r$status == "UNKNOWN"))
    expect_identical(validationRow(r, "provenance.authenticity")$status, "UNKNOWN")
    expect_true(validationDefect(validateProvenance(S4Vectors::SimpleList())))
    pr <- provenance(p)
    pr$threads <- "eight"
    expect_true(validationDefect(validateProvenance(pr)))
    pr <- provenance(p)
    pr$runtime <- -1
    expect_error(validateProvenance(pr, strict = TRUE), "Validation failed")
})

test_that("spatial declarations report conflicts without claiming registration is correct", {
    d <- S4Vectors::DataFrame(molecule_id = "m", x = 1.5, y = 2.5)
    ci <- S4Vectors::SimpleList(units = "micrometres", origin = c(0, 0),
        axis_directions = c("right", "up"), transforms = S4Vectors::SimpleList())
    r <- validateCoordinates(d, ci)
    expect_false(validationDefect(r))
    expect_identical(validationRow(r, "coordinates.registration_evidence")$status,
                     "UNKNOWN")
})

test_that("known provenance fields and partial evidence have distinct outcomes", {
    pr <- provenance(partitionFixture())
    pr[] <- lapply(names(pr), function(field) {
        switch(field, threads = 2L, runtime = 0.5,
            parameters = S4Vectors::SimpleList(seed = 1L),
            observation_window = c(xmin = 0, xmax = 2, ymin = 0, ymax = 2),
            "known")
    })
    before <- serialize(pr, NULL)
    r <- validateProvenance(pr, strict = TRUE)
    expect_false(validationDefect(r))
    expect_true(all(r$status[r$check != "provenance.authenticity"] == "PASS"))
    expect_identical(serialize(pr, NULL), before)
    lapply(names(pr), function(field) {
        absent <- pr[names(pr) != field]
        row <- validationRow(validateProvenance(absent), paste0("provenance.", field))
        expect_identical(row$status, "FAIL")
        expect_identical(row$severity, "error")
        NULL
    })
    lapply(list(c("threads", "numeric"), c("runtime", "infinite"),
                       c("source", "list"), c("observation_window", "bad")), function(entry) {
        bad <- pr
        bad[[entry[1L]]] <- switch(entry[2L], numeric = 2, infinite = Inf,
            list = list("source"), bad = c(xmin = 0, xmax = 0, ymin = 0, ymax = 1))
        expect_true(validationDefect(validateProvenance(bad)))
        NULL
    })
    pr$source_hashes <- S4Vectors::SimpleList(input = NA_character_)
    expect_identical(validationRow(validateProvenance(pr),
                                   "provenance.source_hashes")$status, "UNKNOWN")
    expect_true(validationDefect(validateProvenance(list(source = "x"))))
    lapply(list(setFixture(), compareSegmentations(setFixture(), "native", "other")), function(x) {
        expect_false(validationDefect(validateProvenance(x)))
        NULL
    })
})

test_that("coordinate checks keep every supported ID type", {
    ids <- list(c(1L, 2L), c("9223372036854775809", "9223372036854775810"),
        S4Vectors::as.LLint(c("9007199254740992", "9007199254740993")))
    if (requireNamespace("bit64", quietly = TRUE)) {
        ids[[length(ids) + 1L]] <- bit64::as.integer64(c("9007199254740992",
                                                       "9007199254740993"))
    }
    lapply(ids, function(id) {
        d <- S4Vectors::DataFrame(molecule_id = id, x = c(1.5, 2.5), y = c(2, 3))
        before <- serialize(d, NULL)
        expect_false(validationDefect(validateCoordinates(d, strict = TRUE)))
        expect_identical(serialize(d, NULL), before)
        NULL
    })
    d <- S4Vectors::DataFrame(molecule_id = c(1, 2), x = c(1.5, 2.5), y = c(2, 3))
    expect_true(validationDefect(validateCoordinates(d)))
    d$molecule_id <- c("m1", "m2")
    d$x <- matrix(c(1, 2), ncol = 1)
    expect_true(validationDefect(validateCoordinates(d)))
    d$x <- c(1, 2)
    d$z <- c(1, Inf)
    expect_true(validationDefect(validateCoordinates(d)))
    d$z <- c(1, 2)
    d$molecule_id <- c("m1", NA_character_)
    expect_true(validationDefect(validateCoordinates(d)))
    expect_true(validationDefect(validateCoordinates(matrix(1:4, ncol = 2))))
})

test_that("coordinate reference conflicts never infer registration or repair", {
    m <- moleculeFixture()
    m$x <- c(1.5, 2.5, 3.5)
    m$y <- c(2, 3, 4)
    p <- SegmentationPartition(m, "s", S4Vectors::DataFrame(cell_id = "c"),
        m$molecule_id, rep("assigned", 3), rep("c", 3))
    ci <- S4Vectors::SimpleList(units = "micrometres", origin = c(0, 0),
        axis_directions = c("right", "up"), transforms = S4Vectors::SimpleList(),
        specimen_id = "specimen", crs = NA_character_, registration = NA_character_)
    x <- SegmentationSet(m, list(s = p), "specimen", coordinate_info = ci)
    before <- serialize(x, NULL)
    expect_false(validationDefect(validateCoordinates(x, reference = x)))
    lapply(c("units", "origin", "axis_directions", "specimen_id"), function(field) {
        bad <- ci
        bad[[field]] <- "different"
        expect_true(validationDefect(validateCoordinates(x, bad, reference = x)))
        expect_error(validateCoordinates(x, bad, reference = x, strict = TRUE),
                     "Validation failed")
        NULL
    })
    d <- moleculeData(x)
    expect_true(validationDefect(validateCoordinates(d[-1L, ], reference = x)))
    extra <- d
    extra$molecule_id[1L] <- "extra"
    expect_true(validationDefect(validateCoordinates(extra, reference = x)))
    expect_true(validationDefect(validateCoordinates(d, reference = list())))
    expect_identical(serialize(x, NULL), before)
})

test_that("nested malformed objects and incomplete evidence stay diagnosable", {
    for (count in c(NA_integer_, 2L)) {
        evidence <- ambiguityFixture()
        evidence$evidence$candidate_count <- count
        evidence$evidence$candidate_ids_known <- FALSE
        evidence$candidates <- evidence$candidates[integer(), ]
        p <- partitionFixture(ambiguity = evidence)
        r <- validateSegmentation(p)
        expect_false(validationDefect(r))
        expect_identical(validationRow(r, "ambiguity.completeness")$status, "UNKNOWN")
    }
    p@ambiguity$evidence$candidate_ids_known <- TRUE
    expect_true(validationDefect(validateSegmentation(p)))
    x <- setFixture()
    x@segmentations[[1L]]@universe_fingerprint <- strrep("f", 64)
    expect_true(validationDefect(validateSegmentationSet(x)))
    x <- setFixture()
    x@segmentations[[1L]] <- list()
    expect_true(validationDefect(validateSegmentationSet(x)))
    x <- setFixture()
    x@coordinate_info <- S4Vectors::SimpleList(list(a = 1, b = 2))
    names(x@coordinate_info) <- c("a", "a")
    expect_true(validationDefect(validateSegmentationSet(x)))
    expect_error(validateSegmentation(partitionFixture(), check_integrity = NA),
                 "check_integrity")
    expect_error(validateSegmentation(partitionFixture(), strict = NA), "strict")
})

test_that("Validation accepts arbitrary ancillary metadata", {
    p <- partitionFixture(run_metadata = S4Vectors::SimpleList(7L),
                        metadata = S4Vectors::SimpleList("opaque"))
    x <- setFixture(metadata = S4Vectors::SimpleList("opaque"))
    expect_false(validationDefect(validateSegmentation(p)))
    expect_false(validationDefect(validateSegmentationSet(x)))
})

test_that("set validation fingerprints the universe once and each assignment separately", {
    x <- setFixture()
    tally <- new.env(parent = emptyenv())
    tally$universe <- tally$assignment <- 0L
    universe <- .universeFingerprint
    assignment <- .assignmentFingerprint
    local_mocked_bindings(.universeFingerprint = function(...) {
        tally$universe <- tally$universe + 1L
        universe(...)
    }, .assignmentFingerprint = function(...) {
        tally$assignment <- tally$assignment + 1L
        assignment(...)
    })
    expect_false(validationDefect(validateSegmentationSet(x)))
    expect_identical(tally$universe, 1L)
    expect_identical(tally$assignment, 2L)
    validateSegmentationSet(x, check_integrity = FALSE)
    expect_identical(tally$universe, 1L)
    expect_identical(tally$assignment, 2L)
})

test_that("empty populations remain valid set and coordinate inputs", {
    m <- S4Vectors::DataFrame(molecule_id = character(), feature_id = character(),
                              x = numeric(), y = numeric())
    p <- SegmentationPartition(m, "empty", S4Vectors::DataFrame(cell_id = character()),
                               character(), character())
    x <- SegmentationSet(m, list(empty = p), "specimen")
    expect_false(validationDefect(validateSegmentationSet(x, strict = TRUE)))
    expect_false(validationDefect(validateCoordinates(x, reference = x, strict = TRUE)))
})

test_that("census completeness cannot be inferred from observed assignment mass", {
    r <- validateSegmentation(partitionFixture())
    expect_identical(validationRow(r, "census.source_completeness")$status, "UNKNOWN")
})

test_that("Validation preserves molecule and census ID types and values", {
    kinds <- c("integer", "character", "LLint", "integer64")
    if (!requireNamespace("bit64", quietly = TRUE)) kinds <- kinds[1:3]
    lapply(kinds, function(kind) {
        id <- idLabFixture(kind)$x
        m <- S4Vectors::DataFrame(molecule_id = id,
                                  feature_id = rep("g", length(id)))
        p <- SegmentationPartition(m, "s", S4Vectors::DataFrame(cell_id = id),
                                   id, rep("assigned", length(id)), id)
        x <- SegmentationSet(m, list(s = p), "specimen")
        before <- serialize(x, NULL)
        expect_false(validationDefect(validateSegmentation(p, strict = TRUE)))
        expect_false(validationDefect(validateSegmentationSet(x, strict = TRUE)))
        expect_identical(serialize(x, NULL), before)
        NULL
    })
})

test_that("warnings from backend packages are kept in the report instead of escaping", {
    expect_silent(r <- .validationCheck("probe", { warning("backend evidence"); TRUE }))
    expect_identical(r$status, "UNKNOWN")
    expect_identical(r$severity, "warning")
    expect_match(r$message, "backend evidence")
    expect_silent(r <- .validationCheck("probe", {
        warning("backend evidence")
        stop("failed check")
    }, severity = "warning"))
    expect_identical(r$status, "FAIL")
    expect_identical(r$severity, "warning")
    expect_match(r$message, "failed check")
    expect_match(r$message, "backend evidence")
    expect_silent(.validationFinish(r, TRUE))
})

test_that("explicit metadata cannot hide malformed stored or reference declarations", {
    x <- setFixture()
    x@molecules$x <- c(1.5, 2.5, 3.5)
    x@molecules$y <- c(2.5, 3.5, 4.5)
    x@coordinate_info <- S4Vectors::SimpleList(a = 1, b = 2)
    names(x@coordinate_info) <- c("a", "a")
    r <- validateCoordinates(x, coordinate_info = S4Vectors::SimpleList())
    expect_identical(validationRow(r, "coordinates.declarations.stored")$status, "FAIL")
    r <- validateCoordinates(moleculeData(x), reference = x)
    expect_identical(validationRow(r, "coordinates.reference")$status, "FAIL")
    x@coordinate_info <- S4Vectors::SimpleList(specimen_id = "wrong-specimen")
    r <- validateCoordinates(moleculeData(x), reference = x)
    expect_identical(validationRow(r, "coordinates.reference")$status, "FAIL")
})

test_that("measurement equality does not impose identifier representation rules", {
    m <- moleculeFixture()
    m$x <- 1:3
    m$y <- c(2, 3, 4)
    p <- SegmentationPartition(m, "s", S4Vectors::DataFrame(cell_id = "a"),
        m$molecule_id, rep("assigned", 3), rep("a", 3))
    x <- SegmentationSet(m, list(s = p), "specimen")
    d <- moleculeData(x)
    d$x <- as.double(d$x)
    r <- validateCoordinates(d, reference = x)
    expect_identical(validationRow(r, "coordinates.alignment")$status, "PASS")
})

test_that("a reference specimen never supplies missing external declarations", {
    m <- moleculeFixture()
    m$x <- c(1.5, 2.5, 3.5)
    m$y <- c(2, 3, 4)
    p <- SegmentationPartition(m, "s", S4Vectors::DataFrame(cell_id = "a"),
        m$molecule_id, rep("assigned", 3), rep("a", 3))
    x <- SegmentationSet(m, list(s = p), "specimen")
    r <- validateCoordinates(moleculeData(x), reference = x)
    expect_identical(validationRow(r, "coordinates.specimen_id")$status, "UNKNOWN")
    r <- validateCoordinates(x, reference = x)
    expect_identical(validationRow(r, "coordinates.specimen_id")$status, "PASS")
})
