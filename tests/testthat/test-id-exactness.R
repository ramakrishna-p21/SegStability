# Assisted-by: OpenAI Codex
for (kind in c("integer", "character", "LLint", "integer64")) {
    local({
        representation <- kind
        test_that(paste(representation, "IDs survive matching, ordering, table storage and serialization exactly"), {
            if (representation == "integer64") {
                skip_if_not_installed("bit64")
            }
            fixture <- idLabFixture(representation)
            x <- fixture$x
            expectIdLabExact(idLabValidate(x), x)
            expect_identical(as.character(x), fixture$values)
            expect_true(all(x == x))
            expect_false(any(x[1L] == x[2L]))

            duplicate <- x[c(1L, 2L, 1L)]
            keys <- if (representation == "LLint") {
                as.character(duplicate)
            } else {
                duplicate
            }
            expect_identical(base::duplicated(keys), c(FALSE, FALSE, TRUE))
            expect_error(idLabValidate(duplicate), "Duplicate IDs")
            missing <- if (representation == "LLint") {
                # LLint does not support missing subscripts; test missing values directly.
                S4Vectors::as.LLint(c(fixture$values[1L], NA_character_))
            } else {
                x[c(1L, NA_integer_)]
            }
            expect_error(idLabValidate(missing), "Missing IDs")

            permutation <- rev(seq_along(x))
            query <- x[permutation]
            expect_identical(base::match(query, x), permutation)
            expect_identical(base::match(x[1:2], x[-1L]), c(NA_integer_, 1L))
            expect_identical(base::match(query, x)[permutation], seq_along(x))
            expectIdLabExact(query[permutation], x)

            ordering <- if (representation == "integer64") {
                bit64::order(x)
            } else if (representation == "character") {
                base::order(x, method = "radix")
            } else {
                base::order(x)
            }
            expect_identical(ordering, fixture$sorted)
            expectIdLabExact(x[ordering], x[fixture$sorted])
            sorted <- if (representation == "integer64") {
                base::sort(x)
            } else if (representation == "character") {
                base::sort(x, method = "radix")
            } else {
                base::sort(x)
            }
            expectIdLabExact(sorted, x[fixture$sorted])

            frame <- S4Vectors::DataFrame(id = x, position = seq_along(x))
            expectIdLabExact(frame$id, x)
            expectIdLabExact(frame[["id"]], x)
            reordered <- frame[permutation, , drop = FALSE]
            expectIdLabExact(reordered$id, query)
            aligned <- reordered[base::match(x, reordered$id), , drop = FALSE]
            expectIdLabExact(aligned$id, x)
            expect_identical(aligned$position, seq_along(x))

            path <- tempfile(fileext = ".rds")
            on.exit(unlink(path), add = TRUE)
            for (object in list(x, frame, reordered)) {
                saveRDS(object, path)
                restored <- readRDS(path)
                expect_true(identical(restored, object,
                                      num.eq = FALSE, single.NA = FALSE))
                ids <- if (methods::is(restored, "DataFrame")) restored$id else restored
                expected <- if (methods::is(object, "DataFrame")) object$id else object
                expectIdLabExact(ids, expected)
            }
        })
    })
}

test_that("duplicate detection is unsupported for LLint, but its decimal keys round-trip exactly", {
    x <- idLabFixture("LLint")$x
    expect_error(base::duplicated(x), "applies only to vectors")
    expect_error(x[NA_integer_], "NA")
    expectIdLabExact(S4Vectors::as.LLint(as.character(x)), x)
    lapply(c("-9223372036854775808", "9223372036854775808"), function(value) {
        expect_warning(outside <- S4Vectors::as.LLint(value), "out-of-range")
        expect_error(idLabValidate(outside), "Missing IDs")
        NULL
    })
})

test_that("integer64 IDs need explicit ordering and exact comparisons", {
    skip_if_not_installed("bit64")
    fixture <- idLabFixture("integer64")
    x <- fixture$x
    expect_false(identical(base::order(x), fixture$sorted))
    expect_identical(bit64::order(x), fixture$sorted)
    expectIdLabExact(bit64::as.integer64(as.character(x)), x)
    # Default relative tolerance accepts these distinct scientific identities.
    expect_success(expect_equal(x[1L], x[2L]))
    expect_failure(expect_equal(x[1L], x[2L], tolerance = 0))
    expect_failure(expect_identical(x[1L], x[2L]))
    expect_failure(expect_identical(as.character(x[1L]), as.character(x[2L])))
    lapply(c("-9223372036854775808", "9223372036854775808"), function(value) {
        expect_warning(outside <- bit64::as.integer64(value), "integer64 range")
        expect_error(idLabValidate(outside), "Missing IDs")
        NULL
    })
})

test_that("ID types stay distinct, and a missing bit64 gives an install message", {
    expect_identical(.idFamily(1L), "integer")
    expect_identical(.idFamily("1"), "character")
    expect_identical(.idFamily(S4Vectors::as.LLint("1")), "LLint")

    integer64 <- structure(1, class = "integer64")
    if (requireNamespace("bit64", quietly = TRUE)) {
        integer64 <- bit64::as.integer64("1")
        expect_identical(.idFamily(integer64), "integer64")
    }

    withoutBit64 <- .idFamily
    lookup <- new.env(parent = environment(.idFamily))
    lookup$requireNamespace <- function(package, quietly = FALSE) FALSE
    environment(withoutBit64) <- lookup
    expect_error(withoutBit64(integer64, "molecule_id"),
                 "molecule_id: install the optional 'bit64' package to use integer64 IDs",
                 fixed = TRUE)
})

test_that("exact comparison tells neighbouring LLint values apart", {
    x <- idLabFixture("LLint")$x
    expect_failure(expect_equal(x[1L], x[2L]))
    expect_failure(expect_identical(x[1L], x[2L]))
})

test_that("64-bit ID code never calls numeric conversion methods", {
    llNamespace <- asNamespace("S4Vectors")
    trace(".from_LLint_to_numeric", where = llNamespace,
          tracer = quote(stop("Forbidden numeric ID conversion")), print = FALSE)
    on.exit(untrace(".from_LLint_to_numeric", where = llNamespace), add = TRUE)
    representations <- "LLint"
    if (requireNamespace("bit64", quietly = TRUE)) {
        bitNamespace <- asNamespace("bit64")
        trace("as.double.integer64", where = bitNamespace,
              tracer = quote(stop("Forbidden numeric ID conversion")), print = FALSE)
        on.exit(untrace("as.double.integer64", where = bitNamespace), add = TRUE)
        representations <- c(representations, "integer64")
    }
    for (representation in representations) {
        x <- idLabFixture(representation)$x
        expectIdLabExact(idLabValidate(x), x)
        expect_identical(base::match(x[2:1], x), c(2L, 1L))
        expect_true(all(x == x))
        ordering <- if (representation == "LLint") base::order(x) else bit64::order(x)
        expectIdLabExact(x[ordering], base::sort(x))
        frame <- S4Vectors::DataFrame(id = x)
        expectIdLabExact(frame[c(2L, 1L), , drop = FALSE]$id, x[2:1])
        path <- tempfile(fileext = ".rds")
        on.exit(unlink(path), add = TRUE)
        saveRDS(x, path)
        expectIdLabExact(readRDS(path), x)
    }
})
