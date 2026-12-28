# Assisted-by: OpenAI Codex
test_that("run-specific cell labels, census order and molecule input order do not change results", {
    reference <- replicateAgreement(replicateSet(), c("run_a", "run_b"))
    lapply(c("integer", "character", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        ids <- idLabFixture(kind)$x[1:3]
        x <- replicateSet(cellIds = list(ids, rev(ids)),
            censusOrders = list(c(3L, 1L, 2L), c(2L, 3L, 1L)),
            moleculeOrders = list(c(4L, 2L, 1L, 3L), c(2L, 4L, 3L, 1L)))
        expect_identical(replicateAgreement(x, c("run_a", "run_b")), reference)
        expectIdLabExact(cellCensus(x@segmentations$run_a)$cell_id, ids[c(3, 1, 2)])
        path <- tempfile()
        saveRDS(x, path)
        restored <- readRDS(path)
        unlink(path)
        expect_identical(replicateAgreement(restored, c("run_a", "run_b")), reference)
        NULL
    })
    relabeled <- replicateSet(cellIds = list(c("same", "other", "zero"),
                                         c("other", "same", "empty")))
    expect_identical(replicateAgreement(relabeled, c("run_a", "run_b")), reference)
})

test_that("molecule identity stays exact for every supported ID type", {
    lapply(c("integer", "character", "LLint", "integer64"), function(kind) {
        if (kind == "integer64") skip_if_not_installed("bit64")
        ids <- idLabFixture(kind)$x
        n <- length(ids)
        a <- rep(c(1L, 2L), length.out = n)
        x <- replicateSet(list(a = a, b = a), moleculeIds = ids,
                     moleculeOrders = list(seq_len(n), rev(seq_len(n))))
        expectIdLabExact(moleculeData(x)$molecule_id, ids)
        expect_identical(replicateAgreement(x, c("a", "b"))$pairwise_summary$
            ari_jointly_assigned, 1)
        NULL
    })
})

test_that("pair counts stay exact beyond the precision of ordinary doubles", {
    expect_identical(as.character(.replicateChoose2(.Machine$integer.max)),
                     "2305843005992468481")
    expect_identical(as.character(.replicateChoose2(c(1073741824L, 1073741823L))),
                     "1152921502459363329")
    expect_identical(as.character(.replicateChoose2(integer())), "0")
    expect_identical(as.character(.replicateChoose2(c(0L, 1L, 2L, 3L))), "4")
})

test_that("zero denominators for the adjusted Rand index are decided before any conversion to floating point", {
    total <- replicateLLint("2305843005992468481")
    adjacent <- total - 1L
    expect_identical(suppressWarnings(as.numeric(total)), suppressWarnings(as.numeric(adjacent)))
    expect_identical(.replicateARIFromCounts(total, total, total, total), NA_real_)
    # Arithmetic-only adjacent terms force a nonzero denominator hidden by doubles.
    expect_identical(.replicateARIFromCounts(adjacent, adjacent, adjacent, total), 1)
    margin <- replicateLLint("1152921502459363329")
    expect_identical(.replicateARIFromCounts(margin, margin, margin, total), 1)
    expect_identical(.replicateARIFromCounts(margin, total, margin, total), 0)
    expect_identical(.replicateARIFromCounts(replicateLLint("0"), replicateLLint("0"),
                                             replicateLLint("0"), total), NA_real_)
})

test_that("large sparse count tables give a reproducible adjusted Rand index", {
    h <- S4Vectors::Hits(c(1L, 2L), c(1L, 2L), 3L, 3L)
    S4Vectors::mcols(h) <- S4Vectors::DataFrame(weight = c(1073741824, 1073741823))
    expect_identical(.replicateARI(h), 1)
    # A one-molecule split of a near-limit one-cell partition has ARI exactly zero.
    h <- S4Vectors::Hits(c(1L, 1L), c(1L, 2L), 1L, 2L)
    S4Vectors::mcols(h) <- S4Vectors::DataFrame(weight = c(2147483646, 1))
    expect_identical(.replicateARI(h), 0)
    h <- S4Vectors::Hits(c(1L, 1L, 2L, 2L), c(1L, 2L, 1L, 2L), 2L, 2L)
    S4Vectors::mcols(h) <- S4Vectors::DataFrame(
        weight = c(600000000, 300000000, 200000000, 900000000))
    # Independent Python integer/Fraction calculation, with all pair sums >2^53:
    # exact ARI = 3327999992 / 13327999987.
    expected <- 3327999992 / 13327999987
    expect_equal(.replicateARI(h), expected, tolerance = 1e-15)
    expect_identical(.replicateARI(h), .replicateARI(h))
})
