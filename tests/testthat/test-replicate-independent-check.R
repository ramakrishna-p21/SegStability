test_that("The adjusted Rand index agrees with independent enumeration of molecule pairs", {
    configurations <- as.matrix(expand.grid(rep(list(1:2), 4L)))
    for (i in seq_len(nrow(configurations))) {
        left <- unname(configurations[i, ])
        for (j in seq_len(nrow(configurations))) {
            right <- unname(configurations[j, ])
            pairs <- S4Vectors::DataFrame(query = left, subject = right)
            h <- .aggregatePairs(pairs, 2L, 2L)
            expect_equal(.replicateARI(h), pairEnumerationARI(left, right), tolerance = 1e-14)
        }
    }
})

test_that("sparse counts reproduce the expected adjusted Rand index", {
    # Independent exact-integer aggregates of the three read-only ROI1 tables.
    # Expected values are exact-integer aggregates computed outside the package.
    values <- list(
        c("27107867", "28189168", "28245360", "19163631651", "0.9606257741452051"),
        c("27202443", "28237319", "28305123", "19120781235", "0.9621395697764434"),
        c("27102690", "28201917", "28200823", "19143472285", "0.9609841324123201"))
    lapply(values, function(v) {
        expect_equal(.replicateARIFromCounts(replicateLLint(v[1L]), replicateLLint(v[2L]),
            replicateLLint(v[3L]), replicateLLint(v[4L])), as.numeric(v[5L]), tolerance = 1e-14)
        NULL
    })
})
