# Assisted-by: OpenAI Codex
test_that("Retaining 60 of 100 molecules gives total stability 0.6 and conditional stability 1", {
    cmp <- comparisonFixture(matrix(c(60L, 40L), 1L))
    out <- supportSensitivity(cmp, .5, "left",
        stateMappings(cmp, "s", c("s", NA_character_)))
    expect_identical(out$retained_mass, 60)
    expect_identical(out$excluded_matched_mass, 40)
    expect_identical(out$assigned_mass, 100)
    expect_identical(out$total_mass_stability, .6)
    expect_identical(out$conditional_stability, 1)
    expect_identical(out$unresolved_label_mass, 0)
    expect_identical(out$components[[1]]$component_class, "split")
    expectSupportConservation(out, 1, cmp)
})

test_that("Directional support retains the independently calculated molecule counts", {
    matrices <- list(matrix(c(60L, 0L, 0L, 40L), 2L),
        matrix(c(60L, 40L), 1L), matrix(c(60L, 40L), 2L),
        matrix(c(50L, 20L, 30L, 0L), 2L), matrix(50L, 2L, 2L))
    leftMass <- c(100, 60, 100, 70, 0)
    rightMass <- c(100, 100, 60, 80, 0)
    lapply(seq_along(matrices), function(i) {
        cmp <- comparisonFixture(matrices[[i]])
        out <- supportSensitivity(cmp, .6)
        expect_identical(out$retained_mass, c(leftMass[i], rightMass[i]))
        lapply(1:2, function(j) {
            expectSupportConservation(out, j, cmp)
            NULL
        })
        NULL
    })
})

test_that("retained mass falls as the threshold rises, whatever the component classes", {
    cmp <- comparisonFixture(matrix(c(5L, 1L, 2L, 4L), 2L))
    out <- supportSensitivity(cmp, c(0, .1, .2, .4, .6, 1))
    lapply(c("left", "right"), function(direction) {
        r <- out[out$direction == direction, ]
        expect_true(all(diff(r$retained_edges) <= 0))
        expect_true(all(diff(r$retained_mass) <= 0))
        expect_true(all(diff(r$removed_edges) >= 0))
        expect_true(all(diff(r$excluded_matched_mass) >= 0))
        NULL
    })
    # Same mass can describe different original structure; no inferred ranking.
    a <- supportSensitivity(comparisonFixture(matrix(c(5L, 5L), 1L)), .5, "left")
    b <- supportSensitivity(comparisonFixture(diag(c(5L, 5L))), .5, "left")
    expect_identical(a$retained_mass, b$retained_mass)
    expect_identical(a$components[[1]]$component_class, "split")
    expect_identical(b$components[[1]]$component_class, c("one_to_one", "one_to_one"))
})

test_that("support results keep IDs exact and survive saving and reloading", {
    ids <- list(c("01", "1"), c(1L, 2L),
        S4Vectors::as.LLint(c("9007199254740992", "9007199254740993")),
        c("9223372036854775809", "9223372036854775810"))
    if (requireNamespace("bit64", quietly = TRUE)) {
        ids[[length(ids) + 1L]] <- bit64::as.integer64(c("9007199254740992",
                                                       "9007199254740993"))
    }
    lapply(ids, function(x) {
        cmp <- comparisonFixture(ids1 = x)
        maps <- stateMappings(cmp, c(1L, 2L), factor(c("1", "2")))
        out <- supportSensitivity(cmp, c(1, 0), states = maps)
        expect_identical(out$cells[[1]]$left$cell_id, x)
        expect_identical(out$retained_mass, rep(5, 4L))
        expect_identical(out$same_state_mass, rep(5, 4L))
        f <- tempfile(fileext = ".rds")
        saveRDS(cmp, f)
        expect_identical(supportSensitivity(readRDS(f), c(1, 0), states = maps), out)
        unlink(f)
        NULL
    })
})
