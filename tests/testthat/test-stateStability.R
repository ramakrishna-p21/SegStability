# Assisted-by: OpenAI Codex
test_that("Five endpoint label combinations distinguish agreement, disagreement and missingness", {
    labels <- list(c("s", "s"), c("s", "t"), c("s", NA_character_),
                   c(NA_character_, "s"), rep(NA_character_, 2))
    expected <- list(c(7, 7, 0, 0), c(7, 0, 7, 0), c(0, 0, 0, 7),
                     c(0, 0, 0, 7), c(0, 0, 0, 7))
    cmp <- comparisonFixture(matrix(7L))
    before <- serialize(cmp, NULL)
    Map(function(label, target, i) {
        states <- stateMappings(cmp, label[1], label[2])
        r <- stateStability(cmp, states)
        expect_identical(serialize(cmp, NULL), before)
        fields <- c("resolved_mass", "same_state_mass", "different_state_mass",
                    "unresolved_label_mass")
        expect_identical(unlist(as.list(r$global[, fields]), use.names = FALSE),
                         target)
        e <- S4Vectors::mcols(r$edges)
        expect_identical(e$resolved, i <= 2L)
        expect_identical(e$same_state, if (i <= 2L) i == 1L else NA)
        expectStateConservation(r)
        NULL
    }, labels, expected, seq_along(labels))
})

test_that("splits merges and many-to-many retain mixed numeric evidence", {
    lapply(c(FALSE, TRUE), function(transpose) {
        m <- matrix(c(6L, 4L), 1)
        if (transpose) m <- t(m)
        cmp <- comparisonFixture(m)
        before <- serialize(cmp, NULL)
        lapply(list(c("s", "s"), c("s", "t"),
                           c("s", NA_character_), rep(NA_character_, 2)), function(other) {
            states <- if (transpose) stateMappings(cmp, other, "s") else
                stateMappings(cmp, "s", other)
            r <- stateStability(cmp, states)
            expect_identical(serialize(cmp, NULL), before)
            expect_identical(r$global$same_state_mass,
                             if (all(is.na(other))) 0 else
                                 if (identical(other, c("s", "s"))) 10 else 6)
            expect_identical(r$components$component_class,
                             if (transpose) "merge" else "split")
            expect_identical(r$components$assigned_mass_1,
                             r$global$assigned_mass_1)
            expectStateConservation(r)
            NULL
        })
        NULL
    })
    r <- stateResult(matrix(c(5L, 2L, 3L, 4L), 2), c("s", "t"), c("s", "t"))
    expect_identical(r$global$same_state_mass, 9)
    expect_identical(r$global$different_state_mass, 5)
    expect_identical(r$components$component_class, "many_to_many")
    expectStateConservation(r)
})

test_that("zero denominators and disconnected census cells stay visible", {
    r <- stateResult(matrix(c(3L, 0L, 0L, 0L), 2), c("s", "unused"),
                     c("s", NA_character_))
    expect_identical(r$cells$left$matched_mass, c(3, 0))
    expect_identical(r$cells$left$total_mass_stability, c(1, NA_real_))
    expect_identical(r$components$matched_mass, c(3, 0, 0))
    expect_identical(r$directional$total_estimable_cells, c(1L, 1L))
    expect_identical(r$directional$mean_cell_conditional_stability, c(1, 1))
    expectStateConservation(r)
    r <- stateResult(matrix(integer(), 0, 0), character(), character())
    expect_identical(nrow(r$cells$left), 0L)
    expect_identical(nrow(r$components), 0L)
    expect_identical(length(r$edges), 0L)
    expect_true(is.na(r$global$conditional_stability))
    expect_true(all(is.na(r$directional$mean_cell_total_mass_stability)))
    expectStateConservation(r)
})

test_that("supplied state types survive internal text comparison", {
    cmp <- comparisonFixture(diag(c(3L, 2L, 1L)))
    l <- factor(c("1", "01", NA), levels = c("unused", "01", "1"), ordered = TRUE)
    rr <- c(1L, 1L, NA_integer_)
    states <- stateMappings(cmp, l, rr)
    r <- stateStability(cmp, states)
    expect_identical(r$cells$left$state, l)
    expect_identical(r$cells$right$state, rr)
    expect_identical(S4Vectors::mcols(r$edges)$state_1, l)
    expect_identical(S4Vectors::mcols(r$edges)$state_2, rr)
    expect_identical(r$global$same_state_mass, 3)
    expect_identical(r$global$different_state_mass, 2)
    expect_identical(r$global$unresolved_label_mass, 1)
    text <- c("1", "01", NA_character_)
    r <- stateStability(cmp, stateMappings(cmp, text, rr))
    expect_identical(r$cells$left$state, text)
    expect_identical(S4Vectors::mcols(r$edges)$state_1, text)
    # Different factor codes for the same labels must not alter equality.
    r <- stateStability(cmp, stateMappings(cmp, l,
        factor(c("1", "01", NA), levels = c("1", "01"))))
    expect_identical(r$global$same_state_mass, 5)
})

test_that("ambiguity union counts each molecule once", {
    statuses <- c("assigned", "unassigned", "ambiguous")
    s1 <- rep(statuses, each = 3L)
    s2 <- rep(statuses, 3L)
    extra <- list(i = ifelse(s1 == "assigned", 1L, NA_integer_),
                  j = ifelse(s2 == "assigned", 1L, NA_integer_), s1 = s1, s2 = s2)
    r <- stateResult(matrix(2L), "s", "s", extra = extra)
    expect_identical(r$global$ambiguous_mass_1, 3)
    expect_identical(r$global$ambiguous_mass_2, 3)
    expect_identical(r$global$ambiguous_mass_union, 5)
    expect_identical(r$global$unmatched_mass_1, 2)
    expect_identical(r$global$assigned_mass_1, 5)
    expectStateConservation(r)
})

test_that("unavailable source evidence is reported as UNKNOWN and does not block the analysis", {
    cmp <- comparisonFixture()
    states <- stateMappings(cmp, c("s", "t"), c("s", "t"))
    r <- stateStability(cmp, states)
    report <- r$validation
    unavailable <- c("source.fingerprint_recomputation", "source.census_completeness",
                     "provenance.authenticity")
    expect_true(all(unavailable %in% report$check))
    expect_true(all(report$status[match(unavailable, report$check)] == "UNKNOWN"))
    expect_true(all(report$status[startsWith(report$check, "state.")] == "PASS"))
    expect_identical(r$global$same_state_mass, 5)
    bad <- cmp
    bad@cell_summary_1$assigned_mass[1] <- 1
    expect_error(stateStability(bad, states), "prerequisite|Validation")
    # A captured warning yields UNKNOWN, which must close a required gate.
    dominance <- SegStability:::.directionalDominance
    testthat::local_mocked_bindings(.directionalDominance = function(...) {
        warning("unavailable prerequisite")
        dominance(...)
    }, .package = "SegStability")
    expect_error(stateStability(cmp, states), "UNKNOWN|prerequisite")
})

test_that("required state alignment warnings also block analysis", {
    cmp <- comparisonFixture()
    states <- stateMappings(cmp, c("s", "t"), c("s", "t"))
    align <- SegStability:::.stateAlign
    testthat::local_mocked_bindings(.stateAlign = function(...) {
        warning("alignment evidence unavailable")
        align(...)
    }, .package = "SegStability")
    expect_error(stateStability(cmp, states), "UNKNOWN.*alignment|alignment.*UNKNOWN")
})

test_that("State analysis rejects incomplete dominance and component evidence", {
    cmp <- comparisonFixture()
    states <- stateMappings(cmp, c("s", "t"), c("s", "t"))
    bad <- cmp
    e <- S4Vectors::mcols(bad@edges)
    flags <- c("dominant_1", "dominant_2", "unique_dominant_1",
               "unique_dominant_2", "reciprocal_dominant")
    e[flags] <- rep(list(rep(FALSE, nrow(e))), length(flags))
    S4Vectors::mcols(bad@edges) <- e
    bad@cell_summary_1$dominance_count[] <- 0L
    bad@cell_summary_2$dominance_count[] <- 0L
    expect_true(methods::validObject(bad, test = TRUE))
    expect_error(stateStability(bad, states), "dominance")
    bad <- cmp
    bad@cell_summary_1$component_id[] <- 1L
    bad@cell_summary_2$component_id[] <- 1L
    bad@components <- S4Vectors::DataFrame(component_id = 1L,
        n_segmentation_1 = 2L, n_segmentation_2 = 2L, component_class = "many_to_many")
    expect_true(methods::validObject(bad, test = TRUE))
    expect_error(stateStability(bad, states), "connected components")
})

test_that("equal-cell and mass-weighted summaries each use an explicit set of cells", {
    r <- stateResult(diag(c(7L, 1L)), c("s", "t"), c("s", "s"))
    expect_identical(r$directional$total_mass_stability, c(7 / 8, 7 / 8))
    expect_identical(r$directional$conditional_stability, c(7 / 8, 7 / 8))
    expect_identical(r$directional$mean_cell_total_mass_stability, c(.5, .5))
    expect_identical(r$directional$mean_cell_conditional_stability, c(.5, .5))
    r <- stateResult(diag(c(7L, 1L)), c("s", NA_character_), c("s", "s"))
    expect_identical(r$directional$mean_cell_total_mass_stability, c(.5, .5))
    expect_identical(r$directional$mean_cell_conditional_stability, c(1, 1))
    expect_identical(r$directional$conditional_estimable_cells, c(1L, 1L))
    expect_identical(r$directional$endpoint_unavailable_cells, c(1L, 0L))
})

test_that("reordering cells or categories leaves the results unchanged", {
    m <- matrix(c(5L, 2L, 3L, 4L), 2)
    r <- stateResult(m, c("s", "t"), c("s", "t"))
    renamed <- stateResult(m, c("zebra", "alpha"), c("zebra", "alpha"),
                           ids1 = c("new1", "new2"), ids2 = c("other1", "other2"))
    permuted <- stateResult(m[2:1, 2:1], c("t", "s"), c("t", "s"),
                            ids1 = c("x2", "x1"), ids2 = c("a2", "a1"))
    expect_identical(r$global, renamed$global)
    expect_identical(r$global, permuted$global)
    fields <- setdiff(colnames(r$cells$left), c("cell_id", "state"))
    expect_identical(r$cells$left[, fields], permuted$cells$left[2:1, fields])
    cmp <- comparisonFixture()
    r <- stateStability(cmp, list(left = c(x1 = "", x2 = "NA"),
                                 right = c(a1 = "", a2 = NA_character_)))
    expect_identical(r$global$same_state_mass, 3)
    expect_identical(r$global$unresolved_label_mass, 2)
})

test_that("when one census is empty, the other side's assigned but unmatched cells are kept", {
    extra <- list(i = c(1L, 1L), j = rep(NA_integer_, 2),
                  s1 = rep("assigned", 2), s2 = rep("unassigned", 2))
    r <- stateResult(matrix(integer(), 2, 0), c("s", NA_character_), character(),
                     extra = extra)
    expect_identical(r$global$unmatched_mass_1, 2)
    expect_identical(r$global$assigned_mass_2, 0)
    expect_identical(r$components$assigned_mass_1, c(2, 0))
    expect_identical(r$components$assigned_mass_2, c(0, 0))
    expect_true(all(is.na(r$components$conditional_stability)))
    expect_identical(r$cells$left$total_mass_stability, c(0, NA_real_))
    expectStateConservation(r)
})

test_that("state mappings reject malformed identities shapes and values", {
    cmp <- comparisonFixture()
    valid <- stateMappings(cmp, c("s", "t"), c("s", "t"))
    expect_error(stateStability(list(), valid), "SegmentationComparison|prerequisite")
    expect_error(stateStability(cmp, S4Vectors::SimpleList(valid)), "named list")
    lapply(list(NULL, unname(valid), valid[1], c(valid, list(extra = valid[[1]])),
                     stats::setNames(valid, c("left", "left"))), function(bad) {
        expect_error(stateStability(cmp, bad))
        NULL
    })
    badtables <- list(valid$left[1, ], valid$left[c(1, 1), ],
        S4Vectors::DataFrame(cell_id = c("x1", "unknown"), state = c("s", "t")),
        S4Vectors::DataFrame(cell_id = c("x1", NA_character_), state = c("s", "t")),
        S4Vectors::DataFrame(cell_id = c("x1", ""), state = c("s", "t")),
        S4Vectors::DataFrame(cell_id = 1:2, state = c("s", "t")),
        S4Vectors::DataFrame(cell_id = c("x1", "x2"), wrong = c("s", "t")))
    lapply(badtables, function(table) {
        bad <- valid
        bad$left <- table
        expect_error(stateStability(cmp, bad))
        NULL
    })
    lapply(list(c(1, 2), c(TRUE, NA), list("s", "t"), as.Date(c("2020-01-01",
        "2020-01-02")), c(1 + 0i, 2 + 0i), as.raw(1:2), matrix(c("s", "t"))), function(value) {
        bad <- valid
        bad$left <- stats::setNames(value, c("x1", "x2"))
        expect_error(stateStability(cmp, bad))
        NULL
    })
})

test_that("typed IDs are lossless, and vector names never change an ID's type", {
    families <- list(1:2, S4Vectors::as.LLint(c("9007199254740992", "9007199254740993")))
    if (requireNamespace("bit64", quietly = TRUE)) {
        families[[3]] <- bit64::as.integer64(c("9007199254740992", "9007199254740993"))
    }
    lapply(families, function(ids) {
        cmp <- comparisonFixture(ids1 = ids, ids2 = rev(ids))
        states <- stateMappings(cmp, c("s", "t"), c("s", "t"))
        states$left <- states$left[2:1, ]
        r <- stateStability(cmp, states)
        expect_identical(r$cells$left$cell_id, ids)
        expect_identical(r$cells$left$state, c("s", "t"))
        states$left <- stats::setNames(c("s", "t"), as.character(ids))
        expect_error(stateStability(cmp, states), "character|family|typed")
        NULL
    })
})

test_that("outputs follow the comparison's order and never modify or rematch it", {
    cmp <- comparisonFixture(matrix(c(3L, 1L, 2L, 4L), 2))
    before <- serialize(cmp, NULL)
    states <- list(right = c(a2 = "t", a1 = "s"), left = c(x2 = "t", x1 = "s"))
    r <- stateStability(cmp, states)
    expect_identical(names(r), c("global", "directional", "cells", "edges",
                                "components", "validation"))
    expect_s4_class(r, "SimpleList")
    expect_identical(names(r$cells), c("left", "right"))
    expect_identical(r$directional$segmentation, c("left", "right"))
    expect_identical(S4Vectors::from(r$edges), S4Vectors::from(correspondenceEdges(cmp)))
    expect_identical(S4Vectors::mcols(r$edges)[, colnames(S4Vectors::mcols(cmp@edges))],
                     S4Vectors::mcols(cmp@edges))
    expect_identical(serialize(cmp, NULL), before)
    expect_identical(stateStability(cmp, rev(states)), r)
    path <- tempfile(fileext = ".rds")
    on.exit(unlink(path))
    saveRDS(r, path)
    expect_identical(readRDS(path), r)
    # Equal run-local cell spellings do not create cross-run correspondence.
    sameIds <- comparisonFixture(matrix(c(0L, 3L, 2L, 0L), 2),
                            ids1 = c("a", "b"), ids2 = c("a", "b"))
    r <- stateStability(sameIds, list(left = c(a = "s", b = "t"),
                                      right = c(a = "s", b = "t")))
    expect_identical(r$global$same_state_mass, 0)
    expect_identical(r$global$different_state_mass, 5)
    testthat::local_mocked_bindings(.sharedPairs = function(...) stop("rematch"),
        .aggregatePairs = function(...) stop("rematch"), .package = "SegStability")
    expect_no_error(stateStability(cmp, states))
})
