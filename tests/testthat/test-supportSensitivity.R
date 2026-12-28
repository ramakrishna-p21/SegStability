# Assisted-by: OpenAI Codex
test_that("supportSensitivity has the documented arguments and defaults, and lists results direction by direction", {
    expect_identical(names(formals(supportSensitivity)),
                     c("comparison", "thresholds", "direction", "states"))
    cmp <- comparisonFixture()
    out <- supportSensitivity(cmp)
    expect_s4_class(out, "DataFrame")
    expect_identical(out$direction, rep(c("left", "right"), each = 6L))
    expect_identical(out$threshold, rep(c(0, .01, .025, .05, .1, .2), 2L))
    expect_identical(out$retained_edges, rep(2L, 12L))
    expect_identical(out$retained_mass, rep(5, 12L))
    expect_true(all(is.na(out$resolved_mass)))
    expect_true(all(is.na(out$unresolved_label_mass)))
    expect_true(all(is.na(out$conditional_estimable_cells)))
    expect_identical(supportSensitivity(cmp, c(.5, 0, 1), "right")$threshold,
                     c(.5, 0, 1))
    report <- S4Vectors::metadata(out)$validation
    expect_true(all(report$status[startsWith(report$check, "support.")] == "PASS"))
    expect_identical(report$status[report$check == "source.fingerprint_recomputation"],
                     "UNKNOWN")
    expect_identical(report$status[report$check == "source.census_completeness"], "UNKNOWN")
})

test_that("choosing edges by each direction's fraction keeps each side's own denominators", {
    extra <- list(i = 1L, j = NA_integer_, s1 = "assigned", s2 = "unassigned")
    cmp <- comparisonFixture(matrix(c(6L, 4L), 1L), extra = extra)
    before <- cmp
    out <- supportSensitivity(cmp, c(0, 4/11, 4/11 + 1e-12, 1),
                              states = stateMappings(cmp, "s", c("s", "t")))
    expect_identical(out$retained_edges, c(2L, 2L, 1L, 0L, rep(2L, 4L)))
    expect_identical(out$retained_mass, c(10, 10, 6, 0, rep(10, 4)))
    expect_identical(out$assigned_mass, c(rep(11, 4), rep(10, 4)))
    expect_identical(out$unmatched_mass, c(rep(1, 4), rep(0, 4)))
    expect_identical(out$retained_mass_fraction[3], .6)
    expect_identical(out$total_mass_stability[3], 6/11)
    expect_identical(out$conditional_stability[3], 1)
    expect_identical(out$cells[[3]]$left$assigned_mass, 11)
    expect_identical(out$cells[[3]]$left$matched_mass, 10)
    expect_identical(out$cells[[3]]$left$selected_retained_mass, 6)
    expect_identical(out$cells[[3]]$left$selected_retained_assigned_fraction, 6/11)
    expect_identical(cmp, before)
    lapply(seq_len(nrow(out)), function(i) {
        expectSupportConservation(out, i, cmp)
        NULL
    })
})

test_that("cell states never change the structural support results", {
    cmp <- comparisonFixture(matrix(c(5L, 2L, 1L, 3L, 0L, 0L), 2L),
                        ids1 = c("x", "z"), ids2 = c("a", "b", "empty"))
    capture <- new.env(parent = emptyenv())
    capture$masks <- list()
    real <- .supportCellTables
    testthat::local_mocked_bindings(.supportCellTables = function(
        comparison, weight, keep, labels, ...) {
        capture$masks[[length(capture$masks) + 1L]] <- keep
        real(comparison, weight, keep, labels, ...)
    })
    a <- supportSensitivity(cmp, c(.7, 0, 1, .2))
    b <- supportSensitivity(cmp, c(.7, 0, 1, .2),
        states = stateMappings(cmp, c("s", NA_character_), c("s", "t", "u")))
    masks <- capture$masks
    expect_identical(masks[seq_len(nrow(a))], masks[nrow(a) + seq_len(nrow(b))])
    stateFields <- c("resolved_mass", "same_state_mass", "different_state_mass",
                      "unresolved_label_mass", "conditional_stability",
                      "same_state_fraction_of_matched_mass", "total_mass_stability",
                      "endpoint_unavailable_cells", "total_estimable_cells",
                      "total_nonestimable_cells", "conditional_estimable_cells",
                      "conditional_nonestimable_cells", "mean_cell_total_mass_stability",
                      "mean_cell_conditional_stability")
    scalar <- setdiff(colnames(a), c("states_supplied", stateFields, "cells", "components"))
    # State mapping adds required validation rows, not structural evidence.
    structuralA <- a[, scalar]
    structuralB <- b[, scalar]
    S4Vectors::metadata(structuralA) <- list()
    S4Vectors::metadata(structuralB) <- list()
    expect_identical(structuralA, structuralB)
    lapply(seq_len(nrow(a)), function(i) {
        lapply(1:2, function(side) {
            x <- a$cells[[i]][[side]]
            y <- b$cells[[i]][[side]]
            fields <- setdiff(colnames(x), c("state", paste0("selected_", stateFields)))
            expect_identical(x[, fields], y[, fields])
            NULL
        })
        fields <- setdiff(colnames(a$components[[i]]), c(
            paste0("selected_", stateFields),
            paste0("selected_", stateFields, "_1"),
            paste0("selected_", stateFields, "_2")))
        expect_identical(a$components[[i]][, fields], b$components[[i]][, fields])
        NULL
    })
})

test_that("full censuses and original component IDs survive edge removal", {
    cmp <- comparisonFixture(matrix(c(5L, 1L, 0L, 4L, 0L, 0L), 2L))
    out <- supportSensitivity(cmp, 1)
    lapply(seq_len(nrow(out)), function(i) {
        lapply(1:2, function(side) {
            original <- cellSummary(cmp, segmentationNames(cmp)[side])
            cells <- out$cells[[i]][[side]]
            expect_identical(cells[, colnames(original)], original)
            NULL
        })
        original <- componentSummary(cmp)
        expect_identical(out$components[[i]][, colnames(original)], original)
        expectSupportConservation(out, i, cmp)
        NULL
    })
    tied <- comparisonFixture(matrix(1L, 2L, 2L))
    before <- correspondenceEdges(tied)
    r <- supportSensitivity(tied, c(.5, .5 + 1e-12))
    expect_identical(r$retained_edges, c(4L, 0L, 4L, 0L))
    expect_identical(r$cells[[2]]$left$dominance_count, c(2L, 2L))
    expect_identical(r$components[[2]]$component_class, "many_to_many")
    expect_identical(correspondenceEdges(tied), before)
})

test_that("empty graphs and empty censuses are reported as not estimable", {
    lapply(list(c(0L, 0L), c(2L, 0L), c(0L, 2L), c(2L, 3L)), function(shape) {
        cmp <- comparisonFixture(matrix(0L, shape[1], shape[2]))
        out <- supportSensitivity(cmp, c(0, 1))
        expect_identical(out$retained_edges, rep(0L, 4L))
        expect_identical(out$retained_mass, rep(0, 4L))
        expect_true(all(is.na(out$retained_mass_fraction)))
        expect_true(all(is.na(out$retained_assigned_fraction)))
        lapply(seq_len(nrow(out)), function(i) {
            expectSupportConservation(out, i, cmp)
            NULL
        })
        maps <- stateMappings(cmp, rep("s", shape[1]), rep("s", shape[2]))
        r <- supportSensitivity(cmp, 1, states = maps)
        expect_identical(r$resolved_mass, c(0, 0))
        expect_true(all(is.na(r$conditional_stability)))
        expect_true(all(is.na(r$total_mass_stability)))
        NULL
    })
})

test_that("NULL labels differ from explicitly unresolved labels", {
    cmp <- comparisonFixture(matrix(c(6L, 4L), 1L))
    absent <- supportSensitivity(cmp, .5)
    unknown <- supportSensitivity(cmp, .5,
        states = stateMappings(cmp, "s", c(NA_character_, NA_character_)))
    expect_true(all(is.na(absent$unresolved_label_mass)))
    expect_identical(unknown$unresolved_label_mass, c(6, 10))
    expect_identical(unknown$resolved_mass, c(0, 0))
    expect_true(all(is.na(unknown$conditional_stability)))
    expect_identical(unknown$total_mass_stability, c(0, 0))
    values <- factor(c(NA, "s"), exclude = NULL)
    cmp <- comparisonFixture()
    r <- supportSensitivity(cmp, 0, states = stateMappings(cmp, values, values))
    expect_identical(r$unresolved_label_mass, c(3, 3))
    expect_identical(r$cells[[1]]$left$state, values)
    expect_identical(r$cells[[1]]$left$selected_endpoint_unavailable_cells, c(1L, 0L))
})

test_that("unmatched, assigned-only and ambiguous molecules never gain selected edges", {
    extra <- list(i = c(1L, NA_integer_, NA_integer_),
                  j = c(NA_integer_, 1L, NA_integer_),
                  s1 = c("assigned", "ambiguous", "ambiguous"),
                  s2 = c("ambiguous", "assigned", "ambiguous"))
    cmp <- comparisonFixture(matrix(0L, 2L, 2L), extra = extra)
    status <- assignmentSummary(cmp)
    out <- supportSensitivity(cmp, c(0, 1),
        states = stateMappings(cmp, c("s", "t"), c("s", "t")))
    expect_identical(out$assigned_mass, rep(1, 4L))
    expect_identical(out$unmatched_mass, rep(1, 4L))
    expect_identical(out$total_mass_stability, rep(0, 4L))
    expect_identical(out$zero_correspondence_cells, rep(2L, 4L))
    expect_identical(out$zero_molecule_cells, rep(1L, 4L))
    expect_identical(assignmentSummary(cmp), status)
    lapply(seq_len(nrow(out)), function(i) {
        expectSupportConservation(out, i, cmp)
        NULL
    })
})

# Input and prerequisite validation
test_that("support rejects invalid thresholds and directions without coercion", {
    cmp <- comparisonFixture()
    bad <- list(NULL, numeric(), TRUE, "0.1", NA_real_, NaN, Inf, -.1, 1.1,
                c(.1, .1), matrix(.1), factor("0.1"), structure(.1, class = "custom"))
    lapply(bad, function(x) {
        expect_error(supportSensitivity(cmp, x), "threshold|prerequisite")
        NULL
    })
    lapply(list("", "LEFT", "unknown", NA_character_, 1L,
                   c("left", "right"), character(), factor("left")), function(x) {
        expect_error(supportSensitivity(cmp, direction = x), "direction|prerequisite")
        NULL
    })
    expect_identical(supportSensitivity(cmp, c(0L, 1L))$threshold, c(0, 1, 0, 1))
    expect_error(supportSensitivity(list()), "Comparison|comparison|prerequisite")
    expect_error(supportSensitivity(cmp, states = list()), "state|mapping|prerequisite")
})

test_that("a corrupted comparison blocks the support calculation", {
    cmp <- comparisonFixture()
    lapply(c("weight", "fraction_1", "fraction_2", "dominant_1",
                    "unique_dominant_2", "reciprocal_dominant"), function(field) {
        bad <- cmp
        e <- S4Vectors::mcols(bad@edges)
        e[[field]][1] <- if (is.logical(e[[field]])) !e[[field]][1] else -1
        S4Vectors::mcols(bad@edges) <- e
        expect_error(supportSensitivity(bad), "prerequisite")
        NULL
    })
    bad <- cmp
    bad@cell_summary_1$assigned_mass[1] <- 100
    expect_error(supportSensitivity(bad), "prerequisite")
    bad <- cmp
    e <- S4Vectors::mcols(bad@edges)
    e$duplicate <- e$weight
    colnames(e)[ncol(e)] <- "weight"
    S4Vectors::mcols(bad@edges) <- e
    expect_error(supportSensitivity(bad), "column|prerequisite")
})

test_that("Unknown required dominance evidence blocks support analysis", {
    cmp <- comparisonFixture()
    real <- .directionalDominance
    testthat::local_mocked_bindings(.directionalDominance = function(...) {
        warning("Unavailable required dominance evidence")
        real(...)
    })
    expect_error(supportSensitivity(cmp), "UNKNOWN")
})

test_that("support does not rematch molecules or call stateStability", {
    cmp <- comparisonFixture()
    maps <- stateMappings(cmp, c("s", "t"), c("s", "t"))
    testthat::local_mocked_bindings(
        .sharedPairs = function(...) stop("Molecule rematching forbidden"),
        stateStability = function(...) stop("Nested stateStability forbidden"))
    expect_identical(supportSensitivity(cmp, states = maps)$retained_mass, rep(5, 12L))
})
