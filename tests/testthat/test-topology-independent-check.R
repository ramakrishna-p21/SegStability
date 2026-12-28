# Assisted-by: OpenAI Codex
test_that("reciprocal anchors reproduce the expected fan classifications", {
    skip_if_not_installed("sf")
    # Reference graph cases with independently derived expected values.
    cases <- list(identity = matrix(c(60, 0, 0, 40), 2),
        split = matrix(c(60, 40), 1), merge = matrix(c(60, 40), 2),
        complex = matrix(c(50, 20, 30, 0), 2), tied = matrix(50, 2, 2))
    expected <- list(c("one_to_one_like", "one_to_one_like"), "split_like",
                     "merge_like", "complex", character())
    Map(function(case, target) {
        r <- runTopology(case)
        expect_identical(r$anchors$anchor_topology, target)
        expect_type(S4Vectors::mcols(r$edges)$anchor_topology, "character")
        edgeData <- S4Vectors::mcols(r$edges)
        expect_identical(edgeData$anchor_topology[edgeData$interior_anchor], target)
        lapply(1:2, function(side) {
            expect_type(r$cells[[side]]$anchor_topology, "character")
            expect_identical(r$cells[[side]]$anchor_topology[r$cells[[side]]$interior_anchor],
                             target)
            NULL
        })
        NULL
    }, cases, expected)
    r <- runTopology(cases$complex)
    expect_identical(r$anchors$fan_out, 2L)
    expect_identical(r$anchors$fan_in, 2L)
    expect_identical(S4Vectors::mcols(r$edges)$anchor_topology,
                     c("complex", "undefined", "undefined"))
    expect_identical(runTopology(cases$tied)$cells[[1]]$selection_stratum,
                     rep("tied_dominance", 2))
    expect_identical(nrow(runTopology(matrix(c(50, 50), 1))$anchors), 0L)
})

test_that("interior fan contributors need not be reciprocal and never redefine dominance", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(matrix(c(60, 40), 1))
    g <- topologyGeometry(cmp)
    r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_identical(r$anchors$fan_out, 2L)
    sf::st_geometry(g$right)[[2]] <- topologyBox(0, 1)
    r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_identical(r$anchors$anchor_topology, "one_to_one_like")
    g$right <- g$right[1, ]
    r2 <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_identical(r2$anchors$anchor_topology, "one_to_one_like")
    expect_identical(r2$cells$right$geometry_status, c("eligible", "unavailable"))
    lapply(colnames(S4Vectors::mcols(correspondenceEdges(cmp))), function(field) {
        expect_identical(S4Vectors::mcols(r2$edges)[[field]],
                         S4Vectors::mcols(correspondenceEdges(cmp))[[field]])
        NULL
    })
    # The dominant edge is boundary-excluded; the lesser edge cannot become an anchor.
    g <- topologyGeometry(cmp)
    sf::st_geometry(g$right)[[1]] <- topologyBox(0, 1)
    expect_identical(nrow(anchorTopology(cmp, g, topologyWindow(), topologyInfo())$anchors), 0L)
})

test_that("relabeling cells and swapping the two sides keep the fan definitions", {
    skip_if_not_installed("sf")
    m <- matrix(c(60, 40), 1)
    r <- runTopology(m)
    relabeled <- runTopology(m, ids1 = "other", ids2 = c("z", "a"))
    expect_identical(relabeled$anchors$anchor_topology, r$anchors$anchor_topology)
    expect_identical(relabeled$anchors$fan_out, r$anchors$fan_out)
    expect_identical(relabeled$anchors$fan_in, r$anchors$fan_in)
    cmp <- comparisonFixture(t(m))
    reverse <- anchorTopology(cmp, topologyGeometry(cmp), topologyWindow(), topologyInfo())
    expect_identical(reverse$anchors$anchor_topology, "merge_like")
    expect_identical(reverse$anchors$fan_in, r$anchors$fan_out)
    expect_identical(reverse$anchors$fan_out, r$anchors$fan_in)
})
