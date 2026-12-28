# Assisted-by: OpenAI Codex
test_that("the geometry API and exact overlap quantities are explicit", {
    skip_if_not_installed("sf")
    expect_identical(names(formals(compareGeometry)),
                     c("comparison", "geometry", "coordinate_info"))
    cmp <- comparisonFixture(matrix(3L, 1, 1))
    box <- topologyBox(0, 2, 0, 2)
    others <- list(box, topologyBox(3, 5, 0, 2), topologyBox(1, 3, 0, 2),
                   topologyBox(0, 1, 0, 1))
    expected <- list(c(4, 4, 4, 4, 1, 1, 1, 1),
        c(4, 4, 0, 8, 0, 0, 0, 0), c(4, 4, 2, 6, 1/3, .5, .5, .5),
        c(4, 1, 1, 4, .25, .4, .25, 1))
    metrics <- c("area_1", "area_2", "intersection_area", "union_area",
                 "iou", "dice", "overlap_fraction_1", "overlap_fraction_2")
    Map(function(other, target) {
        g <- geometryFixture(cmp, list(box), list(other))
        before <- serialize(list(cmp, g), NULL)
        result <- runGeometry(cmp, g)
        expect_identical(names(result), c("pairs", "matching", "cells", "edges",
            "components", "summary", "validation", "coordinate_info"))
        expect_equal(as.numeric(unlist(as.list(result$pairs[1, metrics]))), target)
        expect_identical(serialize(list(cmp, g), NULL), before)
        expect_identical(result$components, componentSummary(cmp))
        NULL
    }, others, expected)
})

test_that("geometry-only matches cross original components without changing them", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(diag(2L, 2))
    a <- topologyBox(0, 1, 0, 1)
    b <- topologyBox(2, 3, 0, 1)
    g <- geometryFixture(cmp, list(a, b), list(b, a))
    before <- serialize(cmp, NULL)
    out <- runGeometry(cmp, g)
    expect_identical(nrow(out$pairs), 4L)
    expect_identical(out$matching$edge_index, c(NA_integer_, NA_integer_))
    expect_true(all(out$matching$component_id_1 != out$matching$component_id_2))
    expect_identical(out$matching$cell_index_1, 1:2)
    expect_identical(out$matching$cell_index_2, 2:1)
    expect_identical(out$components, cmp@components)
    expect_identical(serialize(cmp, NULL), before)
    original <- S4Vectors::mcols(cmp@edges)
    annotated <- S4Vectors::mcols(out$edges)
    lapply(colnames(original), function(nm) {
        expect_identical(annotated[[nm]], original[[nm]])
        NULL
    })
    expect_identical(S4Vectors::from(out$edges), S4Vectors::from(cmp@edges))
    expect_identical(S4Vectors::to(out$edges), S4Vectors::to(cmp@edges))
    expect_identical(S4Vectors::nLnode(out$edges), S4Vectors::nLnode(cmp@edges))
    expect_identical(S4Vectors::nRnode(out$edges), S4Vectors::nRnode(cmp@edges))
})
