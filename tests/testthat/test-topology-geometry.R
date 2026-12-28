# Assisted-by: OpenAI Codex
test_that("bounding boxes of whole polygons tell interior cells from touching, crossing and outside ones", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(matrix(3, 1, 1))
    shapes <- list(topologyBox(), topologyBox(0, 2), topologyBox(-1, 2), topologyBox(11, 12))
    lapply(seq_along(shapes), function(i) {
        g <- topologyGeometry(cmp)
        sf::st_geometry(g$left)[[1]] <- shapes[[i]]
        r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
        expect_identical(r$cells$left$strict_interior, i == 1L)
        expect_identical(nrow(r$anchors), as.integer(i == 1L))
        expect_identical(r$cells$left$geometry_status, "eligible")
        if (i > 1L) expect_identical(r$cells$left$selection_stratum,
                                     "reciprocal_noninterior")
        expectTopologyInputsUnchanged(cmp, g, anchorTopology(cmp, g, topologyWindow(), topologyInfo()))
        NULL
    })
    g <- topologyGeometry(cmp)
    sf::st_geometry(g$right)[[1]] <- topologyBox(1, 10)
    expect_identical(nrow(anchorTopology(cmp, g, topologyWindow(), topologyInfo())$anchors), 0L)
})

test_that("holes and every part of a multipolygon decide eligibility, and the geometry is not altered", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(matrix(3, 1, 1))
    g <- topologyGeometry(cmp)
    outer <- unclass(topologyBox(1, 5, 1, 5))[[1]]
    hole <- rbind(c(2, 2), c(2, 3), c(3, 3), c(3, 2), c(2, 2))
    sf::st_geometry(g$left)[[1]] <- sf::st_polygon(list(outer, hole))
    parts <- list(unclass(topologyBox()), unclass(topologyBox(6, 7)))
    sf::st_geometry(g$right)[[1]] <- sf::st_multipolygon(parts)
    expect_identical(anchorTopology(cmp, g, topologyWindow(), topologyInfo())$anchors$anchor_topology,
                     "one_to_one_like")
    parts[[2]] <- unclass(topologyBox(9, 11))
    sf::st_geometry(g$right)[[1]] <- sf::st_multipolygon(parts)
    expect_false(anchorTopology(cmp, g, topologyWindow(), topologyInfo())$cells$right$strict_interior)
    expectTopologyInputsUnchanged(cmp, g, anchorTopology(cmp, g, topologyWindow(), topologyInfo()))
})

test_that("invalid, empty, non-finite, zero-area and missing geometry are kept as separate labelled groups", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture(matrix(3, 1, 1))
    invalid <- sf::st_polygon(list(rbind(c(1, 1), c(3, 3), c(1, 3), c(3, 1), c(1, 1))))
    coords <- unclass(topologyBox())[[1]]
    coords[2, 1] <- Inf
    shapes <- list(invalid, sf::st_polygon(), sf::st_polygon(list(coords)),
        sf::st_polygon(list(rbind(c(1, 1), c(2, 1), c(3, 1), c(1, 1)))))
    lapply(shapes, function(shape) {
        g <- topologyGeometry(cmp)
        sf::st_geometry(g$left)[[1]] <- shape
        before <- serialize(g, NULL)
        r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
        expect_identical(r$cells$left$geometry_status, "ineligible")
        expect_false(r$cells$left$geometry_eligible)
        expect_identical(r$cells$left$selection_stratum, "reciprocal_geometry_ineligible")
        expect_identical(r$cells$right$selection_stratum, "reciprocal_geometry_ineligible")
        expect_identical(nrow(r$cells$left), 1L)
        expect_identical(length(r$edges), 1L)
        expect_identical(nrow(r$anchors), 0L)
        expect_identical(serialize(g, NULL), before)
        NULL
    })
    g <- topologyGeometry(cmp)
    sf::st_geometry(g$left)[[1]] <- invalid
    anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_false(sf::st_is_valid(g$left))
    lapply(list(NULL, g$left[integer(), ]), function(absent) {
        g$left <- absent
        # List replacement must retain the explicit NULL segmentation entry.
        if (!"left" %in% names(g)) g["left"] <- list(NULL)
        r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
        expect_identical(r$cells$left$geometry_status, "unavailable")
        expect_identical(r$cells$right$selection_stratum, "reciprocal_geometry_unavailable")
        expect_true(is.na(r$cells$left$strict_interior))
        expect_identical(nrow(r$cells$left), 1L)
        NULL
    })
})

test_that("ID type and declared CRS conflicts fail instead of being repaired", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture()
    g <- topologyGeometry(cmp)
    lapply(list(c("x1", "x1"), c("x1", "unknown"), 1:2, c("x1", NA)), function(ids) {
        bad <- g
        bad$left$cell_id <- ids
        expect_error(anchorTopology(cmp, bad, topologyWindow(), topologyInfo()), "Validation failed")
        NULL
    })
    bad <- g
    sf::st_geometry(bad$left)[[1]] <- sf::st_point(c(1, 1))
    expect_error(anchorTopology(cmp, bad, topologyWindow(), topologyInfo()), "Validation failed")
    expect_error(anchorTopology(cmp, unname(g), topologyWindow(), topologyInfo()), "geometry")
    expect_error(anchorTopology(cmp, g[1], topologyWindow(), topologyInfo()), "geometry")
    bad <- g
    sf::st_crs(bad$left) <- 4326
    before <- serialize(bad, NULL)
    info <- topologyInfo()
    info$crs <- "EPSG:4326"
    expect_error(anchorTopology(cmp, bad, topologyWindow(), info))
    expect_identical(serialize(bad, NULL), before)
    bad <- g
    sf::st_crs(bad$left) <- 3857
    expect_error(anchorTopology(cmp, bad, topologyWindow(), topologyInfo()), "prerequisite")
    info$crs <- "EPSG:3857"
    expect_error(anchorTopology(cmp, bad, topologyWindow(), info))
    sf::st_crs(bad$right) <- 3857
    expect_identical(nrow(anchorTopology(cmp, bad, topologyWindow(), info)$anchors), 2L)
})

test_that("unverified geometry cannot make a cell an anchor", {
    skip_if_not_installed("sf")
    cmp <- comparisonFixture()
    g <- topologyGeometry(cmp)
    local_mocked_bindings(st_is_valid = function(...) {
        warning("backend unavailable")
        "Valid Geometry"
    }, .package = "sf")
    r <- anchorTopology(cmp, g, topologyWindow(), topologyInfo())
    expect_identical(nrow(r$anchors), 0L)
    expect_identical(r$cells$left$geometry_status, rep("unchecked", 2))
    expect_true(all(is.na(r$cells$left$geometry_eligible)))
})

test_that("all supported ID types align exactly without numeric conversion", {
    skip_if_not_installed("sf")
    families <- list(c("01", "1"), 1:2,
        S4Vectors::as.LLint(c("9007199254740992", "9007199254740993")))
    if (requireNamespace("bit64", quietly = TRUE)) {
        families[[4]] <- bit64::as.integer64(c("9007199254740992", "9007199254740993"))
    }
    lapply(families, function(ids) {
        cmp <- comparisonFixture(ids1 = ids, ids2 = ids)
        g <- topologyGeometry(cmp)
        r <- anchorTopology(cmp, lapply(g, function(x) x[2:1, ]), topologyWindow(), topologyInfo())
        expect_identical(r$anchors$cell_id_1, ids)
        expect_identical(r$anchors$cell_id_2, ids)
        expect_identical(r$cells$left$cell_id, ids)
        # Same geometry, different run-local IDs; correspondence is molecule-based.
        other <- comparisonFixture(ids1 = ids, ids2 = ids[2:1])
        r2 <- anchorTopology(other, topologyGeometry(other), topologyWindow(), topologyInfo())
        expect_identical(r2$anchors$cell_id_2, ids[2:1])
        expect_identical(r2$anchors$anchor_topology, r$anchors$anchor_topology)
        NULL
    })
})

test_that("topology never repairs, transforms, clips, buffers or simplifies geometry", {
    skip_if_not_installed("sf")
    forbidden <- function(...) stop("Forbidden geometry alteration called")
    local_mocked_bindings(st_make_valid = forbidden, st_buffer = forbidden,
        st_intersection = forbidden, st_simplify = forbidden,
        st_transform = forbidden, .package = "sf")
    cmp <- comparisonFixture(matrix(c(60, 40), 1))
    g <- topologyGeometry(cmp)
    sf::st_geometry(g$left)[[1]] <- topologyBox(-1, 11)
    result <- expectTopologyInputsUnchanged(cmp, g, anchorTopology(cmp, g, topologyWindow(), topologyInfo()))
    expect_identical(nrow(result$anchors), 0L)
})
