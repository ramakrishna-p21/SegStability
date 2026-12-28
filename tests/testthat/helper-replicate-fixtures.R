# Assisted-by: OpenAI Codex
replicateSet <- function(assignments = list(run_a = c(1L, 1L, 2L, 2L),
                                       run_b = c(1L, 1L, 2L, 2L)),
                     cellIds = NULL, moleculeIds = NULL,
                     censusOrders = NULL, moleculeOrders = NULL,
                     run_metadata = NULL) {
    n <- length(assignments[[1L]])
    if (is.null(moleculeIds)) moleculeIds <- paste0("m", seq_len(n))
    if (!n) moleculeIds <- character()
    molecules <- S4Vectors::DataFrame(molecule_id = moleculeIds,
                                      feature_id = rep("g", n))
    runs <- lapply(seq_along(assignments), function(i) {
        a <- assignments[[i]]
        nm <- names(assignments)[i]
        ids <- if (is.null(cellIds)) {
            paste0(nm, "_cell", seq_len(max(c(0L, a)) + 1L))
        } else cellIds[[i]]
        census <- if (is.null(censusOrders)) seq_along(ids) else censusOrders[[i]]
        order <- if (is.null(moleculeOrders)) seq_len(n) else moleculeOrders[[i]]
        position <- a
        position[a <= 0L] <- 1L
        values <- ids[position]
        if (any(a <= 0L)) values[a <= 0L] <- NA
        status <- ifelse(a > 0L, "assigned",
                          ifelse(a == 0L, "unassigned", "ambiguous"))
        status <- as.character(status)
        metadata <- if (is.null(run_metadata)) S4Vectors::SimpleList() else {
            run_metadata[[i]]
        }
        SegmentationPartition(molecules, nm,
            S4Vectors::DataFrame(cell_id = ids[census]),
            moleculeIds[order], status[order], values[order],
            run_metadata = metadata)
    })
    names(runs) <- names(assignments)
    SegmentationSet(molecules, runs, "specimen")
}

# Independent tiny reference calculation: enumerate molecule pairs, not contingency margins.
pairEnumerationARI <- function(left, right) {
    joint <- which(left > 0L & right > 0L)
    if (length(joint) < 2L) return(NA_real_)
    pairs <- utils::combn(joint, 2L)
    sameLeft <- left[pairs[1L, ]] == left[pairs[2L, ]]
    sameRight <- right[pairs[1L, ]] == right[pairs[2L, ]]
    a <- sum(sameLeft & sameRight)
    b <- sum(sameLeft & !sameRight)
    c <- sum(!sameLeft & sameRight)
    d <- sum(!sameLeft & !sameRight)
    denominator <- (a + b) * (b + d) + (a + c) * (c + d)
    if (denominator == 0) NA_real_ else 2 * (a * d - b * c) / denominator
}

replicateLLint <- function(x) methods::as(as.character(x), "LLint")
