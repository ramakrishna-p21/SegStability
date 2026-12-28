# Assisted-by: OpenAI Codex
# Error-free floating expansions compare sums of the supplied binary doubles.
# A rounded scalar sum can conceal a real improvement smaller than its ULP.
.geometryExactAdd <- function(x, y) {
    out <- numeric()
    for (a in x) {
        total <- y + a
        recovered <- total - y
        error <- (y - (total - recovered)) + (a - recovered)
        if (error != 0) out <- c(out, error)
        y <- total
    }
    if (y != 0 || !length(out)) out <- c(out, y)
    out
}

.geometryExactSum <- function(x) {
    out <- 0
    for (value in x) out <- .geometryExactAdd(out, value)
    out
}

.geometryExactCompare <- function(x, y) {
    difference <- x
    for (value in y) difference <- .geometryExactAdd(difference, -value)
    sign(difference[length(difference)])
}

.geometryOptimum <- function(q, s, w) {
    if (!length(w)) return(integer())
    # Compact positional nodes, never scientific identifier conversion.
    q <- match(q, unique(q))
    s <- match(s, unique(s))
    n1 <- max(q)
    n2 <- max(s)
    selected <- rep(FALSE, length(w))
    repeat {
        distances <- vector("list", n1 + n2)
        previous <- rep(NA_integer_, n1 + n2)
        roots <- setdiff(seq_len(n1), q[selected])
        distances[roots] <- rep(list(0), length(roots))
        # Residual costs reverse selected edges; Bellman-Ford handles negatives.
        from <- ifelse(selected, n1 + s, q)
        to <- ifelse(selected, q, n1 + s)
        cost <- ifelse(selected, w, -w)
        for (iteration in seq_len(n1 + n2 - 1L)) {
            changed <- FALSE
            for (e in seq_along(w)) {
                if (is.null(distances[[from[e]]])) next
                candidate <- .geometryExactAdd(distances[[from[e]]], cost[e])
                old <- distances[[to[e]]]
                if (is.null(old) || .geometryExactCompare(candidate, old) < 0) {
                    distances[[to[e]]] <- candidate
                    previous[to[e]] <- e
                    changed <- TRUE
                }
            }
            if (!changed) break
        }
        terminals <- n1 + setdiff(seq_len(n2), s[selected])
        terminal <- NA_integer_
        best <- 0
        for (node in terminals) {
            value <- distances[[node]]
            if (!is.null(value) && .geometryExactCompare(value, best) < 0) {
                terminal <- node
                best <- value
            }
        }
        if (is.na(terminal)) break
        # A simple predecessor path visits at most n1 + n2 vertices.
        # Keep the original cycle limit even for a malformed predecessor chain.
        path <- integer(n1 + n2)
        lengthPath <- 0L
        node <- terminal
        while (!is.na(previous[node])) {
            e <- previous[node]
            if (lengthPath == length(path)) stop("Matching residual path cycle")
            lengthPath <- lengthPath + 1L
            path[lengthPath] <- e
            node <- from[e]
        }
        path <- path[seq_len(lengthPath)]
        selected[path] <- !selected[path]
    }
    which(selected)
}

.geometryMatchingComponent <- function(q, s, w) {
    optimum <- .geometryOptimum(q, s, w)
    objective <- .geometryExactSum(w[optimum])
    chosen <- integer(min(length(unique(q)), length(unique(s))))
    nChosen <- 0L
    current <- .geometryExactSum(integer())
    remaining <- seq_along(w)
    for (e in seq_along(w)) {
        if (.geometryExactCompare(current, objective) == 0) {
            break
        }
        if (!e %in% remaining) next
        available <- remaining[remaining > e & q[remaining] != q[e] &
            s[remaining] != s[e]]
        residual <- .geometryOptimum(q[available], s[available], w[available])
        candidate <- c(chosen[seq_len(nChosen)], e, available[residual])
        total <- .geometryExactSum(w[candidate])
        # Determinism requires EXACT equality of the unmodified objective.
        if (.geometryExactCompare(total, objective) == 0) {
            nChosen <- nChosen + 1L
            chosen[nChosen] <- e
            current <- .geometryExactAdd(current, w[e])
            remaining <- available
        } else {
            remaining <- remaining[remaining != e]
        }
    }
    chosen <- chosen[seq_len(nChosen)]
    if (.geometryExactCompare(.geometryExactSum(w[chosen]), objective) != 0) {
        stop("Exact optimal matching tie resolution failed")
    }
    chosen
}

.geometryMatching <- function(q, s, w) {
    if (!length(w)) return(integer())
    if (any(!is.finite(w) | w <= 0 | w > 1)) {
        stop("Matching requires finite positive IoU weights")
    }
    order <- order(q, s, method = "radix")
    q <- q[order]
    s <- s[order]
    w <- w[order]
    # Geometric components are computational partitions, not primary components.
    compactQ <- match(q, unique(q))
    compactS <- match(s, unique(s))
    groups <- .graphComponents(compactQ, compactS,
        max(compactQ), max(compactS))$side1[compactQ]
    positions <- split(seq_along(groups), groups)
    selected <- lapply(positions, function(index) {
        local <- .geometryMatchingComponent(q[index], s[index], w[index])
        index[local]
    })
    sort(order[unlist(selected, use.names = FALSE)])
}
