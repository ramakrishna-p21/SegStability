validationRow <- function(x, check) x[x$check == check, , drop = FALSE]

validationDefect <- function(x) any(x$status == "FAIL" & x$severity == "error")
