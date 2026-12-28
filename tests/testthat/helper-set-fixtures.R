setFixture <- function(...) {
    run <- S4Vectors::SimpleList(seed = 7L, nested = S4Vectors::SimpleList(
        list(parameters = list(a = 1L, b = c("x", "y")))),
        table = S4Vectors::DataFrame(label = c("a", NA_character_)),
        unknown = NA_real_, bytes = as.raw(c(0, 255)))
    args <- list(molecules = moleculeFixture(),
        segmentations = list(native = partitionFixture(run_metadata = run),
            other = partitionFixture(name = "other",
                cells = S4Vectors::DataFrame(cell_id = c("c1", "extra")))),
        specimen_id = "specimen")
    changes <- list(...)
    args[names(changes)] <- changes
    do.call(SegmentationSet, args)
}
