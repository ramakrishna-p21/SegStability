data("segmentationExample", package = "SegStability")
d <- segmentationExample
a <- d$assignments
first <- SegmentationPartition(d$molecules, "first", d$cells$first,
    a$first$molecule_id, a$first$status, a$first$cell_id,
    ambiguity = d$ambiguity$first)
second <- SegmentationPartition(d$molecules, "second", d$cells$second,
    a$second$molecule_id, a$second$status, a$second$cell_id)
ss <- SegmentationSet(d$molecules, list(first = first, second = second),
    specimen_id = "synthetic-example")
cmp <- compareSegmentations(ss, "first", "second")
