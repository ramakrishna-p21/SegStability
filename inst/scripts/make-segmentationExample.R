# Assisted-by: OpenAI Codex
# Assisted-by: Claude Code (Anthropic)
## Regenerate data/segmentationExample.rda with Rscript and an output path.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
    stop("Supply the path to segmentationExample.rda")
}

ids <- sprintf("m%02d", seq_len(24L))
firstCell <- c(rep("a1", 4L), rep("a2", 6L), rep("a3", 3L),
                rep("a4", 3L), rep("a5", 4L), "a1", NA, NA, NA)
secondCell <- c(rep("b1", 4L), rep("b2", 3L), rep("b3", 3L),
                 rep("b4", 6L), rep("b5", 2L), rep("b6", 2L),
                 NA, "b1", "b2", NA)
firstStatus <- c(rep("assigned", 21L), "unassigned", "ambiguous",
                  "unassigned")
secondStatus <- c(rep("assigned", 20L), "unassigned", "assigned",
                   "assigned", "unassigned")

# Bioconductor-native containers: DataFrame tables in SimpleLists. The
# ambiguity entry for the second side is an explicit NULL; states stay in a
# base list because stateStability() reads that wrapper.
DF <- S4Vectors::DataFrame
SL <- S4Vectors::SimpleList
ambiguity <- SL(first = SL(
    evidence = DF(molecule_id = "m23", candidate_count = 2L,
                  candidate_ids_known = TRUE),
    candidates = DF(molecule_id = c("m23", "m23"),
                    cell_id = c("a1", "a2"))),
    second = NULL)
stopifnot(identical(names(ambiguity), c("first", "second")))

firstCells <- c(paste0("a", 1:5), "a0")
secondCells <- c(paste0("b", 1:6), "b0")
firstState <- c("s1", "s2", "s3", "s3", "s4", NA_character_)
secondState <- c("s1", "s2", "s5", "s3", "s4", NA_character_, NA_character_)

segmentationExample <- SL(
    molecules = DF(
        molecule_id = ids,
        feature_id = rep(c("gA", "gB", "gC"), length.out = length(ids)),
        x = as.numeric(rep(seq_len(6L), each = 4L)),
        y = as.numeric(rep(seq_len(4L), times = 6L))),
    cells = SL(first = DF(cell_id = firstCells),
               second = DF(cell_id = secondCells)),
    assignments = SL(
        first = DF(molecule_id = ids, status = firstStatus,
                   cell_id = firstCell),
        second = DF(molecule_id = ids, status = secondStatus,
                    cell_id = secondCell)),
    ambiguity = ambiguity,
    states = list(
        first = DF(cell_id = c("a1", "a2", "a3", "a4", "a5", "a0"),
                   state = firstState),
        second = DF(cell_id = c(paste0("b", 1:6), "b0"),
                    state = secondState)))

save(segmentationExample, file = args[[1L]], compress = "xz", version = 2L)
