#' Small synthetic molecule assignments for two segmentations
#'
#' A 24-molecule example for learning the input contract. The data are entirely
#' synthetic and carry no biological interpretation. Both segmentations use the
#' same molecule IDs, with complete cell censuses that include an empty cell.
#' The first segmentation has one ambiguous molecule with two known candidate
#' cells. The tables also contain assigned and unassigned molecules, a split,
#' a merge, and cells with no correspondence.
#'
#' @format An [S4Vectors::SimpleList-class] with five entries:
#' \describe{
#'   \item{molecules}{A
#'     [S4Vectors::DataFrame-class]
#'     with molecule_id, feature_id and toy x/y coordinates. Row order defines
#'     the shared universe.}
#'   \item{cells}{A SimpleList named `first` and `second` of full
#'     cell-census DataFrames, each with cell_id. The censuses include the
#'     empty cells a0 and b0.}
#'   \item{assignments}{A SimpleList named `first` and `second` of
#'     DataFrames with molecule_id, status and cell_id. Every molecule appears
#'     once on each side; unresolved cell_id values are `NA_character_`.}
#'   \item{ambiguity}{A SimpleList named `first` and
#'     `second`. `first` is a SimpleList with `evidence` and
#'     `candidates` DataFrames keyed by molecule_id. `second` is an
#'     explicit `NULL`: no ambiguity evidence was supplied for that side.}
#'   \item{states}{A plain named list (the wrapper read by
#'     [stateStability()])
#'     of `first` and `second` DataFrames with cell_id and state, one row per
#'     census cell. A missing state (`NA_character_`) means an unresolved
#'     label.}
#' }
#' @details
#' Earlier development versions stored plain lists of `data.frame`s and named
#' state vectors. Look up a state with
#' `states$first$state[match("a1", states$first$cell_id)]`. The scientific
#' content is unchanged. See [segStabilityGlossary] for terms.
#' @usage data(segmentationExample)
#' @examples
#' data(segmentationExample)
#' names(segmentationExample)
#' table(segmentationExample$assignments$first$status)
#' segmentationExample$states$first
#' @seealso
#' [SegmentationPartition()],
#' [SegmentationSet()]
#' @md
"segmentationExample"
