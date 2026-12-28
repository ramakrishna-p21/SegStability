# Assisted-by: Claude Code (Anthropic)
#' Glossary of SegStability terms
#'
#' Plain-language definitions of the terms used in SegStability help pages and
#' the vignette. They follow the package's scientific specification.
#' SegStability
#' describes how results change between segmentations. It does not decide which
#' segmentation is correct.
#'
#' @section Inputs:
#' \describe{
#'   \item{Molecule universe}{The fixed set of detected molecules for one
#'     specimen or region of interest. Each molecule has one exact, opaque ID
#'     that is never inferred from row order. Every segmentation being compared
#'     must use the same universe.}
#'   \item{Segmentation, partition}{A segmentation is one way of drawing cells
#'     around the molecules. A partition
#'     ([SegmentationPartition-class])
#'     is one segmentation's record: its cell census plus a status for every
#'     molecule.}
#'   \item{Cell census}{The complete list of cells a segmentation defines,
#'     including cells with no assigned molecules.}
#'   \item{Assignment status}{Each molecule is `assigned` (exactly one cell),
#'     `unassigned` (no cell) or `ambiguous` (more than one possible cell).
#'     These three are never merged, and ambiguous molecules are never placed
#'     in the nearest cell.}
#'   \item{Ambiguity evidence}{The recorded candidate cells (or candidate
#'     count) for an ambiguous molecule.}
#'   \item{Provenance}{Where each input came from. Provenance that was not
#'     supplied stays unknown; it is never guessed.}
#' }
#'
#' @section Correspondence between two segmentations:
#' \describe{
#'   \item{Correspondence edge}{A link between one cell of the first
#'     segmentation and one cell of the second that share at least one
#'     uniquely assigned molecule.}
#'   \item{Shared-molecule weight}{The whole number of molecules assigned to
#'     both cells of an edge.}
#'   \item{Assigned, matched and unmatched mass}{A cell's assigned mass is
#'     the number of molecules uniquely assigned to it. Its matched mass is the
#'     part of that shared with some cell of the other segmentation. Its
#'     unmatched mass is the rest. Assigned mass is counted from each
#'     segmentation on its own, not from the edges.}
#'   \item{Directional fraction}{An edge weight divided by the assigned mass
#'     of one endpoint. Each edge has two fractions, one per direction.}
#'   \item{Dominance, dominance tie}{A cell's dominant partner is the cell it
#'     shares the most molecules with. If several partners share that maximum
#'     they are all kept as a tie, and none is chosen.}
#'   \item{Reciprocal dominance}{Two cells that are each other's unique
#'     dominant partner.}
#'   \item{Connected component}{A group of cells linked, directly or through
#'     other cells, by correspondence edges.}
#'   \item{Isolate}{A cell with no correspondence edge.}
#'   \item{Connected-component class}{The shape of one connected component,
#'     from edges alone: `one_to_one` (one cell on each side), `split` (one
#'     first-side cell facing several), `merge` (several facing one second-side
#'     cell), `many_to_many`, or `unmatched` (an isolate). These describe
#'     graph shape, not biological division or fusion.}
#'   \item{Reciprocal anchor, reciprocal-anchor topology}{A reciprocal anchor is
#'     a reciprocally dominant pair of cells that also meets the spatial
#'     eligibility rules of
#'     [anchorTopology()].
#'     Its topology class is a different, optional classification that counts
#'     how many anchors dominate each endpoint: `one_to_one_like`,
#'     `split_like`, `merge_like` or `complex`. It describes dominance
#'     relationships, not verified error, and is not the connected-component
#'     class.}
#' }
#'
#' @section Cell states and support:
#' \describe{
#'   \item{Resolved and unresolved state}{A cell state is resolved when a label
#'     was supplied. A missing label is unresolved. Shared molecules on an
#'     unresolved cell are counted as unresolved, never as disagreement.}
#'   \item{Directional support}{Keeping only edges whose directional fraction
#'     is at least a threshold, computed separately for each direction.}
#'   \item{Support sensitivity}{How retained shared mass and state agreement
#'     change as that threshold rises. The original graph, assigned masses,
#'     dominance and census are not changed by filtering.}
#'   \item{Non-estimable quantity}{A ratio whose denominator is zero, for
#'     example a cell with no assigned molecules. It is reported as missing,
#'     not as zero or as perfect agreement.}
#' }
#'
#' @section Other evidence:
#' \describe{
#'   \item{Replicate agreement}{Agreement between repeated runs of a stochastic
#'     segmentation, found by matching molecule IDs. Run-local cell names are
#'     never matched, even when they are spelled alike.}
#'   \item{Geometry qualification}{The checks that cell outlines and their
#'     coordinate declaration (units, origin, axes, registration) are
#'     comparable before spatial functions use them. Geometry is never
#'     repaired, clipped or transformed.}
#' }
#'
#' @return No value. This page is documentation only.
#' @name segStabilityGlossary
#' @seealso
#' [SegStability-package],
#' [compareSegmentations()],
#' [stateStability()],
#' [supportSensitivity()]
#' @md
#' @examples
#' ## The glossary is documentation only; open it with ?segStabilityGlossary.
#' topic <- help("segStabilityGlossary", package = "SegStability")
#' length(topic)
NULL
