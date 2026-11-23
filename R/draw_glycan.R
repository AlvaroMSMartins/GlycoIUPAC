#' Draw a Glycan Candidate from composition_to_iupac function
#'
#' @description Visualizes a specific glycan candidate using the glydraw package.
#'
#' @param candidate_table A dataframe output from composition_to_iupac.
#' @param candidate_rank Integer. Which candidate to draw. Defaults to 1L.
#' @param linkage Logical. Show or hide linkages. Defaults to FALSE.
#' @param orientation Character. "H" for horizontal, "V" for vertical. Defaults to "H".
#'
#' @return A plot of the glycan.
#' @export
#' @examples
#' \dontrun{
#' res <- composition_to_iupac("H5N4S2F1")
#' draw_glycan_candidate(res, candidate_rank = 1)
#' }

draw_glycan_candidate <- function(candidate_table,
                                  candidate_rank = 1L,    # specify candidate rank
                                  linkage        = FALSE, # show or hide linkages
                                  orientation    = "left"    # one of "left", "right", "up", or "down"
) {

  if (!requireNamespace("glydraw", quietly = TRUE)) {
    stop("Package 'glydraw' is required for drawing. Install glycoverse/glydraw first.")
  }
  x <- candidate_table$iupac_condensed[candidate_rank]

  glydraw::draw_cartoon(x,
                        show_linkage = linkage,
                        orient = orientation)

}


