#' Convert Glycan Composition to IUPAC Condensed Format
#'
#' @description Takes a glycan composition string and filters a database to find
#' and rank potential structural candidates based on matching motifs.
#'
#' @param composition A character string representing the glycan composition (e.g., "H5N4S2F1").
#' @param db A dataframe containing glycan database information. Defaults to \code{glydb::glydb_data}.
#' @param glycan_type Character string specifying the class. Options: "N", "O-GalNAc", "O-GlcNAc", "O-Man", "O-Fuc", "O-Glc". Defaults to "N".
#' @param species Character string specifying the species. Defaults to "Homo sapiens".
#' @param required_motifs Optional character vector of required MS2-supported motifs.
#' @param preferred_motifs Optional character vector of preferred motifs for scoring.
#' @param forbidden_motifs Optional character vector of forbidden motifs.
#' @param core_fucose Logical or NA. Filter for core fucose presence.
#' @param bisecting_glcnac Logical or NA. Filter for bisecting GlcNAc.
#' @param lacdinac Logical or NA. Filter for LacDiNAc.
#' @param ignore_linkages Logical. If TRUE, motif matching ignores specific linkages. Defaults to FALSE.
#' @param max_candidates Integer. Maximum number of candidates to return. Defaults to 100L.
#' @param keep_unfiltered Logical. If TRUE, retains candidates that fail motif filters but flags them with warnings. Defaults to FALSE.
#'
#' @return A dataframe containing ranked glycan candidates from glycosmos database, IUPAC strings, and motif scores.
#'
#' @export
#' @examples
#' \dontrun{
#' res <- composition_to_iupac("H5HN4S2F1")
#' head(res)
#' }

# ==============================================================================
# MAIN FUNCTION
# ==============================================================================

composition_to_iupac <- function(
    composition,
    db = glydb::glydb_data,   # Added explicit database injection
    glycan_type = "N",        # Chose between "N";"O-GalNAc";"O-GlcNAc";"O-Man";"O-Fuc";"O-Glc"
    species = "Homo sapiens",

    # MS2-supported motif filters
    required_motifs  = NULL,
    preferred_motifs = NULL,
    forbidden_motifs = NULL,

    # Optional feature-style filters
    core_fucose      = NA,
    bisecting_glcnac = NA,
    lacdinac         = NA,

    # Motif matching behaviour
    ignore_linkages = FALSE,

    # Database behaviour
    max_candidates  = 100L,
    keep_unfiltered = FALSE
) {

  # 1. Parse composition from glycan ID
  comp <- parse_composition(composition)


  # 2. Parse rules and motifs
  motif_rules <- parse_motif_rules(
    core_fucose, bisecting_glcnac, lacdinac,
    required_motifs, preferred_motifs, forbidden_motifs
  )

  # 3. Filter Database by Composition & Species
  db_match <- filter_db_by_composition(db, comp, glycan_type, species)
  if (nrow(db_match) == 0) return(empty_glycan_result(composition, glycan_type))

  # 4. Score, Filter, and Rank Candidates
  scored_cands <- score_and_filter_candidates(
    db_match, motif_rules, ignore_linkages, max_candidates, keep_unfiltered
  )
  if (nrow(scored_cands) == 0) return(.empty_glycan_result(composition, glycan_type))

  # 5. Build Final Output
  out_df <- format_glycan_output(scored_cands, composition, glycan_type, keep_unfiltered)

  return(out_df)
}

run_test <- print("This version is older")

