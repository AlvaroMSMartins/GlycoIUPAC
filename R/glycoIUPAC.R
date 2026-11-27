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
#' @param rank_by Either `"topology"` (default) or `"record"`. With
#'   `"topology"`, database records are grouped by linkage-free topology (see
#'   [rank_topologies()]) and rows are ordered by topology probability, so the
#'   records of the most likely topology come first. Rows that break a
#'   required/forbidden motif rule still come last, and preferred-motif score
#'   still ranks before topology. `"record"` keeps the per-record ranking.
#'
#' @return A dataframe containing ranked glycan candidates from glycosmos database, IUPAC strings, and motif scores.
#'   With `rank_by = "topology"` it also has `topology_rank`,
#'   `topology_probability`, `topology_status` (`"defined"`; `"floating"` = a
#'   partially defined record assigned to its most likely topology; or
#'   `"unresolved"`), `topology_iupac` (the topology's representative
#'   structure) and the composition-level `ambiguity` label. The full topology
#'   table is attached as `attr(x, "topologies")`.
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
    keep_unfiltered = FALSE,

    # Ranking behaviour
    rank_by = c("topology", "record")
) {
  rank_by <- match.arg(rank_by)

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
  # Topology ranking needs every candidate, so it truncates afterwards.
  scored_cands <- score_and_filter_candidates(
    db_match, motif_rules, ignore_linkages,
    if (rank_by == "topology") Inf else max_candidates,
    keep_unfiltered
  )
  if (nrow(scored_cands) == 0) return(empty_glycan_result(composition, glycan_type))

  # 5. Build Final Output
  out_df <- format_glycan_output(scored_cands, composition, glycan_type, keep_unfiltered)
  if (rank_by == "record") return(out_df)

  # 6. Topology-level ranking
  topo <- summarise_topologies(
    structure(out_df$iupac_condensed, glytoucan_ac = out_df$glytoucan_ac),
    out_df$glydb_confidence,
    keep_sialyl_linkage = (comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]]) > 0
  )
  tt  <- topo$topologies
  idx <- match(topo$rows$topology_key, tt$topology_key)

  out_df$topology_rank        <- tt$topology_rank[idx]
  out_df$topology_probability <- tt$probability[idx]
  out_df$topology_status      <- topo$rows$topology_status
  out_df$topology_iupac       <- tt$representative_iupac[idx]
  out_df$ambiguity            <- topo$summary$ambiguity

  viol <- (scored_cands$miss_req %in% TRUE) | (scored_cands$has_forb %in% TRUE)
  ord  <- order(viol, -out_df$motif_score,
                ifelse(is.na(out_df$topology_rank), Inf, out_df$topology_rank),
                seq_len(nrow(out_df)))
  out_df <- out_df[ord, , drop = FALSE]
  if (!is.null(max_candidates) && nrow(out_df) > max_candidates) out_df <- out_df[seq_len(max_candidates), , drop = FALSE]
  out_df$candidate_rank <- seq_len(nrow(out_df))
  rownames(out_df) <- NULL

  attr(out_df, "topologies") <- cbind(tt, topo$summary[rep(1L, nrow(tt)), , drop = FALSE],
                                      row.names = NULL)
  out_df
}

