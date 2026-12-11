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
#' @param lacdinac Logical or NA. Filter for LacDiNAc. In the evidence-limited
#'   annotation, `NA` writes an extra HexNAc that could be either GlcNAc or a
#'   LacDiNAc GalNAc as a floating `{HexNAc(?1-?)}`; `TRUE` requires at least
#'   one `GalNAc(b1-4)` (floating, or on the antennae when its sites are
#'   unique); `FALSE` makes every extra HexNAc a GlcNAc.
#' @param sialyl_lewis Logical or NA. Sialyl Lewis evidence (e.g. an MS2
#'   fragment), without telling SLeX from SLeA: a sialylated Gal with a fucose
#'   on the same GlcNAc (`Neu5Ac(a2-?)Gal(b1-?)[Fuc(a1-?)]GlcNAc`). `TRUE`
#'   keeps only database records with the motif, `FALSE` drops them; records
#'   with unknown linkages at that spot count as having it, but records whose
#'   only fucose is the core fucose or whose sialic acids are all a2-6 are
#'   dropped by `TRUE`. The evidence-limited annotation builds its core
#'   structure from every record (sialic acids and fucoses are stripped first
#'   anyway); there `TRUE` makes at least one fucose an antenna
#'   fucose and one sialic acid a2-3; a sialyl Lewis unit that can be placed
#'   is written `Neu5Ac(a2-3)Gal(b1-3/4)[Fuc(a1-3/4)]GlcNAc`. `FALSE` keeps
#'   fucoses off the GlcNAc of sialylated antennae.
#' @param ignore_linkages Logical. If TRUE, motif matching ignores specific linkages. Defaults to FALSE.
#' @param max_candidates Integer. Maximum number of candidates to return. Defaults to 100L.
#' @param keep_unfiltered Logical. If TRUE, retains candidates that fail motif filters but flags them with warnings. Defaults to FALSE.
#' @param rank_by Either `"topology"` (default) or `"record"`. With
#'   `"topology"`, database records are grouped by linkage-free topology (see
#'   [rank_topologies()]) and rows are ordered by topology probability, so the
#'   records of the most likely topology come first. Rows that break a
#'   required/forbidden motif rule still come last, and preferred-motif score
#'   still ranks before topology. `"record"` keeps the per-record ranking.
#' @param antennae `NULL` or a whole number: how many antennae the glycan has
#'   (e.g. from MS2). Used by the evidence-limited annotation. When `NULL`,
#'   antennae beyond the baseline (2, or one per sialic acid if more) are
#'   treated as unknown, so extra LacNAc units float.
#' @param resolution `"evidence"` (default) or `"database"`. With
#'   `"evidence"` (N-glycans only), the first row is an evidence-limited
#'   annotation: residues are placed only where your evidence (`core_fucose`,
#'   `bisecting_glcnac`, `antennae`, `Am`/`E` sialic acids) or a unique site
#'   puts them; every other residue is written as a floating `{...}` part. The
#'   core structure is the part shared by the database topologies, or, when no
#'   record matches, one built from N-glycan biosynthesis rules. The database
#'   records follow from row 2 (up to `max_candidates` of them). `"database"`
#'   returns the database records only.
#'
#' @return A dataframe containing ranked glycan candidates from the glydb database (GlyTouCan structures), IUPAC strings, and motif scores.
#'   With `resolution = "evidence"`, row 1 has `structural_isomer =
#'   "evidence_annotation"` and `db_match_status` `"database_consensus"` or
#'   `"biosynthesis_only"`.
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
#' res <- composition_to_iupac("H5N4S2F1")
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
    sialyl_lewis     = NA,

    # Motif matching behaviour
    ignore_linkages = FALSE,

    # Database behaviour
    max_candidates  = 100L,
    keep_unfiltered = FALSE,

    # Structural evidence beyond the composition
    antennae = NULL,

    # Ranking behaviour
    rank_by    = c("topology", "record"),
    resolution = c("evidence", "database")
) {
  rank_by    <- match.arg(rank_by)
  resolution <- match.arg(resolution)
  if (!is.null(antennae)) {
    if (!is.numeric(antennae) || length(antennae) != 1L || is.na(antennae) ||
        antennae < 0 || antennae != round(antennae)) {
      stop("`antennae` must be NULL or a single whole number.", call. = FALSE)
    }
    antennae <- as.integer(antennae)
  }

  # 1. Parse composition from glycan ID
  comp <- parse_composition(composition)

  # 2. Parse rules and motifs
  for (nm in c("core_fucose", "bisecting_glcnac", "lacdinac", "sialyl_lewis")) {
    v <- get(nm)
    if (!is.logical(v) || length(v) != 1L) {
      stop("`", nm, "` must be TRUE, FALSE or NA.", call. = FALSE)
    }
  }
  motif_rules <- parse_motif_rules(
    core_fucose, bisecting_glcnac, lacdinac,
    required_motifs, preferred_motifs, forbidden_motifs,
    sialyl_lewis = sialyl_lewis
  )

  # Evidence-limited annotation row (needs every candidate record).
  ev_input <- NULL   # evidence records when they differ from the listed ones
  with_evidence <- function(out_df, records, conf, ambiguity) {
    if (resolution != "evidence" || glycan_type != "N") return(out_df)
    if (!is.null(ev_input)) { records <- ev_input$records; conf <- ev_input$conf }
    ev <- evidence_annotation(records, conf, comp,
                              core_fucose = core_fucose,
                              bisecting_glcnac = bisecting_glcnac,
                              antennae = antennae,
                              lacdinac = lacdinac,
                              sialyl_lewis = sialyl_lewis)
    if (is.na(ev$iupac)) return(out_df)
    row <- .evidence_row(ev, composition, glycan_type, species, comp,
                         core_fucose, bisecting_glcnac, antennae, ambiguity,
                         lacdinac = lacdinac, sialyl_lewis = sialyl_lewis)
    if (is.null(out_df) || nrow(out_df) == 0L || all(is.na(out_df$iupac_condensed))) {
      return(row)
    }
    for (nm in setdiff(names(row), names(out_df))) out_df[[nm]] <- NA
    out <- rbind(row, out_df[, names(row), drop = FALSE])
    out$candidate_rank <- seq_len(nrow(out))
    rownames(out) <- NULL
    attr(out, "topologies") <- attr(out_df, "topologies")
    out
  }
  no_records <- function() {
    with_evidence(empty_glycan_result(composition, glycan_type),
                  character(), numeric(), "unresolved")
  }

  # 3. Filter Database by Composition & Species
  db_match <- filter_db_by_composition(db, comp, glycan_type, species)

  # Sialyl Lewis evidence. The evidence annotation strips sialic acids and
  # fucoses before building its core structure, so it uses every record that
  # passes the other rules: a record's own (unproven) sialic acid / fucose
  # placement says nothing against the skeleton. The listed records must be
  # able to carry the motif; glymotif can't check floating parts, so records
  # whose only fucoses are core fucoses, or whose sialic acids are all a2-6,
  # are dropped here.
  if (!is.na(sialyl_lewis) && nrow(db_match) > 0L) {
    if (resolution == "evidence" && glycan_type == "N") {
      rules_ev <- parse_motif_rules(core_fucose, bisecting_glcnac, lacdinac,
                                    required_motifs, preferred_motifs, forbidden_motifs)
      sc <- score_and_filter_candidates(db_match, rules_ev, ignore_linkages, Inf, FALSE)
      ok <- !((sc$miss_req %in% TRUE) | (sc$has_forb %in% TRUE))
      ev_input <- list(records = sc$iupac[ok], conf = sc$db_conf[ok])
    }
    if (isTRUE(sialyl_lewis)) {
      db_match <- db_match[.could_have_sialyl_lewis(db_match$glycan_structure), , drop = FALSE]
    }
  }
  if (nrow(db_match) == 0) return(no_records())

  # 4. Score, Filter, and Rank Candidates
  # Topology ranking and the evidence annotation need every candidate, so
  # truncation happens afterwards.
  need_all <- rank_by == "topology" || resolution == "evidence"
  scored_cands <- score_and_filter_candidates(
    db_match, motif_rules, ignore_linkages,
    if (need_all) Inf else max_candidates,
    keep_unfiltered
  )
  if (nrow(scored_cands) == 0) return(no_records())

  # 5. Build Final Output
  out_df <- format_glycan_output(scored_cands, composition, glycan_type, keep_unfiltered)
  viol <- (scored_cands$miss_req %in% TRUE) | (scored_cands$has_forb %in% TRUE)
  records <- out_df$iupac_condensed[!viol]
  conf    <- out_df$glydb_confidence[!viol]

  truncate <- function(df) {
    if (!is.null(max_candidates) && nrow(df) > max_candidates) {
      df <- df[seq_len(max_candidates), , drop = FALSE]
    }
    df$candidate_rank <- seq_len(nrow(df))
    rownames(df) <- NULL
    df
  }

  if (rank_by == "record") {
    return(with_evidence(truncate(out_df), records, conf, NA_character_))
  }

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

  ord <- order(viol, -out_df$motif_score,
               ifelse(is.na(out_df$topology_rank), Inf, out_df$topology_rank),
               seq_len(nrow(out_df)))
  out_df <- truncate(out_df[ord, , drop = FALSE])

  attr(out_df, "topologies") <- cbind(tt, topo$summary[rep(1L, nrow(tt)), , drop = FALSE],
                                      row.names = NULL)
  with_evidence(out_df, records, conf, topo$summary$ambiguity)
}
