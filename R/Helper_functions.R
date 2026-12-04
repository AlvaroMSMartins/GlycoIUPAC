# R/Helper_functions.R

#' @noRd
empty_glycan_result <- function(composition, glycan_type) {
  data.frame(
    composition              = composition,
    candidate_rank           = NA_integer_,
    glycan_class             = glycan_type,
    structural_isomer        = NA_character_,
    iupac_condensed          = NA_character_,
    core_fucose              = NA,
    antenna_fucose           = NA,
    terminal_fucose_position = NA_character_,
    bisecting_glcnac         = NA,
    antenna_count            = NA_integer_,
    lacdinac_count           = NA_integer_,
    sialyl_linkage           = NA_character_,
    features_confirmed       = NA_character_,
    features_assumed         = NA_character_,
    warnings                 = NA_character_,
    glytoucan_ac             = NA_character_,
    species                  = NA_character_,
    glydb_confidence         = NA_real_,
    db_match_status          = "None",
    motif_score              = NA_real_,
    topology_rank            = NA_integer_,
    topology_probability     = NA_real_,
    topology_status          = NA_character_,
    topology_iupac           = NA_character_,
    ambiguity                = "unresolved",
    stringsAsFactors         = FALSE
  )
}

#' @noRd
parse_motif_rules <- function(core_fuc, bisect_glcnac, lacdinac, req, pref, forb,
                              sialyl_lewis = NA) {
  feat_req  <- character()
  feat_forb <- character()

  if (isTRUE(core_fuc)) {
    feat_req <- c(feat_req, .DEFAULT_MOTIFS["core_fucose"])
  } else if (identical(core_fuc, FALSE)) {
    feat_forb <- c(feat_forb, .DEFAULT_MOTIFS["core_fucose"])
  }

  if (isTRUE(bisect_glcnac)) {
    feat_req <- c(feat_req, .DEFAULT_MOTIFS["bisecting_glcnac"])
  } else if (identical(bisect_glcnac, FALSE)) {
    feat_forb <- c(feat_forb, .DEFAULT_MOTIFS["bisecting_glcnac"])
  }

  if (isTRUE(lacdinac)) {
    feat_req <- c(feat_req, .DEFAULT_MOTIFS["lacdinac"])
  } else if (identical(lacdinac, FALSE)) {
    feat_forb <- c(feat_forb, .DEFAULT_MOTIFS["lacdinac"])
  }

  if (isTRUE(sialyl_lewis)) {
    feat_req <- c(feat_req, .DEFAULT_MOTIFS["sialyl_lewis"])
  } else if (identical(sialyl_lewis, FALSE)) {
    feat_forb <- c(feat_forb, .DEFAULT_MOTIFS["sialyl_lewis"])
  }

  clean_vec <- function(x) {
    if (is.null(x)) return(NULL)
    x <- unique(x[nzchar(x)])
    if (length(x) > 0L) x else NULL
  }

  list(
    required  = clean_vec(c(req, unname(feat_req))),
    preferred = clean_vec(pref),
    forbidden = clean_vec(c(forb, unname(feat_forb))),
    defaults  = .DEFAULT_MOTIFS
  )
}

#' @noRd
filter_db_by_composition <- function(db, comp, glycan_type, species) {
  n <- nrow(db)
  if (n == 0L) return(db)

  keep <- rep(TRUE, n)

  # Step 1: Build single logical mask for glycan_type and species
  if (!is.null(glycan_type)) {
    gt_col <- db$glycan_type
    keep <- keep & !is.na(gt_col) & (as.character(gt_col) == glycan_type)
    if (!any(keep)) return(db[0L, , drop = FALSE])
  }

  if (!is.null(species)) {
    sp_col <- db$species
    sp_u <- unique(sp_col[keep])
    valid_sp <- sp_u[!is.na(sp_u) & grepl(species, as.character(sp_u), fixed = TRUE)]
    keep <- keep & (sp_col %in% valid_sp)
    if (!any(keep)) return(db[0L, , drop = FALSE])
  }

  # Helper to safely extract composition counts without NA propagation
  get_comp <- function(x, nm) {
    val <- unname(x[nm])
    if (is.na(val)) 0 else val
  }

  # Count non-overlapping fixed-substring hits per string (NA-safe)
  count_fixed <- function(x, pattern) {
    hits <- gregexpr(pattern, x, fixed = TRUE)
    vapply(hits, function(p) sum(p > 0L), integer(1L))
  }

  n_a23 <- get_comp(comp, "a23neu5Ac")
  n_a26 <- get_comp(comp, "a26neu5Ac")
  neu5Ac_total <- get_comp(comp, "Neu5Ac") + n_a23 + n_a26

  # Step 2a: Monosaccharide counts using glyrepr::count_mono() on pre-filtered indices only
  idx <- which(keep)
  strs <- db$glycan_structure

  mono_targets <- c(
    Hex    = get_comp(comp, "Hex"),
    HexNAc = get_comp(comp, "HexNAc"),
    Fuc    = get_comp(comp, "Fuc"),
    Neu5Ac = neu5Ac_total,
    Neu5Gc = get_comp(comp, "Neu5Gc")
  )

  for (mono in names(mono_targets)) {
    if (length(idx) == 0L) break
    counts <- glyrepr::count_mono(strs[idx], mono)
    idx <- idx[!is.na(counts) & (counts == mono_targets[[mono]])]
  }

  # Step 2c: compositions carry no substituents (sulfate, phosphate,
  # O-acetyl, ...), and count_mono() ignores them, so e.g. Gal3S would
  # otherwise pass as Gal. A structure with a substituent is a different
  # composition.
  if (length(idx) > 0L) {
    s   <- strs[idx]
    idx <- idx[as.character(glyrepr::remove_substituents(s)) == as.character(s)]
  }

  # Step 2b: Sialic acid linkages (a2-3 / a2-6), on the survivors only.
  # The total Neu5Ac count has already been matched exactly above, so requiring
  # "at least" n_a23 and n_a26 is enough:
  #   - if every Neu5Ac in `comp` has a linkage, this forces an exact match;
  #   - plain "Neu5Ac" with no linkage can still be on either linkage (or a2-8).
  link_targets <- c(a23neu5Ac = n_a23, a26neu5Ac = n_a26)
  link_targets <- link_targets[link_targets > 0]

  if (length(link_targets) > 0L && length(idx) > 0L) {
    iupac <- as.character(strs[idx])
    for (nm in names(link_targets)) {
      if (length(idx) == 0L) break
      counts <- count_fixed(iupac, .MOTIF_NAMES[[nm]])
      ok     <- !is.na(counts) & (counts >= link_targets[[nm]])
      idx    <- idx[ok]
      iupac  <- iupac[ok]
    }
  }

  db[idx, , drop = FALSE]
}

#' Parse motif strings before glymotif sees them
#'
#' glymotif parses character motifs with glyparse::auto_parse(), whose format
#' detection costs several minutes the first time it runs in a session. The
#' motifs here are IUPAC-condensed, so the direct parser gives the same result
#' at once. Anything it can't parse (e.g. GGM motif names) is passed on as is.
#' @noRd
.as_motif_structures <- function(motifs) {
  if (!is.character(motifs) || !length(motifs)) return(motifs)
  key <- paste(names(motifs), motifs, sep = "\r", collapse = "\n")
  hit <- .motif_cache[[key]]
  if (!is.null(hit)) return(hit)
  out <- tryCatch({
    s <- glyparse::parse_iupac_condensed(unname(motifs))
    if (anyNA(s)) motifs else {
      names(s) <- if (is.null(names(motifs))) motifs else names(motifs)
      s
    }
  }, error = function(e) motifs)
  assign(key, out, envir = .motif_cache)
  out
}
.motif_cache <- new.env(parent = emptyenv())

#' @noRd
get_motif_matrix <- function(glycans, motifs, ignore_linkages) {
  if (is.null(motifs) || length(motifs) == 0L || length(glycans) == 0L) return(NULL)

  # Direct vectorized call avoids PSOCK worker startup overhead and respects user plans
  mat <- as.matrix(glymotif::have_motifs(glycans, .as_motif_structures(motifs),
                                         ignore_linkages = ignore_linkages))
  if (is.null(colnames(mat))) {
    colnames(mat) <- if (!is.null(names(motifs))) names(motifs) else motifs
  }
  mat
}


#' @noRd
format_glycan_output <- function(cands, composition, glycan_type, keep_unfiltered) {
  n <- nrow(cands)

  confirmed <- rep("database structure from glydb", n)
  if (any(cands$core_fuc, na.rm = TRUE)) {
    idx <- which(cands$core_fuc)
    confirmed[idx] <- paste0(confirmed[idx], "; core fucose motif detected")
  }
  if (any(cands$bisect, na.rm = TRUE)) {
    idx <- which(cands$bisect)
    confirmed[idx] <- paste0(confirmed[idx], "; bisecting GlcNAc motif detected")
  }
  if (any(cands$lacdinac_n > 0L, na.rm = TRUE)) {
    idx <- which(cands$lacdinac_n > 0L)
    confirmed[idx] <- paste0(confirmed[idx], "; ", cands$lacdinac_n[idx], " LacDiNAc motif(s) detected")
  }
  if (any(nzchar(cands$req_hits), na.rm = TRUE)) {
    idx <- which(nzchar(cands$req_hits))
    confirmed[idx] <- paste0(confirmed[idx], "; required motif(s): ", cands$req_hits[idx])
  }

  assumed <- rep("", n)
  if (any(nzchar(cands$pref_hits), na.rm = TRUE)) {
    idx <- which(nzchar(cands$pref_hits))
    assumed[idx] <- paste0("preferred motif(s) matched: ", cands$pref_hits[idx])
  }

  base_warn <- "Candidate retrieved from glydb; absence of a database hit does not prove absence of a valid biological structure."
  warns <- rep(base_warn, n)
  if (any(cands$miss_req, na.rm = TRUE)) {
    idx <- which(cands$miss_req)
    warns[idx] <- paste("Candidate does not satisfy all required motifs.", warns[idx], sep = "; ")
  }
  if (any(cands$has_forb, na.rm = TRUE)) {
    idx <- which(cands$has_forb)
    warns[idx] <- paste("Candidate contains at least one forbidden motif.", warns[idx], sep = "; ")
  }

  data.frame(
    composition              = composition,
    candidate_rank           = seq_len(n),
    glycan_class             = paste0("glydb ", glycan_type, "-glycan candidate"),
    structural_isomer        = "glydb_database_structure",
    iupac_condensed          = cands$iupac,
    core_fucose              = as.logical(cands$core_fuc),
    antenna_fucose           = NA,
    terminal_fucose_position = NA_character_,
    bisecting_glcnac         = as.logical(cands$bisect),
    antenna_count            = NA_integer_,
    lacdinac_count           = as.integer(cands$lacdinac_n),
    sialyl_linkage           = NA_character_,
    features_confirmed       = confirmed,
    features_assumed         = assumed,
    warnings                 = warns,
    glytoucan_ac             = cands$glytoucan_ac,
    species                  = cands$species,
    glydb_confidence         = cands$db_conf,
    db_match_status          = rep("composition_and_motif_match", n),
    motif_score              = cands$motif_score,
    stringsAsFactors         = FALSE
  )
}
