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
    stringsAsFactors         = FALSE
  )
}

#' @noRd
parse_motif_rules <- function(core_fuc, bisect_glcnac, lacdinac, req, pref, forb) {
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

  neu5Ac_total <- get_comp(comp, "Neu5Ac") + get_comp(comp, "a23neu5Ac") + get_comp(comp, "a26neu5Ac")

  has_comp_indices <- !is.null(db$comp_hex) && !is.null(db$comp_hexNAc) &&
    !is.null(db$comp_fuc) && !is.null(db$comp_neu5Ac) &&
    !is.null(db$comp_neu5Gc)

  if (has_comp_indices) {
    # Step 2a: Vectorized integer index comparison (single subset at the end)
    keep <- keep &
      !is.na(db$comp_hex)    & (db$comp_hex    == get_comp(comp, "Hex")) &
      !is.na(db$comp_hexNAc) & (db$comp_hexNAc == get_comp(comp, "HexNAc")) &
      !is.na(db$comp_fuc)    & (db$comp_fuc    == get_comp(comp, "Fuc")) &
      !is.na(db$comp_neu5Ac) & (db$comp_neu5Ac == neu5Ac_total) &
      !is.na(db$comp_neu5Gc) & (db$comp_neu5Gc == get_comp(comp, "Neu5Gc"))

    # Apply linkage-specific filters only when explicitly requested (> 0)
    a23_val <- get_comp(comp, "a23neu5Ac")
    if (!is.null(db$comp_a23neu5Ac) && a23_val > 0) {
      keep <- keep & !is.na(db$comp_a23neu5Ac) & (db$comp_a23neu5Ac == a23_val)
    }

    a26_val <- get_comp(comp, "a26neu5Ac")
    if (!is.null(db$comp_a26neu5Ac) && a26_val > 0) {
      keep <- keep & !is.na(db$comp_a26neu5Ac) & (db$comp_a26neu5Ac == a26_val)
    }

    return(db[keep, , drop = FALSE])
  }

  # Step 2b: Progressive fallback using glyrepr::count_mono() on pre-filtered indices only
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

  db[idx, , drop = FALSE]
}

#' @noRd
get_motif_matrix <- function(glycans, motifs, ignore_linkages) {
  if (is.null(motifs) || length(motifs) == 0L || length(glycans) == 0L) return(NULL)

  # Direct vectorized call avoids PSOCK worker startup overhead and respects user plans
  mat <- as.matrix(glymotif::have_motifs(glycans, motifs, ignore_linkages = ignore_linkages))
  if (is.null(colnames(mat))) {
    colnames(mat) <- if (!is.null(names(motifs))) names(motifs) else motifs
  }
  mat
}

#' @noRd
score_and_filter_candidates <- function(db_match, rules, ignore_links, max_cands, keep_unfiltered) {
  n_in <- nrow(db_match)
  if (n_in == 0L) return(db_match)

  strs <- db_match$glycan_structure
  req  <- rules$required
  pref <- rules$preferred
  forb <- rules$forbidden

  if (!isTRUE(keep_unfiltered)) {
    # 1. Filter by required and forbidden motifs FIRST to prune candidates early
    hard_motifs <- unique(c(req, forb))
    hard_mat <- get_motif_matrix(strs, hard_motifs, ignore_links)

    keep <- rep(TRUE, n_in)
    if (!is.null(req)) {
      req_sub <- hard_mat[, req, drop = FALSE]
      keep <- keep & (rowSums(req_sub) == length(req))
    }
    if (!is.null(forb)) {
      forb_sub <- hard_mat[, forb, drop = FALSE]
      keep <- keep & (rowSums(forb_sub) == 0L)
    }

    if (!any(keep)) return(db_match[0L, , drop = FALSE])

    strs     <- strs[keep]
    db_match <- db_match[keep, , drop = FALSE]
    if (!is.null(hard_mat)) hard_mat <- hard_mat[keep, , drop = FALSE]

    # 2. Evaluate preferred motifs ONLY on surviving candidates (reusing any already-scanned motifs)
    pref_mat <- NULL
    if (!is.null(pref)) {
      missing_pref <- setdiff(pref, colnames(hard_mat))
      extra_pref   <- get_motif_matrix(strs, missing_pref, ignore_links)
      combined     <- cbind(hard_mat, extra_pref)
      pref_mat     <- combined[, pref, drop = FALSE]
    }
    req_mat  <- if (!is.null(req)) hard_mat[, req, drop = FALSE] else NULL
    forb_mat <- NULL
  } else {
    # Single combined scan across all unique rule motifs when keeping unfiltered rows
    all_motifs <- unique(c(req, pref, forb))
    all_mat    <- get_motif_matrix(strs, all_motifs, ignore_links)

    req_mat  <- if (!is.null(req))  all_mat[, req,  drop = FALSE] else NULL
    pref_mat <- if (!is.null(pref)) all_mat[, pref, drop = FALSE] else NULL
    forb_mat <- if (!is.null(forb)) all_mat[, forb, drop = FALSE] else NULL
  }

  # 3. Rank candidates and truncate to max_cands BEFORE expensive default-motif & count_motif scans
  motif_score <- if (!is.null(pref_mat)) rowSums(pref_mat) else rep(0, length(strs))
  db_conf     <- suppressWarnings(as.numeric(db_match$confidence))
  db_conf[is.na(db_conf)] <- 0

  ranking <- order(-motif_score, -db_conf, as.character(strs))
  if (length(ranking) > max_cands) {
    ranking <- ranking[seq_len(max_cands)]
  }

  top_strs <- strs[ranking]
  top_db   <- db_match[ranking, , drop = FALSE]

  # 4. Run default motif detection and LacDiNAc counting ONLY on the final <= max_cands structures
  key_mat <- as.matrix(glymotif::have_motifs(top_strs, rules$defaults, ignore_linkages = ignore_links))
  if (is.null(colnames(key_mat))) colnames(key_mat) <- names(rules$defaults)

  lacdinac_n <- glymotif::count_motif(top_strs, rules$defaults["lacdinac"], ignore_linkages = ignore_links)

  collapse_hits <- function(mat) {
    if (is.null(mat)) return(rep("", length(ranking)))
    sub_mat <- mat[ranking, , drop = FALSE]
    cnames  <- colnames(sub_mat)
    vapply(seq_len(nrow(sub_mat)), function(i) {
      paste(cnames[sub_mat[i, ]], collapse = "; ")
    }, character(1L))
  }

  miss_req <- if (isTRUE(keep_unfiltered) && !is.null(req_mat)) {
    rowSums(req_mat[ranking, , drop = FALSE]) < ncol(req_mat)
  } else {
    rep(FALSE, length(ranking))
  }

  has_forb <- if (isTRUE(keep_unfiltered) && !is.null(forb_mat)) {
    rowSums(forb_mat[ranking, , drop = FALSE]) > 0L
  } else {
    rep(FALSE, length(ranking))
  }

  data.frame(
    iupac        = as.character(top_strs),
    glytoucan_ac = top_db$glytoucan_ac,
    species      = top_db$species,
    db_conf      = db_conf[ranking],
    motif_score  = motif_score[ranking],
    core_fuc     = key_mat[, "core_fucose"],
    bisect       = key_mat[, "bisecting_glcnac"],
    lacdinac     = key_mat[, "lacdinac"],
    lacdinac_n   = lacdinac_n,
    req_hits     = collapse_hits(req_mat),
    pref_hits    = collapse_hits(pref_mat),
    miss_req     = miss_req,
    has_forb     = has_forb,
    stringsAsFactors = FALSE
  )
}

#' @noRd
format_glycan_output <- function(cands, composition, glycan_type, keep_unfiltered) {
  n <- nrow(cands)

  confirmed <- rep("database structure from glydb", n)
  if (any(cands$core_fuc)) {
    idx <- which(cands$core_fuc)
    confirmed[idx] <- paste0(confirmed[idx], "; core fucose motif detected")
  }
  if (any(cands$bisect)) {
    idx <- which(cands$bisect)
    confirmed[idx] <- paste0(confirmed[idx], "; bisecting GlcNAc motif detected")
  }
  if (any(cands$lacdinac_n > 0L)) {
    idx <- which(cands$lacdinac_n > 0L)
    confirmed[idx] <- paste0(confirmed[idx], "; ", cands$lacdinac_n[idx], " LacDiNAc motif(s) detected")
  }
  if (any(nzchar(cands$req_hits))) {
    idx <- which(nzchar(cands$req_hits))
    confirmed[idx] <- paste0(confirmed[idx], "; required motif(s): ", cands$req_hits[idx])
  }

  assumed <- rep("", n)
  if (any(nzchar(cands$pref_hits))) {
    idx <- which(nzchar(cands$pref_hits))
    assumed[idx] <- paste0("preferred motif(s) matched: ", cands$pref_hits[idx])
  }

  base_warn <- "Candidate retrieved from glydb; absence of a database hit does not prove absence of a valid biological structure."
  warns <- rep(base_warn, n)
  if (any(cands$miss_req)) {
    idx <- which(cands$miss_req)
    warns[idx] <- paste("Candidate does not satisfy all required motifs.", warns[idx], sep = "; ")
  }
  if (any(cands$has_forb)) {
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
