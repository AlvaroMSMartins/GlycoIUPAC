# ---------------------------------------------------------------------------
# Motif scanning that survives glymotif's variant limit
# ---------------------------------------------------------------------------

# Structures already known to exceed glymotif's max_variants limit (per session).
# Later scans skip them straight away instead of paying for the failed
# expansion again. Keyed by ignore_linkages + IUPAC string.
.unresolved_cache <- new.env(parent = emptyenv())

# Number of "?" in an IUPAC string: a cheap measure of how unresolved it is.
.count_unknown_links <- function(x) {
  nchar(x) - nchar(gsub("?", "", x, fixed = TRUE))
}

.is_variant_limit_error <- function(e) {
  grepl("max_variants", conditionMessage(e), fixed = TRUE)
}

# Run `scan_fun(x)` (one row per structure, one column per motif) on all
# structures in as few calls as possible. If glymotif hits its variant limit,
# the batch is split in half until only the offending structures are left;
# their rows become NA and they are reported in `failed`. Any other error is
# re-thrown unchanged.
#' @noRd
.scan_motifs_safely <- function(x, motif_names, scan_fun, ignore_links) {
  n <- length(x)
  k <- length(motif_names)
  out    <- matrix(NA_real_, n, k, dimnames = list(NULL, motif_names))
  failed <- rep(FALSE, n)
  if (n == 0L || k == 0L) return(list(mat = out, failed = failed))

  keys <- paste0(isTRUE(ignore_links), "|", as.character(x))
  known_bad <- unlist(mget(keys, envir = .unresolved_cache,
                           ifnotfound = list(FALSE)), use.names = FALSE)
  failed[known_bad] <- TRUE

  run <- function(idx) {
    res <- tryCatch(scan_fun(x[idx]), error = function(e) e)

    if (inherits(res, "error")) {
      if (!.is_variant_limit_error(res)) stop(res)
      if (length(idx) == 1L) {
        failed[idx] <<- TRUE
        assign(keys[idx], TRUE, envir = .unresolved_cache)
        return(invisible(NULL))
      }
      half <- seq_len(length(idx) %/% 2L)
      run(idx[half])
      run(idx[-half])
      return(invisible(NULL))
    }

    res <- if (is.matrix(res) || is.data.frame(res)) {
      as.matrix(res)
    } else {
      matrix(res, nrow = length(idx), byrow = TRUE)
    }
    if (!is.null(colnames(res)) && all(motif_names %in% colnames(res))) {
      res <- res[, motif_names, drop = FALSE]
    }
    if (nrow(res) != length(idx) || ncol(res) != k) {
      stop("Motif scan returned a ", nrow(res), " x ", ncol(res),
           " result for ", length(idx), " structures and ", k, " motifs.",
           call. = FALSE)
    }
    out[idx, ] <<- res
    invisible(NULL)
  }

  # Best-defined structures first: the clean part of the batch then succeeds
  # in one call and the splitting only happens among the unresolved ones.
  todo <- which(!failed)
  if (length(todo) > 0L) {
    run(todo[order(.count_unknown_links(as.character(x[todo])))])
  }

  list(mat = out, failed = failed)
}

# ---------------------------------------------------------------------------
# Main helper
# ---------------------------------------------------------------------------

#' @noRd
score_and_filter_candidates <- function(db_match,
                                        rules,
                                        ignore_links,
                                        max_cands,
                                        keep_unfiltered,
                                        drop_unresolved = FALSE) {
  # --- Validate inputs -------------------------------------------------------
  if (is.null(max_cands)) max_cands <- Inf
  if (!is.numeric(max_cands) || length(max_cands) != 1L ||
      is.na(max_cands) || max_cands < 1) {
    stop("`max_cands` must be a single number >= 1, or NULL/Inf for no limit.",
         call. = FALSE)
  }
  max_cands <- floor(max_cands)

  default_names <- c("core_fucose", "bisecting_glcnac", "lacdinac")
  missing_defaults <- setdiff(default_names, names(rules$defaults))
  if (length(missing_defaults) > 0L) {
    stop("`rules$defaults` is missing: ", paste(missing_defaults, collapse = ", "),
         call. = FALSE)
  }

  empty_result <- function() {
    data.frame(
      iupac        = character(),
      glytoucan_ac = if (is.null(db_match$glytoucan_ac)) character() else db_match$glytoucan_ac[0L],
      species      = if (is.null(db_match$species))      character() else db_match$species[0L],
      db_conf      = numeric(),
      motif_score  = numeric(),
      core_fuc     = logical(),
      bisect       = logical(),
      lacdinac     = logical(),
      lacdinac_n   = integer(),
      req_hits     = character(),
      pref_hits    = character(),
      miss_req     = logical(),
      has_forb     = logical(),
      resolved     = logical(),
      stringsAsFactors = FALSE
    )
  }

  n_rows <- nrow(db_match)
  if (n_rows == 0L) return(empty_result())

  req  <- unique(rules$required)
  pref <- unique(rules$preferred)
  forb <- unique(rules$forbidden)

  # --- 1. Work on unique structures only ------------------------------------
  # The same structure can appear in several rows (accessions, species);
  # every motif scan runs once per structure and is mapped back to rows.
  strs  <- db_match$glycan_structure
  keys  <- as.character(strs)
  first <- !duplicated(keys)
  ustr  <- strs[first]
  ukeys <- keys[first]
  row_u <- match(keys, ukeys)
  n_u   <- length(ukeys)
  n_q_u <- .count_unknown_links(ukeys)

  rule_motifs <- unique(c(req, pref, forb))
  rule_mat <- matrix(NA, n_u, length(rule_motifs),
                     dimnames = list(NULL, rule_motifs))
  unres <- rep(FALSE, n_u)   # TRUE = hit the variant limit in some scan

  scan_rules <- function(motifs, u_idx) {
    if (length(motifs) == 0L || length(u_idx) == 0L) return(invisible(NULL))
    res <- .scan_motifs_safely(
      ustr[u_idx], motifs,
      function(x) get_motif_matrix(x, motifs, ignore_links),
      ignore_links
    )
    rule_mat[u_idx, motifs] <<- res$mat > 0
    unres[u_idx] <<- unres[u_idx] | res$failed
    invisible(NULL)
  }

  # --- 2. Rule motifs --------------------------------------------------------
  # Unresolved structures can't be checked, so they are kept (benefit of the
  # doubt), flagged, and ranked after resolved ones with the same evidence.
  alive_u <- rep(TRUE, n_u)
  if (isTRUE(keep_unfiltered)) {
    scan_rules(rule_motifs, seq_len(n_u))
  } else {
    hard <- unique(c(req, forb))
    scan_rules(hard, seq_len(n_u))
    if (length(req) > 0L) {
      has_all <- rowSums(rule_mat[, req, drop = FALSE]) == length(req)
      alive_u <- alive_u & (is.na(has_all) | has_all)
    }
    if (length(forb) > 0L) {
      has_none <- rowSums(rule_mat[, forb, drop = FALSE]) == 0
      alive_u <- alive_u & (is.na(has_none) | has_none)
    }
    if (isTRUE(drop_unresolved)) alive_u <- alive_u & !unres
    # Preferred motifs only on survivors, reusing anything already scanned
    scan_rules(setdiff(pref, hard), which(alive_u))
  }
  if (isTRUE(drop_unresolved)) alive_u <- alive_u & !unres
  if (!any(alive_u)) return(empty_result())

  # --- 3. Rank, then truncate BEFORE the default-motif scan ------------------
  miss_req_u <- if (length(req) > 0L) {
    rowSums(rule_mat[, req, drop = FALSE]) < length(req)
  } else {
    rep(FALSE, n_u)
  }
  has_forb_u <- if (length(forb) > 0L) {
    rowSums(rule_mat[, forb, drop = FALSE]) > 0
  } else {
    rep(FALSE, n_u)
  }
  viol_u  <- as.integer(miss_req_u %in% TRUE) + as.integer(has_forb_u %in% TRUE)
  score_u <- if (length(pref) > 0L) {
    rowSums(rule_mat[, pref, drop = FALSE], na.rm = TRUE)
  } else {
    rep(0, n_u)
  }

  db_conf <- if (is.null(db_match$confidence)) {
    rep(0, n_rows)
  } else {
    suppressWarnings(as.numeric(db_match$confidence))
  }
  db_conf[is.na(db_conf)] <- 0

  # Order: known rule violations last > more preferred motifs > resolved before
  # unresolved > database confidence > fewer unknown linkages > alphabetical.
  rank_rows <- function(rows) {
    u <- row_u[rows]
    rows[order(viol_u[u], -score_u[u], unres[u], -db_conf[rows],
               n_q_u[u], keys[rows])]
  }

  ranking <- rank_rows(which(alive_u[row_u]))
  if (length(ranking) > max_cands) ranking <- ranking[seq_len(max_cands)]

  # --- 4. Default motifs, on the final candidates only, in ONE pass ----------
  # count_motifs() gives presence (count > 0) and the LacDiNAc count at once.
  top_u   <- unique(row_u[ranking])
  def_cnt <- matrix(NA_real_, n_u, length(default_names),
                    dimnames = list(NULL, default_names))

  # No fucose in the structure -> no core fucose; no need to scan for it.
  fuc    <- glyrepr::count_mono(ustr[top_u], "Fuc")
  no_fuc <- !is.na(fuc) & fuc == 0
  scan_defaults <- if (all(no_fuc)) setdiff(default_names, "core_fucose") else default_names
  def_motifs    <- .as_motif_structures(rules$defaults[scan_defaults])

  res <- .scan_motifs_safely(
    ustr[top_u], scan_defaults,
    function(x) glymotif::count_motifs(x, def_motifs, ignore_linkages = ignore_links),
    ignore_links
  )
  def_cnt[top_u, scan_defaults] <- res$mat
  def_cnt[top_u[no_fuc], "core_fucose"] <- 0
  unres[top_u] <- unres[top_u] | res$failed

  # --- 5. Final order, now that every top candidate's status is known --------
  ranking <- rank_rows(ranking)
  if (isTRUE(drop_unresolved)) {
    ranking <- ranking[!unres[row_u[ranking]]]
    if (length(ranking) == 0L) return(empty_result())
  }
  u <- row_u[ranking]

  collapse_hits <- function(motifs) {
    if (length(motifs) == 0L) return(rep("", length(u)))
    m <- rule_mat[u, motifs, drop = FALSE]
    vapply(seq_len(nrow(m)), function(i) {
      hit <- m[i, ]
      if (anyNA(hit)) NA_character_ else paste(motifs[hit], collapse = "; ")
    }, character(1L))
  }

  data.frame(
    iupac        = keys[ranking],
    glytoucan_ac = db_match$glytoucan_ac[ranking],
    species      = db_match$species[ranking],
    db_conf      = db_conf[ranking],
    motif_score  = score_u[u],
    core_fuc     = def_cnt[u, "core_fucose"] > 0,
    bisect       = def_cnt[u, "bisecting_glcnac"] > 0,
    lacdinac     = def_cnt[u, "lacdinac"] > 0,
    lacdinac_n   = as.integer(def_cnt[u, "lacdinac"]),
    req_hits     = collapse_hits(req),
    pref_hits    = collapse_hits(pref),
    miss_req     = miss_req_u[u],
    has_forb     = has_forb_u[u],
    resolved     = !unres[u],
    stringsAsFactors = FALSE,
    row.names    = NULL
  )
}
