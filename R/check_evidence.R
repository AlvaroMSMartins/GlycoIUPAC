# R/check_evidence.R
#
# Self-check of the evidence-limited annotation against known structures.
#
# Fully defined N-glycans in the database are the test set: for each one, its
# composition (and optionally its features as "evidence") is annotated, and
# the annotation is checked against the true structure:
#   * consistent: the placed part embeds in the true structure (same residues,
#     compatible linkages) and every floating part matches some residue group
#     of the true structure;
#   * inconsistent: something was placed where the true structure has
#     something else -> a bug or a too-strong assumption;
#   * no_annotation: nothing could be built.
# placed_fraction (placed residues / all residues) measures how specific the
# annotation is.

# ==============================================================================
# Structure helpers
# ==============================================================================

#' @noRd
.mono_compatible <- function(p, t) {
  p == t ||
    (p == "Hex"    && t %in% c("Man", "Gal", "Glc")) ||
    (p == "HexNAc" && t %in% c("GlcNAc", "GalNAc")) ||
    (p == "dHex"   && t == "Fuc")
}

# Can the subtree of P at u be mapped one-to-one into the subtree of Tt at v
# (residues compatible, linkages compatible)?
#' @noRd
.embeds_at <- function(P, u, Tt, v) {
  if (!.mono_compatible(P$mono[u], Tt$mono[v])) return(FALSE)
  pc <- P$children[[u]]
  tc <- Tt$children[[v]]
  if (length(pc) == 0L) return(TRUE)
  if (length(pc) > length(tc)) return(FALSE)
  ok <- matrix(FALSE, length(pc), length(tc))
  for (i in seq_along(pc)) for (j in seq_along(tc)) {
    ok[i, j] <- .linkage_compatible(P$link[pc[i]], Tt$link[tc[j]]) &&
      .embeds_at(P, pc[i], Tt, tc[j])
  }
  # Every pattern child needs its own target child
  assign_ok <- function(i, used) {
    if (i > length(pc)) return(TRUE)
    for (j in which(ok[i, ] & !used)) {
      used2 <- used; used2[j] <- TRUE
      if (assign_ok(i + 1L, used2)) return(TRUE)
    }
    FALSE
  }
  assign_ok(1L, rep(FALSE, length(tc)))
}

# Placed part and floating parts of an annotation, as tree infos.
#' @noRd
.annotation_parts <- function(iupac) {
  g  <- .parse_graph(iupac)
  A  <- .tree_info(g)
  fp <- igraph::graph_attr(g, "floating_parts")
  float_nodes <- unlist(lapply(fp, function(p) p$nodes), use.names = FALSE)
  core_nodes  <- setdiff(seq_along(A$mono), float_nodes)
  core <- .tree_info(.subgraph(A, core_nodes, igraph::graph_attr(g, "anomer")))
  frags <- lapply(fp, function(p) {
    list(tree = .tree_info(.subgraph(A, p$nodes, "?1")), linkage = p$linkage)
  })
  list(core = core, frags = frags, n_core = length(core_nodes), n_all = length(A$mono))
}

# Is the annotation consistent with the true structure?
#' @noRd
.annotation_consistent <- function(iupac, truth) {
  P  <- .annotation_parts(iupac)
  Tt <- .tree_info(.parse_graph(truth))
  if (!.embeds_at(P$core, P$core$root, Tt, Tt$root)) return(FALSE)
  for (f in P$frags) {
    hit <- FALSE
    for (v in seq_along(Tt$mono)) {
      if (v == Tt$root) next
      if (!is.null(f$linkage) && !.linkage_compatible(f$linkage, Tt$link[v])) next
      if (.embeds_at(f$tree, f$tree$root, Tt, v)) { hit <- TRUE; break }
    }
    if (!hit) return(FALSE)
  }
  TRUE
}

# Composition string (H/N/F/S/G) of a defined structure, NA if it has other
# residues.
#' @noRd
.composition_of <- function(A) {
  m <- A$mono
  if (!all(m %in% c("Man", "Gal", "Glc", "GlcNAc", "GalNAc", "Fuc", "Neu5Ac", "Neu5Gc"))) {
    return(NA_character_)
  }
  n <- c(H = sum(m %in% c("Man", "Gal", "Glc")), N = sum(m %in% c("GlcNAc", "GalNAc")),
         F = sum(m == "Fuc"), S = sum(m == "Neu5Ac"), G = sum(m == "Neu5Gc"))
  n <- n[n > 0L | names(n) %in% c("H", "N")]
  paste0(names(n), n, collapse = "")
}

# Features of a defined structure, as composition_to_iupac() evidence.
#' @noRd
.true_features <- function(A) {
  C <- .core_nodes(A)
  kids <- function(v, monos) { k <- A$children[[v]]; k[A$mono[k] %in% monos] }
  glc <- setdiff(which(A$mono == "GlcNAc"), c(C$root, C$chito))
  sle <- any(vapply(glc, function(v) {
    if (!length(kids(v, "Fuc"))) return(FALSE)
    any(vapply(kids(v, "Gal"), function(g) {
      s <- kids(g, .SIALIC)
      length(s) > 0L && any(A$link[s] == "a2-3")
    }, logical(1L)))
  }, logical(1L)))
  list(
    core_fucose      = length(kids(C$root, "Fuc")) > 0L,
    bisecting_glcnac = !is.na(C$bman) && length(kids(C$bman, "GlcNAc")) > 0L,
    lacdinac         = any(vapply(glc, function(v) length(kids(v, "GalNAc")) > 0L, logical(1L))),
    sialyl_lewis     = sle,
    antennae         = .antenna_count(A)
  )
}

# ==============================================================================
# Main function
# ==============================================================================

#' Check the evidence-limited annotation against known structures
#'
#' @description Takes fully defined N-glycans from the database as a test set.
#'   For each one, its composition is annotated with [composition_to_iupac()]
#'   (`resolution = "evidence"`) and the annotation is compared with the true
#'   structure. Use it to find compositions where the evidence mode places
#'   something wrong, gives no annotation, or leaves too much floating.
#'
#' @param n Number of structures to check (one per composition, sampled).
#' @param db Database, as for [composition_to_iupac()].
#' @param species Species filter, as for [composition_to_iupac()].
#' @param evidence Which evidence to give: `"none"` (composition only) and/or
#'   `"full"` (core fucose, bisecting GlcNAc, LacDiNAc, sialyl Lewis and the
#'   antenna count, all taken from the true structure).
#' @param leave_one_out If `TRUE` (default), the structure being checked is
#'   removed from the database first, so the annotation can't simply copy it.
#' @param compositions Optional character vector: only check structures with
#'   these compositions (e.g. `"H5N4S1F1"`).
#' @param seed Random seed for the sample.
#' @param verbose Print progress (one line per structure).
#' @param save_to Optional .rds path: results so far are saved there after
#'   each structure, so a long run that stops keeps what it did.
#'
#' @return A data frame, one row per structure and evidence level:
#'   `status` is `"consistent"`, `"inconsistent"` (the annotation places
#'   something the true structure doesn't have there), `"no_annotation"` or
#'   `"error"`; `placed_fraction` is the share of residues placed (1 = fully
#'   defined). A summary per evidence level is attached as `attr(x, "summary")`.
#' @export
#' @examples
#' \dontrun{
#' chk <- check_evidence_annotation(n = 50)
#' attr(chk, "summary")
#' subset(chk, status != "consistent")
#' }
check_evidence_annotation <- function(n = 100L,
                                      db = glydb::glydb_data,
                                      species = "Homo sapiens",
                                      evidence = c("none", "full"),
                                      leave_one_out = TRUE,
                                      compositions = NULL,
                                      seed = 1L,
                                      verbose = interactive(),
                                      save_to = NULL) {
  evidence <- match.arg(evidence, several.ok = TRUE)

  # --- Test set: fully defined N-glycans, one per composition ---------------
  keep <- !is.na(db$glycan_type) & as.character(db$glycan_type) == "N"
  if (!is.null(species)) keep <- keep & grepl(species, as.character(db$species), fixed = TRUE)
  cand <- db[keep, , drop = FALSE]
  strs <- as.character(cand$glycan_structure)
  defined <- !grepl("{", strs, fixed = TRUE) &
    !grepl("?", sub("\\([ab?][0-9?]-$", "", strs), fixed = TRUE)
  cand <- cand[defined, , drop = FALSE]
  strs <- strs[defined]
  no_sub <- as.character(glyrepr::remove_substituents(cand$glycan_structure)) == strs
  cand <- cand[no_sub, , drop = FALSE]
  strs <- strs[no_sub]

  infos <- lapply(.graphs_of(cand$glycan_structure), .tree_info)
  comp  <- vapply(infos, .composition_of, character(1L))
  full_core <- vapply(infos, function(A) !is.na(.core_nodes(A)$bman), logical(1L))
  ok <- !is.na(comp) & full_core
  if (!is.null(compositions)) ok <- ok & comp %in% compositions
  idx <- which(ok)
  if (!length(idx)) stop("No fully defined N-glycan matches the selection.", call. = FALSE)

  conf <- suppressWarnings(as.numeric(cand$confidence))
  conf[is.na(conf)] <- -Inf
  idx <- idx[order(comp[idx], -conf[idx])]
  idx <- idx[!duplicated(comp[idx])]               # best-supported per composition
  set.seed(seed)
  if (length(idx) > n) idx <- sort(sample(idx, n))

  db_keys <- if (leave_one_out) as.character(db$glycan_structure) else NULL

  # --- Annotate and compare ---------------------------------------------------
  rows <- list()
  for (k in seq_along(idx)) {
    i <- idx[k]
    truth <- strs[i]
    db_k  <- if (leave_one_out) db[db_keys != truth, , drop = FALSE] else db
    feats <- .true_features(infos[[i]])
    for (ev in evidence) {
      args <- list(composition = comp[i], db = db_k, species = species,
                   max_candidates = 1L, resolution = "evidence")
      if (ev == "full") {
        args$core_fucose      <- feats$core_fucose
        args$bisecting_glcnac <- feats$bisecting_glcnac
        args$lacdinac         <- feats$lacdinac
        args$sialyl_lewis     <- feats$sialyl_lewis
        args$antennae         <- feats$antennae
      }
      res <- tryCatch(do.call(composition_to_iupac, args), error = function(e) e)
      row <- data.frame(glytoucan_ac = as.character(cand$glytoucan_ac[i]),
                        composition = comp[i], evidence = ev, truth_iupac = truth,
                        annotation_iupac = NA_character_, source = NA_character_,
                        status = NA_character_, placed_fraction = NA_real_,
                        n_floating = NA_integer_, message = NA_character_,
                        stringsAsFactors = FALSE)
      if (inherits(res, "error")) {
        row$status <- "error"; row$message <- conditionMessage(res)
      } else if (!identical(res$structural_isomer[1], "evidence_annotation")) {
        row$status <- "no_annotation"
      } else {
        a <- res$iupac_condensed[1]
        row$annotation_iupac <- a
        row$source <- res$db_match_status[1]
        chk <- tryCatch({
          P <- .annotation_parts(a)
          list(ok = .annotation_consistent(a, truth), frac = P$n_core / P$n_all,
               nf = length(P$frags))
        }, error = function(e) e)
        if (inherits(chk, "error")) {
          row$status <- "error"; row$message <- conditionMessage(chk)
        } else {
          row$status <- if (chk$ok) "consistent" else "inconsistent"
          row$placed_fraction <- chk$frac
          row$n_floating <- chk$nf
        }
      }
      rows[[length(rows) + 1L]] <- row
    }
    if (verbose) {
      st <- vapply(rows[(length(rows) - length(evidence) + 1L):length(rows)],
                   function(r) r$status, character(1L))
      message(sprintf("[%d/%d] %s: %s", k, length(idx), comp[i], paste(st, collapse = " / ")))
    }
    if (!is.null(save_to)) saveRDS(do.call(rbind, rows), save_to)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  summ <- do.call(rbind, lapply(split(out, out$evidence), function(d) {
    data.frame(evidence = d$evidence[1], n = nrow(d),
               consistent = mean(d$status == "consistent"),
               inconsistent = mean(d$status == "inconsistent"),
               no_annotation = mean(d$status == "no_annotation"),
               error = mean(d$status == "error"),
               mean_placed_fraction = mean(d$placed_fraction, na.rm = TRUE),
               fully_placed = mean(d$placed_fraction == 1, na.rm = TRUE),
               stringsAsFactors = FALSE)
  }))
  rownames(summ) <- NULL
  attr(out, "summary") <- summ
  out
}
