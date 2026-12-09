# R/rank_topologies.R
#
# Topology-level ranking.
#
# A glycan database holds many records for the same glycan, written at
# different levels of detail (a2-6 / a2-? / ?2-?, reduced "-ol" ends, ...).
# For MS-based annotation the question is not "which record?" but "which
# topology?", so this module:
#   1. collapses records that share a linkage-free topology,
#   2. weights each topology by its database support (glydb `confidence`
#      is log(evidence count); -1 = no evidence),
#   3. spreads the support of partially defined ("floating", `{...}`) records
#      over the defined topologies they are compatible with,
#   4. turns support into probabilities and a per-composition ambiguity score,
#   5. picks one representative IUPAC string per topology, and builds a
#      consensus string (shared part + floating `{...}` residues) when several
#      topologies compete.

# ==============================================================================
# Small helpers
# ==============================================================================

# glydb `confidence` is log(number of supporting records); -1 means none.
#' @noRd
.evidence_weight <- function(conf, no_evidence_weight = 0.25) {
  conf <- suppressWarnings(as.numeric(conf))
  w <- exp(conf)
  w[is.na(conf) | conf < 0] <- no_evidence_weight
  w
}

# Linkage-free topology, ignoring the reduced ("-ol") end: same glycan.
#' @noRd
.topology_key <- function(x) {
  k <- as.character(glyrepr::remove_linkages(x))
  gsub("-ol(", "(", k, fixed = TRUE)
}

# Blank out linkages a composition-level measurement cannot resolve.
# Sialic acid linkages are kept only when the composition specified them
# (Am = a2-3, E = a2-6).
#' @noRd
.mask_unresolvable <- function(x, keep_sialyl_linkage = FALSE) {
  if (!isTRUE(keep_sialyl_linkage)) {
    x <- gsub("(Neu5Ac|Neu5Gc)\\([ab?]2-[0-9?/]+\\)", "\\1(a2-?)", x)
  }
  x
}

# Parse and re-print, so equivalent strings become identical. Strings that
# can't be parsed are returned unchanged.
#' @noRd
.canonical_iupac <- function(x) {
  out <- tryCatch(as.character(glyrepr::as_glycan_structure(x)),
                  error = function(e) NULL)
  if (is.null(out) || length(out) != length(x)) x else out
}

# One string for a group of equivalent records: records differing only in
# the reducing-end anomer are the same released glycan, so they are pooled;
# the best-supported pool wins and its most defined version is printed.
#' @noRd
.pick_representative <- function(strings, weights) {
  grp <- sub("\\([ab?][0-9?]-$", "(?-", strings)
  grp_sup <- tapply(weights, grp, sum)
  gs  <- names(grp_sup)
  win <- gs[order(-grp_sup, .count_unknown_links(gs), gs)[1L]]
  cs  <- unique(strings[grp == win])
  cs_sup <- vapply(cs, function(x) sum(weights[strings == x]), numeric(1L))
  cs[order(.count_unknown_links(cs), -cs_sup, cs)[1L]]
}

# For each floating structure, the defined topologies (from `known_keys`) it
# could be. Enumerating localizations is unconstrained (it also proposes
# biologically odd placements), so only topologies that are themselves in the
# database result count.
#' @noRd
.localize_floating <- function(x, known_keys, max_variants = 256L) {
  lapply(seq_along(x), function(i) {
    if (length(known_keys) == 0L) return(character())
    e <- tryCatch(
      glyrepr::enumerate_floating_localizations(x[i], max_variants = max_variants),
      error = function(e) NULL
    )
    if (is.null(e) || nrow(e) == 0L) return(character())
    intersect(unique(.topology_key(e$structure)), known_keys)
  })
}

# ==============================================================================
# Consensus structure: maximum common rooted subtree
# ==============================================================================

#' @noRd
.tree_info <- function(g) {
  n  <- igraph::vcount(g)
  el <- igraph::as_edgelist(g, names = FALSE)   # parent -> child
  link <- rep(NA_character_, n)
  parent <- rep(0L, n)
  if (nrow(el) > 0L) {
    link[el[, 2]]   <- igraph::edge_attr(g, "linkage")
    parent[el[, 2]] <- el[, 1]
  }
  children <- unname(split(el[, 2], factor(el[, 1], levels = seq_len(n))))
  sub <- igraph::vertex_attr(g, "sub")
  if (is.null(sub)) sub <- rep("", n)
  list(
    g        = g,
    mono     = paste0(igraph::vertex_attr(g, "mono"), sub),
    link     = link,
    parent   = parent,
    children = children,
    root     = which(parent == 0L)[1L]
  )
}

# Two linkages are compatible when each part (anomer, position) is unknown on
# either side or the alternatives overlap ("3/6" vs "6").
#' @noRd
.linkage_compatible <- function(a, b) {
  if (is.na(a) || is.na(b)) return(TRUE)
  pa <- strsplit(a, "-", fixed = TRUE)[[1L]]
  pb <- strsplit(b, "-", fixed = TRUE)[[1L]]
  if (length(pa) != 2L || length(pb) != 2L) return(identical(a, b))
  part_ok <- function(x, y) {
    grepl("?", x, fixed = TRUE) || grepl("?", y, fixed = TRUE) ||
      length(intersect(strsplit(x, "/", fixed = TRUE)[[1L]],
                       strsplit(y, "/", fixed = TRUE)[[1L]])) > 0L
  }
  part_ok(pa[1L], pb[1L]) && part_ok(pa[2L], pb[2L])
}

# Best one-to-one matching of child subtrees (children per residue are few, so
# exhaustive search is fine).
#' @noRd
.best_child_matching <- function(ca, cb, rec) {
  if (length(ca) == 0L || length(cb) == 0L) return(list(size = 0, nodes = integer()))
  res <- matrix(list(), length(ca), length(cb))
  for (i in seq_along(ca)) for (j in seq_along(cb)) res[[i, j]] <- rec(ca[i], cb[j])
  sizes <- matrix(vapply(res, function(r) r$size, numeric(1L)), nrow = length(ca))

  best_s <- 0
  best_pick <- rep(NA_integer_, length(ca))
  go <- function(i, used, s, pick) {
    if (i > length(ca)) {
      if (s > best_s) { best_s <<- s; best_pick <<- pick }
      return(invisible(NULL))
    }
    go(i + 1L, used, s, pick)
    for (j in which(!used & sizes[i, ] > 0)) {
      used2 <- used; used2[j] <- TRUE
      pick2 <- pick; pick2[i] <- j
      go(i + 1L, used2, s + sizes[i, j], pick2)
    }
  }
  go(1L, rep(FALSE, length(cb)), 0, best_pick)

  picked <- lapply(seq_along(ca), function(i) {
    if (is.na(best_pick[i])) NULL else res[[i, best_pick[i]]]
  })
  nodes <- unlist(lapply(picked, function(r) r$nodes), use.names = FALSE)
  map   <- unlist(lapply(picked, function(r) r$map))
  list(size = best_s, nodes = nodes, map = if (is.null(map)) integer() else map)
}

# Nodes of tree A (restricted to `allowed`) that belong to the largest
# subtree, rooted at the reducing end, shared with tree B. Residues must have
# the same monosaccharide and compatible linkages; identical linkages win ties
# (so the a1-3 and a1-6 arms are not swapped).
#' @noRd
#' With `ignore_links`, residues are matched on monosaccharide alone (compatible
#' linkages still win ties); with `with_map`, returns the matched B node for
#' each A node (a vector named by the A node) instead of the A nodes.
.common_subtree <- function(A, B, allowed = rep(TRUE, length(A$mono)),
                            ignore_links = FALSE, with_map = FALSE) {
  memo <- new.env(parent = emptyenv())
  rec <- function(u, v) {
    key <- paste(u, v)
    hit <- memo[[key]]
    if (!is.null(hit)) return(hit)
    compatible <- .linkage_compatible(A$link[u], B$link[v])
    res <- if (!allowed[u] || A$mono[u] != B$mono[v] ||
               (!ignore_links && !compatible)) {
      list(size = 0, nodes = integer(), map = integer())
    } else {
      ca <- A$children[[u]]
      ca <- ca[allowed[ca]]
      best <- .best_child_matching(ca, B$children[[v]], rec)
      bonus <- if (identical(A$link[u], B$link[v])) 1e-3 else 0
      if (ignore_links && compatible) bonus <- bonus + 1e-2
      list(size = 1 + bonus + best$size, nodes = c(u, best$nodes),
           map = c(stats::setNames(v, u), best$map))
    }
    assign(key, res, envir = memo)
    res
  }
  r <- rec(A$root, B$root)
  if (with_map) r$map else r$nodes
}

# The linkage two disagreeing linkages share: the anomer if they agree, and the
# positions of both ("a1-3" + "a1-6" -> "a1-3/6"; "b1-4" + "a1-4" -> "?1-4").
#' @noRd
.merge_linkages <- function(a, b) {
  pa <- strsplit(a, "-", fixed = TRUE)[[1L]]
  pb <- strsplit(b, "-", fixed = TRUE)[[1L]]
  if (length(pa) != 2L || length(pb) != 2L) return("??-?")
  ano_a <- substr(pa[1L], 1L, 1L); ano_b <- substr(pb[1L], 1L, 1L)
  ano <- if (ano_a == ano_b) ano_a else "?"
  c1 <- if (pa[1L] == pb[1L]) substring(pa[1L], 2L) else
    if (substring(pa[1L], 2L) == substring(pb[1L], 2L)) substring(pa[1L], 2L) else "?"
  pos <- c(strsplit(pa[2L], "/", fixed = TRUE)[[1L]], strsplit(pb[2L], "/", fixed = TRUE)[[1L]])
  pos <- if ("?" %in% pos) "?" else paste(sort(unique(pos)), collapse = "/")
  paste0(ano, c1, "-", pos)
}

# Graphs of a structure vector, always as a list.
#' @noRd
.graphs_of <- function(x) {
  glyrepr::get_structure_graphs(x, return_list = TRUE)
}

# Node `r` and everything attached below it.
#' @noRd
.descendants <- function(A, r) {
  out <- r
  todo <- unlist(A$children[r], use.names = FALSE)
  while (length(todo)) {
    out  <- c(out, todo)
    todo <- unlist(A$children[todo], use.names = FALSE)
  }
  out
}

# Connected piece of tree A as its own graph (reducing-end anomer `anomer`).
#' @noRd
.subgraph <- function(A, nodes, anomer, alditol = FALSE) {
  sg <- igraph::induced_subgraph(A$g, sort(nodes))
  igraph::V(sg)$name <- as.character(seq_len(igraph::vcount(sg)))
  for (nm in setdiff(igraph::graph_attr_names(sg), c("anomer", "alditol"))) {
    sg <- igraph::delete_graph_attr(sg, nm)
  }
  sg <- igraph::set_graph_attr(sg, "anomer", anomer)
  igraph::set_graph_attr(sg, "alditol", alditol)
}

#' @noRd
.graph_iupac <- function(g) as.character(glyrepr::glycan_structure(g))

# A detached piece written as a floating part: "{Gal(b1-4)GlcNAc(b1-?)}".
#' @noRd
.fragment_iupac <- function(g) paste0("{", .graph_iupac(g), "?)}")

#' Consensus of several defined structures (best first): the part they all
#' share (`core`, a graph) and the remaining residues of the first structure
#' as detached pieces (`frags`, a list of graphs). NULL if it can't be built.
#' @noRd
#'
#' With `weights`, a residue of the first structure is shared when structures
#' holding at least `min_support` of the total weight carry it (support only
#' falls going out from the reducing end, so the shared part stays connected).
#' Structures in `must` are always intersected, whatever the weights.
#' @noRd
.consensus_parts <- function(reps, weights = NULL, min_support = 1,
                             must = character(), min_contra = 0.05) {
  if (!is.null(weights)) {
    ok <- !is.na(reps)
    reps <- reps[ok]; weights <- weights[ok]
    # Same structure twice: one entry with the summed weight.
    weights <- as.numeric(tapply(weights, factor(reps, levels = unique(reps)), sum))
    reps <- unique(reps)
  } else {
    reps <- unique(reps[!is.na(reps)])
  }
  must <- setdiff(unique(must[!is.na(must)]), reps[1L])
  if (length(reps) == 0L) return(NULL)
  tryCatch({
    infos <- lapply(.graphs_of(glyrepr::as_glycan_structure(c(reps, must))), .tree_info)
    A <- infos[[1L]]
    n_rep <- length(reps)
    if (is.null(weights)) {
      core <- rep(TRUE, length(A$mono))
      for (B in infos[-1L]) {
        core <- seq_along(core) %in% .common_subtree(A, B, core)
      }
    } else {
      # Support is counted on the monosaccharide topology; a residue whose
      # linkage some structures contradict keeps only what they all share
      # ("a1-3" vs "a1-6" -> "a1-3/6"), unless the contradicting weight is
      # below `min_contra`.
      total   <- sum(weights)
      support <- rep(weights[1L], length(A$mono))
      contra  <- rep(0, length(A$mono))
      merged  <- A$link
      for (i in seq_len(n_rep)[-1L]) {
        B <- infos[[i]]
        m <- .common_subtree(A, B, ignore_links = TRUE, with_map = TRUE)
        u <- as.integer(names(m))
        support[u] <- support[u] + weights[i]
        for (k in seq_along(u)) {
          if (u[k] == A$root || .linkage_compatible(A$link[u[k]], B$link[m[[k]]])) next
          contra[u[k]] <- contra[u[k]] + weights[i]
          merged[u[k]] <- .merge_linkages(merged[u[k]], B$link[m[[k]]])
        }
      }
      weak <- contra >= min_contra * total - 1e-9 & contra > 0
      if (any(weak)) {
        A$link[weak] <- merged[weak]
        el <- igraph::as_edgelist(A$g, names = FALSE)
        A$g <- igraph::set_edge_attr(A$g, "linkage", value = A$link[el[, 2]])
      }
      core <- support >= min_support * total - 1e-9
      for (B in infos[-seq_len(n_rep)]) {
        core <- seq_along(core) %in% .common_subtree(A, B, core)
      }
      # Keep it connected: drop anything whose parent was dropped.
      changed <- TRUE
      while (changed) {
        drop <- core & A$parent > 0L & !core[pmax(A$parent, 1L)]
        drop[A$root] <- FALSE
        changed <- any(drop)
        core[drop] <- FALSE
      }
    }
    if (!core[A$root]) return(NULL)

    frag_roots <- which(!core & A$parent > 0L)
    frag_roots <- frag_roots[core[A$parent[frag_roots]]]
    frags <- lapply(frag_roots, function(r) {
      .subgraph(A, .descendants(A, r), sub("-.*$", "", A$link[r]))
    })
    list(
      core  = .subgraph(A, which(core), igraph::graph_attr(A$g, "anomer"),
                        isTRUE(igraph::graph_attr(A$g, "alditol"))),
      frags = frags
    )
  }, error = function(e) NULL)
}

#' Consensus as one IUPAC string (shared part + floating `{...}` parts).
#' Returns NA if it can't be built.
#' @noRd
.consensus_iupac <- function(reps) {
  reps <- unique(reps[!is.na(reps)])
  if (length(reps) <= 1L) return(if (length(reps)) reps else NA_character_)
  parts <- .consensus_parts(reps)
  if (is.null(parts)) return(NA_character_)
  if (length(parts$frags) == 0L) return(reps[1L])
  tryCatch({
    frags <- vapply(parts$frags, .fragment_iupac, character(1L))
    as.character(glyrepr::as_glycan_structure(
      paste0(paste(sort(frags), collapse = ""), .graph_iupac(parts$core))
    ))
  }, error = function(e) NA_character_)
}

# ==============================================================================
# Main internal helper
# ==============================================================================

#' Summarise candidate records at topology level
#'
#' @param iupac Character vector of candidate IUPAC strings (one per record).
#' @param conf  glydb confidence per record.
#' @return list(topologies = one row per topology,
#'              rows       = per-record topology assignment,
#'              summary    = one-row data.frame for the composition)
#' @noRd
summarise_topologies <- function(iupac,
                                 conf,
                                 keep_sialyl_linkage = FALSE,
                                 no_evidence_weight  = 0.25,
                                 unique_at           = 0.9,
                                 dominant_at         = 0.6,
                                 consensus_min_prob  = 0.05,
                                 max_variants        = 256L) {
  n <- length(iupac)
  w <- .evidence_weight(conf, no_evidence_weight)

  rows <- data.frame(
    topology_key    = rep(NA_character_, n),
    topology_status = rep("unresolved", n),
    stringsAsFactors = FALSE
  )
  empty_topo <- data.frame(
    topology_rank = integer(), topology_key = character(),
    probability = numeric(), support = numeric(),
    n_defined_records = integer(), n_floating_records = integer(),
    representative_iupac = character(), glytoucan_ac = character(),
    stringsAsFactors = FALSE
  )

  if (n == 0L) {
    return(list(topologies = empty_topo, rows = rows,
                summary = .ambiguity_summary(numeric(), 0, NA_character_,
                                             NA_character_, unique_at, dominant_at)))
  }

  s <- glyrepr::as_glycan_structure(iupac)
  floating <- glyrepr::has_floating_parts(s)
  def <- which(!floating)

  key <- rep(NA_character_, n)
  if (length(def)) key[def] <- .topology_key(s[def])
  rows$topology_key[def]    <- key[def]
  rows$topology_status[def] <- "defined"

  support <- if (length(def)) tapply(w[def], key[def], sum) else numeric()
  support <- stats::setNames(as.numeric(support), names(support))
  defined_support <- support
  n_float <- stats::setNames(rep(0, length(support)), names(support))
  unresolved_w <- 0

  # Floating records: share their weight among compatible defined topologies,
  # in proportion to how well supported those topologies already are.
  fl <- which(floating)
  if (length(fl)) {
    compat <- .localize_floating(s[fl], names(defined_support), max_variants)
    for (j in seq_along(fl)) {
      k <- compat[[j]]
      if (length(k) == 0L) {
        unresolved_w <- unresolved_w + w[fl[j]]
        next
      }
      share <- defined_support[k] / sum(defined_support[k])
      support[k] <- support[k] + w[fl[j]] * share
      n_float[k] <- n_float[k] + 1
      rows$topology_key[fl[j]]    <- k[which.max(share)]
      rows$topology_status[fl[j]] <- "floating"
    }
  }

  total <- sum(support) + unresolved_w
  if (length(support) == 0L || total <= 0) {
    return(list(topologies = empty_topo, rows = rows,
                summary = .ambiguity_summary(numeric(), 1, NA_character_,
                                             NA_character_, unique_at, dominant_at)))
  }

  ord  <- order(-support, names(support))
  keys <- names(support)[ord]

  # Representative per topology: mask what the measurement can't resolve,
  # pool records that become identical, and take the best-supported string
  # (non-reduced end preferred, then fewer unknown linkages).
  masked <- rep(NA_character_, n)
  if (length(def)) {
    masked[def] <- .canonical_iupac(.mask_unresolvable(iupac[def], keep_sialyl_linkage))
  }
  rep_iupac <- character(length(keys))
  rep_ac    <- rep(NA_character_, length(keys))
  for (i in seq_along(keys)) {
    m <- def[key[def] == keys[i]]
    alditol <- grepl("-ol(", masked[m], fixed = TRUE)
    if (any(!alditol)) m <- m[!alditol]
    best <- .pick_representative(masked[m], w[m])
    rep_iupac[i] <- best
    members <- m[masked[m] == best]
    rep_ac[i] <- attr(iupac, "glytoucan_ac")[members[which.max(w[members])]] %||% NA_character_
  }

  prob <- support[keys] / total
  n_def <- as.integer(table(factor(key[def], levels = keys)))
  topologies <- data.frame(
    topology_rank        = seq_along(keys),
    topology_key         = keys,
    probability          = as.numeric(prob),
    support              = as.numeric(support[keys]),
    n_defined_records    = n_def,
    n_floating_records   = as.integer(n_float[keys]),
    representative_iupac = rep_iupac,
    glytoucan_ac         = rep_ac,
    stringsAsFactors     = FALSE,
    row.names            = NULL
  )

  # Consensus over every topology that is a realistic option.
  in_cons <- which(prob >= consensus_min_prob)
  if (length(in_cons) == 0L) in_cons <- 1L
  consensus <- .consensus_iupac(rep_iupac[in_cons])

  list(
    topologies = topologies,
    rows       = rows,
    summary    = .ambiguity_summary(as.numeric(prob), unresolved_w / total,
                                    rep_iupac[1L], consensus,
                                    unique_at, dominant_at)
  )
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# One-row composition summary. Entropy is over the topologies plus the
# share of records that could not be placed on any of them.
#' @noRd
.ambiguity_summary <- function(prob, unresolved_prob, best_iupac, consensus,
                               unique_at, dominant_at) {
  p <- c(prob, unresolved_prob)
  p <- p[p > 0]
  h <- if (length(p)) -sum(p * log2(p)) else NA_real_
  top <- if (length(prob)) max(prob) else NA_real_

  ambiguity <- if (length(prob) == 0L) {
    "unresolved"
  } else if (top >= unique_at) {
    "unique"
  } else if (top >= dominant_at) {
    "dominant"
  } else {
    "ambiguous"
  }

  annotation <- if (ambiguity %in% c("unique", "dominant")) {
    best_iupac
  } else if (ambiguity == "ambiguous" && !is.na(consensus)) {
    consensus
  } else {
    best_iupac
  }

  data.frame(
    ambiguity              = ambiguity,
    top_probability        = top,
    n_topologies           = length(prob),
    n_effective_topologies = if (is.na(h)) NA_real_ else 2^h,
    entropy_bits           = h,
    unresolved_probability = unresolved_prob,
    best_topology_iupac    = best_iupac,
    consensus_iupac        = consensus,
    database_annotation_iupac = annotation,
    stringsAsFactors       = FALSE
  )
}

# ==============================================================================
# Exported functions
# ==============================================================================

#' Rank candidate topologies for a glycan composition
#'
#' @description Collapses the database records matching a composition into
#' linkage-free topologies, weights each topology by its glydb support and
#' returns one row per topology with its probability. Use it to see how
#' certain the database is about a composition: H5N4S2 is almost always one
#' biantennary topology, while H6N5S1 is split between triantennary isomers.
#' This is the database view; [annotate_compositions()] and
#' [composition_to_iupac()] give the evidence-limited annotation by default.
#'
#' @details
#' * **Support.** glydb `confidence` is the log of the number of supporting
#'   records, so each record weighs `exp(confidence)`; records without
#'   evidence (`confidence = -1`) weigh `no_evidence_weight`.
#' * **Topology.** Records are grouped after removing linkages and the reduced
#'   ("-ol") end.
#' * **Floating records** (structures with `{...}` parts) are spread over the
#'   defined topologies they are compatible with, in proportion to those
#'   topologies' support. Records compatible with none count as "unresolved".
#' * **Representative IUPAC.** Linkages that a composition can't resolve
#'   (sialic acid linkage, unless given as `Am`/`E`) are set to `?`, records
#'   that become identical are pooled, and the best-supported string is used.
#' * **Ambiguity** (repeated on every row): `"unique"` when the top topology has
#'   probability >= `unique_at`, `"dominant"` when >= `dominant_at`, otherwise
#'   `"ambiguous"`. `n_effective_topologies` is 2^entropy (1 = a single
#'   topology). `consensus_iupac` is the part shared by every topology with
#'   probability >= `consensus_min_prob`, with the remaining residues written as
#'   floating `{...}` parts (glydraw draws these as "position uncertain").
#'
#' @param composition A composition string, e.g. `"H6N5S1"`.
#' @param ... Passed to [composition_to_iupac()] (database, glycan type,
#'   species, motif filters).
#' @param no_evidence_weight Weight of a record with no database evidence.
#' @param unique_at,dominant_at Probability thresholds for the ambiguity label.
#' @param consensus_min_prob Topologies at or above this probability are used
#'   for the consensus structure.
#'
#' @return A data.frame with one row per topology, best first.
#' @export
#' @examples
#' \dontrun{
#' rank_topologies("H6N5S1")
#' }
rank_topologies <- function(composition,
                            ...,
                            no_evidence_weight = 0.25,
                            unique_at          = 0.9,
                            dominant_at        = 0.6,
                            consensus_min_prob = 0.05) {
  res <- .topology_result(composition, list(...), no_evidence_weight,
                          unique_at, dominant_at, consensus_min_prob)
  topo <- res$topo$topologies
  if (nrow(topo) == 0L) {
    return(cbind(data.frame(composition = composition, stringsAsFactors = FALSE),
                 topo[NA_integer_, , drop = FALSE], res$topo$summary,
                 row.names = NULL)[0L, , drop = FALSE])
  }
  cbind(data.frame(composition = rep(composition, nrow(topo)), stringsAsFactors = FALSE),
        topo,
        res$topo$summary[rep(1L, nrow(topo)), , drop = FALSE],
        row.names = NULL)
}

#' Annotate glycan compositions with a structure and its uncertainty
#'
#' @description For each composition, returns one IUPAC annotation plus how
#' certain the database is about it.
#'
#' With `resolution = "evidence"` (default) `annotation_iupac` places a
#' residue only where your evidence (`core_fucose`, `bisecting_glcnac`,
#' `antennae`, `Am`/`E` sialic acids, passed through `...`) or a unique site
#' puts it; every other residue is a floating `{...}` part. For example
#' H5N4S1F1 gives `{Fuc(a1-?)}{Neu5Ac(a2-?)}` on a biantennary core
#' structure, and H6N5S1 gives `{Gal(b1-4)GlcNAc(b1-?)}{Neu5Ac(a2-?)}` on a
#' biantennary core structure. Without database records the core structure
#' comes from N-glycan biosynthesis rules (`annotation_source`).
#'
#' With `resolution = "database"`, `annotation_iupac` is the best-supported
#' database topology (or the database consensus when that is ambiguous); see
#' [rank_topologies()] for how probabilities are computed.
#'
#' @param compositions Character vector of compositions.
#' @param resolution `"evidence"` (default) or `"database"`.
#' @inheritParams rank_topologies
#'
#' @return A data.frame with one row per composition.
#' @export
#' @examples
#' \dontrun{
#' annotate_compositions(c("H5N4S2", "H6N5S3", "H6N5S1"))
#' }
annotate_compositions <- function(compositions,
                                  ...,
                                  resolution         = c("evidence", "database"),
                                  no_evidence_weight = 0.25,
                                  unique_at          = 0.9,
                                  dominant_at        = 0.6,
                                  consensus_min_prob = 0.05) {
  resolution <- match.arg(resolution)
  args <- list(...)
  rows <- lapply(compositions, function(cmp) {
    res <- .topology_result(cmp, args, no_evidence_weight,
                            unique_at, dominant_at, consensus_min_prob)
    topo <- res$topo$topologies

    annotation <- res$topo$summary$database_annotation_iupac
    source     <- if (nrow(topo)) "database" else "none"
    n_ant      <- NA_integer_
    glycan_type <- args$glycan_type %||% "N"
    if (resolution == "evidence" && identical(glycan_type, "N")) {
      ev <- evidence_annotation(
        res$records, res$conf, parse_composition(cmp),
        core_fucose        = args$core_fucose %||% NA,
        bisecting_glcnac   = args$bisecting_glcnac %||% NA,
        antennae           = args$antennae,
        lacdinac           = args$lacdinac %||% NA,
        sialyl_lewis       = args$sialyl_lewis %||% NA,
        no_evidence_weight = no_evidence_weight,
        min_prob           = consensus_min_prob
      )
      annotation <- ev$iupac
      source     <- ev$source
      n_ant      <- ev$antenna_count
    }

    cbind(
      data.frame(composition = cmp, n_records = res$n_records,
                 annotation_iupac = annotation, annotation_source = source,
                 antenna_count = n_ant, stringsAsFactors = FALSE),
      res$topo$summary,
      data.frame(best_glytoucan_ac = if (nrow(topo)) topo$glytoucan_ac[1L] else NA_character_,
                 stringsAsFactors = FALSE)
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Shared by the exported functions: collect every candidate for a
# composition (no truncation) and summarise them at topology level.
#' @noRd
.topology_result <- function(composition, args, no_evidence_weight,
                             unique_at, dominant_at, consensus_min_prob) {
  args$max_candidates <- Inf
  args$rank_by    <- "record"
  args$resolution <- "database"
  cands <- do.call(composition_to_iupac, c(list(composition = composition), args))
  cands <- cands[!is.na(cands$iupac_condensed), , drop = FALSE]
  # Rule-breaking rows (keep_unfiltered = TRUE) are not evidence for anything
  ok <- !grepl("does not satisfy|forbidden motif", cands$warnings)

  comp <- parse_composition(composition)
  iupac <- cands$iupac_condensed
  attr(iupac, "glytoucan_ac") <- cands$glytoucan_ac

  topo <- summarise_topologies(
    iupac, cands$glydb_confidence,
    keep_sialyl_linkage = (comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]]) > 0,
    no_evidence_weight  = no_evidence_weight,
    unique_at           = unique_at,
    dominant_at         = dominant_at,
    consensus_min_prob  = consensus_min_prob
  )
  list(topo = topo, n_records = nrow(cands),
       records = cands$iupac_condensed[ok], conf = cands$glydb_confidence[ok])
}
