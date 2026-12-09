# R/evidence_annotation.R
#
# Evidence-limited annotation.
#
# A composition (plus whatever the user knows from MS2) rarely pins down every
# residue. The annotation therefore only places a residue when either
#   * the user supplied evidence for it (core_fucose, bisecting_glcnac,
#     antennae, a2-3/a2-6 sialic acid via Am/E), or
#   * there is only one place it can go (e.g. 2 sialic acids on 2 terminal Gal);
# every other residue is written as a floating `{...}` part.
#
# How:
#   1. Sialic acids, fucoses and bisecting GlcNAc are removed from every
#      candidate record ("stripped"), because where they sit should come from
#      evidence, not from which isomers glydb happens to hold.
#   2. Partially defined records are expanded into their biosynthetically
#      plausible placements, so topologies glydb only knows as floating records
#      (e.g. LacNAc-extended biantennary for H6N5S1) are considered too.
#   3. The stripped topologies are weighted like in rank_topologies(); the
#      shared part of all realistic ones is the core structure, the rest of the
#      best one becomes floating parts.
#   4. Without any database record, the core structure is built from N-glycan
#      biosynthesis rules instead.
#   5. Stripped residues are added back: placed where evidence or a unique site
#      allows, floating otherwise. Every assignment of the leftover residues
#      that fits the composition and the evidence is listed (bisect or not,
#      GalNAc or GlcNAc, Gal or Man, core or antenna fucose); a residue is
#      placed only when all of them agree. E.g. H3N6F3 has no Gal, so its two
#      antenna fucoses force two LacDiNAc (GalNAc-capped GlcNAc) antennae.

.SIALIC <- c("Neu5Ac", "Neu5Gc")

# ==============================================================================
# Structure helpers
# ==============================================================================

# Reducing-end GlcNAc, chitobiose GlcNAc, beta-Man and the alpha-Man arms.
#' @noRd
.core_nodes <- function(A) {
  out <- list(root = A$root, chito = NA_integer_, bman = NA_integer_, arms = integer())
  if (A$mono[A$root] != "GlcNAc") return(out)
  ch <- A$children[[A$root]]
  ch <- ch[A$mono[ch] == "GlcNAc"]
  if (!length(ch)) return(out)
  out$chito <- ch[1L]
  b <- A$children[[out$chito]]
  b <- b[A$mono[b] == "Man"]
  if (!length(b)) return(out)
  out$bman <- b[1L]
  arms <- A$children[[out$bman]]
  out$arms <- arms[A$mono[arms] == "Man"]
  out
}

# Antennae = GlcNAc residues attached to the alpha-Man arms.
#' @noRd
.antenna_count <- function(A) {
  core <- .core_nodes(A)
  if (!length(core$arms)) return(0L)
  kids <- unlist(A$children[core$arms], use.names = FALSE)
  sum(A$mono[kids] == "GlcNAc")
}

# Branches on the wrong arm for human N-glycan biosynthesis: GnT-IV adds
# GlcNAc(b1-4) to the a1-3 arm and GnT-V GlcNAc(b1-6) to the a1-6 arm, so
# GlcNAc(b1-6) on Man(a1-3) or GlcNAc(b1-4) on Man(a1-6) (GnT-VI, not made in
# humans) usually means the record has its arms swapped.
#' @noRd
.unusual_branching <- function(A) {
  core <- .core_nodes(A)
  for (arm in core$arms) {
    kids <- A$children[[arm]]
    kids <- kids[A$mono[kids] == "GlcNAc"]
    pos <- sub("^.*-", "", A$link[kids])
    if (A$link[arm] == "a1-3" && any(pos == "6")) return(TRUE)
    if (A$link[arm] == "a1-6" && any(pos == "4")) return(TRUE)
  }
  FALSE
}

# Does anything other than a sialic acid (polysialic acid) sit on a sialic
# acid? No cell makes that; such a record is malformed.
#' @noRd
.has_residue_on_sialic <- function(A) {
  mono <- igraph::vertex_attr(A$g, "mono")   # without substituents
  kids <- which(A$parent > 0L)
  any(mono[A$parent[kids]] %in% .SIALIC & !(mono[kids] %in% .SIALIC))
}

# Is a fully defined structure a biosynthetically sensible N-glycan?
# Used to discard placements of floating parts that glyrepr proposes but a cell
# would not make (two sialic acids on one Gal, LacNAc on a sialic acid, ...).
#' @noRd
.is_plausible_n_glycan <- function(A) {
  core <- .core_nodes(A)
  if (is.na(core$bman)) return(FALSE)
  core_set <- c(core$root, core$chito, core$bman)
  n_kids <- function(v, monos) sum(A$mono[A$children[[v]]] %in% monos)

  for (v in seq_along(A$mono)) {
    m <- A$mono[v]
    if (!(v %in% core_set)) {
      q <- A$mono[A$parent[v]]
      ok <- switch(m,
        Neu5Ac = , Neu5Gc = q %in% c("Gal", "GalNAc", .SIALIC),
        Fuc    = q %in% c("GlcNAc", "Gal") && length(A$children[[v]]) == 0L,
        Gal    = , GalNAc = q %in% c("GlcNAc", "Gal"),
        GlcNAc = q %in% c("Man", "Gal"),
        Man    = q == "Man",
        Glc    = q %in% c("Man", "Glc"),
        TRUE
      )
      if (!ok) return(FALSE)
    }
    # How many of each residue a single residue can carry
    if (m %in% c("Gal", "GalNAc") && (n_kids(v, .SIALIC) > 1L || n_kids(v, "GlcNAc") > 2L)) return(FALSE)
    # A sialic acid caps its Gal: nothing else is added to that Gal
    if (m %in% c("Gal", "GalNAc") && n_kids(v, .SIALIC) == 1L &&
        length(A$children[[v]]) > 1L) return(FALSE)
    if (m == "GlcNAc" && !(v %in% core_set) &&
        (n_kids(v, c("Gal", "GalNAc")) > 1L || n_kids(v, "Fuc") > 1L)) return(FALSE)
    if (v %in% core$arms && n_kids(v, "GlcNAc") > 2L) return(FALSE)
    if (v == core$bman && (n_kids(v, "GlcNAc") > 1L || n_kids(v, "Man") > 2L)) return(FALSE)
    # Two children can't share one known position (e.g. two b1-2 GlcNAc)
    pos <- sub("^.*-", "", A$link[A$children[[v]]])
    pos <- pos[grepl("^[0-9]+$", pos)]
    if (anyDuplicated(pos)) return(FALSE)
  }
  # A GlcNAc on the beta-Man is the bisecting one: b1-4 (or unknown)
  for (k in A$children[[core$bman]]) {
    if (A$mono[k] == "GlcNAc" && !grepl("-(4|\\?)$", A$link[k])) return(FALSE)
  }
  TRUE
}

# Topology that still tells the a1-3 arm from the a1-6 arm: all linkages
# removed except those of the two core alpha-Man residues. So a triantennary
# glycan branched on the a1-3 arm and one branched on the a1-6 arm differ.
#' @noRd
.arm_key <- function(g) {
  A <- .tree_info(g)
  core <- .core_nodes(A)
  el <- igraph::as_edgelist(g, names = FALSE)
  if (nrow(el)) {
    link <- igraph::edge_attr(g, "linkage")
    keep <- el[, 2] %in% core$arms
    link[!keep] <- "??-?"
    g <- igraph::set_edge_attr(g, "linkage", value = link)
  }
  g <- igraph::set_graph_attr(g, "anomer", "??")
  .graph_iupac(g)
}

# Remove sialic acids (with anything on them), fucoses, LacDiNAc GalNAc and a
# bare bisecting GlcNAc. Returns the stripped graph, as a released (non-reduced) glycan.
#' @noRd
.strip_uncertain <- function(g) {
  A <- .tree_info(g)
  drop <- integer()
  for (v in which(A$mono %in% c(.SIALIC, "Fuc"))) drop <- c(drop, .descendants(A, v))
  # LacDiNAc GalNAc: whether a HexNAc is GalNAc is decided from evidence too
  for (v in which(A$mono == "GalNAc")) {
    if (A$parent[v] > 0L && A$mono[A$parent[v]] == "GlcNAc") drop <- c(drop, .descendants(A, v))
  }
  core <- .core_nodes(A)
  if (!is.na(core$bman)) {
    for (b in A$children[[core$bman]]) {
      if (A$mono[b] == "GlcNAc" && all(.descendants(A, b)[-1L] %in% drop)) {
        drop <- c(drop, .descendants(A, b))
      }
    }
  }
  g <- igraph::delete_vertices(g, unique(drop))
  igraph::V(g)$name <- as.character(seq_len(igraph::vcount(g)))
  igraph::set_graph_attr(g, "alditol", FALSE)
}

# Drop floating parts made only of sialic acids / fucoses (they are stripped
# anyway). Remaining floating parts lose their candidate-parent lists if any
# of those parents was removed.
#' @noRd
.drop_floating_uncertain <- function(g) {
  fp <- igraph::graph_attr(g, "floating_parts")
  if (is.null(fp) || !length(fp)) return(g)
  mono <- igraph::vertex_attr(g, "mono")
  drop_part <- vapply(fp, function(p) all(mono[p$nodes] %in% c(.SIALIC, "Fuc")), logical(1L))
  if (!any(drop_part)) return(g)

  del  <- unlist(lapply(fp[drop_part], function(p) p$nodes), use.names = FALSE)
  keep <- setdiff(seq_len(igraph::vcount(g)), del)
  remap <- function(i) { j <- match(i, keep); j[!is.na(j)] }
  fp2 <- lapply(fp[!drop_part], function(p) {
    pp <- remap(p$parents)
    list(root = match(p$root, keep), nodes = remap(p$nodes), linkage = p$linkage,
         parents = if (length(pp) < length(p$parents)) integer() else pp)
  })

  g <- igraph::delete_vertices(g, del)
  igraph::V(g)$name <- as.character(seq_len(igraph::vcount(g)))
  if (length(fp2)) igraph::set_graph_attr(g, "floating_parts", fp2)
  else igraph::delete_graph_attr(g, "floating_parts")
}

# Fill linkages that never vary in N-glycans, when a record left them unknown:
#   * chitobiose GlcNAc(b1-4)GlcNAc and Man(b1-4)GlcNAc;
#   * the two alpha-Man arms on the beta-Man are a1-3 and a1-6: if one is
#     known, the other is the other one;
#   * Man on Man is alpha; GlcNAc on Man or Gal is beta; Gal/GalNAc on GlcNAc
#     is beta.
# Nothing is assumed beyond that: antenna positions on the arms, Gal type 1
# vs type 2 and Gal on Gal (alpha-Gal epitope) stay as the record has them.
#' @noRd
.fill_invariant_linkages <- function(g) {
  A <- .tree_info(g)
  C <- .core_nodes(A)
  if (is.na(C$chito)) return(g)
  link <- A$link
  set_anomer <- function(l, a) sub("^\\?", a, l)
  set_pos    <- function(l, p) sub("-\\?$", paste0("-", p), l)

  link[C$chito] <- set_pos(set_anomer(link[C$chito], "b"), "4")
  if (!is.na(C$bman)) {
    link[C$bman] <- set_pos(set_anomer(link[C$bman], "b"), "4")
    arms <- C$arms
    if (length(arms) == 2L) {
      pos <- sub("^.*-", "", link[arms])
      known <- pos[pos %in% c("3", "6")]
      if (length(known) == 1L) {
        k <- arms[!(pos %in% c("3", "6"))]
        if (grepl("-\\?$", link[k])) link[k] <- set_pos(link[k], setdiff(c("3", "6"), known))
      }
    }
  }
  p <- A$parent
  pm <- ifelse(p > 0L, A$mono[pmax(p, 1L)], NA_character_)
  is_alpha <- A$mono == "Man" & pm %in% "Man"
  is_beta  <- (A$mono == "GlcNAc" & pm %in% c("Man", "Gal")) |
              (A$mono %in% c("Gal", "GalNAc") & pm %in% "GlcNAc")
  link[is_alpha] <- set_anomer(link[is_alpha], "a")
  link[is_beta]  <- set_anomer(link[is_beta], "b")

  el <- igraph::as_edgelist(g, names = FALSE)
  if (nrow(el)) g <- igraph::set_edge_attr(g, "linkage", value = link[el[, 2]])
  g
}

# How defined a linkage is: anomer known, position known (a single one).
#' @noRd
.link_specificity <- function(l) {
  if (is.na(l)) return(0)
  p <- strsplit(l, "-", fixed = TRUE)[[1L]]
  if (length(p) != 2L) return(0)
  an  <- !grepl("?", p[1L], fixed = TRUE)
  pos <- if (grepl("?", p[2L], fixed = TRUE)) 0 else if (grepl("/", p[2L], fixed = TRUE)) 0.5 else 1
  an + pos
}

# Map tree P (from node u) into tree Tt (from node v): same residues,
# compatible linkages. Returns an integer vector Tt-node per P-node (named by
# P-node), or NULL. Exact linkage matches are tried first.
#' @noRd
.embed_map <- function(P, u, Tt, v) {
  if (P$mono[u] != Tt$mono[v]) return(NULL)
  here <- stats::setNames(v, u)
  pc <- P$children[[u]]
  tc <- Tt$children[[v]]
  if (!length(pc)) return(here)
  if (length(pc) > length(tc)) return(NULL)
  maps <- matrix(list(), length(pc), length(tc))
  for (i in seq_along(pc)) for (j in seq_along(tc)) {
    if (.linkage_compatible(P$link[pc[i]], Tt$link[tc[j]])) {
      mm <- .embed_map(P, pc[i], Tt, tc[j])
      if (!is.null(mm)) maps[[i, j]] <- mm
    }
  }
  go <- function(i, used) {
    if (i > length(pc)) return(integer())
    js <- which(!used & !vapply(maps[i, ], is.null, logical(1L)))
    js <- js[order(!(Tt$link[tc[js]] %in% P$link[pc[i]]))]
    for (j in js) {
      used2 <- used; used2[j] <- TRUE
      rest <- go(i + 1L, used2)
      if (!is.null(rest)) return(c(maps[[i, j]], rest))
    }
    NULL
  }
  rest <- go(1L, rep(FALSE, length(tc)))
  if (is.null(rest)) NULL else c(here, rest)
}

# The consensus copies its linkages from the first record; give every shared
# residue the most specific linkage the records have for it, as long as no
# record contradicts it (records saying a1-3 and a1-6 leave it a1-?).
#' @noRd
.refine_core_linkages <- function(core, reps) {
  Ac <- .tree_info(core)
  link <- Ac$link
  seen <- vector("list", length(link))   # linkages the records have per residue
  for (r in reps) {
    B <- tryCatch(.tree_info(.parse_graph(r)), error = function(e) NULL)
    if (is.null(B)) next
    m <- .embed_map(Ac, Ac$root, B, B$root)
    if (is.null(m)) next
    for (k in names(m)) {
      u <- as.integer(k)
      seen[[u]] <- c(seen[[u]], B$link[m[[k]]])
    }
  }
  # A truncated core keeps either arm, so a record's arm position says little
  C <- .core_nodes(Ac)
  skip <- if (length(C$arms) == 1L) C$arms else integer()
  for (u in seq_along(link)) {
    if (u == Ac$root || u %in% skip || !length(seen[[u]])) next
    cand <- unique(seen[[u]])
    cand <- cand[order(-vapply(cand, .link_specificity, numeric(1L)))]
    for (c1 in cand) {
      if (.link_specificity(c1) <= .link_specificity(link[u])) break
      if (.linkage_compatible(link[u], c1) &&
          all(vapply(cand, function(c2) .linkage_compatible(c1, c2), logical(1L)))) {
        link[u] <- c1
        break
      }
    }
  }
  el <- igraph::as_edgelist(core, names = FALSE)
  if (nrow(el)) core <- igraph::set_edge_attr(core, "linkage", value = link[el[, 2]])
  core
}

# Every plausible, stripped, fully defined form of one record.
# (Stripping also removes LacDiNAc GalNAc: see .strip_uncertain().)
#' @noRd
.stripped_forms <- function(g, max_variants, min_arms = 0L) {
  # Malformed records (e.g. two antennae written in a row, so a GlcNAc sits on
  # a sialic acid) would lose part of their structure when the sialic acid is
  # stripped and pass as a smaller skeleton: leave them out.
  if (.has_residue_on_sialic(.tree_info(g))) return(character())
  floating <- length(igraph::graph_attr(g, "floating_parts")) > 0L
  variants <- if (!floating) {
    list(g)
  } else {
    g <- .drop_floating_uncertain(g)
    if (!length(igraph::graph_attr(g, "floating_parts"))) {
      list(g)
    } else {
      e <- tryCatch(
        glyrepr::enumerate_floating_localizations(glyrepr::glycan_structure(g),
                                                  max_variants = max_variants),
        error = function(e) NULL
      )
      if (is.null(e) || !nrow(e)) return(character())
      v <- .graphs_of(e$structure)
      v[vapply(v, function(x) .is_plausible_n_glycan(.tree_info(x)), logical(1L))]
    }
  }
  forms <- vapply(variants, function(x) {
    tryCatch({
      s <- .fill_invariant_linkages(.strip_uncertain(x))
      # Records without the full N-glycan core (GlcNAc-GlcNAc-Man, and both
      # alpha-Man arms when the composition has the hexoses for them) would
      # shrink the shared core structure; leave them out. A truncated core
      # (two Man, one arm) is a real structure class and is kept; a one-armed
      # record with 3+ Man (e.g. a linear Man-Man-Man) is not.
      A <- .tree_info(s)
      C <- .core_nodes(A)
      one_arm_ok <- sum(A$mono == "Man") <= 2L
      if (is.na(C$bman) || (length(C$arms) < min_arms && !one_arm_ok)) NA_character_ else .graph_iupac(s)
    }, error = function(e) NA_character_)
  }, character(1L))
  unique(forms[!is.na(forms)])
}

# ==============================================================================
# Core structure from N-glycan biosynthesis (no database record)
# ==============================================================================

#' @noRd
.parse_graph <- function(x) .graphs_of(glyrepr::as_glycan_structure(x))[[1L]]

# Core + antennae for a composition, before sialic acid / fucose / bisect are
# added back. Antennae: `antennae` if given, else at least 2 and at least one
# per sialic acid. Returns list(core, frags) or NULL if unsupported.
# `n_core_man = 2` builds a truncated core with a single alpha-Man arm (arm
# unknown, at most 2 antennae on it): for compositions whose hexoses can't
# fill the Man3 core and the Gal residues the rest of the composition needs.
#' @noRd
.build_core_structure <- function(comp, antennae = NULL, n_core_man = 3L) {
  n_hexnac <- comp[["HexNAc"]]
  n_hex    <- comp[["Hex"]]
  n_sia    <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]] + comp[["Neu5Gc"]]
  if (n_hexnac < 2L || n_hex < n_core_man) return(NULL)
  truncated <- n_core_man == 2L

  tail <- "Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  arms <- if (truncated) "Man(a1-?)" else "Man(a1-3)[Man(a1-6)]"
  n_glcnac <- n_hexnac - 2L

  # High-mannose: Man3 core, every other hexose floats (Glc beyond Man9).
  if (n_glcnac == 0L) {
    extra <- n_hex - n_core_man
    n_man <- min(extra, 6L)
    frags <- c(rep("Man(a1-", n_man), rep("Glc(a1-", extra - n_man))
    return(list(core  = .parse_graph(paste0(arms, tail)),
                frags = lapply(frags, .parse_graph)))
  }

  max_ant <- if (truncated) 2L else 4L
  a <- if (!is.null(antennae)) as.integer(antennae) else min(n_glcnac, max(2L, n_sia), max_ant)
  if (a < 1L || a > n_glcnac || a > max_ant) return(NULL)

  n_gal <- n_hex - n_core_man
  galactosylated <- n_gal >= a
  ant <- if (galactosylated) "Gal(b1-4)GlcNAc" else "GlcNAc"

  core <- if (truncated) {
    switch(as.character(a),
      `1` = paste0(ant, "(b1-2)Man(a1-?)", tail),
      `2` = paste0(ant, "(b1-2)[", ant, "(b1-?)]Man(a1-?)", tail))
  } else {
    switch(as.character(a),
      `1` = paste0(arms, tail),
      `2` = ,
      `3` = paste0(ant, "(b1-2)Man(a1-3)[", ant, "(b1-2)Man(a1-6)]", tail),
      `4` = paste0(ant, "(b1-2)[", ant, "(b1-4)]Man(a1-3)[", ant, "(b1-2)[",
                   ant, "(b1-6)]Man(a1-6)]", tail))
  }
  frags <- character()
  if (!truncated && a %in% c(1L, 3L)) frags <- c(frags, paste0(ant, "(b1-"))   # arm unknown

  if (galactosylated) {
    extra_gal    <- n_gal - a
    extra_glcnac <- n_glcnac - a
    n_lacnac <- min(extra_gal, extra_glcnac)
    frags <- c(frags, rep("Gal(b1-4)GlcNAc(b1-", n_lacnac),
               rep("Hex(?1-", extra_gal - n_lacnac))
    # Unpaired GlcNAc is left for the bisect rule.
  } else {
    frags <- c(frags, rep("Gal(b1-", n_gal))
  }
  list(core = .parse_graph(core), frags = lapply(frags, .parse_graph))
}

# Biosynthetic core structure that the composition and evidence can be fitted
# to: the full Man3 core if possible, else a truncated core with one alpha-Man
# arm (e.g. H3N3S1: two Man and a Gal for the sialic acid). Returns
# list(parts, res) or NULL.
#' @noRd
.biosynthetic_fit <- function(comp, antennae, core_fucose, bisecting_glcnac,
                              lacdinac, sialyl_lewis) {
  fit <- function(n_core_man, cf, bg, ld, sl, ant) {
    parts <- tryCatch(.build_core_structure(comp, ant, n_core_man), error = function(e) NULL)
    if (is.null(parts)) return(NULL)
    res <- tryCatch(.add_back(parts$core, parts$frags, comp, cf, bg, ld, ant, sl),
                    error = function(e) NULL)
    if (is.null(res) || !.matches_composition(res$iupac, comp)) return(NULL)
    list(parts = parts, res = res)
  }
  full <- fit(3L, core_fucose, bisecting_glcnac, lacdinac, sialyl_lewis, antennae)
  if (!is.null(full)) return(full)
  # The truncated core is for compositions that can't fill Man3 at all, not a
  # way around evidence that contradicts the composition: if Man3 fits
  # without the evidence, the evidence is what doesn't fit.
  if (!is.null(fit(3L, NA, NA, NA, NA, NULL))) return(NULL)
  fit(2L, core_fucose, bisecting_glcnac, lacdinac, sialyl_lewis, antennae)
}

# ==============================================================================
# Adding stripped residues back
# ==============================================================================

#' @noRd
.add_residue <- function(g, parent, mono, linkage) {
  n <- igraph::vcount(g)
  g <- igraph::add_vertices(g, 1L, name = as.character(n + 1L), mono = mono, sub = "")
  igraph::add_edges(g, c(parent, n + 1L), linkage = linkage)
}

#' @noRd
.count_in <- function(graphs, monos) {
  sum(vapply(graphs, function(g) sum(igraph::vertex_attr(g, "mono") %in% monos),
             numeric(1L)))
}

# Leaves that can carry a sialic acid.
#' @noRd
.sialic_sites <- function(g) {
  A <- .tree_info(g)
  which(A$mono %in% c("Gal", "GalNAc") & lengths(A$children) == 0L)
}

# Acceptor residues of one piece (the core structure or a fragment):
# antenna GlcNAc without / with a Gal or GalNAc cap (the core GlcNAc residues
# and a bisecting GlcNAc don't count), and terminal Gal / GalNAc.
#' @noRd
.acceptors <- function(g, is_core) {
  A <- .tree_info(g)
  skip <- integer()
  if (is_core) {
    C <- .core_nodes(A)
    skip <- c(C$root, C$chito)
    if (!is.na(C$bman)) {
      k <- A$children[[C$bman]]
      skip <- c(skip, k[A$mono[k] == "GlcNAc"])
    }
  }
  glc <- setdiff(which(A$mono == "GlcNAc"), skip)
  capped <- vapply(glc, function(v) any(A$mono[A$children[[v]]] %in% c("Gal", "GalNAc")),
                   logical(1L))
  leaf <- lengths(A$children) == 0L
  list(
    uncapped  = glc[!capped],
    capped    = glc[capped],
    gal_term  = which(A$mono == "Gal" & leaf),
    galx_term = which(A$mono %in% c("Gal", "GalNAc") & leaf),
    gal       = sum(A$mono == "Gal"),
    galnac    = sum(A$mono == "GalNAc")
  )
}

# Every way the residues missing from core + fragments can be assigned that
# fits the composition and the evidence. One row per option:
#   b  bisecting GlcNAc (0/1)       d  GalNAc capping a GlcNAc (LacDiNAc)
#   e  other GlcNAc (new antenna or extension on a Gal)
#   gl hexoses that are Gal capping a GlcNAc (the rest are Man/unknown)
#   c  core fucose (0/1); the other fucoses sit on antenna GlcNAc (a1-3/4,
#      only on capped GlcNAc) or terminal Gal (a1-2).
#' @noRd
.residue_options <- function(L, H, n_fuc, n_sia, st, has_bman, n_antennae,
                             core_fucose, bisecting_glcnac, lacdinac, antennae,
                             n_float_caps = 0L, sialyl_lewis = NA, n_sia_a23 = n_sia) {
  tot <- function(f) sum(vapply(st, f, numeric(1L)))
  U         <- tot(function(s) length(s$uncapped))
  capped    <- tot(function(s) length(s$capped)) + n_float_caps
  gal_term  <- tot(function(s) length(s$gal_term))
  galx_term <- tot(function(s) length(s$galx_term))
  gal       <- tot(function(s) s$gal)
  galnac    <- tot(function(s) s$galnac)

  bset <- if (isTRUE(bisecting_glcnac)) 1L else if (isFALSE(bisecting_glcnac) || !has_bman) 0L else 0:1
  if (isTRUE(bisecting_glcnac) && !has_bman) bset <- integer()
  cset <- if (isTRUE(core_fucose)) 1L else if (isFALSE(core_fucose) || n_fuc == 0L) 0L else 0:1
  if (!length(bset)) return(data.frame(b = integer(), d = integer(), e = integer(), gl = integer(), c = integer()))

  o <- expand.grid(b = bset, d = 0:L, gl = 0:H, c = cset)
  o$e <- L - o$b - o$d
  # New GlcNAc: an extra antenna (at most 4 in all, none if the antenna count
  # is given) or an extension on a Gal.
  ext_cap <- (if (is.null(antennae)) max(0L, 4L - n_antennae) else 0L) + gal + o$gl
  fa <- n_fuc - o$c
  keep <- o$e >= 0L &
    o$e <= ext_cap &
    o$d + o$gl <= U + o$e &                                   # one cap per GlcNAc
    o$c <= n_fuc &
    fa <= (capped + o$d + o$gl) + pmax(0L, gal_term + o$gl - n_sia) &
    n_sia <= galx_term + o$gl + o$d
  if (isTRUE(lacdinac))  keep <- keep & (o$d + galnac >= 1L)
  if (isFALSE(lacdinac)) keep <- keep & o$d == 0L
  # Sialyl Lewis: an a2-3 sialylated Gal whose GlcNAc carries a fucose.
  if (isTRUE(sialyl_lewis)) {
    keep <- keep & fa >= 1L & (gal + o$gl) >= 1L & n_sia_a23 >= 1L
  }
  # No sialyl Lewis: GlcNAc under a sialylated Gal can't carry a fucose.
  if (isFALSE(sialyl_lewis)) {
    sia_on_gal <- pmax(0L, n_sia - (galx_term - gal_term) - o$d)
    keep <- keep & fa <= (capped + o$d + o$gl - sia_on_gal) + pmax(0L, gal_term + o$gl - n_sia)
  }
  o[keep, c("b", "d", "e", "gl", "c"), drop = FALSE]
}

# Fucose linkage on an antenna GlcNAc follows its cap: type 2 (b1-4) -> a1-3,
# type 1 (b1-3) -> a1-4.
#' @noRd
.antenna_fuc_linkage <- function(A, v) {
  k <- A$children[[v]]
  cap <- k[A$mono[k] %in% c("Gal", "GalNAc")][1L]
  switch(A$link[cap], `b1-4` = "a1-3", `b1-3` = "a1-4", "a1-?")
}

#' @noRd
.set_linkage <- function(g, parent, child, linkage) {
  igraph::set_edge_attr(g, "linkage", igraph::get_edge_ids(g, c(parent, child)), linkage)
}

#' @noRd
.child_of <- function(A, v, monos) {
  k <- A$children[[v]]
  k[A$mono[k] %in% monos]
}

# Antennae that could become the sialyl Lewis unit: GlcNAc capped by a
# terminal Gal, with no fucose yet. Returns a list of c(glcnac, gal) pairs.
#' @noRd
.sle_units <- function(g, is_core) {
  A <- .tree_info(g)
  s <- .acceptors(g, is_core)
  out <- list()
  for (v in s$capped) {
    gal <- .child_of(A, v, "Gal")
    gal <- gal[lengths(A$children[gal]) == 0L]
    if (length(gal) && !length(.child_of(A, v, "Fuc"))) out <- c(out, list(c(v, gal[1L])))
  }
  out
}

# Could a record carry a sialyl Lewis unit at all? Needs a sialic acid that
# isn't a2-6 and a fucose that isn't the core a1-6 fucose (floating residues
# count as possible). Vectorised over a glycan_structure vector.
#' @noRd
.could_have_sialyl_lewis <- function(x) {
  if (!length(x)) return(logical())
  vapply(.graphs_of(x), function(g) {
    A <- .tree_info(g)
    for (p in igraph::graph_attr(g, "floating_parts")) {
      if (is.na(A$link[p$root]) && !is.null(p$linkage)) A$link[p$root] <- p$linkage
    }
    sia <- which(A$mono %in% .SIALIC)
    fuc <- which(A$mono == "Fuc")
    sia_ok <- any(is.na(A$link[sia]) | A$link[sia] != "a2-6")
    fuc_ok <- any(A$parent[fuc] != A$root | !grepl("-6$", A$link[fuc]))
    sia_ok && fuc_ok
  }, logical(1L))
}

# Write every Neu5Ac-Gal-[Fuc]GlcNAc unit as a type-neutral sialyl Lewis:
# Neu5Ac(a2-3)Gal(b1-3/4)[Fuc(a1-3/4)]GlcNAc.
#' @noRd
.neutral_sialyl_lewis <- function(g) {
  A <- .tree_info(g)
  for (v in which(A$mono == "GlcNAc")) {
    fuc <- .child_of(A, v, "Fuc")
    gal <- .child_of(A, v, "Gal")
    if (!length(fuc) || !length(gal)) next
    sia <- .child_of(A, gal[1L], "Neu5Ac")
    if (!length(sia) || identical(A$link[sia[1L]], "a2-6")) next
    g <- .set_linkage(g, v, fuc[1L], "a1-3/4")
    g <- .set_linkage(g, v, gal[1L], "b1-3/4")
    g <- .set_linkage(g, gal[1L], sia[1L], "a2-3")
  }
  g
}

#' Put sialic acids, fucoses, bisecting GlcNAc and LacDiNAc GalNAc back on
#' core + frags. A residue is placed only when every option that fits the
#' composition and the evidence puts it there; otherwise it floats.
#' @return list(iupac, placed = named logical, lacdinac_count, antenna_fucose)
#'   or NULL if the composition can't be matched.
#' @noRd
.add_back <- function(core, frags, comp, core_fucose, bisecting_glcnac,
                      lacdinac = NA, antennae = NULL, sialyl_lewis = NA) {
  placed <- c(core_fucose = FALSE, bisect = FALSE, sialic = FALSE,
              lacdinac = FALSE, antenna_fucose = FALSE, sialyl_lewis = FALSE)
  floats <- character()
  sle_roots <- integer()
  all_pieces <- function() c(list(core), frags)
  root_mono <- function(g) igraph::vertex_attr(g, "mono")[.tree_info(g)$root]

  # A lone GlcNAc fragment is just an extra HexNAc of unknown place (it could
  # as well be a LacDiNAc GalNAc): leave it to the options below. Not when the
  # antenna count is given: then it is that known antenna.
  if (is.null(antennae)) frags <- Filter(function(g) !(igraph::vcount(g) == 1L && root_mono(g) == "GlcNAc"), frags)
  # Floating Gal/GalNAc-rooted fragments cap some GlcNAc we can't point to.
  n_float_caps <- sum(vapply(frags, function(g) root_mono(g) %in% c("Gal", "GalNAc"), logical(1L)))

  L <-comp[["HexNAc"]] - .count_in(all_pieces(), c("GlcNAc", "GalNAc", "HexNAc"))
  H <- comp[["Hex"]]    - .count_in(all_pieces(), c("Man", "Gal", "Glc", "Hex"))
  if (L < 0L || H < 0L) return(NULL)
  n_fuc <- comp[["Fuc"]]
  n_sia <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]] + comp[["Neu5Gc"]]

  C <- .core_nodes(.tree_info(core))
  n_ant <- .antenna_count(.tree_info(core)) +
    sum(vapply(frags, function(g) root_mono(g) == "GlcNAc", logical(1L)))
  st <- lapply(seq_along(all_pieces()), function(i) .acceptors(all_pieces()[[i]], i == 1L))
  opt <- .residue_options(L, H, n_fuc, n_sia, st, !is.na(C$bman), n_ant,
                          core_fucose, bisecting_glcnac, lacdinac, antennae,
                          n_float_caps, sialyl_lewis,
                          n_sia_a23 = comp[["Neu5Ac"]] + comp[["a23neu5Ac"]])
  # Evidence the composition can't satisfy: no annotation rather than a
  # silently ignored constraint.
  if (!nrow(opt)) return(NULL)

  # --- Bisecting GlcNAc ---
  if (all(opt$b == 1L)) {
    core <- .add_residue(core, C$bman, "GlcNAc", "b1-4")
    placed["bisect"] <- TRUE
  }

  # --- HexNAc identity: GalNAc (LacDiNAc) or GlcNAc ---
  dmin <- min(opt$d); dmax <- max(opt$d)
  U <- sum(vapply(st, function(s) length(s$uncapped), numeric(1L)))
  if (dmin == dmax && dmin > 0L && dmin == U && all(opt$e == 0L) && all(opt$gl == 0L)) {
    # Every free antenna GlcNAc gets a GalNAc: unique sites
    pieces <- all_pieces()
    for (i in seq_along(pieces)) {
      for (v in st[[i]]$uncapped) pieces[[i]] <- .add_residue(pieces[[i]], v, "GalNAc", "b1-4")
    }
    core <- pieces[[1L]]; frags <- pieces[-1L]
    placed["lacdinac"] <- TRUE
  } else {
    floats <- c(floats, rep("{GalNAc(b1-4)}", dmin), rep("{HexNAc(?1-?)}", dmax - dmin))
  }
  n_glcnac_float <- L - dmax - placed[["bisect"]]
  floats <- c(floats, rep("{GlcNAc(b1-?)}", n_glcnac_float), rep("{Hex(?1-?)}", H))
  # Floating residues that could still become a Gal/GalNAc acceptor
  open_acceptors <- H > 0L || (!placed[["lacdinac"]] && dmax > 0L)

  sia <- c(rep("Neu5Ac|a2-?", comp[["Neu5Ac"]]),
           rep("Neu5Ac|a2-3", comp[["a23neu5Ac"]]),
           rep("Neu5Ac|a2-6", comp[["a26neu5Ac"]]),
           rep("Neu5Gc|a2-?", comp[["Neu5Gc"]]))

  # --- Sialyl Lewis: placed when only one antenna (Gal-capped GlcNAc) can
  # carry it. When several core antennae could, they are all detached and
  # float, one of them as the whole sialyl Lewis antenna, so its sialic acid
  # and fucose stay on the same GlcNAc-Gal.
  if (isTRUE(sialyl_lewis) && !open_acceptors && n_float_caps == 0L) {
    pieces <- all_pieces()
    units <- lapply(seq_along(pieces), function(i) .sle_units(pieces[[i]], i == 1L))
    n_units <- sum(lengths(units))
    if (n_units == 1L || (n_units > 1L && length(units[[1L]]) == n_units)) {
      i <- which(lengths(units) > 0L)[1L]
      u <- units[[i]][[1L]]
      pieces[[i]] <- .add_residue(pieces[[i]], u[2L], "Neu5Ac", "a2-3")
      pieces[[i]] <- .add_residue(pieces[[i]], u[1L], "Fuc", "a1-3/4")
      # Vertices are only appended from here on, so these ids stay valid
      if (n_units > 1L) sle_roots <- vapply(units[[1L]], function(x) as.integer(x[1L]), integer(1L))
      core <- pieces[[1L]]; frags <- pieces[-1L]
      used <- match("Neu5Ac|a2-3", sia)
      if (is.na(used)) used <- match("Neu5Ac|a2-?", sia)
      sia <- sia[-used]
      placed["sialyl_lewis"] <- TRUE
    }
  }

  # --- Sialic acids: placed only if they fill every free Gal/GalNAc and are
  # all of the same kind; otherwise each floats with what is known about it.
  if (length(sia)) {
    pieces <- all_pieces()
    sites  <- lapply(pieces, .sialic_sites)
    if (!open_acceptors && sum(lengths(sites)) == length(sia) && length(unique(sia)) == 1L) {
      kind <- strsplit(sia[1L], "|", fixed = TRUE)[[1L]]
      for (i in seq_along(pieces)) {
        for (s in sites[[i]]) pieces[[i]] <- .add_residue(pieces[[i]], s, kind[1L], kind[2L])
      }
      core <- pieces[[1L]]; frags <- pieces[-1L]
      placed["sialic"] <- TRUE
    } else {
      # Sialyl Lewis evidence: at least one floating sialic acid is a2-3
      if (isTRUE(sialyl_lewis) && !placed[["sialyl_lewis"]] && !("Neu5Ac|a2-3" %in% sia)) {
        sia[match("Neu5Ac|a2-?", sia)] <- "Neu5Ac|a2-3"
      }
      floats <- c(floats, vapply(strsplit(sia, "|", fixed = TRUE), function(k) {
        paste0("{", k[1L], "(", k[2L], ")}")
      }, character(1L)))
    }
  }

  # --- Fucose: core when every option has it there (evidence, or no antenna
  # site could take it); antenna fucoses placed when they fill every site.
  fuc_left <- n_fuc - placed[["sialyl_lewis"]]
  if (n_fuc > 0L && all(opt$c == 1L)) {
    core <- .add_residue(core, .tree_info(core)$root, "Fuc", "a1-6")
    fuc_left <- fuc_left - 1L
    placed["core_fucose"] <- TRUE
  }
  core_known <- all(opt$c == opt$c[1L])
  if (fuc_left > 0L && core_known && !open_acceptors && n_float_caps == 0L &&
      placed[["sialic"]] == (length(sia) > 0L)) {
    pieces <- all_pieces()
    sites <- lapply(seq_along(pieces), function(i) {
      s <- .acceptors(pieces[[i]], i == 1L)
      A <- .tree_info(pieces[[i]])
      glc <- s$capped[!vapply(s$capped, function(v) length(.child_of(A, v, "Fuc")) > 0L, logical(1L))]
      if (isFALSE(sialyl_lewis)) {
        # A fucose here would make a sialyl Lewis unit
        sialylated <- vapply(glc, function(v) {
          any(vapply(.child_of(A, v, "Gal"), function(g) length(.child_of(A, g, .SIALIC)) > 0L, logical(1L)))
        }, logical(1L))
        glc <- glc[!sialylated]
      }
      list(glc = glc, gal = s$gal_term)
    })
    if (sum(vapply(sites, function(s) length(s$glc) + length(s$gal), numeric(1L))) == fuc_left) {
      for (i in seq_along(pieces)) {
        A <- .tree_info(pieces[[i]])
        for (v in sites[[i]]$glc) pieces[[i]] <- .add_residue(pieces[[i]], v, "Fuc", .antenna_fuc_linkage(A, v))
        for (v in sites[[i]]$gal) pieces[[i]] <- .add_residue(pieces[[i]], v, "Fuc", "a1-2")
      }
      core <- pieces[[1L]]; frags <- pieces[-1L]
      fuc_left <- 0L
      placed["antenna_fucose"] <- TRUE
    }
  }
  fuc_floats <- rep("{Fuc(a1-?)}", fuc_left)
  if (isTRUE(sialyl_lewis) && !placed[["sialyl_lewis"]] && fuc_left > 0L &&
      !(placed[["antenna_fucose"]])) {
    fuc_floats[1L] <- "{Fuc(a1-3/4)}"   # the sialyl Lewis fucose
  }
  floats <- c(floats, fuc_floats)

  if (isTRUE(sialyl_lewis)) {
    core  <- .neutral_sialyl_lewis(core)
    frags <- lapply(frags, .neutral_sialyl_lewis)
    placed["sialyl_lewis"] <- any(grepl("Fuc(a1-3/4)", vapply(all_pieces(), .graph_iupac, character(1L)),
                                        fixed = TRUE))
    # Several antennae could carry the unit and they now differ: which one is
    # the sialyl Lewis antenna is unknown, so all of them float.
    if (length(sle_roots)) {
      A <- .tree_info(core)
      detached <- lapply(sle_roots, function(r) .descendants(A, r))
      new_frags <- lapply(seq_along(sle_roots), function(k) {
        .subgraph(A, detached[[k]], sub("-.*$", "", A$link[sle_roots[k]]))
      })
      if (length(unique(vapply(new_frags, .graph_iupac, character(1L)))) > 1L) {
        core <- .subgraph(A, setdiff(seq_along(A$mono), unlist(detached)),
                          igraph::graph_attr(A$g, "anomer"),
                          isTRUE(igraph::graph_attr(A$g, "alditol")))
        frags <- c(frags, new_frags)
      }
    }
  }

  iupac <- tryCatch({
    s <- paste0(paste(c(vapply(frags, .fragment_iupac, character(1L)), floats), collapse = ""),
                .graph_iupac(core))
    as.character(glyrepr::as_glycan_structure(s))
  }, error = function(e) NA_character_)
  if (is.na(iupac)) return(NULL)

  fa <- n_fuc - opt$c
  list(
    iupac          = iupac,
    placed         = placed,
    # Hexoses in no piece: stripping never removes a hexose, so these are
    # residues the structure it started from did not have.
    unexplained_hex = as.integer(H),
    lacdinac_count = if (dmin == dmax) as.integer(dmin + sum(vapply(st, function(s) s$galnac, numeric(1L)))) else NA_integer_,
    antenna_fucose = if (all(fa > 0L)) TRUE else if (all(fa == 0L)) FALSE else NA
  )
}

# Does an annotation have exactly the composition's residues?
#' @noRd
.matches_composition <- function(iupac, comp) {
  # Counted on the graph: glyrepr's count_mono() can't count concrete residues
  # in a structure that also has generic ones (e.g. a floating HexNAc).
  mono <- igraph::vertex_attr(.parse_graph(iupac), "mono")
  n_sia <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]]
  isTRUE(all(
    sum(mono %in% c("Hex", "Man", "Gal", "Glc"))          == comp[["Hex"]],
    sum(mono %in% c("HexNAc", "GlcNAc", "GalNAc"))        == comp[["HexNAc"]],
    sum(mono %in% c("dHex", "Fuc"))                       == comp[["Fuc"]],
    sum(mono == "Neu5Ac")                                 == n_sia,
    sum(mono == "Neu5Gc")                                 == comp[["Neu5Gc"]],
    length(mono) == comp[["Hex"]] + comp[["HexNAc"]] + comp[["Fuc"]] + n_sia + comp[["Neu5Gc"]]
  ))
}

# ==============================================================================
# Main internal helper
# ==============================================================================

#' Evidence-limited annotation of one composition
#'
#' @param iupac,conf Candidate records (may be empty) and their glydb
#'   confidence.
#' @param comp Parsed composition.
#' @return list(iupac, source, antenna_count, n_floating, skeletons, placed,
#'   lacdinac_count, antenna_fucose), the last two NA when undetermined, with
#'   `iupac = NA` if nothing could be built.
#' @noRd
evidence_annotation <- function(iupac, conf, comp,
                                core_fucose        = NA,
                                bisecting_glcnac   = NA,
                                antennae           = NULL,
                                lacdinac           = NA,
                                sialyl_lewis       = NA,
                                no_evidence_weight = 0.25,
                                min_prob           = 0.05,
                                max_variants       = 1024L,
                                consensus_support  = 0.8,
                                unusual_branch_weight = 0.25) {
  fail <- list(iupac = NA_character_, source = "none", antenna_count = NA_integer_,
               n_floating = NA_integer_, skeletons = NULL, placed = NULL,
               lacdinac_count = NA_integer_, antenna_fucose = NA)
  n_sia <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]] + comp[["Neu5Gc"]]

  # --- 1-2. Stripped forms of every record ---------------------------------
  forms <- data.frame(form = character(), weight = numeric(), stringsAsFactors = FALSE)
  if (length(iupac)) {
    w <- tapply(.evidence_weight(conf, no_evidence_weight), as.character(iupac), sum)
    graphs <- .graphs_of(glyrepr::as_glycan_structure(names(w)))
    min_arms <- if (comp[["Hex"]] >= 3L) 2L else 0L
    pieces <- lapply(seq_along(w), function(i) {
      f <- .stripped_forms(graphs[[i]], max_variants, min_arms)
      if (!length(f)) return(NULL)
      data.frame(form = f, weight = w[[i]] / length(f), stringsAsFactors = FALSE)
    })
    forms <- do.call(rbind, c(list(forms), pieces))
  }

  # --- 3. Weight stripped topologies; keep the realistic ones ---------------
  skeletons <- NULL
  if (nrow(forms)) {
    forms$form <- .canonical_iupac(forms$form)
    fg <- .graphs_of(glyrepr::as_glycan_structure(forms$form))
    forms$key      <- vapply(fg, .arm_key, character(1L))
    forms$antennae <- vapply(fg, function(g) .antenna_count(.tree_info(g)), integer(1L))
    # Arms likely swapped: counted, but at `unusual_branch_weight` of the weight
    unusual <- vapply(fg, function(g) .unusual_branching(.tree_info(g)), logical(1L))
    forms$weight[unusual] <- forms$weight[unusual] * unusual_branch_weight

    if (!is.null(antennae)) {
      forms <- forms[forms$antennae == antennae, , drop = FALSE]
    } else if (any(forms$antennae >= n_sia)) {
      forms <- forms[forms$antennae >= n_sia, , drop = FALSE]
    }
  }
  if (nrow(forms)) {
    sup  <- tapply(forms$weight, forms$key, sum)
    keys <- names(sup)[order(-sup, names(sup))]
    rep_form <- vapply(keys, function(k) {
      m <- forms[forms$key == k, , drop = FALSE]
      .pick_representative(m$form, m$weight)
    }, character(1L))
    prob <- as.numeric(sup[keys]) / sum(sup)
    skeletons <- data.frame(
      skeleton_iupac = unname(rep_form),
      probability    = prob,
      antennae       = forms$antennae[match(keys, forms$key)],
      stringsAsFactors = FALSE, row.names = NULL
    )
  }

  # --- 4. Core structure: database consensus, else biosynthesis ------------
  parts <- NULL
  source <- "database"
  bio <- .biosynthetic_fit(comp, antennae, core_fucose, bisecting_glcnac,
                           lacdinac, sialyl_lewis)
  if (!is.null(skeletons)) {
    use <- which(skeletons$probability >= min_prob)
    if (!length(use)) use <- 1L
    reps <- skeletons$skeleton_iupac[use]
    # The biosynthetic core structure joins the consensus, so only what the
    # records share with it is placed:
    #   * without antenna evidence, antennae beyond the baseline (2, or one per
    #     sialic acid) and their arm are not known, so extra LacNAc units float;
    #   * with an antenna count, the count is known but not which arm carries
    #     an extension (poly-LacNAc, alpha-Gal, ...) or an unusual branch; with
    #     few records left, one record's arm details would otherwise be placed
    #     as fact.
    must <- if (comp[["HexNAc"]] > 2L && !is.null(bio)) .graph_iupac(bio$parts$core) else character()
    # A residue is placed when skeletons holding `consensus_support` of the
    # weight carry it, so small minorities (a hybrid among complex records, a
    # few odd records) don't veto the dominant structure.
    parts <- .consensus_parts(skeletons$skeleton_iupac, skeletons$probability,
                              consensus_support, must)
    if (!is.null(parts)) {
      # Database records only: the biosynthetic core's Gal(b1-4) etc. are
      # assumptions, not record linkages.
      parts$core <- tryCatch(.refine_core_linkages(parts$core, skeletons$skeleton_iupac[use]),
                             error = function(e) parts$core)
    }
  }

  # --- 5. Add stripped residues back ----------------------------------------
  res <- if (is.null(parts)) NULL else
    .add_back(parts$core, parts$frags, comp, core_fucose, bisecting_glcnac,
              lacdinac, antennae, sialyl_lewis)
  # The database skeletons explain too little when hexoses are left that none
  # of them has; biosynthesis is used instead if it places every hexose, and
  # only when its LacNAc antennae are not a guess: LacDiNAc is ruled out, or
  # no HexNAc is spare (antenna GlcNAc beyond the Gal residues) to be a GalNAc.
  spare_hexnac <- comp[["HexNAc"]] - 2L - isTRUE(bisecting_glcnac) - (comp[["Hex"]] - 3L)
  short <- !is.null(res) && isTRUE(res$unexplained_hex > 0L) &&
    !is.null(bio) && isTRUE(bio$res$unexplained_hex == 0L) &&
    (isFALSE(lacdinac) || spare_hexnac <= 0L)
  if (is.null(res) || short || !.matches_composition(res$iupac, comp)) {
    # No usable database core (no records, or unusual ones): biosynthesis.
    if (is.null(bio)) return(fail)
    source <- "biosynthesis"
    parts <- bio$parts
    res <- bio$res
  }

  # Antenna count is known only if nothing GlcNAc-rooted floats.
  floating_glcnac <- any(vapply(parts$frags, function(g) {
    igraph::vertex_attr(g, "mono")[.tree_info(g)$root] == "GlcNAc"
  }, logical(1L))) || grepl("{GlcNAc(", res$iupac, fixed = TRUE) ||
    grepl("{HexNAc(", res$iupac, fixed = TRUE)
  n_ant <- if (!is.null(antennae)) {
    as.integer(antennae)
  } else if (floating_glcnac) {
    NA_integer_
  } else {
    .antenna_count(.tree_info(parts$core))
  }

  list(
    iupac         = res$iupac,
    source        = source,
    antenna_count = n_ant,
    n_floating    = lengths(regmatches(res$iupac, gregexpr("{", res$iupac, fixed = TRUE))),
    skeletons     = skeletons,
    placed        = res$placed,
    lacdinac_count = res$lacdinac_count,
    antenna_fucose = res$antenna_fucose
  )
}

# ==============================================================================
# Output row for composition_to_iupac()
# ==============================================================================

#' One composition_to_iupac() row holding the evidence-limited annotation.
#' @noRd
.evidence_row <- function(ev, composition, glycan_type, species, comp,
                          core_fucose, bisecting_glcnac, antennae, ambiguity,
                          lacdinac = NA, sialyl_lewis = NA) {
  row <- empty_glycan_result(composition, glycan_type)
  iupac <- ev$iupac

  given <- c(
    if (!is.na(core_fucose))      paste0("core fucose = ", core_fucose),
    if (!is.na(bisecting_glcnac)) paste0("bisecting GlcNAc = ", bisecting_glcnac),
    if (!is.na(lacdinac))         paste0("LacDiNAc = ", lacdinac),
    if (!is.na(sialyl_lewis))     paste0("sialyl Lewis = ", sialyl_lewis),
    if (!is.null(antennae))      paste0("antennae = ", antennae),
    if (comp[["a23neu5Ac"]] > 0L) paste0(comp[["a23neu5Ac"]], " x a2-3 Neu5Ac (Am)"),
    if (comp[["a26neu5Ac"]] > 0L) paste0(comp[["a26neu5Ac"]], " x a2-6 Neu5Ac (E)")
  )
  links <- c(if (comp[["Neu5Ac"]] > 0L) "a2-?", if (comp[["a23neu5Ac"]] > 0L) "a2-3",
             if (comp[["a26neu5Ac"]] > 0L) "a2-6")

  row$candidate_rank     <- 1L
  row$glycan_class       <- paste0("evidence-limited ", glycan_type, "-glycan annotation")
  row$structural_isomer  <- "evidence_annotation"
  row$iupac_condensed    <- iupac
  row$core_fucose        <- if (comp[["Fuc"]] == 0L) FALSE else if (isTRUE(ev$placed[["core_fucose"]])) TRUE else NA
  row$bisecting_glcnac   <- if (isTRUE(ev$placed[["bisect"]])) TRUE else if (grepl("{GlcNAc(", iupac, fixed = TRUE) || grepl("{HexNAc(", iupac, fixed = TRUE)) NA else FALSE
  row$antenna_fucose     <- ev$antenna_fucose
  row$lacdinac_count     <- ev$lacdinac_count
  if (isTRUE(sialyl_lewis)) row$terminal_fucose_position <- "sialyl Lewis (SLeX or SLeA)"
  row$antenna_count      <- ev$antenna_count
  row$sialyl_linkage     <- if (length(links)) paste(links, collapse = "; ") else NA_character_
  row$features_confirmed <- if (length(given)) paste("evidence given:", paste(given, collapse = "; ")) else "composition only"
  row$features_assumed   <- if (ev$n_floating > 0L) {
    paste0(ev$n_floating, " residue group(s) in {} have an undetermined position")
  } else {
    "every residue placed (unique site or evidence)"
  }
  row$warnings <- if (ev$source == "biosynthesis") {
    "No usable database record: core structure built from N-glycan biosynthesis rules."
  } else {
    "Core structure shared by the database topologies; positions without evidence left floating."
  }
  row$species            <- species
  row$db_match_status    <- if (ev$source == "biosynthesis") "biosynthesis_only" else "database_consensus"
  row$topology_status    <- "evidence"
  row$topology_iupac     <- iupac
  row$ambiguity          <- ambiguity
  row
}
