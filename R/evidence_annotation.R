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
#      allows, floating otherwise.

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

# Remove sialic acids (with anything on them), fucoses and a bare bisecting
# GlcNAc. Returns the stripped graph, as a released (non-reduced) glycan.
#' @noRd
.strip_uncertain <- function(g) {
  A <- .tree_info(g)
  drop <- integer()
  for (v in which(A$mono %in% c(.SIALIC, "Fuc"))) drop <- c(drop, .descendants(A, v))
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

# Every plausible, stripped, fully defined form of one record.
#' @noRd
.stripped_forms <- function(g, max_variants) {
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
    tryCatch(.graph_iupac(.strip_uncertain(x)), error = function(e) NA_character_)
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
#' @noRd
.build_core_structure <- function(comp, antennae = NULL) {
  n_hexnac <- comp[["HexNAc"]]
  n_hex    <- comp[["Hex"]]
  n_sia    <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]] + comp[["Neu5Gc"]]
  if (n_hexnac < 2L || n_hex < 3L) return(NULL)

  tail <- "Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  n_glcnac <- n_hexnac - 2L

  # High-mannose: Man3 core, every other hexose floats (Glc beyond Man9).
  if (n_glcnac == 0L) {
    extra <- n_hex - 3L
    n_man <- min(extra, 6L)
    frags <- c(rep("Man(a1-", n_man), rep("Glc(a1-", extra - n_man))
    return(list(core  = .parse_graph(paste0("Man(a1-3)[Man(a1-6)]", tail)),
                frags = lapply(frags, .parse_graph)))
  }

  a <- if (!is.null(antennae)) as.integer(antennae) else min(n_glcnac, max(2L, n_sia), 4L)
  if (a < 1L || a > n_glcnac || a > 4L) return(NULL)

  n_gal <- n_hex - 3L
  galactosylated <- n_gal >= a
  ant <- if (galactosylated) "Gal(b1-4)GlcNAc" else "GlcNAc"

  core <- switch(as.character(a),
    `1` = paste0("Man(a1-3)[Man(a1-6)]", tail),
    `2` = ,
    `3` = paste0(ant, "(b1-2)Man(a1-3)[", ant, "(b1-2)Man(a1-6)]", tail),
    `4` = paste0(ant, "(b1-2)[", ant, "(b1-4)]Man(a1-3)[", ant, "(b1-2)[",
                 ant, "(b1-6)]Man(a1-6)]", tail)
  )
  frags <- character()
  if (a %in% c(1L, 3L)) frags <- c(frags, paste0(ant, "(b1-"))   # arm unknown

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

#' Put sialic acids, fucoses and extra GlcNAc back on core + frags.
#' @return list(iupac, placed = named logical) or NULL if the composition
#'   can't be matched.
#' @noRd
.add_back <- function(core, frags, comp, core_fucose, bisecting_glcnac) {
  placed <- c(core_fucose = FALSE, bisect = FALSE, sialic = FALSE)
  floats <- character()

  # HexNAc: anything missing is an extra GlcNAc (bisecting or of unknown place)
  hexnac_left <- comp[["HexNAc"]] - .count_in(c(list(core), frags), c("GlcNAc", "GalNAc", "HexNAc"))
  hex_left    <- comp[["Hex"]] - .count_in(c(list(core), frags), c("Man", "Gal", "Glc", "Hex"))
  if (hexnac_left < 0L || hex_left < 0L) return(NULL)
  if (hexnac_left > 0L && isTRUE(bisecting_glcnac)) {
    C <- .core_nodes(.tree_info(core))
    if (!is.na(C$bman)) {
      core <- .add_residue(core, C$bman, "GlcNAc", "b1-4")
      hexnac_left <- hexnac_left - 1L
      placed["bisect"] <- TRUE
    }
  }
  # Evidence the composition can't satisfy: no annotation rather than a
  # silently ignored constraint.
  if (isTRUE(bisecting_glcnac) && !placed[["bisect"]]) return(NULL)
  if (isTRUE(core_fucose) && comp[["Fuc"]] == 0L) return(NULL)
  floats <- c(floats, rep("{GlcNAc(b1-?)}", hexnac_left), rep("{Hex(?1-?)}", hex_left))

  # Fucose: core only with evidence, otherwise its position is unknown
  n_fuc <- comp[["Fuc"]]
  if (n_fuc > 0L && isTRUE(core_fucose)) {
    core <- .add_residue(core, .tree_info(core)$root, "Fuc", "a1-6")
    n_fuc <- n_fuc - 1L
    placed["core_fucose"] <- TRUE
  }
  floats <- c(floats, rep("{Fuc(a1-?)}", n_fuc))

  # Sialic acids: placed only if they fill every free Gal/GalNAc and are all
  # of the same kind; otherwise each one floats with what is known about it.
  sia <- c(rep("Neu5Ac|a2-?", comp[["Neu5Ac"]]),
           rep("Neu5Ac|a2-3", comp[["a23neu5Ac"]]),
           rep("Neu5Ac|a2-6", comp[["a26neu5Ac"]]),
           rep("Neu5Gc|a2-?", comp[["Neu5Gc"]]))
  if (length(sia)) {
    pieces <- c(list(core), frags)
    sites  <- lapply(pieces, .sialic_sites)
    if (sum(lengths(sites)) == length(sia) && length(unique(sia)) == 1L) {
      kind <- strsplit(sia[1L], "|", fixed = TRUE)[[1L]]
      for (i in seq_along(pieces)) {
        for (s in sites[[i]]) pieces[[i]] <- .add_residue(pieces[[i]], s, kind[1L], kind[2L])
      }
      core  <- pieces[[1L]]
      frags <- pieces[-1L]
      placed["sialic"] <- TRUE
    } else {
      floats <- c(floats, vapply(strsplit(sia, "|", fixed = TRUE), function(k) {
        paste0("{", k[1L], "(", k[2L], ")}")
      }, character(1L)))
    }
  }

  iupac <- tryCatch({
    s <- paste0(paste(c(vapply(frags, .fragment_iupac, character(1L)), floats), collapse = ""),
                .graph_iupac(core))
    as.character(glyrepr::as_glycan_structure(s))
  }, error = function(e) NA_character_)
  if (is.na(iupac)) return(NULL)
  list(iupac = iupac, placed = placed)
}

# Does an annotation have exactly the composition's residues?
#' @noRd
.matches_composition <- function(iupac, comp) {
  s <- glyrepr::as_glycan_structure(iupac)
  n_sia <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]]
  all(
    glyrepr::count_mono(s, "Hex")    == comp[["Hex"]],
    glyrepr::count_mono(s, "HexNAc") == comp[["HexNAc"]],
    glyrepr::count_mono(s, "Fuc")    == comp[["Fuc"]],
    glyrepr::count_mono(s, "Neu5Ac") == n_sia,
    glyrepr::count_mono(s, "Neu5Gc") == comp[["Neu5Gc"]]
  )
}

# ==============================================================================
# Main internal helper
# ==============================================================================

#' Evidence-limited annotation of one composition
#'
#' @param iupac,conf Candidate records (may be empty) and their glydb
#'   confidence.
#' @param comp Parsed composition.
#' @return list(iupac, source, antenna_count, n_floating, skeletons, placed),
#'   with `iupac = NA` if nothing could be built.
#' @noRd
evidence_annotation <- function(iupac, conf, comp,
                                core_fucose        = NA,
                                bisecting_glcnac   = NA,
                                antennae           = NULL,
                                no_evidence_weight = 0.25,
                                min_prob           = 0.05,
                                max_variants       = 1024L) {
  fail <- list(iupac = NA_character_, source = "none", antenna_count = NA_integer_,
               n_floating = NA_integer_, skeletons = NULL, placed = NULL)
  n_sia <- comp[["Neu5Ac"]] + comp[["a23neu5Ac"]] + comp[["a26neu5Ac"]] + comp[["Neu5Gc"]]

  # --- 1-2. Stripped forms of every record ---------------------------------
  forms <- data.frame(form = character(), weight = numeric(), stringsAsFactors = FALSE)
  if (length(iupac)) {
    w <- tapply(.evidence_weight(conf, no_evidence_weight), as.character(iupac), sum)
    graphs <- .graphs_of(glyrepr::as_glycan_structure(names(w)))
    pieces <- lapply(seq_along(w), function(i) {
      f <- .stripped_forms(graphs[[i]], max_variants)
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
  if (!is.null(skeletons)) {
    use <- which(skeletons$probability >= min_prob)
    if (!length(use)) use <- 1L
    reps <- skeletons$skeleton_iupac[use]
    # Without antenna evidence, antennae beyond the baseline (2, or one per
    # sialic acid) and their arm are not known: the minimal biosynthetic core
    # structure joins the consensus, so extra LacNAc units float.
    if (is.null(antennae) && comp[["HexNAc"]] > 2L) {
      minimal <- tryCatch(.build_core_structure(comp), error = function(e) NULL)
      if (!is.null(minimal)) reps <- c(reps, .graph_iupac(minimal$core))
    }
    parts <- .consensus_parts(reps)
  }
  if (is.null(parts)) {
    source <- "biosynthesis"
    parts <- tryCatch(.build_core_structure(comp, antennae), error = function(e) NULL)
  }
  if (is.null(parts)) return(fail)

  # --- 5. Add stripped residues back ----------------------------------------
  res <- .add_back(parts$core, parts$frags, comp, core_fucose, bisecting_glcnac)
  if (is.null(res) || !.matches_composition(res$iupac, comp)) {
    if (source == "database") {
      # Database core didn't fit (unusual records): fall back to biosynthesis.
      parts <- tryCatch(.build_core_structure(comp, antennae), error = function(e) NULL)
      res <- if (is.null(parts)) NULL else .add_back(parts$core, parts$frags, comp,
                                                     core_fucose, bisecting_glcnac)
      source <- "biosynthesis"
      if (is.null(res) || !.matches_composition(res$iupac, comp)) return(fail)
    } else {
      return(fail)
    }
  }

  # Antenna count is known only if nothing GlcNAc-rooted floats.
  floating_glcnac <- any(vapply(parts$frags, function(g) {
    igraph::vertex_attr(g, "mono")[.tree_info(g)$root] == "GlcNAc"
  }, logical(1L))) || grepl("{GlcNAc(", res$iupac, fixed = TRUE)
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
    placed        = res$placed
  )
}

# ==============================================================================
# Output row for composition_to_iupac()
# ==============================================================================

#' One composition_to_iupac() row holding the evidence-limited annotation.
#' @noRd
.evidence_row <- function(ev, composition, glycan_type, species, comp,
                          core_fucose, bisecting_glcnac, antennae, ambiguity) {
  row <- empty_glycan_result(composition, glycan_type)
  iupac <- ev$iupac

  given <- c(
    if (!is.na(core_fucose))      paste0("core fucose = ", core_fucose),
    if (!is.na(bisecting_glcnac)) paste0("bisecting GlcNAc = ", bisecting_glcnac),
    if (!is.null(antennae))       paste0("antennae = ", antennae),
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
  row$bisecting_glcnac   <- if (isTRUE(ev$placed[["bisect"]])) TRUE else if (grepl("{GlcNAc(", iupac, fixed = TRUE)) NA else FALSE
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
