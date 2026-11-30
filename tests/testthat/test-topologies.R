# tests/testthat/test-topologies.R
#
# Topology-level ranking: grouping records, probabilities, ambiguity and
# consensus structures.

skip_if_not_installed("glyrepr")

bi_a26 <- "Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
bi_a23 <- "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
bi_ol  <- "Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc-ol(?1-"
bi_mask <- "Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"

# H6N5S1 isomers: triantennary (branch on the a1-3 or the a1-6 arm)
tri_13 <- "Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)[Gal(b1-4)GlcNAc(b1-2)[Gal(b1-4)GlcNAc(b1-4)]Man(a1-3)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
tri_16 <- "Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)[Gal(b1-4)GlcNAc(b1-6)]Man(a1-6)[Gal(b1-4)GlcNAc(b1-2)Man(a1-3)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"

test_that(".evidence_weight() undoes glydb's log count", {
  expect_equal(.evidence_weight(c(-1, 0, log(3), NA)), c(0.25, 1, 3, 0.25))
  expect_equal(.evidence_weight(-1, no_evidence_weight = 0.1), 0.1)
})

test_that(".mask_unresolvable() hides sialic acid linkages unless asked", {
  expect_equal(.mask_unresolvable(bi_a26), bi_mask)
  expect_equal(.mask_unresolvable(bi_a26, keep_sialyl_linkage = TRUE), bi_a26)
  expect_equal(.mask_unresolvable("Neu5Ac(?2-?)Gal(b1-"), "Neu5Ac(a2-?)Gal(b1-")
})

test_that(".topology_key() ignores linkages and the reduced end", {
  k <- .topology_key(glyrepr::as_glycan_structure(c(bi_a26, bi_a23, bi_ol, tri_13)))
  expect_equal(k[1], k[2])
  expect_equal(k[1], k[3])
  expect_false(k[1] == k[4])
})

test_that("summarise_topologies() pools records of one topology", {
  res <- summarise_topologies(c(bi_a26, bi_a23, bi_ol, tri_13),
                              conf = c(log(10), log(5), log(2), 0))
  tt <- res$topologies
  expect_equal(nrow(tt), 2)
  expect_equal(tt$support, c(17, 1))
  expect_equal(sum(tt$probability) + res$summary$unresolved_probability, 1)
  expect_equal(tt$n_defined_records, c(3L, 1L))
  # Representative: sialyl linkage masked, non-reduced end preferred
  expect_equal(tt$representative_iupac[1], bi_mask)
  expect_equal(res$summary$ambiguity, "unique")
  expect_equal(res$summary$database_annotation_iupac, bi_mask)
  expect_equal(res$rows$topology_status, rep("defined", 4))
})

test_that("summarise_topologies() flags competing topologies as ambiguous", {
  res <- summarise_topologies(c(tri_13, tri_16), conf = c(log(4), log(5)))
  expect_equal(res$summary$ambiguity, "ambiguous")
  expect_equal(res$summary$n_topologies, 2L)
  expect_equal(res$summary$n_effective_topologies, 2^(-(4/9) * log2(4/9) - (5/9) * log2(5/9)))
  cons <- res$summary$consensus_iupac
  expect_false(is.na(cons))
  expect_equal(res$summary$database_annotation_iupac, cons)
  expect_true(glyrepr::has_floating_parts(glyrepr::as_glycan_structure(cons)))
})

test_that("summarise_topologies() spreads floating records over compatible topologies", {
  floating <- "{Gal(b1-4)GlcNAc(b1-?)}Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)[Gal(b1-4)GlcNAc(b1-2)Man(a1-3)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  res <- summarise_topologies(c(tri_13, tri_16, floating), conf = c(log(1), log(3), log(4)))
  tt <- res$topologies
  # The floating record's weight (4) goes 1:3 to the two triantennary options
  expect_equal(sum(tt$support), 8)
  expect_equal(tt$support, c(3 + 3, 1 + 1))
  expect_equal(res$rows$topology_status[3], "floating")
  expect_equal(res$summary$unresolved_probability, 0)
})

test_that(".consensus_iupac() keeps the shared part and floats the rest", {
  expect_equal(.consensus_iupac(bi_mask), bi_mask)
  cons <- .consensus_iupac(c(tri_13, tri_16))
  s <- glyrepr::as_glycan_structure(cons)
  expect_true(glyrepr::has_floating_parts(s))
  # Same composition as the inputs
  for (mono in c("Gal", "GlcNAc", "Man", "Neu5Ac")) {
    expect_equal(glyrepr::count_mono(s, mono),
                 glyrepr::count_mono(glyrepr::as_glycan_structure(tri_13), mono))
  }
})

test_that("summarise_topologies() handles no candidates", {
  res <- summarise_topologies(character(), numeric())
  expect_equal(nrow(res$topologies), 0)
  expect_equal(res$summary$ambiguity, "unresolved")
})

test_that("filter_db_by_composition() drops structures with substituents", {
  db <- tibble::tibble(
    glytoucan_ac     = c("A", "B"),
    glycan_structure = glyrepr::as_glycan_structure(c(
      "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
      "Gal3S(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
    )),
    species     = "Homo sapiens",
    confidence  = 0,
    glycan_type = "N"
  )
  res <- filter_db_by_composition(db, parse_composition("H4N3"), "N", "Homo sapiens")
  expect_equal(res$glytoucan_ac, "A")
})

# ---- Evidence-limited annotation (no database needed) -----------------------
canon <- function(x) as.character(glyrepr::as_glycan_structure(x))
bi_core <- "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"

ev <- function(records, cmp, ...) {
  evidence_annotation(records, rep(0, length(records)), parse_composition(cmp), ...)
}

test_that("evidence annotation keeps fully determined structures", {
  a <- ev(c(bi_a26, bi_a23, bi_ol), "H5N4S2")
  expect_equal(a$iupac, canon(bi_mask))
  expect_equal(a$n_floating, 0L)
  expect_equal(a$antenna_count, 2L)
})

test_that("evidence annotation floats the extra LacNAc and sialic acid of H6N5S1", {
  a <- ev(c(tri_13, tri_16), "H6N5S1")
  expect_equal(a$iupac, canon(paste0("{Neu5Ac(a2-?)}{Gal(b1-4)GlcNAc(b1-?)}", bi_core)))
  expect_true(is.na(a$antenna_count))
  expect_equal(a$source, "database")
})

test_that("evidence annotation floats sialic acid and fucose unless evidence places them", {
  rec <- "Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b1-"
  a <- ev(rec, "H5N4S1F1")
  expect_equal(a$iupac, canon(paste0("{Neu5Ac(a2-?)}{Fuc(a1-?)}", bi_core)))

  b <- ev(rec, "H5N4S1F1", core_fucose = TRUE)
  expect_equal(b$iupac, canon(paste0("{Neu5Ac(a2-?)}",
    "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b1-")))
  expect_true(b$placed[["core_fucose"]])
})

test_that("fucose goes on the core when no antenna could carry it", {
  man3_f <- "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b1-"
  # A record without the chitobiose core must not shrink the core structure
  no_chito <- "Gal(b1-4)GlcNAc(b1-2)Man(a1-6)Man(b1-4)[Fuc(a1-6)]GlcNAc(b1-"
  a <- ev(c(man3_f, no_chito), "H3N2F1")
  expect_equal(a$iupac, canon(man3_f))
  expect_true(a$placed[["core_fucose"]])
  expect_equal(ev(character(), "H3N2F1")$iupac, canon(man3_f))
  # Linear (one-armed) Man3 records don't take an arm off the core
  man3 <- "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  linear <- "Man(a1-2)Man(a1-3)Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  expect_equal(ev(c(man3, linear, linear), "H3N2")$iupac, canon(man3))
  # A bare (agalacto) GlcNAc doesn't carry fucose: still core
  b <- ev(character(), "H3N3F1")
  expect_true(b$placed[["core_fucose"]])
  expect_true(grepl("{GlcNAc(b1-?)}", b$iupac, fixed = TRUE))
  # With a capped antenna GlcNAc the fucose position is unknown again
  expect_true(grepl("{Fuc(a1-?)}", ev(character(), "H4N3F1")$iupac, fixed = TRUE))
})

test_that("extra HexNAc may be LacDiNAc GalNAc unless evidence says otherwise", {
  bi_agal <- "GlcNAc(b1-2)Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  tetra <- "GlcNAc(b1-2)[GlcNAc(b1-4)]Man(a1-3)[GlcNAc(b1-2)[GlcNAc(b1-6)]Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  tri <- "GlcNAc(b1-2)[GlcNAc(b1-4)]Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  recs <- c(tri, tetra, bi_agal)
  expect_equal(ev(recs, "H3N6")$iupac, canon(paste0("{HexNAc(?1-?)}{HexNAc(?1-?)}", bi_agal)))
  expect_equal(ev(recs, "H3N6", lacdinac = FALSE)$iupac,
               canon(paste0("{GlcNAc(b1-?)}{GlcNAc(b1-?)}", bi_agal)))
  a <- ev(recs, "H3N6", lacdinac = TRUE)
  expect_equal(a$iupac, canon(paste0("{GalNAc(b1-4)}{HexNAc(?1-?)}", bi_agal)))
  expect_equal(a$lacdinac_count, NA_integer_)
  # Antenna count and bisect known: both extra HexNAc are LacDiNAc GalNAc
  b <- ev(recs, "H3N6", lacdinac = TRUE, antennae = 2, bisecting_glcnac = FALSE)
  expect_equal(b$iupac, canon("GalNAc(b1-4)GlcNAc(b1-2)Man(a1-3)[GalNAc(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"))
  expect_equal(b$lacdinac_count, 2L)
})

test_that("antenna fucoses without Gal force LacDiNAc (H3N6F3)", {
  ldnf <- paste0("Fuc(a1-3)[GalNAc(b1-4)]GlcNAc(b1-2)Man(a1-3)[Fuc(a1-3)[GalNAc(b1-4)]GlcNAc(b1-2)Man(a1-6)]",
                 "Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b1-")
  for (recs in list(character(), ldnf)) {
    a <- ev(recs, "H3N6F3")
    expect_equal(a$iupac, canon(ldnf))
    expect_equal(a$lacdinac_count, 2L)
    expect_true(a$antenna_fucose)
  }
  # A sialic acid without Gal needs a GalNAc too
  expect_equal(ev(character(), "H3N5S1")$lacdinac_count, 1L)
  # Gal and GalNAc compete for the fucose: it floats
  expect_true(grepl("{Fuc(a1-?)}", ev(character(), "H4N4F2")$iupac, fixed = TRUE))
  # Contradiction: no LacDiNAc allowed, but 3 fucoses need it
  expect_true(is.na(ev(character(), "H3N6F3", lacdinac = FALSE)$iupac))
})

test_that("known sialic acid linkages are kept on floating sialic acids", {
  expect_equal(ev(bi_a26, "H5N4E1")$iupac, canon(paste0("{Neu5Ac(a2-6)}", bi_core)))
  expect_equal(ev(bi_a26, "H5N4Am1")$iupac, canon(paste0("{Neu5Ac(a2-3)}", bi_core)))
  # Two sites, two different linkages: which goes where is unknown
  expect_equal(ev(bi_a26, "H5N4Am1E1")$iupac,
               canon(paste0("{Neu5Ac(a2-3)}{Neu5Ac(a2-6)}", bi_core)))
  # Two sites, two a2-6: placed
  expect_false(grepl("{", ev(bi_a26, "H5N4E2")$iupac, fixed = TRUE))
})

test_that("bisecting GlcNAc floats unless bisecting_glcnac = TRUE", {
  bis <- "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)][GlcNAc(b1-4)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  expect_equal(ev(bis, "H5N5")$iupac, canon(paste0("{GlcNAc(b1-?)}", bi_core)))
  a <- ev(bis, "H5N5", bisecting_glcnac = TRUE)
  expect_equal(a$iupac, canon(bis))
  expect_true(a$placed[["bisect"]])
})

test_that("without records the core structure comes from biosynthesis rules", {
  a <- ev(character(), "H5N4S1F1")
  expect_equal(a$source, "biosynthesis")
  expect_equal(a$iupac, canon(paste0("{Neu5Ac(a2-?)}{Fuc(a1-?)}", bi_core)))

  # Three sialic acids imply at least three antennae; their arm is unknown
  b <- ev(character(), "H6N5S3")
  expect_true(.matches_composition(b$iupac, parse_composition("H6N5S3")))
  expect_true(grepl("{Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-?)}", b$iupac, fixed = TRUE))

  c4 <- ev(character(), "H7N6S4", antennae = 4)
  expect_false(grepl("{", c4$iupac, fixed = TRUE))
  expect_equal(c4$antenna_count, 4L)

  expect_true(is.na(ev(character(), "H2N1")$iupac))
})

test_that("contradictory evidence gives no annotation", {
  # 3 antennae + bisect needs 4 extra GlcNAc; H5N5 has 3
  expect_true(is.na(ev(character(), "H5N5", antennae = 3, bisecting_glcnac = TRUE)$iupac))
  expect_true(is.na(ev(character(), "H5N4", core_fucose = TRUE)$iupac))
  expect_true(is.na(ev(character(), "H5N4", antennae = 3)$iupac))
})

test_that(".is_plausible_n_glycan() rejects odd placements", {
  ok  <- glyrepr::as_glycan_structure(bi_a26)
  two <- glyrepr::as_glycan_structure("Neu5Ac(a2-3)[Neu5Ac(a2-6)]Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-")
  on_sia <- glyrepr::as_glycan_structure("Gal(b1-4)GlcNAc(b1-?)Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-")
  check <- function(s) .is_plausible_n_glycan(.tree_info(.graphs_of(s)[[1]]))
  expect_true(check(ok))
  expect_false(check(two))
  expect_false(check(on_sia))
})

# ---- Against the real database ---------------------------------------------
test_that("annotate_compositions() gives evidence-limited annotations", {
  skip_on_cran()
  skip_if_not_installed("glydb")
  skip_if_not_installed("glymotif")

  a <- annotate_compositions(c("H5N4S2", "H6N5S1", "H5N4S1F1"))
  expect_equal(a$composition, c("H5N4S2", "H6N5S1", "H5N4S1F1"))
  expect_equal(a$annotation_iupac,
               canon(c(bi_mask,
                       paste0("{Neu5Ac(a2-?)}{Gal(b1-4)GlcNAc(b1-?)}", bi_core),
                       paste0("{Neu5Ac(a2-?)}{Fuc(a1-?)}", bi_core))))
  expect_equal(a$annotation_source, rep("database", 3))
  expect_equal(a$ambiguity[1], "unique")
  expect_true(a$top_probability[2] < a$top_probability[1])

  d <- annotate_compositions("H5N4S2", resolution = "database")
  expect_equal(d$annotation_iupac, bi_mask)
})

test_that("composition_to_iupac() puts the evidence annotation first", {
  skip_on_cran()
  skip_if_not_installed("glydb")
  skip_if_not_installed("glymotif")

  res <- composition_to_iupac("H6N5S1", max_candidates = 10)
  expect_equal(nrow(res), 11)
  expect_equal(res$structural_isomer[1], "evidence_annotation")
  expect_equal(res$candidate_rank, 1:11)
  expect_true(grepl("{Gal(b1-4)GlcNAc(b1-?)}", res$iupac_condensed[1], fixed = TRUE))
  expect_false(is.unsorted(res$topology_rank, na.rm = TRUE))
  expect_s3_class(attr(res, "topologies"), "data.frame")

  db_only <- composition_to_iupac("H6N5S1", max_candidates = 10, resolution = "database")
  expect_equal(nrow(db_only), 10)
  expect_false("evidence_annotation" %in% db_only$structural_isomer)

  # Composition with no database record still gets an annotation
  none <- composition_to_iupac("H7N6S4F1", db = glydb::glydb_data[0, ])
  expect_equal(nrow(none), 1)
  expect_equal(none$db_match_status, "biosynthesis_only")
})
