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
  expect_equal(res$summary$annotation_iupac, bi_mask)
  expect_equal(res$rows$topology_status, rep("defined", 4))
})

test_that("summarise_topologies() flags competing topologies as ambiguous", {
  res <- summarise_topologies(c(tri_13, tri_16), conf = c(log(4), log(5)))
  expect_equal(res$summary$ambiguity, "ambiguous")
  expect_equal(res$summary$n_topologies, 2L)
  expect_equal(res$summary$n_effective_topologies, 2^(-(4/9) * log2(4/9) - (5/9) * log2(5/9)))
  cons <- res$summary$consensus_iupac
  expect_false(is.na(cons))
  expect_equal(res$summary$annotation_iupac, cons)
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

# ---- Against the real database ---------------------------------------------
test_that("annotate_compositions() separates easy and ambiguous compositions", {
  skip_on_cran()
  skip_if_not_installed("glydb")
  skip_if_not_installed("glymotif")

  a <- annotate_compositions(c("H5N4S2", "H6N5S1"))
  expect_equal(a$composition, c("H5N4S2", "H6N5S1"))
  expect_equal(a$ambiguity[1], "unique")
  expect_equal(a$annotation_iupac[1], bi_mask)
  expect_true(a$top_probability[2] < a$top_probability[1])
  expect_true(a$n_effective_topologies[2] > a$n_effective_topologies[1])

  res <- composition_to_iupac("H6N5S1", max_candidates = 10)
  expect_lte(nrow(res), 10)
  expect_false(is.unsorted(res$topology_rank, na.rm = TRUE))
  expect_true(all(c("topology_rank", "topology_probability", "topology_iupac",
                    "ambiguity") %in% names(res)))
  expect_s3_class(attr(res, "topologies"), "data.frame")
})
