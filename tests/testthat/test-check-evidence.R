# tests/testthat/test-check-evidence.R
#
# Self-check of the evidence-limited annotation.

skip_if_not_installed("glyrepr")

bi_core <- "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
truth   <- "Neu5Ac(a2-6)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(b1-"

test_that(".annotation_consistent() accepts annotations the truth fits", {
  expect_true(.annotation_consistent(paste0("{Neu5Ac(a2-?)}{Fuc(a1-?)}", bi_core), truth))
  expect_true(.annotation_consistent(truth, truth))
  # Generic floating residues match any residue of their class
  agal <- "GlcNAc(b1-2)Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  ldn  <- "GalNAc(b1-4)GlcNAc(b1-2)Man(a1-3)[GalNAc(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  expect_true(.annotation_consistent(paste0("{HexNAc(?1-?)}{HexNAc(?1-?)}", agal), ldn))
})

test_that(".annotation_consistent() rejects wrong placements", {
  # Fucose placed on an antenna, truth has it on the core
  wrong <- "Neu5Ac(a2-?)Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
  expect_false(.annotation_consistent(wrong, truth))
  # a2-3 sialic acid, truth is a2-6
  expect_false(.annotation_consistent(paste0("{Neu5Ac(a2-3)}{Fuc(a1-?)}", bi_core), truth))
})

test_that("composition and features are read from the true structure", {
  A <- .tree_info(.parse_graph(truth))
  expect_equal(.composition_of(A), "H5N4F1S1")
  f <- .true_features(A)
  expect_true(f$core_fucose)
  expect_false(f$bisecting_glcnac)
  expect_false(f$sialyl_lewis)
  expect_equal(f$antennae, 2L)
  expect_equal(.annotation_parts(paste0("{Neu5Ac(a2-?)}{Fuc(a1-?)}", bi_core))$n_core, 9L)
})

test_that("check_evidence_annotation() runs on a small database", {
  skip_if_not_installed("glymotif")
  db <- tibble::tibble(
    glytoucan_ac     = c("A", "B"),
    glycan_structure = glyrepr::as_glycan_structure(c(truth, paste0("Neu5Ac(a2-3)", bi_core))),
    species          = "Homo sapiens",
    confidence       = 0,
    glycan_type      = "N"
  )
  chk <- check_evidence_annotation(n = 5, db = db)
  expect_equal(nrow(chk), 4L)
  expect_true(all(chk$status %in% c("consistent", "inconsistent", "no_annotation", "error")))
  expect_false(any(chk$status == "error"))
  expect_equal(attr(chk, "summary")$evidence, c("full", "none"))
})
