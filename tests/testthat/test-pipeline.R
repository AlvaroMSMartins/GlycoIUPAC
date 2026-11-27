# tests/testthat/test-pipeline.R
#
# Step-by-step test of the composition -> IUPAC pipeline.
# Each step:
#   * runs the helper and records how long it took,
#   * checks that its output is correct,
#   * saves the output so the next step can use it.
# If a step fails, the steps after it are skipped (not failed), so the first
# failure is easy to spot. A timing table is printed at the end of the file.

skip_if_not_installed("glydb")
skip_if_not_installed("glyrepr")
skip_if_not_installed("glymotif")

# ---- Shared inputs -------------------------------------------------------
inputs <- list(
  composition      = "H5N4S2",
  db               = glydb::glydb_data,
  glycan_type      = "N",            # "N", "O-GalNAc", "O-GlcNAc", "O-Man", "O-Fuc", "O-Glc"
  species          = "Homo sapiens",
  required_motifs  = NULL,
  preferred_motifs = NULL,
  forbidden_motifs = NULL,
  core_fucose      = NA,
  bisecting_glcnac = NA,
  lacdinac         = NA,
  ignore_linkages  = FALSE,
  max_candidates   = 200L,
  keep_unfiltered  = FALSE
)

# ---- Pipeline state + timing helpers --------------------------------------
.pipe <- new.env(parent = emptyenv())
.pipe$timings <- data.frame(step = character(), seconds = numeric(),
                            ok = logical(), stringsAsFactors = FALSE)

# Run `expr`, record elapsed time and success, save the result as `step`.
run_step <- function(step, expr) {
  t0  <- proc.time()[["elapsed"]]
  res <- tryCatch(expr, error = function(e) e)
  el  <- proc.time()[["elapsed"]] - t0
  ok  <- !inherits(res, "error")
  .pipe$timings[nrow(.pipe$timings) + 1L, ] <- list(step, el, ok)
  if (!ok) stop(res)
  assign(step, res, envir = .pipe)
  res
}

# Get an earlier step's output, or skip if that step failed.
need <- function(step) {
  if (!exists(step, envir = .pipe, inherits = FALSE)) {
    skip(paste0("upstream step failed: ", step))
  }
  get(step, envir = .pipe)
}

# ---- 1. parse_composition ---------------------------------------------------
test_that("parse_composition() parses H5N4E2", {
  comp <- run_step("comp", parse_composition(inputs$composition))

  expect_true(is.numeric(comp))
  expect_false(is.null(names(comp)))
  expect_equal(unname(comp[["Hex"]]), 5)
  expect_equal(unname(comp[["HexNAc"]]), 4)

  # Two sialic acids in total, however the parser splits them by linkage
  sia_names <- intersect(c("Neu5Ac", "a23neu5Ac", "a26neu5Ac"), names(comp))
  expect_equal(sum(comp[sia_names], na.rm = TRUE), 2)
})

# ---- 2. parse_motif_rules ---------------------------------------------------
test_that("parse_motif_rules() returns a usable rules list", {
  rules <- run_step("rules", parse_motif_rules(
    inputs$core_fucose, inputs$bisecting_glcnac, inputs$lacdinac,
    inputs$required_motifs, inputs$preferred_motifs, inputs$forbidden_motifs
  ))

  expect_type(rules, "list")
  expect_true(all(c("core_fucose", "bisecting_glcnac", "lacdinac") %in%
                    names(rules$defaults)))
  expect_null(rules$required)
  expect_null(rules$preferred)
  expect_null(rules$forbidden)
})

# ---- 3. filter_db_by_composition --------------------------------------------
test_that("filter_db_by_composition() keeps only matching structures", {
  comp <- need("comp")

  db_match <- run_step("db_match", filter_db_by_composition(
    inputs$db, comp, inputs$glycan_type, inputs$species
  ))

  expect_s3_class(db_match, "data.frame")
  expect_gt(nrow(db_match), 0)
  expect_true(all(as.character(db_match$glycan_type) == inputs$glycan_type))
  expect_true(all(grepl(inputs$species, db_match$species, fixed = TRUE)))

  strs <- db_match$glycan_structure
  expect_true(all(glyrepr::count_mono(strs, "Hex")    == 5))
  expect_true(all(glyrepr::count_mono(strs, "HexNAc") == 4))
  expect_true(all(glyrepr::count_mono(strs, "Neu5Ac") == 2))

  # Linkage check, if the parser gave linkage-specific sialic acids
  iupac <- as.character(strs)
  count_fixed <- function(x, p) {
    vapply(gregexpr(p, x, fixed = TRUE), function(m) sum(m > 0L), integer(1L))
  }
  for (nm in intersect(names(.MOTIF_NAMES), names(comp))) {
    if (isTRUE(comp[[nm]] > 0)) {
      expect_true(all(count_fixed(iupac, .MOTIF_NAMES[[nm]]) >= comp[[nm]]),
                  info = nm)
    }
  }
})

test_that("filter_db_by_composition() returns 0 rows for an impossible composition", {
  # H1N1 can't be an N-glycan: the core alone is H3N2
  comp_none <- parse_composition("H1N1")
  res <- filter_db_by_composition(inputs$db, comp_none, "N", inputs$species)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 0)
})

# ---- 4. score_and_filter_candidates -----------------------------------------
test_that("score_and_filter_candidates() ranks and truncates", {
  db_match <- need("db_match")
  rules    <- need("rules")

  scored <- run_step("scored", score_and_filter_candidates(
    db_match, rules, inputs$ignore_linkages,
    inputs$max_candidates, inputs$keep_unfiltered
  ))

  expect_s3_class(scored, "data.frame")
  expect_gt(nrow(scored), 0)
  expect_lte(nrow(scored), inputs$max_candidates)
  expect_lte(nrow(scored), nrow(db_match))
  expect_true(all(c("iupac", "glytoucan_ac", "db_conf", "motif_score",
                    "core_fuc", "bisect", "lacdinac", "lacdinac_n",
                    "miss_req", "has_forb", "resolved") %in% names(scored)))

  # Ranking: preferred-motif score never goes up, and within the same score
  # resolved structures come before unresolved ones
  expect_false(is.unsorted(-scored$motif_score))
  for (s in unique(scored$motif_score)) {
    expect_false(is.unsorted(!scored$resolved[scored$motif_score == s]))
  }

  # Filtered mode: no known rule-breaking rows (unresolved ones may be NA)
  expect_false(any(scored$miss_req %in% TRUE))
  expect_false(any(scored$has_forb %in% TRUE))

  # Unresolved rows have unknown (NA) motif flags, resolved rows don't
  expect_false(anyNA(scored$bisect[scored$resolved]))
})

test_that("score_and_filter_candidates() survives unresolved structures (H5N4S2F1)", {
  rules <- need("rules")
  comp  <- parse_composition("H5N4S2F1")
  dbm   <- filter_db_by_composition(inputs$db, comp, inputs$glycan_type, inputs$species)
  skip_if(nrow(dbm) == 0L, "no H5N4S2F1 structures in the database")

  scored <- run_step("scored_H5N4S2F1", score_and_filter_candidates(
    dbm, rules, inputs$ignore_linkages, inputs$max_candidates, inputs$keep_unfiltered
  ))
  expect_gt(nrow(scored), 0)
  expect_lte(nrow(scored), nrow(dbm))

  dropped <- score_and_filter_candidates(
    dbm, rules, inputs$ignore_linkages, inputs$max_candidates,
    inputs$keep_unfiltered, drop_unresolved = TRUE
  )
  expect_true(all(dropped$resolved))
})

test_that("score_and_filter_candidates() returns the same columns when empty", {
  db_match <- need("db_match")
  rules    <- need("rules")
  full  <- need("scored")
  empty <- score_and_filter_candidates(db_match[0L, , drop = FALSE], rules,
                                       inputs$ignore_linkages,
                                       inputs$max_candidates,
                                       inputs$keep_unfiltered)
  expect_equal(nrow(empty), 0)
  expect_named(empty, names(full))
})

# ---- 5. format_glycan_output ------------------------------------------------
test_that("format_glycan_output() builds the final table", {
  scored <- need("scored")

  out_df <- run_step("out_df", format_glycan_output(
    scored, inputs$composition, inputs$glycan_type, inputs$keep_unfiltered
  ))

  expect_s3_class(out_df, "data.frame")
  expect_equal(nrow(out_df), nrow(scored))
})

test_that("the empty-result helper exists", {
  # Steps 3 and 4 of the main function used two different names for it
  expect_true(exists("empty_glycan_result", mode = "function") ||
                exists(".empty_glycan_result", mode = "function"))
})

# ---- 6. draw_glycan_candidate -----------------------------------------------
test_that("draw_glycan_candidate() draws the top candidates", {
  out_df <- need("out_df")
  n_draw <- min(3L, nrow(out_df))   # drawing every candidate is slow

  grDevices::pdf(NULL)               # draw off-screen
  on.exit(grDevices::dev.off(), add = TRUE)

  run_step("plots", lapply(seq_len(n_draw), function(i) {
    p <- draw_glycan_candidate(out_df, candidate_rank = i, linkage = TRUE)
    print(p)
    p
  }))

  expect_length(need("plots"), n_draw)
})

# ---- Timing report ---------------------------------------------------------
local({
  tm <- .pipe$timings
  if (nrow(tm) > 0L) {
    tm$seconds <- round(tm$seconds, 3)
    message("\nPipeline step timings (", inputs$composition, "):\n",
            paste(utils::capture.output(print(tm, row.names = FALSE)),
                  collapse = "\n"))
  }
})
