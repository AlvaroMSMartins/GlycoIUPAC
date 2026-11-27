composition <- "H6N5S1"
db = glydb::glydb_data   # Added explicit database injection
glycan_type = "N"        # Chose between "N";"O-GalNAc";"O-GlcNAc";"O-Man";"O-Fuc";"O-Glc"
species = "Homo sapiens"

# MS2-supported motif filters
required_motifs  = NULL
preferred_motifs = NULL
forbidden_motifs = NULL

# Optional feature-style filters
core_fucose      = NA
bisecting_glcnac = NA
lacdinac         = NA

# Motif matching behaviour
ignore_linkages = FALSE

# Database behaviour
max_candidates  = 200L
keep_unfiltered = FALSE

comp <- parse_composition(composition)


# 2. Parse rules and motifs
motif_rules <- parse_motif_rules(
  core_fucose, bisecting_glcnac, lacdinac,
  required_motifs, preferred_motifs, forbidden_motifs
)

# 3. Filter Database by Composition & Species
db_match <- filter_db_by_composition(db, comp, glycan_type, species)
if (nrow(db_match) == 0) return(empty_glycan_result(composition, glycan_type))

# 4. Score, Filter, and Rank Candidates
scored_cands <- score_and_filter_candidates(
  db_match, motif_rules, ignore_linkages, max_candidates, keep_unfiltered
)
if (nrow(scored_cands) == 0) return(.empty_glycan_result(composition, glycan_type))

# 5. Build Final Output
out_df <- format_glycan_output(scored_cands, composition, glycan_type, keep_unfiltered)


for (i in seq_along(1:nrow(out_df))) {

  p <- draw_glycan_candidate(out_df,
                             candidate_rank = i,
                             linkage = TRUE)
  print(p)


}

p <- draw_glycan_candidate(out_df,
                           candidate_rank = 5,
                           linkage = TRUE)

glycan <- "H6N5S2"
t <- composition_to_iupac(glycan)

draw_glycan_candidate(t)
