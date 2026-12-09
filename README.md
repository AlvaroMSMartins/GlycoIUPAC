# GlycoIUPAC
GlycoIUPAC is an R package designed to parse glycan composition strings, 
search structural databases, and rank candidate IUPAC-condensed structures using MS2-supported motif rules.


💡Overview
 
Glycomics data often yields composition-level assignments (e.g., H5N4S2F1). 
GlycoIUPAC bridges the gap between monosaccharide composition and full structural candidates by:
Parsing standard shorthand composition notation (e.g., Hex, HexNAc, Neu5Ac, Fuc).
Filtering structure databases (such as glydb) by species and glycan class (N-linked, O-linked).
Scoring and ranking candidates based on required, preferred, or forbidden structural motifs.
Visualizing candidate cartoons via glydraw.

📦 Installation
  
Since GlycoIUPAC is currently hosted in a private repository, ensure your GitHub Personal Access Token is configured locally before installing.

```r
install.packages("pak")
pak::pak("AlvaroMSMartins/GlycoIUPAC")
```

GlycoIUPAC is pure R, and its compiled dependencies (glyrepr, glyparse, glymotif, igraph) install as binaries from CRAN, so Rtools is not needed. glydb is installed from GitHub (glycoverse/glydb) automatically.

# Main Functions

composition_to_iupac() - Primary function to parse composition, filter database, and score candidates.

draw_glycan_candidate() - Plots cartoon structure for a specific rank from the candidate output table.


# Quick Start. Convert Composition to Ranked on glycosmos db

1. Find ranked IUPAC structures for a biantennary sialylated glycan

res <- composition_to_iupac(
  composition = "H5N4S2F1",
  glycan_type = "N",
  species     = "Homo sapiens",
  core_fucose = TRUE
)
      
2. View top candidates

head(res)

3. Visualize a Candidate

Draw cartoon representation of the top candidate (rank 1)

draw_glycan_candidate(
  candidate_table = res, 
  candidate_rank  = 1, 
  linkage         = FALSE, 
  orientation     = "H"
)



# License
This project is licensed under the MIT License - see the LICENSE file for details.
