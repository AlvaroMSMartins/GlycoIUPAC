# GlycoIUPAC

GlycoIUPAC turns glycan compositions from glycomics data (e.g. `H5N4S2F1`) into
IUPAC-condensed structures. It looks up candidate structures in the
[glydb](https://github.com/glycoverse/glydb) database of GlyTouCan structures,
filters them by glycan class, species and the structural evidence you have
(MS2 motifs, core fucose, antennae, ...), and ranks them by database support.

For N-glycans it also gives an **evidence-limited annotation**: a single
structure that places each residue only where your evidence or the database
consensus determines it, and leaves the rest as floating `{...}` parts.

## Installation

GlycoIUPAC is pure R, so it installs without Rtools. Install it in two steps:

1. Install the dependencies. glydb is not on CRAN, so it comes from the
   glycoverse r-universe; the others come from CRAN.

   ```r
   install.packages(c("glydb", "glymotif", "glyparse", "glyrepr", "glydraw", "igraph"),
                    repos = c("https://glycoverse.r-universe.dev", "https://cloud.r-project.org"))
   ```

2. Install GlycoIUPAC from GitHub:

   ```r
   install.packages("https://github.com/AlvaroMSMartins/GlycoIUPAC/archive/refs/heads/master.tar.gz",
                    repos = NULL, type = "source")
   ```

Step 2 does not install dependencies, so run step 1 first. On Windows without
Rtools, avoid `pak::pkg_install("AlvaroMSMartins/GlycoIUPAC")`: pak treats
every GitHub package as needing compilation and stops when no build tools are
found.

## Quick start

```r
library(GlycoIUPAC)

# Candidates for a core-fucosylated, disialylated N-glycan
res <- composition_to_iupac("H5N4S2F1", core_fucose = TRUE)

res$iupac_condensed[1]   # row 1: the evidence-limited annotation
head(res)                # rows 2+: the matching database records, best first

# Draw the annotation (rank 1)
draw_glycan_candidate(res, candidate_rank = 1, linkage = TRUE, orientation = "left")
```

## Composition notation

| Letter | Full name | Residue |
|---|---|---|
| `H` | `Hex` | hexose |
| `N` | `HexNAc` | N-acetylhexosamine |
| `F` | `Fuc` | fucose |
| `S` | `Neu5Ac` | sialic acid, linkage unknown |
| `Am` | | a2-3 linked sialic acid |
| `E` | | a2-6 linked sialic acid |
| `G` | `Neu5Gc` | N-glycolylneuraminic acid |

A missing count means 1, and brackets are ignored: `"H5N4S2F1"`,
`"H(5)N(4)S(2)F(1)"` and `"Hex5HexNAc4Neu5Ac2Fuc1"` are the same composition.
Use `Am`/`E` when your data distinguishes sialic acid linkages (e.g. after
linkage-specific derivatization): `"H5N4E2"` has two a2-6 sialic acids.

## The evidence-limited annotation

With the default `resolution = "evidence"` (N-glycans only), row 1 of
`composition_to_iupac()` is one structure built from what is actually known:

* The **core structure** is the part shared by the database structures for the
  composition (`db_match_status = "database_consensus"`). When no record
  matches, it is built from N-glycan biosynthesis rules
  (`"biosynthesis_only"`).
* A residue whose position is not determined is written as a **floating part**,
  e.g. `{Fuc(a1-?)}` or `{Gal(b1-4)GlcNAc(b1-?)}`, meaning "present, position
  unknown". glydraw draws these as position uncertain.
* **Your evidence** places residues that would otherwise float:

| Argument | Meaning |
|---|---|
| `core_fucose` | `TRUE`/`FALSE`: the core GlcNAc does / does not carry a1-6 fucose |
| `bisecting_glcnac` | `TRUE`/`FALSE`: a bisecting GlcNAc is / is not present |
| `antennae` | number of antennae, e.g. `3` |
| `lacdinac` | `TRUE`/`FALSE`: LacDiNAc (GalNAc-GlcNAc) antennae are / are not present |
| `sialyl_lewis` | `TRUE`/`FALSE`: a sialyl Lewis epitope is / is not present |

`NA` (the default) means "unknown". For example, `H5N4S2F1` alone leaves the
fucose floating, `{Fuc(a1-?)}`, because it could be on the core or on an
antenna; with `core_fucose = TRUE` it is placed on the core.

Use `resolution = "database"` to get only the database records.

## Motif filters

`required_motifs`, `preferred_motifs` and `forbidden_motifs` take motifs from
your MS2 data, written as IUPAC-condensed fragments (e.g.
`"Neu5Ac(a2-6)Gal(b1-"`) or as GlycoMotif (GGM) motif names (e.g.
`"Sialyl Lewis x"`; list them with
`glymotif::db_motif_info() |> dplyr::filter(source_id == "GGM")`). Records that lack a
required motif or carry a forbidden one are removed; preferred motifs move
records up the ranking.

## Main functions

| Function | What it does |
|---|---|
| `composition_to_iupac()` | Candidates for one composition: the evidence-limited annotation, then the ranked database records |
| `annotate_compositions()` | One annotation per composition, for many compositions at once, with how certain the database is |
| `rank_topologies()` | The database view: each candidate topology of a composition with its probability |
| `draw_glycan_candidate()` | Draws one row of a `composition_to_iupac()` result |
| `parse_composition()` | Parses a composition string into residue counts |
| `check_evidence_annotation()` | Self-check: re-annotates known glydb structures and reports how often the annotation agrees with them |

```r
ann <- annotate_compositions(c("H5N4S2F1", "H6N5S1"))
ann$annotation_iupac
#> [1] "{Fuc(a1-?)}Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Neu5Ac(a2-?)Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
#> [2] "{Gal(b1-4)GlcNAc(b1-?)}{Neu5Ac(a2-?)}Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Gal(b1-4)GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"
```

In H6N5S1, one LacNAc antenna and the sialic acid float: the database can't
tell which arm carries the third antenna or which antenna is sialylated.

## Glycan classes and species

`glycan_type` selects the class: `"N"` (default), `"O-GalNAc"`, `"O-GlcNAc"`,
`"O-Man"`, `"O-Fuc"` or `"O-Glc"`. The evidence-limited annotation is for
N-glycans only; other classes return the ranked database records.
`species` defaults to `"Homo sapiens"`.

## Data source

Structures come from [glydb](https://github.com/glycoverse/glydb), part of the
[glycoverse](https://github.com/glycoverse) ecosystem, which collects glycan
structures from [GlyTouCan](https://glytoucan.org). Please cite them when you
use results from GlycoIUPAC.

## License

MIT. See [LICENSE.md](LICENSE.md).
