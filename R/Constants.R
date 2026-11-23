# R/constants.R

# Internal package constants

.DEFAULT_MOTIFS <- c(
  core_fucose      = "[Fuc(a1-6)]GlcNAc(b1-",
  bisecting_glcnac = "[GlcNAc(b1-4)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
  lacdinac         = "GalNAc(b1-4)GlcNAc(b1-",
  lacnac           = "Gal(b1-4)GlcNAc(b1-"
)

# a23neu5Ac and a26neu5Ac motif strings

# Pre-computed monosaccharide count indices for fast filtering (regex patterns)
.MONO_COUNT_INDICES <- list(
  comp_hex        = "[Hex|H]",
  comp_hexNAc     = "[HexNAc|N]",
  comp_neu5Ac     = "[Neu5Ac|S]",
  comp_a23neu5Ac  = "[Am]",
  comp_a26neu5Ac  = "[E]",
  comp_neu5Gc     = "[Neu5Gc|G]",
  comp_fuc        = "[Fuc|F]"
)

.MONO_MAP <- c(
  H      = "Hex",
  Hex    = "Hex",
  N      = "HexNAc",
  HexNAc = "HexNAc",
  S      = "Neu5Ac",
  Am     = "a23neu5Ac",
  E      = "a26neu5Ac",
  Neu5Ac = "Neu5Ac",
  G      = "Neu5Gc",
  Neu5Gc = "Neu5Gc",
  F      = "Fuc",
  Fuc    = "Fuc"
)

# a23neu5Ac and a26neu5Ac glycan motif strings (for downstream use)
.MOTIF_NAMES <- c(
  a23neu5Ac   = "Neu5Ac(a2-3)",
  a26neu5Ac   = "Neu5Ac(a2-6)"
)
