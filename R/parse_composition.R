#' Parse a glycan composition strings into canonical monosaccharide counts
#'
#' Converts a glycan composition string into a named integer vector containing
#' counts for the residue classes: `Hex`, `HexNAc`, `Neu5Ac`, `a23neu5Ac`,
#' `a26neu5Ac`, `Neu5Gc`, and `Fuc`.
#'
#' The function accepts both abbreviated and full residue symbols. Non-alphanumeric
#' characters are removed before parsing, so inputs such as `"H5N4S2F1"`,
#' `"H(5)N(4)S(2)F(1)"`, and `"Hex5HexNAc4Neu5Ac2Fuc1"` can be parsed.
#'
#' Supported residue nomenclature is:
#'
#' - `H` or `Hex` for hexose
#' - `N` or `HexNAc` for N-acetylhexosamine
#' - `S`, `Am`, or `E` (abbreviated Neu5Ac)
#' - `G` or `Neu5Gc` for N-glycolylneuraminic acid
#' - `F` or `Fuc` for fucose
#'
#' Missing counts are interpreted as `1`. For example, `"H5N4S2F1"` is parsed as
#' `Hex = 5`, `Neu5Ac = 2`, and `Fuc = 1`.
#'
#' @param x A character string containing a glycan composition. For example "H5N4S2F1"
#'
#' @return A named integer vector with the following elements:
#' `Hex`, `HexNAc`, `Neu5Ac`, `a23neu5Ac`, `a26neu5Ac`, `Neu5Gc`, and `Fuc`.
#' Note that both "S" (sialic acid) and its abbreviations "Am" and "E" are mapped
#' to the output classes: Am -> a23neu5Ac, E -> a26neu5Ac.
#'
#' @details
#' The input string is first cleaned by removing all characters except letters
#' and numbers. The cleaned string is then tokenized into residue symbols and
#' optional numeric counts. The parsed residue symbols are mapped to canonical
#' residue names, and counts are summed when multiple aliases for the same
#' residue are present.
#'
#' The function stops with an error if the composition cannot be parsed or if
#' unsupported symbols remain after tokenization.
#'
#' @examples
#' parse_composition("H5N4S2F1")
#' # Hex HexNAc Neu5Ac a23neu5Ac a26neu5Ac Neu5Gc Fuc
#' #   5     4      0       0       0      0    1
#'
#' parse_composition("H5N4E")
#' # E maps to a26neu5Ac
#' @export

parse_composition <- function(x) {
  x_clean <- gsub("_.*|\\W", "", x)

  pattern <- "(HexNAc|Neu5Ac|Neu5Gc|Fuc|Hex|H|N|S|E|Am|G|F)([0-9]*)"
  m <- gregexpr(pattern, x_clean, perl = TRUE)
  tokens  <- regmatches(x_clean, m)[[1]]

  if (length(tokens) == 0 || tokens[1] == "-1") {
    stop("Could not parse composition: ", x)
  }

  covered <- paste0(tokens, collapse = "")
  if (!identical(covered, x_clean)) {
    stop(
      "Composition contains unsupported symbols: ", x,
      "\nSupported examples: H5N4S2F1, Hex5HexNAc4Neu5Ac2Fuc1"
    )
  }

  symbols <- sub(pattern, "\\1", tokens, perl = TRUE)
  counts  <- sub(pattern, "\\2", tokens, perl = TRUE)
  counts[counts == ""] <- "1"
  counts  <- as.integer(counts)

  out <- c(
    Hex           = 0L,
    HexNAc        = 0L,
    Neu5Ac        = 0L,
    a23neu5Ac     = 0L,
    a26neu5Ac     = 0L,
    Neu5Gc        = 0L,
    Fuc           = 0L
  )

  for (i in seq_along(symbols)) {
    canonical <- unname(.MONO_MAP[symbols[i]])
    if (is.na(canonical)) {
      stop("Unsupported residue symbol: ", symbols[i])
    }

    out[canonical] <- out[canonical] + counts[i]
  }

  out
}
