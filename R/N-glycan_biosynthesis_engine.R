# Used when HexNAc = 2 and no antennae are present

make_mannose <- function(
  hex_count,
  core_fuc = FALSE,
  generate_truncated_isomers = TRUE
  ) {
    core_fuc_branch <- if (isTRUE(core_fuc)) "[Fuc(a1-6)]" else ""

    chitobiose_tail <- paste0(
      "GlcNAc(b1-4)",
      core_fuc_branch,
      "GlcNAc(b1-"
    )

    man_tail <- paste0(
      "Man(b1-4)",
      chitobiose_tail
    )

    templates <- list(
      `0` = c(
        chitobiose_truncated = chitobiose_tail
      ),

      `1` = c(
        Man1_truncated = man_tail
      ),

      `2` = c(
        Man2_a13_truncated = paste0("Man(a1-3)", man_tail),
        Man2_a16_truncated = paste0("Man(a1-6)", man_tail)
      ),

      `3` = c(
        Man3_core = paste0(
          "Man(a1-3)[Man(a1-6)]",
          man_tail
        )
      ),

      `4` = c(
        Man4_representative = paste0(
          "Man(a1-2)Man(a1-3)[Man(a1-6)]",
          man_tail
        )
      ),

      `5` = c(
        Man5_representative = paste0(
          "Man(a1-2)Man(a1-2)Man(a1-3)[Man(a1-6)]",
          man_tail
        )
      ),

      `6` = c(
        Man6_1 = paste0(
          "Man(a1-2)Man(a1-3)",
          "[Man(a1-3)[Man(a1-6)]Man(a1-6)]",
          man_tail),

        Man6_2 = paste0(
          "Man(a1-3)",
          "Man(a1-2)[Man(a1-3)[Man(a1-6)]Man(a1-6)]",
          man_tail)

      ),

      `7` = c(
        Man7_representative = paste0(
          "Man(a1-2)Man(a1-3)",
          "[Man(a1-2)Man(a1-3)[Man(a1-6)]Man(a1-6)]",
          man_tail
        )
      ),

      `8` = c(
        Man8_representative = paste0(
          "Man(a1-2)Man(a1-2)Man(a1-3)",
          "[Man(a1-2)Man(a1-3)[Man(a1-6)]Man(a1-6)]",
          man_tail
        )
      ),

      `9` = c(
        Man9_representative = paste0(
          "Man(a1-2)Man(a1-2)Man(a1-3)",
          "[Man(a1-2)Man(a1-3)[Man(a1-2)Man(a1-6)]Man(a1-6)]",
          man_tail
        )
      )
    )

    out <- templates[[as.character(hex_count)]]
  }
