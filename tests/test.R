glycan <- "H3N6F3"

t <- composition_to_iupac(glycan,
                          resolution = "evidence",
                          lacdinac = T
                          )

draw_glycan_candidate(t,
                      linkage = T)


stru <- "{Fuc(a1-?)}{Fuc(a1-?)}{Fuc(a1-?)}{HexNAc(b1-?)}{HexNAc(b1-?)}GlcNAc(b1-2)Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-"

glydraw::draw_cartoon(structure = stru)
