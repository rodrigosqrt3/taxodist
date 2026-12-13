library(ggplot2)
library(hexSticker)
library(ggtree)
library(tinytex)
library(ape)
library(taxodist)

# ══════════════════════════════════════════════════════════════════════════════
# PASSO 1: Calcular matriz de distâncias
# ══════════════════════════════════════════════════════════════════════════════

taxa_full <- c(
  "Amphimedon queenslandica", "Hydra vulgaris", "Aurelia aurita",
  "Octopus vulgaris", "Helix pomatia", "Lumbricus terrestris",
  "Drosophila melanogaster", "Caenorhabditis elegans",
  "Strongylocentrotus purpuratus", "Branchiostoma lanceolatum",
  "Squalus acanthias", "Latimeria chalumnae", "Danio rerio",
  "Xenopus laevis", "Iguana iguana", "Crocodylus niloticus",
  "Gallus gallus", "Ornithorhynchus anatinus", "Macropus rufus",
  "Balaenoptera musculus", "Homo sapiens", "Carnotaurus sastrei"
)

# Se já tiver o RDS salvo, pula esta parte:
if (file.exists("taxodist_dmat.rds")) {
  message("Carregando matriz salva...")
  d_mat <- readRDS("taxodist_dmat.rds")
} else {
  message("Calculando distâncias (pode demorar)...")
  d     <- taxodist::distance_matrix(taxa_full)
  d_mat <- as.matrix(d)
  keep  <- rowSums(is.na(d_mat)) < ncol(d_mat) - 1
  d_mat <- d_mat[keep, keep]
  saveRDS(d_mat, "taxodist_dmat.rds")
  message("Matriz salva em taxodist_dmat.rds")
}

# ══════════════════════════════════════════════════════════════════════════════
# PASSO 2: Subconjunto de táxons finais (distâncias bem espaçadas)
# ══════════════════════════════════════════════════════════════════════════════

keep_taxa <- c(
  "Amphimedon queenslandica", "Hydra vulgaris", "Aurelia aurita",
  "Octopus vulgaris", "Helix pomatia", "Lumbricus terrestris",
  "Drosophila melanogaster", "Caenorhabditis elegans",
  "Strongylocentrotus purpuratus",
  "Squalus acanthias", "Latimeria chalumnae", "Danio rerio",
  "Xenopus laevis", "Iguana iguana", "Crocodylus niloticus",
  "Ornithorhynchus anatinus", "Macropus rufus",
  "Homo sapiens", "Carnotaurus sastrei"
)

keep_taxa <- keep_taxa[keep_taxa %in% rownames(d_mat)]
d_sub     <- d_mat[keep_taxa, keep_taxa]
tree      <- as.phylo(hclust(as.dist(d_sub), method = "average"))

# ══════════════════════════════════════════════════════════════════════════════
# PASSO 3: Paletas
# ══════════════════════════════════════════════════════════════════════════════

paletas <- list(
  sepia = list(
    bg     = "#faf6ee",
    border = "#5c3d1e",
    branch = "#8b5e3c",
    tip    = "#b8865a",
    nome   = "3d2510",
    label  = "sepia"
  ),
  light_green = list(
    bg     = "#ffffff",
    border = "#2c5f2e",
    branch = "#4a9e4f",
    tip    = "#7bc47f",
    nome   = "2c5f2e",
    label  = "light_green"
  ),
  dark = list(
    bg     = "#2a231d",
    border = "#3d362e",
    branch = "#c2946d",
    tip    = "#ede5d0",
    nome   = "f4f1ea",
    label  = "dark"
  ),
  blue = list(
    bg     = "#f0f4f8",
    border = "#1a3a5c",
    branch = "#2e6da4",
    tip    = "#5a9fd4",
    nome   = "1a3a5c",
    label  = "blue"
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# PASSO 4: Função geradora
# ══════════════════════════════════════════════════════════════════════════════

gerar_badge <- function(tree, pal) {
  message("Gerando: taxodist_", pal$label, ".pdf")

  p <- ggtree(tree,
              layout    = "circular",
              color     = pal$branch,
              alpha     = 0.6,
              linewidth = 0.3) +
    geom_tippoint(color = pal$tip, size = 0.6, shape = 16, alpha = 0.6) +
    theme(plot.background  = element_rect(fill = NA, color = NA),
          panel.background = element_rect(fill = NA, color = NA))

  tree_png <- tempfile(fileext = ".png")

  sticker(
    subplot    = p,
    package    = "",
    p_size     = 0,
    s_x        = 1.00,
    s_y        = 1.00,
    s_width    = 2.20,
    s_height   = 2.20,
    h_fill     = pal$bg,
    h_color    = pal$border,
    h_size     = 1.8,
    filename   = tree_png,
    dpi        = 600,
    white_around_sticker = FALSE
  )

  tex_file <- tempfile(fileext = ".tex")
  pdf_out  <- paste0("taxodist_", pal$label, ".pdf")
  png_path <- gsub("\\\\", "/", tree_png)

  tex_code <- paste0(
    '\\documentclass[border=0pt]{standalone}\n',
    '\\usepackage{graphicx}\n',
    '\\usepackage{tikz}\n',
    '\\usepackage[T1]{fontenc}\n',
    '\\usepackage{lmodern}\n',
    '\\usepackage{xcolor}\n',
    '\\definecolor{nomecor}{HTML}{', pal$nome, '}\n',
    '\\begin{document}\n',
    '\\begin{tikzpicture}\n',
    '  \\node[inner sep=0] (hex) {\\includegraphics[width=6cm]{', png_path, '}};\n',
    '  \\node at (hex.center) {\n',
    '    \\color{nomecor}\\fontsize{30}{30}\\selectfont\n',
    '    \\rmfamily taxodist\n',
    '  };\n',
    '\\end{tikzpicture}\n',
    '\\end{document}\n'
  )

  tex_file_final <- tempfile(fileext = ".tex")
  writeLines(tex_code, tex_file_final)
  pdf_tmp <- tinytex::pdflatex(tex_file_final)
  file.copy(pdf_tmp, pdf_out, overwrite = TRUE)

  message("Salvo: ", pdf_out)
  pdf_out
}

# ══════════════════════════════════════════════════════════════════════════════
# PASSO 5: Gera os 4 badges
# ══════════════════════════════════════════════════════════════════════════════

for (pal in paletas) {
  gerar_badge(tree, pal)
}
