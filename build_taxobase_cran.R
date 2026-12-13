if (!requireNamespace("pkgload", quietly = TRUE)) {
  stop("Package 'pkgload' is required to build taxobase from the source tree.")
}

pkgload::load_all(".", quiet = TRUE)
clear_cache()

# Pin names with more than one valid biological entry so rebuilding the data
# does not depend on the order of Taxonomicon search results.
pinned_ids <- c(
  Panthera = "67263",
  Ursus = "66546",
  Equus = "68947",
  Octopus = "40343",
  Amanita = "2936"
)
for (taxon in names(pinned_ids)) {
  assign(
    paste0("id_", taxon),
    unname(pinned_ids[[taxon]]),
    envir = taxodist:::.taxodist_cache
  )
}

source_version <- unname(read.dcf("DESCRIPTION", fields = "Version")[1, 1])

set.seed(42)

groups <- list(
  dinosaurs  = c("Tyrannosaurus", "Velociraptor", "Triceratops", "Brachiosaurus",
                 "Stegosaurus", "Ankylosaurus", "Spinosaurus", "Diplodocus"),
  birds      = c("Gallus", "Struthio", "Falco", "Corvus", "Spheniscus",
                 "Aquila", "Ara", "Passer"),
  mammals    = c("Homo", "Panthera", "Canis", "Loxodonta", "Tursiops",
                 "Gorilla", "Ursus", "Equus"),
  reptiles   = c("Crocodylus", "Python", "Varanus", "Testudo", "Naja"),
  amphibians = c("Rana", "Ambystoma", "Xenopus", "Dendrobates"),
  fish       = c("Danio", "Carcharodon", "Salmo", "Thunnus"),
  insects    = c("Drosophila", "Apis", "Danaus", "Periplaneta"),
  plants     = c("Quercus", "Pinus", "Arabidopsis", "Zea", "Rosa"),
  fungi      = c("Saccharomyces", "Amanita", "Aspergillus"),
  other      = c("Octopus", "Asterias", "Lumbricus")
)

cran_taxa <- unlist(groups, use.names = FALSE)

statistical_taxa <- c(
  "Priodontes", "Myrmecophaga", "Chrysocyon", "Tapirus", "Didelphis",
  "Leontopithecus", "Brachyteles", "Panthera", "Pteronura", "Puma",
  "Sotalia", "Pontoporia", "Trichechus", "Mazama", "Blastocerus"
)

example_coverage <- check_coverage(cran_taxa, verbose = FALSE)
found_taxa       <- names(example_coverage)[example_coverage == TRUE]
example_matrix   <- distance_matrix(found_taxa, verbose = FALSE, progress = FALSE)

statistical_coverage <- check_coverage(statistical_taxa, verbose = FALSE)
if (!all(statistical_coverage)) {
  stop(
    "Could not rebuild the statistical vignette dataset. Missing taxa: ",
    paste(names(statistical_coverage)[!statistical_coverage], collapse = ", ")
  )
}
statistical_matrix <- distance_matrix(
  statistical_taxa,
  verbose = FALSE,
  progress = FALSE
)

example_pairwise <- taxo_distance("Tyrannosaurus", "Homo", verbose = FALSE)
example_lineage_homo          <- get_lineage("Homo", verbose = FALSE)
example_lineage_tyrannosaurus <- get_lineage("Tyrannosaurus", verbose = FALSE)
example_closest  <- closest_relative(
  "Tyrannosaurus",
  c("Velociraptor", "Triceratops", "Brachiosaurus", "Panthera", "Quercus", "Drosophila"),
  verbose = FALSE
)
example_filter <- filter_clade(found_taxa, "Theropoda", verbose = FALSE)
example_search <- taxo_search("Bacteria", verbose = FALSE)

taxobase <- list(
  taxa = cran_taxa,
  found_taxa = found_taxa,
  coverage = example_coverage,
  matrix = example_matrix,
  pairwise = example_pairwise,
  lineage_homo = example_lineage_homo,
  lineage_tyrannosaurus = example_lineage_tyrannosaurus,
  closest = example_closest,
  filter = example_filter,
  search = example_search,
  statistical_taxa = statistical_taxa,
  statistical_matrix = statistical_matrix,
  metadata = list(
    source = "The Taxonomicon",
    source_url = "http://taxonomicon.taxonomy.nl",
    generated_on = as.character(Sys.Date()),
    package_version = source_version,
    distance_definition = "0 for identical nodes; otherwise 1 / depth(MRCA)"
  )
)

stopifnot(
  identical(names(taxobase), c(
    "taxa", "found_taxa", "coverage", "matrix", "pairwise",
    "lineage_homo", "lineage_tyrannosaurus", "closest", "filter",
    "search", "statistical_taxa", "statistical_matrix", "metadata"
  )),
  inherits(taxobase$matrix, "dist"),
  inherits(taxobase$statistical_matrix, "dist"),
  identical(attr(taxobase$matrix, "Labels"), taxobase$found_taxa),
  identical(
    attr(taxobase$statistical_matrix, "Labels"),
    taxobase$statistical_taxa
  ),
  all(diag(as.matrix(taxobase$matrix)) == 0),
  all(diag(as.matrix(taxobase$statistical_matrix)) == 0),
  all(is.finite(taxobase$matrix)),
  all(is.finite(taxobase$statistical_matrix)),
  isTRUE(all.equal(
    as.matrix(taxobase$matrix),
    t(as.matrix(taxobase$matrix)),
    check.attributes = FALSE
  )),
  isTRUE(all.equal(
    as.matrix(taxobase$statistical_matrix),
    t(as.matrix(taxobase$statistical_matrix)),
    check.attributes = FALSE
  )),
  inherits(taxobase$pairwise, "taxodist_result"),
  is.character(taxobase$lineage_homo),
  is.character(taxobase$lineage_tyrannosaurus),
  is.data.frame(taxobase$closest),
  identical(taxobase$metadata$package_version, source_version)
)

save(taxobase, file = "data/taxobase.rda", compress = "xz")

cat("Saved data/taxobase.rda —", length(found_taxa), "taxa,",
    round(file.size("data/taxobase.rda") / 1024, 1), "KB\n")
