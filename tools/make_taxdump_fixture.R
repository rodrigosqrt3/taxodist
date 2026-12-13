# Builds the small taxdump used by the tests (tests/testthat/fixtures/taxdump)
# from a complete NCBI taxdump, so that the offline NCBI source reproduces the
# recorded online resolutions of tests/testthat/fixtures/sources.
#
# Run from the package root:
#   Rscript tools/make_taxdump_fixture.R <directory with the complete taxdump>
#
# The files hold: every name (but authorities and type material) equal to one
# of the names resolved in the shared fixtures, the taxa they name and their
# ancestors, the scientific name of each of them, and the merged identifiers
# that point to one of them.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, file.exists(file.path(args, "nodes.dmp")))
full <- args
out <- file.path("tests", "testthat", "fixtures", "taxdump")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

queried <- c("homo", "pan", "mus", "drosophila", "nereis", "quercus", "fakeosaurus",
             "human", "homo sapiens")
extra_ids <- c(9606L, 9598L)

lines_of <- function(file) readLines(file.path(full, file), encoding = "UTF-8", warn = FALSE)
field <- function(lines, k) {
  lines <- sub("\t\\|$", "", lines)
  trimws(vapply(strsplit(lines, "\t|\t", fixed = TRUE), `[`, "", k))
}

names_lines <- lines_of("names.dmp")
n_name <- field(names_lines, 2L)
n_class <- field(names_lines, 4L)
n_id <- as.integer(field(names_lines, 1L))
hit <- tolower(n_name) %in% queried & !n_class %in% c("authority", "type material")
ids <- unique(c(n_id[hit], extra_ids))

nodes_lines <- lines_of("nodes.dmp")
id <- as.integer(field(nodes_lines, 1L))
parent <- as.integer(field(nodes_lines, 2L))
keep <- ids
repeat {
  up <- setdiff(parent[match(keep, id)], keep)
  if (length(up) == 0L) break
  keep <- c(keep, up)
}
writeLines(nodes_lines[id %in% keep], file.path(out, "nodes.dmp"), useBytes = TRUE)
writeLines(names_lines[(hit | (n_id %in% keep & n_class == "scientific name"))], file.path(out, "names.dmp"),
           useBytes = TRUE)

merged_lines <- lines_of("merged.dmp")
m_new <- as.integer(field(merged_lines, 2L))
writeLines(merged_lines[m_new %in% keep], file.path(out, "merged.dmp"), useBytes = TRUE)
cat("nodes", sum(id %in% keep), "names", sum(hit | (n_id %in% keep & n_class == "scientific name")),
    "merged", sum(m_new %in% keep), "\n")
