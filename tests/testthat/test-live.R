# Live integration tests: every source is asked for a few well-known taxa and
# the answers are checked for structure, not for exact content (classifications
# change). They need network access and are skipped unless the environment
# variable TAXODIST_LIVE_TESTS is set (for example TAXODIST_LIVE_TESTS=1), and
# never run on CRAN. Restrict them to some sources with
# TAXODIST_LIVE_SOURCES=gbif,worms.

live_sources <- function() {
  skip_on_cran()
  skip_if(!nzchar(Sys.getenv("TAXODIST_LIVE_TESTS")), "set TAXODIST_LIVE_TESTS=1 to run the live tests")
  selected <- Sys.getenv("TAXODIST_LIVE_SOURCES", "")
  if (nzchar(selected)) strsplit(selected, ",")[[1]] else setdiff(taxodist:::.source_ids, "taxonomicon")
}

# One taxon that every source of the family should know.
LIVE_NAMES <- c(
  ott = "Homo sapiens", ncbi = "Homo sapiens", gbif = "Homo sapiens", col = "Homo sapiens",
  worms = "Delphinus delphis", itis = "Homo sapiens", inat = "Homo sapiens",
  pbdb = "Tyrannosaurus", gtdb = "Escherichia coli", irmng = "Tyrannosaurus",
  bold = "Homo sapiens", wikidata = "Homo sapiens"
)

test_that("every source resolves a well-known taxon with a coherent lineage", {
  sources <- live_sources()
  for (source in sources) {
    clear_cache()
    res <- suppressWarnings(taxo_resolve(
      LIVE_NAMES[[source]], source = source, progress = FALSE, ambiguity = "first"
    ))
    info <- paste(source, LIVE_NAMES[[source]])
    expect_true(res$status %in% c("resolved", "ambiguous"), info = info)
    lineage <- res$lineage[[1]]
    ranks <- res$ranks[[1]]
    expect_true(length(lineage) >= 4L, info = info)
    expect_identical(length(ranks), length(lineage), info = info)
    expect_false(anyNA(lineage), info = info)
    expect_false(anyDuplicated(lineage) > 0L, info = info)
    expect_true(startsWith(res$id[[1]], paste0(source, ":")), info = info)
    expect_identical(
      tolower(utils::tail(lineage, 1L)),
      tolower(LIVE_NAMES[[source]]), info = info
    )
    # The same taxon is found again by its identifier.
    again <- taxo_resolve(res$id[[1]], source = source, progress = FALSE)
    expect_identical(again$lineage[[1]], lineage, info = info)
    expect_identical(attr(res, "source_url") == "", FALSE, info = info)
  }
})

test_that("two taxa of a source are at a finite distance", {
  sources <- live_sources()
  pairs <- list(
    ott = c("Homo", "Pan"), ncbi = c("Homo", "Pan"), gbif = c("Homo", "Pan"),
    col = c("Homo", "Pan"), worms = c("Delphinus", "Orcinus"), itis = c("Homo", "Pan"),
    inat = c("Homo", "Pan"), pbdb = c("Tyrannosaurus", "Triceratops"),
    gtdb = c("Escherichia", "Bacillus"), irmng = c("Homo", "Pan"),
    bold = c("Homo", "Pan"), wikidata = c("Homo", "Pan")
  )
  for (source in sources) {
    clear_cache()
    res <- suppressWarnings(taxo_resolve(pairs[[source]], source = source, progress = FALSE,
                                         ambiguity = "first"))
    expect_true(all(res$status %in% c("resolved", "ambiguous")), info = source)
    d <- distance_matrix(res)
    expect_true(is.finite(as.matrix(d)[1, 2]), info = source)
  }
})

test_that("an invented name is unresolved, not an error, in every source", {
  sources <- live_sources()
  for (source in sources) {
    clear_cache()
    res <- taxo_resolve("Fakeosaurus inventus", source = source, progress = FALSE)
    expect_identical(res$status, "unresolved", info = source)
  }
})
