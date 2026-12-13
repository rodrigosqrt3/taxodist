# Open Tree Taxonomy and NCBI Taxonomy sources. Requests are answered from
# real responses stored in fixtures/sources (see tools/record_source_fixtures.R);
# a request without a stored response behaves as a failed request.

source_fixture <- function(...) test_path("fixtures", "sources", ...)

read_fixture_response <- function(file) {
  path <- source_fixture(file)
  if (!file.exists(path)) return(list(status = NA_integer_, text = NULL))
  text <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
  # An empty file stands for 204 (no content), the answer of WoRMS to an
  # unknown name.
  if (!nzchar(trimws(text))) return(list(status = 204L, text = ""))
  # GTDB answers an unknown taxon with 404 and a {"detail": ...} body.
  if (grepl("^gtdb_", file) && startsWith(text, "{\"detail\"")) {
    return(list(status = 404L, text = text))
  }
  list(status = 200L, text = text)
}

fixture_slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(utils::URLdecode(x)))
fixture_query <- function(url, key) sub(paste0(".*[?&]", key, "=([^&]*).*"), "\\1", url)
fixture_last <- function(url, pattern) sub(pattern, "\\1", url)

# Fixture of a request to the GBIF, Catalogue of Life, or WoRMS APIs.
rest_fixture <- function(source, url) {
  file <- switch(source,
    gbif = if (grepl("/species/match?", url, fixed = TRUE)) {
      paste0("gbif_match_", fixture_slug(fixture_query(url, "name")), ".json")
    } else if (grepl("/dataset/", url, fixed = TRUE)) {
      "gbif_dataset.json"
    } else if (grepl("/parents$", url)) {
      paste0("gbif_parents_", fixture_last(url, ".*/species/([0-9]+)/parents$"), ".json")
    } else if (grepl("/species\\?", url)) {
      paste0("gbif_species_", fixture_slug(fixture_query(url, "name")), ".json")
    } else {
      paste0("gbif_info_", fixture_last(url, ".*/species/([0-9]+)$"), ".json")
    },
    col = if (grepl("/dataset?", url, fixed = TRUE)) {
      if (grepl("[?&]q=", url)) {
        paste0("col_datasets_", fixture_slug(fixture_query(url, "q")), ".json")
      } else {
        "col_datasets_largest.json"
      }
    } else if (grepl("/nameusage/search", url, fixed = TRUE)) {
      paste0("col_search_", fixture_slug(fixture_query(url, "q")), ".json")
    } else if (grepl("/classification$", url)) {
      paste0("col_classification_",
             fixture_last(url, ".*/taxon/([A-Za-z0-9]+)/classification$"), ".json")
    } else if (grepl("/taxon/", url, fixed = TRUE)) {
      paste0("col_taxon_", fixture_last(url, ".*/taxon/([A-Za-z0-9]+)$"), ".json")
    } else {
      "col_dataset.json"
    },
    worms = if (grepl("AphiaRecordsByMatchNames", url, fixed = TRUE)) {
      paste0("worms_matchnames_", fixture_slug(fixture_query(url, "scientificnames%5B%5D")), ".json")
    } else if (grepl("AphiaRecordsByName", url, fixed = TRUE)) {
      paste0("worms_records_",
             fixture_slug(fixture_last(url, "^.*/AphiaRecordsByName/([^?]*)\\?.*$")), ".json")
    } else {
      paste0("worms_class_",
             fixture_last(url, ".*/AphiaClassificationByAphiaID/([0-9]+)$"), ".json")
    },
    itis = if (grepl("[?&]q=tsn", url)) {
      paste0("itis_tsn_", fixture_last(url, ".*[?&]q=tsn%3A([0-9]+).*"), ".json")
    } else {
      name <- sub("^nameWOInd:\"(.*)\"$", "\\1", utils::URLdecode(fixture_query(url, "q")))
      paste0("itis_search_", fixture_slug(name), ".json")
    },
    inat = if (grepl("/taxa/autocomplete?", url, fixed = TRUE)) {
      paste0("inat_search_", fixture_slug(fixture_query(url, "q")), ".json")
    } else {
      paste0("inat_taxon_", fixture_last(url, ".*/taxa/([0-9]+)$"), ".json")
    },
    irmng = if (grepl("AphiaRecordsByMatchNames", url, fixed = TRUE)) {
      paste0("irmng_matchnames_", fixture_slug(fixture_query(url, "scientificnames%5B%5D")), ".json")
    } else if (grepl("AphiaRecordsByName", url, fixed = TRUE)) {
      paste0("irmng_records_",
             fixture_slug(fixture_last(url, "^.*/AphiaRecordsByName/([^?]*)\\?.*$")), ".json")
    } else {
      paste0("irmng_class_",
             fixture_last(url, ".*/AphiaClassificationByIRMNG_ID/([0-9]+)$"), ".json")
    },
    bold = if (grepl("/TaxonSearch?", url, fixed = TRUE)) {
      paste0("bold_search_", fixture_slug(fixture_query(url, "taxName")), ".json")
    } else {
      paste0("bold_tree_", fixture_query(url, "taxId"), ".json")
    },
    wikidata = {
      query <- utils::URLdecode(fixture_query(url, "query"))
      if (grepl("wdt:P171*", query, fixed = TRUE)) {
        paste0("wikidata_lineage_", sub(".*wd:(Q[0-9]+) .*", "\\1", query), ".json")
      } else {
        paste0("wikidata_search_", fixture_slug(sub(".*wdt:P225 \"([^\"]*)\".*", "\\1", query)), ".json")
      }
    },
    gtdb = paste0("gtdb_partial_",
                  fixture_slug(fixture_last(url, ".*/taxonomy/partial/(.*)$")), ".json"),
    pbdb = if (grepl("[?&]name=", url)) {
      paste0("pbdb_name_", fixture_slug(fixture_query(url, "name")), ".json")
    } else {
      id <- sub("^txn:", "", utils::URLdecode(fixture_query(url, "id")))
      paste0("pbdb_parents_", id, ".json")
    }
  )
  read_fixture_response(file)
}

fixture_request <- function(source, method, url, body = NULL) {
  if (source %in% c("gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb", "irmng", "bold", "wikidata")) {
    return(rest_fixture(source, url))
  }
  if (grepl("/taxonomy/about$", url)) return(read_fixture_response("ott_about.json"))
  if (grepl("/tnrs/match_names$", url)) {
    return(read_fixture_response(
      if (isTRUE(body$do_approximate_matching)) "ott_match_names_approx.json" else "ott_match_names.json"
    ))
  }
  if (grepl("/taxonomy/taxon_info$", url)) {
    return(read_fixture_response(paste0("ott_taxon_info_", body$ott_id, ".json")))
  }
  if (grepl("esearch.fcgi", url, fixed = TRUE)) {
    term <- utils::URLdecode(sub(".*[?&]term=([^&]*).*", "\\1", url))
    name <- tolower(sub("^\"(.*)\"\\[.*$", "\\1", term))
    field <- if (grepl("[Scientific Name]", term, fixed = TRUE)) "scientific" else "all"
    return(read_fixture_response(
      paste0("ncbi_esearch_", gsub("[^a-z0-9]+", "_", name), "_", field, ".json")
    ))
  }
  if (grepl("efetch.fcgi", url, fixed = TRUE)) {
    ids <- strsplit(utils::URLdecode(sub(".*[?&]id=([^&]*).*", "\\1", url)), ",")[[1]]
    taxa <- vapply(ids, function(id) {
      path <- source_fixture(paste0("ncbi_taxon_", id, ".xml"))
      if (!file.exists(path)) return("")
      doc <- xml2::read_xml(path)
      as.character(xml2::xml_find_first(doc, "/TaxaSet/Taxon"))
    }, character(1))
    return(list(status = 200L, text = paste0("<TaxaSet>", paste(taxa, collapse = ""), "</TaxaSet>")))
  }
  list(status = NA_integer_, text = NULL)
}

failing_request <- function(source, method, url, body = NULL) {
  list(status = NA_integer_, text = NULL)
}

# Answers source requests from the fixtures for the rest of the calling test,
# starting from an empty cache.
local_sources <- function(request = fixture_request, env = parent.frame()) {
  clear_cache()
  testthat::local_mocked_bindings(.source_request = request, .env = env)
}

expected_resolutions <- function() {
  jsonlite::read_json(source_fixture("expected_resolutions.json"))
}

NAMES <- c(
  "Homo", "Pan", "Mus", "Drosophila", "Nereis", "Quercus",
  "Fakeosaurus", "human", "Homo sapiens"
)
IDS <- list(
  ott = c("ott:770309", "417957"), ncbi = c("ncbi:9606", "9598"),
  gbif = c("gbif:2436435", "2436437"), col = c("col:636X2", "col:6D2G"),
  worms = c("worms:1455976", "137094"),
  itis = c("itis:180092", "180091"), inat = c("inat:43584", "43583"),
  pbdb = c("pbdb:38613", "40901"),
  gtdb = c("gtdb:g__Escherichia", "gtdb:s__Escherichia coli"),
  irmng = c("irmng:1206683", "1035772"), bold = c("bold:4523", "12439"),
  wikidata = c("wikidata:Q35255", "wikidata:Q15978631", "wikidata:Q5")
)
# Names added to NAMES for one source (see tools/record_source_fixtures.R).
EXTRA <- list(itis = "Felis concolor", inat = "Felis concolor coryi", pbdb = "Anatotitan", irmng = "Anatotitan")
# Names used instead of NAMES and EXTRA: GTDB has only Bacteria and Archaea.
ONLY <- list(gtdb = c("Escherichia", "escherichia coli", "Bacillus", "Methanobrevibacter",
                      "Pseudomonadota", "Fakeosaurus"))
test_that("resolutions reproduce the recorded expectations (shared fixture)", {
  local_sources()
  expected <- expected_resolutions()
  expect_setequal(
    names(expected),
    c(names(IDS), paste0(names(IDS), "_within_", c("metazoa", "metazoa", rep("animalia", 6), "bacteria", rep("animalia", 3))))
  )
  for (key in names(expected)) {
    source <- sub("_within_[a-z]+$", "", key)
    within <- if (grepl("within", key)) {
      tools::toTitleCase(sub("^.*_within_", "", key))
    } else {
      NULL
    }
    res <- suppressWarnings(taxo_resolve(
      c(if (is.null(ONLY[[source]])) c(NAMES, EXTRA[[source]]) else ONLY[[source]], IDS[[source]]),
      source = source, progress = FALSE, ambiguity = "first", within = within
    ))
    exp <- expected[[key]]
    expect_identical(attr(res, "source"), exp$source, info = key)
    expect_identical(attr(res, "source_url"), exp$source_url, info = key)
    for (i in seq_along(exp$records)) {
      rec <- exp$records[[i]]
      info <- paste(key, rec$input)
      expect_identical(res$input[[i]], rec$input, info = info)
      expect_identical(res$status[[i]], rec$status, info = info)
      expect_identical(res$id[[i]], if (is.null(rec$id)) NA_character_ else rec$id, info = info)
      expect_identical(res$n_candidates[[i]], as.integer(rec$n_candidates), info = info)
      expect_identical(
        res$lineage[[i]],
        if (is.null(rec$lineage)) NULL else unlist(rec$lineage),
        info = info
      )
      expect_identical(
        res$ranks[[i]],
        if (is.null(rec$ranks)) NULL else vapply(rec$ranks, function(r) if (is.null(r)) NA_character_ else r, ""),
        info = info
      )
      expect_identical(
        res$candidates[[i]]$id,
        vapply(rec$candidates, `[[`, "", "id"),
        info = info
      )
    }
  }
})

test_that("external sources resolve the expected taxa", {
  local_sources()
  ott <- taxo_resolve(c("Homo", "Nereis", "Fakeosaurus"), source = "ott", progress = FALSE)
  expect_identical(ott$id, c("ott:770309", "ott:305738", NA))
  expect_identical(ott$status, c("resolved", "resolved", "unresolved"))
  expect_identical(utils::tail(ott$lineage[[1]], 3L), c("Hominidae", "Homininae", "Homo"))
  expect_identical(ott$lineage[[1]][[1]], "life")
  expect_identical(utils::tail(ott$ranks[[1]], 1L), "Genus")
  expect_match(attr(ott, "source"), "^Open Tree Taxonomy 3\\.7")

  ncbi <- suppressWarnings(taxo_resolve(c("Mus", "Drosophila", "human"), source = "ncbi", progress = FALSE))
  # The nominotypical subgenus Mus (Mus) is not counted as a homonym.
  expect_identical(ncbi$id[[1]], "ncbi:10088")
  expect_identical(ncbi$status[[1]], "resolved")
  # Drosophila is a true homonym (a fly and a fungus); the fly has the lower ID.
  expect_identical(ncbi$id[[2]], "ncbi:7215")
  expect_identical(ncbi$status[[2]], "ambiguous")
  # A common name is matched through "All Names".
  expect_identical(ncbi$resolved_name[[3]], "Homo sapiens")
  expect_identical(ncbi$lineage[[1]][[1]], "cellular organisms")
  expect_identical(attr(ncbi, "source"), "NCBI Taxonomy")
})

test_that("resolutions from other sources feed every matrix function", {
  local_sources()
  res <- taxo_resolve(c("Homo", "Pan", "Mus", "Quercus"), source = "ott", progress = FALSE)
  d <- distance_matrix(res, progress = FALSE)
  expect_s3_class(d, "dist")
  m <- as.matrix(d)
  expect_lt(m["Homo", "Pan"], m["Homo", "Mus"])
  expect_lt(m["Homo", "Mus"], m["Homo", "Quercus"])
  expect_s3_class(taxo_tree(res, progress = FALSE), "phylo")

  bundle <- taxo_bundle(res, progress = FALSE)
  expect_match(bundle$source$name, "^Open Tree Taxonomy")
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file), add = TRUE)
  write_taxodist_bundle(bundle, file)
  back <- read_taxodist_bundle(file)
  expect_identical(back$source$name, bundle$source$name)
  expect_identical(back$resolution$id, res$id)
  expect_identical(as.vector(back$matrix), as.vector(d))

  bundle2 <- taxo_bundle(c("Homo", "Pan"), source = "ncbi", progress = FALSE)
  expect_identical(bundle2$source$name, "NCBI Taxonomy")
})

test_that("failed requests are retrieval errors", {
  local_sources(failing_request)
  ott <- taxo_resolve(c("Homo", "770309"), source = "ott", progress = FALSE)
  expect_identical(ott$status, c("retrieval_error", "retrieval_error"))
  expect_identical(attr(ott, "source"), "Open Tree Taxonomy")
  ncbi <- taxo_resolve("Homo", source = "ncbi", progress = FALSE)
  expect_identical(ncbi$status, "retrieval_error")
})

test_that("a candidate whose lineage cannot be retrieved is a retrieval error", {
  local_sources(function(source, method, url, body = NULL) {
    if (grepl("taxon_info", url)) return(list(status = 500L, text = ""))
    fixture_request(source, method, url, body)
  })
  res <- taxo_resolve("Homo", source = "ott", progress = FALSE)
  expect_identical(res$status, "retrieval_error")
  expect_identical(res$candidates[[1]]$id, "ott:770309")
  inside <- taxo_resolve("Homo", source = "ott", progress = FALSE, within = "Metazoa")
  expect_identical(inside$status, "retrieval_error")
})

test_that("within restricts candidates of external sources", {
  local_sources()
  plants <- taxo_resolve(c("Homo", "Quercus"), source = "ott", progress = FALSE,
                         within = "Chloroplastida")
  expect_identical(plants$status, c("unresolved", "resolved"))
  expect_identical(plants$n_candidates, c(0L, 1L))
})

test_that("taxo_sources describes every source", {
  s <- taxo_sources()
  expect_identical(
    s$id, c("taxonomicon", "ott", "ncbi", "gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb",
          "irmng", "bold", "wikidata")
  )
  expect_identical(
    s$id_prefix, c("", "ott:", "ncbi:", "gbif:", "col:", "worms:", "itis:", "inat:", "pbdb:", "gtdb:",
                 "irmng:", "bold:", "wikidata:")
  )
  expect_true(all(nzchar(s$citation)))
  expect_named(s, c("id", "name", "url", "id_prefix", "ranks", "licence", "citation"))
})

test_that("sources are validated", {
  expect_error(taxo_resolve("Homo", source = "nowhere"), "Unknown taxonomic source")
  expect_error(taxo_resolve("Homo", source = c("ott", "ncbi")), "single string")
  expect_error(taxo_resolve("Homo", source = NA_character_), "single string")
})

test_that("source ranks follow the Taxonomicon convention", {
  expect_identical(
    taxodist:::.normalize_source_rank(c("genus", "no rank", "clade", "cellular root",
                                        "", NA, "Superfamily", "no rank - terminal")),
    c("Genus", NA, "Clade", NA, NA, NA, "Superfamily", NA)
  )
})

test_that("nested candidates of the same name are not homonyms", {
  outer <- taxodist:::.outermost_candidates
  expect_identical(
    outer(list(c("a", "Mus"), c("a", "Mus", "Mus (Mus)"), c("b", "Mus"), NULL)),
    c(TRUE, FALSE, TRUE, TRUE)
  )
  expect_identical(outer(list(c("a", "x"))), TRUE)
})

test_that("the Taxonomicon ignores nominotypical subgenera when resolving", {
  resolve <- taxo_resolve
  mockery::stub(resolve, ".taxo_search_details", function(...) list(
    status = "ok",
    results = data.frame(id = c("2", "1"), name = c("Mus (Mus)", "Mus"),
                         stringsAsFactors = FALSE)
  ))
  mockery::stub(resolve, "get_lineage_by_id", function(id, ...) {
    if (id == "1") c("Biota", "Rodentia", "Mus") else c("Biota", "Rodentia", "Mus", "Mus (Mus)")
  })
  mockery::stub(resolve, ".cached_ranks", function(id, lineage) rep(NA_character_, length(lineage)))
  res <- resolve("Mus", progress = FALSE)
  expect_identical(res$status, "resolved")
  expect_identical(res$id, "1")
  expect_identical(res$n_candidates, 1L)
})

test_that("the NCBI request rate depends on the API key", {
  old <- options(taxodist.ncbi_api_key = "", taxodist.min_interval = 0)
  on.exit(options(old), add = TRUE)
  expect_equal(taxodist:::.source_interval("ncbi"), 0.4)
  options(taxodist.ncbi_api_key = "abc")
  expect_equal(taxodist:::.source_interval("ncbi"), 0.12)
  expect_match(taxodist:::.ncbi_url("esearch.fcgi", c(db = "taxonomy")), "api_key=abc")
  expect_equal(taxodist:::.source_interval("ott"), 0)
  options(taxodist.min_interval = "bad")
  expect_equal(taxodist:::.source_interval("ott"), 0)
  options(taxodist.ncbi_api_key = NA)
  expect_identical(taxodist:::.ncbi_api_key(), "")
})

test_that("NCBI merged identifiers and malformed responses are handled", {
  clear_cache()
  on.exit(clear_cache(), add = TRUE)
  taxodist:::.ncbi_parse_taxa("not xml")
  expect_null(taxodist:::.source_cache_get("src_ncbi_lin_1"))
  xml <- paste0(
    "<TaxaSet><Taxon><TaxId>2</TaxId><ScientificName>B</ScientificName>",
    "<Rank>genus</Rank><AkaTaxIds><TaxId>3</TaxId></AkaTaxIds>",
    "<LineageEx><Taxon><TaxId>1</TaxId><ScientificName>A</ScientificName>",
    "<Rank>no rank</Rank></Taxon></LineageEx></Taxon></TaxaSet>"
  )
  taxodist:::.ncbi_parse_taxa(xml)
  merged <- taxodist:::.source_cache_get("src_ncbi_lin_3")
  expect_identical(as.character(merged), c("A", "B"))
  expect_identical(attr(merged, "ranks"), c(NA, "Genus"))
  expect_null(taxodist:::.parse_json(NULL))
  expect_null(taxodist:::.parse_json("{not json"))
})

test_that("external requests are built and throttled per source", {
  seen <- character(0)
  captured <- NULL
  request <- taxodist:::.source_request
  mockery::stub(request, ".throttle", function(source, interval) seen <<- c(seen, source))
  mockery::stub(request, ".http_request", function(method, url, body = NULL, ...) {
    captured <<- c(list(method = method, url = url, body = body), list(...))
    list(status = 200L, text = "{\"a\":1}")
  })
  res <- request("ott", "POST", "http://example.org", body = list(a = 1))
  expect_identical(res, list(status = 200L, text = "{\"a\":1}"))
  expect_identical(seen, "ott")
  expect_identical(captured$body, "{\"a\":1}")
  expect_identical(captured$method, "POST")
  # 429 (too many requests) is retried; other client errors are not.
  expect_false(429L %in% captured$terminate_on)
  expect_true(all(c(400L, 404L) %in% captured$terminate_on))

  mockery::stub(request, ".http_request", function(...) NULL)
  expect_identical(request("ncbi", "GET", "http://example.org"),
                   list(status = NA_integer_, text = NULL))
})

test_that("compare_sources compares distances across sources", {
  local_sources()
  set.seed(42)
  cmp <- compare_sources(
    c("Homo", "Pan", "Mus", "Quercus", "Fakeosaurus", "Homo"),
    sources = c("ott", "ncbi"), permutations = 99
  )
  expect_s3_class(cmp, "taxodist_source_comparison")
  expect_identical(cmp$shared, c("Homo", "Pan", "Mus", "Quercus"))
  expect_identical(nrow(cmp$taxa), 6L)
  expect_true(all(c("status_ott", "id_ncbi", "depth_ncbi") %in% names(cmp$taxa)))
  expect_identical(cmp$agreement$n_taxa, 4L)
  expect_true(cmp$agreement$spearman > 0.9)
  expect_true(cmp$agreement$p_value > 0 && cmp$agreement$p_value <= 1)
  expect_output(print(cmp), "ott")
  expect_message(print(cmp), "Taxa resolved in every source: 4 of 6")

  no_test <- compare_sources(c("Homo", "Pan", "Mus"), sources = c("ott", "ncbi"),
                             permutations = 0, within = c(ott = "Metazoa"), progress = FALSE)
  expect_true(is.na(no_test$agreement$p_value))
  shared_within <- compare_sources(c("Homo", "Pan", "Mus"), sources = c("ott", "ncbi"),
                                   permutations = 0, within = "Metazoa", progress = FALSE)
  expect_identical(shared_within$shared, c("Homo", "Pan", "Mus"))
})

test_that("compare_sources validates its arguments", {
  expect_error(compare_sources(c("a", "b", "c"), sources = "ott"), "at least two")
  expect_error(compare_sources(c("a", "b", "c"), sources = c("ott", "ott")), "at least two")
  expect_error(compare_sources(c("a", "b", "c"), sources = c("ott", "nowhere")), "Unknown")
  expect_error(compare_sources(c("a", "b"), sources = c("ott", "ncbi")), "at least three")
  expect_error(compare_sources(c("a", "b", "c"), sources = c("ott", "ncbi"), permutations = -1),
               "non-negative")
  local_sources()
  expect_error(
    compare_sources(c("Homo", "Pan", "Mus"), sources = c("ott", "ncbi"),
                    within = c("a", "b"), progress = FALSE),
    "named by source"
  )
})

test_that("the Mantel statistic handles degenerate inputs", {
  mantel <- taxodist:::.mantel
  a <- stats::as.dist(matrix(c(0, 1, 2, 1, 0, 3, 2, 3, 0), 3))
  b <- stats::as.dist(matrix(c(0, Inf, 2, Inf, 0, 3, 2, 3, 0), 3))
  expect_identical(mantel(a, b, 10L), list(r = NA_real_, p = NA_real_))
  flat <- stats::as.dist(matrix(c(0, 1, 1, 1, 0, 1, 1, 1, 0), 3))
  expect_true(is.na(mantel(a, flat, 10L)$r))
  set.seed(1)
  expect_equal(mantel(a, a, 9L)$r, 1)
})

test_that("verbose resolution reports each request", {
  local_sources()
  expect_message(
    taxo_resolve(c("Homo", "Pan"), source = "ott", progress = FALSE, verbose = TRUE),
    "Matching 2 names in the Open Tree Taxonomy"
  )
  expect_message(
    taxo_resolve("Mus", source = "ott", progress = FALSE, verbose = TRUE),
    "Retrieving lineage of ott:1068778"
  )
  expect_message(
    taxo_resolve("Quercus", source = "ncbi", progress = FALSE, verbose = TRUE),
    "Searching NCBI Taxonomy for Quercus"
  )
  clear_cache()
  expect_message(
    taxo_resolve("Quercus", source = "ncbi", progress = FALSE, verbose = TRUE),
    "Retrieving 1 lineage from NCBI Taxonomy"
  )
})

test_that("missing metadata and failed lineage batches are tolerated", {
  local_sources(function(source, method, url, body = NULL) {
    if (grepl("/taxonomy/about$", url)) {
      return(list(status = 200L, text = "{\"version\": \"9.9\", \"source\": \"ott9.9\"}"))
    }
    if (grepl("efetch.fcgi", url, fixed = TRUE)) return(list(status = 503L, text = ""))
    fixture_request(source, method, url, body)
  })
  about <- taxodist:::.ott_about()
  expect_identical(about$name, "Open Tree Taxonomy 9.9 (ott9.9)")
  expect_identical(about$url, "https://tree.opentreeoflife.org/about/taxonomy-version")
  # The name was found but its lineage could not be retrieved.
  res <- taxo_resolve("Quercus", source = "ncbi", progress = FALSE)
  expect_identical(res$status, "retrieval_error")
})

# -- GBIF, Catalogue of Life, and WoRMS ---------------------------------------

# A request function answering with the first route whose pattern matches the
# URL: a string is a 200 response, a list is returned as is.
route_request <- function(routes) {
  function(source, method, url, body = NULL) {
    for (pattern in names(routes)) {
      if (grepl(pattern, url)) {
        answer <- routes[[pattern]]
        return(if (is.list(answer)) answer else list(status = 200L, text = answer))
      }
    }
    list(status = NA_integer_, text = NULL)
  }
}

test_that("GBIF resolves names, synonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Nereis", "Fakeosaurus", "2436437", "gbif:2436435"),
    source = "gbif", progress = FALSE
  ))
  expect_identical(res$id[1:2], c("gbif:2436435", "gbif:2308106"))
  expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved", "resolved"))
  expect_identical(res$lineage[[1]][[1]], "Biota")
  expect_identical(utils::tail(res$lineage[[1]], 2L), c("Hominidae", "Homo"))
  expect_identical(res$ranks[[1]][1:2], c(NA, "Kingdom"))
  expect_identical(utils::tail(res$ranks[[1]], 1L), "Genus")
  expect_identical(res$resolved_name[[4]], "Pan")
  expect_identical(attr(res, "source"), "GBIF Backbone Taxonomy (2023-08-28)")
  # Drosophila is a homonym (fly and others); synonyms point to accepted taxa.
  drosophila <- suppressWarnings(taxo_resolve("Drosophila", source = "gbif", progress = FALSE))
  expect_identical(drosophila$status, "ambiguous")
  expect_identical(drosophila$n_candidates, 2L)
  inside <- taxo_resolve("Nereis", source = "gbif", progress = FALSE, within = "Animalia")
  expect_identical(inside$status, "resolved")
})

test_that("GBIF follows synonyms to the accepted taxon and tolerates failures", {
  routes <- list(
    "/species/2/parents$" = "[{\"canonicalName\":\"Animalia\",\"rank\":\"KINGDOM\"}]",
    "/species/2$" = "{\"canonicalName\":\"Accepted\",\"rank\":\"GENUS\"}",
    "/species/1$" = "{\"canonicalName\":\"Old\",\"rank\":\"GENUS\",\"acceptedKey\":2}"
  )
  local_sources(route_request(routes))
  res <- taxo_resolve("1", source = "gbif", progress = FALSE)
  expect_identical(res$resolved_name, "Accepted")
  expect_identical(res$lineage[[1]], c("Biota", "Animalia", "Accepted"))
  expect_identical(taxodist:::.gbif_info("2")$key, "2")

  local_sources(route_request(list(
    "/species/3$" = "{\"rank\":\"GENUS\"}",
    "/species/4$" = "{\"canonicalName\":\"X\",\"rank\":\"GENUS\"}"
  )))
  # No name, or no parents: the lineage cannot be retrieved.
  expect_identical(taxo_resolve("3", source = "gbif", progress = FALSE)$status, "retrieval_error")
  expect_identical(taxo_resolve("4", source = "gbif", progress = FALSE)$status, "retrieval_error")
  # A parent without a name is an unexpected shape, not a lineage.
  local_sources(route_request(list(
    "/species/5/parents$" = "[{\"rank\":\"KINGDOM\"}]",
    "/species/5$" = "{\"canonicalName\":\"Y\",\"rank\":\"GENUS\"}"
  )))
  expect_identical(taxo_resolve("5", source = "gbif", progress = FALSE)$status, "retrieval_error")
  local_sources(failing_request)
  expect_identical(taxo_resolve("Homo", source = "gbif", progress = FALSE)$status, "retrieval_error")
  expect_identical(attr(taxo_resolve("Homo", source = "gbif", progress = FALSE), "source"),
                   "GBIF Backbone Taxonomy")
})

test_that("GBIF candidates keep the accepted record of an identifier first", {
  routes <- list(
    "/species\\?" = paste0(
      "{\"results\":[",
      "{\"key\":10,\"taxonomicStatus\":\"SYNONYM\",\"acceptedKey\":20},",
      "{\"key\":20,\"taxonomicStatus\":\"ACCEPTED\"}]}"
    ),
    "/species/20$" = "{\"canonicalName\":\"Zed\",\"rank\":\"GENUS\"}"
  )
  local_sources(route_request(routes))
  candidates <- taxodist:::.gbif_candidates("Zed")
  expect_identical(candidates$id, "gbif:20")
  expect_identical(candidates$name, "Zed")
  expect_false(candidates$synonym)
  expect_message(
    taxodist:::.gbif_candidates("Zed", verbose = TRUE), NA
  )
  clear_cache()
  expect_message(taxodist:::.gbif_candidates("Zed", verbose = TRUE), "Searching the GBIF Backbone")
  expect_message(taxodist:::.gbif_lineage("gbif:20", verbose = TRUE), "Retrieving lineage of gbif:20")
})

test_that("the Catalogue of Life resolves names, synonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Nereis", "Fakeosaurus", "col:636X2"), source = "col", progress = FALSE
  ))
  expect_identical(res$id[[1]], "col:636X2")
  expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved"))
  expect_identical(res$lineage[[1]][1:3], c("Biota", "Eukaryota", "Animalia"))
  expect_identical(utils::tail(res$lineage[[1]], 1L), "Homo")
  expect_identical(utils::tail(res$ranks[[1]], 1L), "Genus")
  expect_identical(attr(res, "source"), "Catalogue of Life 2026 Base")
  expect_identical(attr(res, "source_url"), "https://doi.org/10.48580/dgzzv")
  # Synonyms of Mus resolve to the accepted genus only.
  mus <- suppressWarnings(taxo_resolve("Mus", source = "col", progress = FALSE))
  expect_identical(mus$id, "col:5VV3")
  # Without the prefix, an alphanumeric identifier is a name.
  local_sources(route_request(list("nameusage/search" = "{\"result\":[]}")))
  expect_identical(taxo_resolve("636X2", source = "col", progress = FALSE)$status, "unresolved")
})

test_that("Catalogue of Life lineages, synonyms, metadata, and failures", {
  usage <- function(id, status, parent = NULL) {
    list(id = id, status = status, parentId = parent, name = list(scientificName = paste("n", id)))
  }
  classification <- list(list(id = "r", name = "Root", rank = "kingdom"), list(id = "s", name = "Self"))
  # Accepted: ancestors then the usage; synonym: ends at the accepted taxon.
  accepted <- taxodist:::.col_lineage_from(classification[1], usage("s", "accepted"))
  expect_identical(as.character(accepted), c("Biota", "Root", "n s"))
  expect_identical(attr(accepted, "ranks"), c(NA, "Kingdom", NA))
  synonym <- taxodist:::.col_lineage_from(classification, usage("s", "synonym", "a"))
  expect_identical(as.character(synonym), c("Biota", "Root"))

  local_sources(route_request(list(
    "/dataset/3LR/taxon/X1/classification$" = "[{\"id\":\"r\",\"name\":\"Root\",\"rank\":\"kingdom\"}]",
    "/dataset/3LR/taxon/X1$" = "{\"id\":\"X1\",\"status\":\"accepted\",\"name\":{\"scientificName\":\"Xus\",\"rank\":\"genus\"}}",
    "/dataset/3LR/taxon/X2/classification$" = "[]",
    "/dataset/3LR/taxon/X2$" = "{\"id\":\"X2\",\"status\":\"accepted\"}",
    "/dataset/3LR$" = "{\"title\":\"Catalogue of Life\"}"
  )))
  expect_identical(taxo_resolve("col:X1", source = "col", progress = FALSE)$resolved_name, "Xus")
  expect_message(taxodist:::.col_lineage("col:X1", verbose = TRUE), NA)
  clear_cache()
  expect_message(taxodist:::.col_lineage("col:X1", verbose = TRUE), "Retrieving lineage of col:X1")
  # A usage without a name, one without a classification, and unknown ids.
  expect_identical(taxo_resolve("col:X2", source = "col", progress = FALSE)$status, "retrieval_error")
  expect_identical(taxo_resolve("col:X3", source = "col", progress = FALSE)$status, "retrieval_error")
  # Metadata without a version or DOI falls back to the title and site.
  about <- taxodist:::.col_about()
  expect_identical(about$name, "Catalogue of Life")
  expect_identical(about$url, "https://www.catalogueoflife.org")
  local_sources(failing_request)
  expect_identical(taxodist:::.col_about()$name, "Catalogue of Life")
  expect_null(taxodist:::.col_candidates("Homo"))
  expect_identical(taxo_resolve("Homo", source = "col", progress = FALSE)$status, "retrieval_error")
  clear_cache()
  expect_message(taxodist:::.col_candidates("Homo", verbose = TRUE), "Searching the Catalogue of Life")
})

test_that("the Catalogue of Life release can be pinned and is validated", {
  old <- options(taxodist.col_dataset = "317052")
  on.exit(options(old), add = TRUE)
  seen <- character(0)
  local_sources(function(source, method, url, body = NULL) {
    seen <<- c(seen, url)
    list(status = 200L, text = "{\"result\":[]}")
  })
  taxodist:::.col_candidates("Homo")
  expect_true(any(grepl("/dataset/317052/nameusage/search", seen, fixed = TRUE)))
  for (bad in list("a b", NA_character_, c("a", "b"), 3)) {
    options(taxodist.col_dataset = bad)
    expect_error(taxodist:::.col_dataset(), "ChecklistBank dataset key")
  }
})

test_that("WoRMS resolves names, synonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Pan", "Mus", "137094", "worms:1455976"), source = "worms", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "unresolved", "resolved", "resolved", "resolved"))
  expect_identical(res$id[c(1, 3)], c("worms:1455976", "worms:993615"))
  expect_identical(res$lineage[[1]][[1]], "Biota")
  expect_identical(res$resolved_name[[4]], "Delphinus delphis")
  expect_identical(utils::tail(res$ranks[[4]], 1L), "Species")
  expect_identical(attr(res, "source"), "World Register of Marine Species (WoRMS)")
})

test_that("WoRMS handles unaccepted names, missing fields, and failures", {
  routes <- list(
    "AphiaRecordsByName/Old" = paste0(
      "[{\"AphiaID\":1,\"scientificname\":\"Old\",\"status\":\"unaccepted\",",
      "\"valid_AphiaID\":2,\"valid_name\":\"New\"},",
      "{\"AphiaID\":2,\"scientificname\":\"New\",\"status\":\"accepted\"}]"
    ),
    "AphiaRecordsByName/Bare" = "[{\"AphiaID\":5,\"scientificname\":\"Bare\",\"status\":\"accepted\"}]",
    "AphiaRecordsByName/Bad" = list(status = 500L, text = ""),
    "ByAphiaID/2$" = "{\"AphiaID\":1,\"scientificname\":\"Biota\",\"child\":{\"AphiaID\":2,\"scientificname\":\"New\"}}",
    "ByAphiaID/5$" = "{}"
  )
  local_sources(route_request(routes))
  old <- taxodist:::.worms_candidates("Old")
  expect_identical(old$id, "worms:2")
  expect_identical(old$name, c("New"))
  bare <- taxodist:::.worms_candidates("Bare")
  expect_identical(bare$id, "worms:5")
  expect_identical(bare$name, "Bare")
  expect_null(taxodist:::.worms_candidates("Bad"))
  resolved <- taxo_resolve("Old", source = "worms", progress = FALSE)
  expect_identical(resolved$lineage[[1]], c("Biota", "New"))
  expect_identical(resolved$ranks[[1]], c(NA_character_, NA_character_))
  expect_identical(taxo_resolve("Bare", source = "worms", progress = FALSE)$status, "retrieval_error")
  expect_identical(taxo_resolve("Bad", source = "worms", progress = FALSE)$status, "retrieval_error")
  clear_cache()
  expect_message(taxodist:::.worms_candidates("Old", verbose = TRUE), "Searching WoRMS for Old")
  expect_message(taxodist:::.worms_lineage("worms:2", verbose = TRUE), "Retrieving lineage of worms:2")
})

test_that("unranked nodes of the REST sources have no rank", {
  expect_identical(
    taxodist:::.normalize_source_rank(c("UNRANKED", "KINGDOM", "unranked")),
    c(NA, "Kingdom", NA)
  )
  expect_identical(taxodist:::.or_else(NULL, 1), 1)
  expect_identical(taxodist:::.or_else(2, 1), 2)
  expect_identical(taxodist:::.source_id_pattern("col"), "^col:[A-Za-z0-9]+$")
  expect_identical(taxodist:::.source_id_pattern("gbif"), "^(gbif:)?[0-9]+$")
})

test_that("resolutions from the REST sources feed matrices and bundles", {
  local_sources()
  for (source in c("gbif", "col", "worms", "itis", "inat")) {
    res <- taxo_resolve(c("Homo", "Mus", "Nereis"), source = source, progress = FALSE)
    d <- distance_matrix(res, progress = FALSE)
    expect_s3_class(d, "dist")
    expect_true(all(is.finite(d)))
    bundle <- taxo_bundle(res, progress = FALSE)
    expect_identical(bundle$source$name, attr(res, "source"))
    file <- tempfile(fileext = ".json")
    write_taxodist_bundle(bundle, file)
    back <- read_taxodist_bundle(file)
    expect_identical(back$resolution$id, res$id)
    unlink(file)
  }
})

test_that("responses of unexpected shape are failed requests, never errors", {
  bad_bodies <- c(
    "\"just a string\"", "42", "[1, 2]", "{\"results\": \"x\"}", "{\"result\": 5}",
    "{\"results\": [{\"key\": null}]}",
    "{\"result\": [{\"usage\": {\"status\": \"accepted\"}}]}"
  )
  for (body in bad_bodies) {
    local_sources(function(source, method, url, body_ = NULL) list(status = 200L, text = body))
    expect_null(taxodist:::.gbif_candidates("Homo"))
    expect_null(taxodist:::.col_candidates("Homo"))
    expect_null(taxodist:::.worms_candidates("Homo"))
    expect_null(taxodist:::.itis_candidates("Homo"))
    expect_null(taxodist:::.inat_candidates("Homo"))
    expect_null(taxodist:::.pbdb_candidates("Homo"))
    expect_null(taxodist:::.gtdb_candidates("Homo"))
    expect_null(taxodist:::.irmng_candidates("Homo"))
    expect_null(taxodist:::.bold_candidates("Homo"))
    expect_null(taxodist:::.wikidata_candidates("Homo"))
    for (source in c("gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb", "irmng", "bold", "wikidata")) {
      expect_identical(
        taxo_resolve("Homo", source = source, progress = FALSE)$status, "retrieval_error",
        info = paste(source, body)
      )
    }
    expect_identical(taxo_resolve("gbif:1", source = "gbif", progress = FALSE)$status, "retrieval_error")
    expect_identical(taxo_resolve("col:A1", source = "col", progress = FALSE)$status, "retrieval_error")
    expect_identical(taxo_resolve("worms:1", source = "worms", progress = FALSE)$status, "retrieval_error")
    for (id in c("itis:1", "inat:1", "pbdb:1", "gtdb:g__X", "irmng:1", "bold:1", "wikidata:Q1")) {
      source <- sub(":.*$", "", id)
      expect_identical(taxo_resolve(id, source = source, progress = FALSE)$status, "retrieval_error")
    }
  }
})

test_that("a missing rank is a missing rank in every REST source", {
  local_sources(route_request(list(
    "/species/9/parents$" = "[{\"canonicalName\":\"Animalia\"}]",
    "/species/9$" = "{\"canonicalName\":\"Thing\"}"
  )))
  res <- taxo_resolve("gbif:9", source = "gbif", progress = FALSE)
  expect_identical(res$lineage[[1]], c("Biota", "Animalia", "Thing"))
  expect_identical(res$ranks[[1]], rep(NA_character_, 3))
})

test_that("the Catalogue of Life release follows the shared environment variable", {
  old <- options(taxodist.col_dataset = "OPT")
  on.exit(options(old), add = TRUE)
  expect_identical(taxodist:::.col_dataset(), "OPT")
  withr_env <- Sys.getenv("TAXODIST_COL_DATASET", NA)
  Sys.setenv(TAXODIST_COL_DATASET = "ENV1")
  on.exit(if (is.na(withr_env)) Sys.unsetenv("TAXODIST_COL_DATASET") else
    Sys.setenv(TAXODIST_COL_DATASET = withr_env), add = TRUE)
  # The environment variable, shared by the three implementations, wins.
  expect_identical(taxodist:::.col_dataset(), "ENV1")
  Sys.setenv(TAXODIST_COL_DATASET = "bad key")
  expect_error(taxodist:::.col_dataset(), "TAXODIST_COL_DATASET")
})

test_that("ITIS resolves names, synonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Felis concolor", "Fakeosaurus", "180092", "itis:180091"),
    source = "itis", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved", "resolved"))
  expect_identical(res$id[c(1, 2)], c("itis:180091", "itis:552479"))
  # A synonym resolves to its accepted taxon, with the lineage of that taxon.
  expect_identical(res$resolved_name[[2]], "Puma concolor")
  expect_identical(res$lineage[[1]][1:3], c("Biota", "Animalia", "Bilateria"))
  expect_identical(utils::tail(res$ranks[[4]], 2L), c("Genus", "Species"))
  expect_identical(res$ranks[[1]][[1]], NA_character_)
  expect_identical(attr(res, "source"), "Integrated Taxonomic Information System (ITIS)")
})

test_that("ITIS handles unexpected answers and verbose messages", {
  routes <- list(
    "nameWOInd%3A%22Bad%22" = "{\"response\":{\"docs\":[{\"tsn\":\"1\"}]}}",
    "nameWOInd%3A%22Broken%22" = list(status = 500L, text = ""),
    "q=tsn%3A1$" ="{\"response\":{\"docs\":[{\"hierarchySoFarWRanks\":[\"1:$Kingdom:A$NoRank$\"]}]}}",
    "q=tsn%3A2$" ="{\"response\":{\"docs\":[]}}",
    "q=tsn%3A3$" ="{\"response\":{\"docs\":[{\"hierarchySoFarWRanks\":[\"3:$\"]}]}}"
  )
  local_sources(route_request(routes))
  expect_null(taxodist:::.itis_candidates("Bad"))
  expect_null(taxodist:::.itis_candidates("Broken"))
  for (id in c("itis:1", "itis:2", "itis:3")) expect_null(taxodist:::.itis_lineage(id))
  expect_identical(taxo_resolve("Bad", source = "itis", progress = FALSE)$status, "retrieval_error")
  clear_cache()
  expect_message(taxodist:::.itis_candidates("Bad", verbose = TRUE), "Searching ITIS for Bad")
  expect_message(taxodist:::.itis_lineage("itis:1", verbose = TRUE), "Retrieving lineage of itis:1")
  # Quotation marks cannot break the query.
  expect_null(taxodist:::.itis_candidates("a\"b"))
})

test_that("iNaturalist resolves names, inactive taxa, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Mus", "Fakeosaurus", "Felis concolor coryi", "43584", "inat:43583"),
    source = "inat", progress = FALSE
  ))
  expect_identical(
    res$status, c("resolved", "resolved", "unresolved", "resolved", "resolved", "resolved")
  )
  # The nominotypical subgenus Mus (Mus) is not a homonym of the genus.
  expect_identical(res$id[[2]], "inat:44678")
  # An inactive taxon resolves to the taxon that replaced it.
  expect_identical(res$id[[4]], "inat:143589")
  expect_identical(res$resolved_name[[4]], "Puma concolor couguar")
  expect_identical(res$lineage[[1]][1:3], c("Biota", "Animalia", "Chordata"))
  expect_identical(utils::tail(res$ranks[[5]], 2L), c("Genus", "Species"))
  expect_identical(attr(res, "source"), "iNaturalist Taxonomy")
})

test_that("iNaturalist handles unexpected answers and verbose messages", {
  routes <- list(
    "q=Gone" = "{\"results\":[{\"id\":1,\"name\":\"Gone\",\"is_active\":false}]}",
    "q=Odd" = "{\"results\":[{\"id\":\"x\",\"name\":\"Odd\",\"is_active\":true}]}",
    "q=Ok" = "{\"results\":[{\"id\":7,\"name\":\"Ok\",\"is_active\":true}]}",
    "taxa/7$" = "{\"results\":[{\"id\":7,\"name\":\"Ok\"}]}",
    "taxa/8$" = "{\"results\":[]}"
  )
  local_sources(route_request(routes))
  # An inactive taxon without a replacement has no usable classification.
  expect_identical(nrow(taxodist:::.inat_candidates("Gone")), 0L)
  expect_identical(taxo_resolve("Gone", source = "inat", progress = FALSE)$status, "unresolved")
  expect_null(taxodist:::.inat_candidates("Odd"))
  # Without ancestors or rank, the lineage is the taxon below the root.
  res <- taxo_resolve("Ok", source = "inat", progress = FALSE)
  expect_identical(res$lineage[[1]], c("Biota", "Ok"))
  expect_identical(res$ranks[[1]], c(NA_character_, NA_character_))
  expect_identical(taxo_resolve("inat:8", source = "inat", progress = FALSE)$status, "retrieval_error")
  clear_cache()
  expect_message(taxodist:::.inat_candidates("Ok", verbose = TRUE), "Searching iNaturalist for Ok")
  expect_message(taxodist:::.inat_lineage("inat:7", verbose = TRUE), "Retrieving lineage of inat:7")
})

test_that("iNaturalist requests are spaced by at least one second", {
  old <- options(taxodist.min_interval = 0.25)
  on.exit(options(old), add = TRUE)
  expect_identical(taxodist:::.source_interval("inat"), 1)
  options(taxodist.min_interval = 3)
  expect_identical(taxodist:::.source_interval("inat"), 3)
  expect_identical(taxodist:::.source_interval("pbdb"), 3)
})

test_that("the Paleobiology Database resolves names, synonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Anatotitan", "Fakeosaurus", "pbdb:38613", "40901"),
    source = "pbdb", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved", "resolved"))
  # A junior synonym resolves to the accepted taxon.
  expect_identical(res$id[[2]], "pbdb:38761")
  expect_identical(res$resolved_name[[2]], "Edmontosaurus")
  # PBDB's root "Life" is replaced by the synthetic root.
  expect_identical(res$lineage[[1]][1:2], c("Biota", "Eucarya"))
  expect_false("Life" %in% res$lineage[[1]])
  # Unranked clades and informal groups have no rank.
  expect_true(anyNA(res$ranks[[4]]))
  expect_identical(utils::tail(res$ranks[[4]], 1L), "Genus")
  expect_identical(res$ranks[[4]][res$lineage[[4]] == "Animalia"], "Kingdom")
  expect_identical(attr(res, "source"), "The Paleobiology Database")
})

test_that("the Paleobiology Database handles unexpected answers", {
  routes <- list(
    "name=Odd" = "{\"records\":[{\"orig_no\":\"1\"}]}",
    "name=Lost" = "{\"warnings\":[\"no match\"]}",
    "id=txn%3A1&" = "{\"records\":[{\"orig_no\":\"2\",\"taxon_name\":\"X\"}]}",
    "id=txn%3A3&" = "{\"records\":[]}",
    "id=txn%3A4&" = paste0(
      "{\"records\":[{\"orig_no\":\"9\",\"taxon_name\":\"Root\"},",
      "{\"orig_no\":\"4\",\"taxon_name\":\"Thing\"}]}"
    )
  )
  local_sources(route_request(routes))
  expect_null(taxodist:::.pbdb_candidates("Odd"))
  expect_null(taxodist:::.pbdb_candidates("Lost"))
  # The last record must be the taxon itself.
  expect_null(taxodist:::.pbdb_lineage("pbdb:1"))
  expect_null(taxodist:::.pbdb_lineage("pbdb:3"))
  res <- taxo_resolve("pbdb:4", source = "pbdb", progress = FALSE)
  expect_identical(res$lineage[[1]], c("Biota", "Root", "Thing"))
  expect_identical(res$ranks[[1]], rep(NA_character_, 3))
  clear_cache()
  expect_message(taxodist:::.pbdb_candidates("Odd", verbose = TRUE), "Searching the Paleobiology Database")
  expect_message(taxodist:::.pbdb_lineage("pbdb:4", verbose = TRUE), "Retrieving lineage of pbdb:4")
})

test_that("the Genome Taxonomy Database resolves names at every rank and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("escherichia", "Escherichia coli", "Pseudomonadota", "Fakeosaurus", "gtdb:g__Bacillus"),
    source = "gtdb", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "resolved", "resolved", "unresolved", "resolved"))
  expect_identical(res$id[c(1, 2, 3, 5)],
                   c("gtdb:g__Escherichia", "gtdb:s__Escherichia coli", "gtdb:p__Pseudomonadota",
                     "gtdb:g__Bacillus"))
  expect_identical(res$lineage[[1]][1:3], c("Biota", "Bacteria", "Pseudomonadota"))
  expect_identical(res$ranks[[2]], c(NA, "Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"))
  expect_identical(res$resolved_name[[3]], "Pseudomonadota")
  expect_identical(attr(res, "source"), "Genome Taxonomy Database (GTDB)")
  expect_identical(attr(res, "source_url"), "https://gtdb.ecogenomic.org")
  # The prefix is required: identifiers are not numbers.
  expect_identical(taxodist:::.source_id_pattern("gtdb"), "^gtdb:[dpcofgs]__.+$")
})

test_that("the Genome Taxonomy Database handles unexpected answers and verbose messages", {
  nothing <- "{\"d\":null,\"p\":null,\"c\":null,\"o\":null,\"f\":null,\"g\":null,\"s\":null}"
  routes <- list(
    "partial/g__Odd$" = "{\"d\":\"Bacteria\"}",
    "partial/g__Typed$" = "{\"d\":1,\"p\":null,\"c\":null,\"o\":null,\"f\":null,\"g\":null,\"s\":null}",
    "partial/g__Broken$" = list(status = 500L, text = ""),
    "partial/d__Dom$" = nothing,
    "partial/g__Dom$" = "{\"detail\":\"Not Found\"}",
    "partial/f__Dom$" = "{\"detail\":\"Not Found\"}",
    "partial/o__Dom$" = "{\"detail\":\"Not Found\"}",
    "partial/c__Dom$" = "{\"detail\":\"Not Found\"}",
    "partial/p__Dom$" = "{\"detail\":\"Not Found\"}"
  )
  rt <- route_request(routes)
  local_sources(function(source, method, url, body = NULL) {
    res <- rt(source, method, url, body)
    if (grepl("\\{\"detail\"", res$text %||% "")) res$status <- 404L
    res
  })
  expect_null(taxodist:::.gtdb_candidates("Odd"))
  expect_null(taxodist:::.gtdb_candidates("Typed"))
  expect_null(taxodist:::.gtdb_candidates("Broken"))
  expect_null(taxodist:::.gtdb_lineage("gtdb:g__Odd"))
  expect_null(taxodist:::.gtdb_lineage("gtdb:g__Missing"))
  # A domain has no partial taxonomy: the taxon itself is added.
  res <- taxo_resolve("Dom", source = "gtdb", progress = FALSE)
  expect_identical(res$id, "gtdb:d__Dom")
  expect_identical(res$lineage[[1]], c("Biota", "Dom"))
  expect_identical(res$ranks[[1]], c(NA, "Domain"))
  clear_cache()
  expect_message(taxodist:::.gtdb_candidates("Dom", verbose = TRUE), "Searching the Genome Taxonomy Database")
  expect_message(taxodist:::.gtdb_lineage("gtdb:d__Dom", verbose = TRUE), "Retrieving lineage of gtdb:d__Dom")
})

test_that("IRMNG resolves names, synonyms, and identifiers like WoRMS", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Anatotitan", "Fakeosaurus", "irmng:1206683", "1035772"),
    source = "irmng", progress = FALSE
  ))
  expect_identical(res$status[c(1, 3, 4, 5)], c("resolved", "unresolved", "resolved", "resolved"))
  expect_identical(res$status[[2]] %in% c("resolved", "ambiguous"), TRUE)
  expect_identical(res$lineage[[1]][1:2], c("Biota", "Animalia"))
  expect_identical(utils::tail(res$ranks[[5]], 1L), "Genus")
  expect_identical(attr(res, "source"), "Interim Register of Marine and Nonmarine Genera (IRMNG)")
  clear_cache()
  expect_message(taxodist:::.irmng_candidates("Homo", verbose = TRUE), "Searching IRMNG for Homo")
  expect_message(taxodist:::.irmng_lineage("irmng:1035772", verbose = TRUE), "Retrieving lineage of irmng:1035772")
})

test_that("BOLD resolves names and identifiers, with the division below the root", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Homo sapiens", "Fakeosaurus", "bold:4523", "12439"), source = "bold", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved", "resolved"))
  expect_identical(res$lineage[[1]][1:3], c("Biota", "Animalia", "Chordata"))
  # The division has no rank, and BOLD's own ranks are kept.
  expect_identical(res$ranks[[1]][1:3], c(NA, NA, "Phylum"))
  expect_identical(utils::tail(res$ranks[[2]], 2L), c("Genus", "Species"))
  expect_identical(attr(res, "source"), "Barcode of Life Data System (BOLD)")
})

test_that("BOLD handles unexpected answers and verbose messages", {
  routes <- list(
    "taxName=Odd" = "{\"top_matched_names\":[{\"taxon\":\"Odd\"}]}",
    "taxName=Lost" = "{\"total_matched_names\":0}",
    "taxId=1&" = "[]",
    "taxId=2&" = "{\"2\":{\"taxon\":\"Loop\",\"parentid\":3},\"3\":{\"taxon\":\"Back\",\"parentid\":2}}",
    "taxId=3&" = "{\"3\":{\"taxon\":\"Top\"}}",
    "taxId=4&" = "{\"4\":{\"taxon\":\"Same\",\"tax_division\":\"Same\"}}"
  )
  local_sources(route_request(routes))
  expect_null(taxodist:::.bold_candidates("Odd"))
  expect_null(taxodist:::.bold_candidates("Lost"))
  expect_null(taxodist:::.bold_lineage("bold:1"))
  # A cycle is not a lineage.
  expect_null(taxodist:::.bold_lineage("bold:2"))
  # Without a division the lineage starts below the root; a taxon named as its
  # division is not repeated.
  expect_identical(as.character(taxodist:::.bold_lineage("bold:3")), c("Biota", "Top"))
  expect_identical(as.character(taxodist:::.bold_lineage("bold:4")), c("Biota", "Same"))
  clear_cache()
  expect_message(taxodist:::.bold_candidates("Odd", verbose = TRUE), "Searching BOLD for Odd")
  expect_message(taxodist:::.bold_lineage("bold:3", verbose = TRUE), "Retrieving lineage of bold:3")
})

test_that("Wikidata resolves names, homonyms, and identifiers", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo", "Mus", "Fakeosaurus", "wikidata:Q35255", "wikidata:Q5"),
    source = "wikidata", progress = FALSE
  ))
  expect_identical(res$status, c("resolved", "ambiguous", "unresolved", "resolved", "retrieval_error"))
  expect_identical(res$n_candidates[[2]], 2L)
  expect_identical(res$lineage[[1]][1:2], c("Biota", "Eukaryota"))
  expect_identical(utils::tail(res$lineage[[4]], 1L), "Puma concolor")
  # Wikidata has many unranked clades.
  expect_true(sum(is.na(res$ranks[[1]])) > 10L)
  expect_identical(utils::tail(res$ranks[[1]], 1L), "Genus")
  expect_identical(taxodist:::.source_interval("wikidata"), 1)
  expect_identical(attr(res, "source"), "Wikidata")
  # The parent of the identifier must be an item.
  expect_null(taxodist:::.wikidata_lineage("wikidata:Q1; DROP"))
})

test_that("Wikidata handles unexpected answers, several parents, and verbose messages", {
  row <- function(t, name, parent = NULL, rank = NULL) {
    item <- function(q) list(type = "uri", value = paste0("http://www.wikidata.org/entity/", q))
    lit <- function(x) list(type = "literal", value = x)
    r <- list(t = item(t), name = lit(name))
    if (!is.null(parent)) r$parent <- item(parent)
    if (!is.null(rank)) r$rank <- lit(rank)
    r
  }
  answer <- function(rows) as.character(jsonlite::toJSON(
    list(results = list(bindings = rows)), auto_unbox = TRUE
  ))
  lineage_rows <- list(
    row("Q10", "Leaf", "Q30", "species"), row("Q10", "Leaf", "Q20", "species"),
    row("Q20", "Mid", "Q40", "clade"), row("Q30", "Other", "Q40"), row("Q40", "Biota")
  )
  routes <- list(
    "wdt%3AP225%20%5C%22Odd" = "{\"results\":{\"bindings\":[{\"item\":{\"value\":\"http://x/notanitem\"}}]}}",
    "wdt%3AP225%20%22Odd%22" = "{\"results\":{\"bindings\":[{\"item\":{\"value\":\"http://x/notanitem\"}}]}}",
    "wdt%3AP225%20%22Lost%22" = "{\"results\":{}}",
    "wd%3AQ10%20" = answer(lineage_rows),
    "wd%3AQ11%20" = answer(list(row("Q99", "Elsewhere")))
  )
  local_sources(route_request(routes))
  expect_null(taxodist:::.wikidata_candidates("Odd"))
  expect_null(taxodist:::.wikidata_candidates("Lost"))
  # Of several parents the lowest item number is followed; the clade has no
  # rank; the chain reaches "Biota", so no root is added.
  lineage <- taxodist:::.wikidata_lineage("wikidata:Q10")
  expect_identical(as.character(lineage), c("Biota", "Mid", "Leaf"))
  expect_identical(attr(lineage, "ranks"), c(NA, NA, "Species"))
  # The taxon must be in its own lineage.
  expect_null(taxodist:::.wikidata_lineage("wikidata:Q11"))
  clear_cache()
  expect_message(taxodist:::.wikidata_candidates("Odd", verbose = TRUE), "Searching Wikidata for Odd")
  expect_message(taxodist:::.wikidata_lineage("wikidata:Q10", verbose = TRUE), "Retrieving lineage of wikidata:Q10")
})

test_that("fuzzy = TRUE resolves misspelled names in the sources that match them", {
  for (case in list(
    list(source = "gbif", typo = "Homo sapiem", fixed = "Homo sapiens", id = "gbif:2436436"),
    list(source = "worms", typo = "Delphinus delfis", fixed = "Delphinus delphis", id = "worms:137094"),
    list(source = "irmng", typo = "Tyrannosaurus rexx", fixed = "Tyrannosaurus rex", id = "irmng:11241064"),
    list(source = "ott", typo = "Quercus roburr", fixed = "Quercus robur", id = "ott:239659")
  )) {
    local_sources()
    names <- c(case$typo, "Fakeosaurus inventus")
    res <- suppressWarnings(taxo_resolve(names, source = case$source, progress = FALSE, fuzzy = TRUE))
    info <- case$source
    expect_identical(res$status, c("resolved", "unresolved"), info = info)
    expect_identical(res$input[[1]], case$typo, info = info)
    expect_identical(res$id[[1]], case$id, info = info)
    expect_identical(res$resolved_name[[1]], case$fixed, info = info)
    fuzzy <- attr(res, "fuzzy")
    expect_identical(fuzzy$input, case$typo, info = info)
    expect_identical(fuzzy$matched, case$fixed, info = info)
    expect_true(fuzzy$distance >= 1 && fuzzy$distance <= 2, info = info)
    # Without fuzzy, the misspelled name is unknown; with a smaller distance
    # the match is refused.
    local_sources()
    plain <- taxo_resolve(names, source = case$source, progress = FALSE)
    expect_identical(plain$status, c("unresolved", "unresolved"), info = info)
    expect_null(attr(plain, "fuzzy"))
    strict <- taxo_resolve(names, source = case$source, progress = FALSE, fuzzy = TRUE, max_distance = 0)
    expect_identical(strict$status, c("unresolved", "unresolved"), info = info)
    expect_identical(nrow(attr(strict, "fuzzy")), 0L, info = info)
  }
})

test_that("fuzzy matching leaves exact names alone and validates its arguments", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Homo sapiem", "gbif:2436436"), source = "gbif", progress = FALSE, fuzzy = TRUE, verbose = TRUE
  ))
  expect_identical(res$status, c("resolved", "resolved"))
  expect_identical(nrow(attr(res, "fuzzy")), 1L)
  # A match outside the clade asked for is not a resolution.
  outside <- taxo_resolve("Homo sapiem", source = "gbif", progress = FALSE, fuzzy = TRUE, within = "Plantae")
  expect_identical(outside$status, "unresolved")
  expect_identical(nrow(attr(outside, "fuzzy")), 0L)
  expect_error(taxo_resolve("Homo", fuzzy = NA), "must be TRUE or FALSE")
  expect_error(taxo_resolve("Homo", source = "gbif", max_distance = -1), "non-negative")
  expect_error(taxo_resolve("Homo", source = "gbif", max_distance = "a"), "non-negative")
  expect_error(taxo_resolve("Homo", fuzzy = TRUE), "not available for the source")
})

test_that("fuzzy matching ignores unexpected answers and matches of other names", {
  local_sources(route_request(list(
    "name=Bad%20name" = "{\"matchType\":\"NONE\"}",
    "name=Far%20away" = paste0(
      "{\"usageKey\":1,\"canonicalName\":\"Something else\",\"matchType\":\"FUZZY\",\"status\":\"ACCEPTED\",",
      "\"alternatives\":[{\"usageKey\":2,\"canonicalName\":\"Far awaay\",\"status\":\"SYNONYM\",",
      "\"acceptedUsageKey\":3,\"matchType\":\"FUZZY\"}]}"
    ),
    "name=Odd" = "{\"usageKey\":\"x\",\"canonicalName\":1}",
    "name=Lost" = list(status = 500L, text = ""),
    "scientificnames%5B%5D=Gone" = list(status = 204L, text = ""),
    "scientificnames%5B%5D=Odd" = "[[{\"AphiaID\":1}]]",
    "scientificnames%5B%5D=Null" = "[null]",
    "scientificnames%5B%5D=Broken" = list(status = 500L, text = "")
  )))
  expect_identical(nrow(taxodist:::.gbif_fuzzy("Bad name")), 0L)
  # The match of another name is refused by distance; a synonym's match counts
  # with the accepted taxon's identifier.
  far <- taxodist:::.fuzzy_candidates("gbif", "Far away", 2)[["Far away"]]
  expect_identical(far$id, "gbif:3")
  expect_identical(far$distance, 1)
  expect_identical(nrow(taxodist:::.gbif_fuzzy("Odd")), 0L)
  expect_null(taxodist:::.gbif_fuzzy("Lost"))
  for (source in c("worms", "irmng")) {
    expect_identical(nrow(taxodist:::.aphia_fuzzy(source, "Gone")), 0L)
    expect_null(taxodist:::.aphia_fuzzy(source, "Odd"))
    expect_identical(nrow(taxodist:::.aphia_fuzzy(source, "Null")), 0L)
    expect_null(taxodist:::.aphia_fuzzy(source, "Broken"))
  }
  expect_null(taxodist:::.fuzzy_candidates("gbif", "Lost", 2)[["Lost"]])
  # An alternative that is not a record makes the answer unusable.
  local_sources(route_request(list("name=Weird" = "{\"usageKey\":1,\"canonicalName\":\"Weird\",\"alternatives\":[1]}")))
  expect_null(taxodist:::.gbif_fuzzy("Weird"))
  clear_cache()
  expect_message(taxodist:::.gbif_fuzzy("Bad name", verbose = TRUE), "approximately in the GBIF")
  expect_message(taxodist:::.aphia_fuzzy("irmng", "Gone", verbose = TRUE), "approximately in IRMNG")
})

test_that("approximate matches are cached", {
  local_sources()
  first <- taxodist:::.gbif_fuzzy("Homo sapiem")
  expect_identical(nrow(first), 1L)
  second <- taxodist:::.aphia_fuzzy("worms", "Delphinus delfis")
  expect_true(nrow(second) >= 1L)
  testthat::local_mocked_bindings(.source_request = failing_request)
  expect_identical(taxodist:::.gbif_fuzzy("Homo sapiem"), first)
  expect_identical(taxodist:::.aphia_fuzzy("worms", "Delphinus delfis"), second)
})

# -- HTTP layer (curl) ---------------------------------------------------------

test_that("a single request returns the status and the UTF-8 text", {
  once <- taxodist:::.curl_once
  mockery::stub(once, "curl::curl_fetch_memory", function(url, handle) {
    list(status_code = 200L, content = charToRaw("caf\u00e9"))
  })
  res <- once("GET", "http://example.org")
  expect_identical(res$status, 200L)
  expect_identical(res$text, "caf\u00e9")
  expect_identical(Encoding(res$text), "UTF-8")

  # A body makes it a request of the given method with a JSON content type.
  options_set <- list()
  headers_set <- list()
  mockery::stub(once, "curl::handle_setopt", function(handle, ...) options_set <<- list(...))
  mockery::stub(once, "curl::handle_setheaders", function(handle, ...) headers_set <<- list(...))
  once("POST", "http://example.org", body = "{\"a\":1}")
  expect_identical(options_set$customrequest, "POST")
  expect_identical(options_set$postfields, "{\"a\":1}")
  expect_identical(headers_set[["Content-Type"]], "application/json")
})

test_that("a real request to an unreachable address is an error handled by the caller", {
  expect_error(taxodist:::.curl_once("GET", "http://127.0.0.1:9/", timeout = 2))
  expect_null(taxodist:::.http_request("GET", "http://127.0.0.1:9/", timeout = 2, tries = 1L))
})

test_that("requests are retried after errors and error statuses", {
  request <- taxodist:::.http_request
  slept <- numeric(0)
  mockery::stub(request, "Sys.sleep", function(seconds) slept <<- c(slept, seconds))
  answers <- list()
  next_answer <- function() {
    a <- answers[[1]]
    answers <<- answers[-1]
    if (inherits(a, "error")) stop(a)
    a
  }
  mockery::stub(request, ".curl_once", function(...) next_answer())

  answers <- list(simpleError("down"), list(status = 503L, text = ""), list(status = 200L, text = "ok"))
  expect_identical(request("GET", "u", tries = 3L), list(status = 200L, text = "ok"))
  expect_identical(slept, c(1, 2))

  # After the last attempt the last response is returned, whatever its status.
  slept <- numeric(0)
  answers <- list(list(status = 503L, text = "a"), list(status = 500L, text = "b"))
  expect_identical(request("GET", "u", tries = 2L)$status, 500L)
  expect_identical(slept, 1)

  # A network error on the last attempt gives no response.
  answers <- list(simpleError("down"), simpleError("down"))
  expect_null(request("GET", "u", tries = 2L))

  # Statuses in `terminate_on` are final; others of 400 or more are retried.
  slept <- numeric(0)
  answers <- list(list(status = 404L, text = "gone"))
  expect_identical(request("GET", "u", tries = 3L, terminate_on = 400:499)$status, 404L)
  expect_length(slept, 0L)
  answers <- list(list(status = 429L, text = ""), list(status = 200L, text = "ok"))
  expect_identical(request("GET", "u", tries = 3L, terminate_on = setdiff(400:499, 429L))$status, 200L)
  expect_identical(slept, 1)

  # A single attempt never waits.
  slept <- numeric(0)
  answers <- list(list(status = 500L, text = ""))
  request("GET", "u", tries = 1L)
  expect_length(slept, 0L)
})

test_that("the backoff pause doubles up to five seconds", {
  expect_identical(vapply(1:5, taxodist:::.retry_pause, numeric(1)), c(1, 2, 4, 5, 5))
})

test_that("handles are pooled per host and dropped after a network error", {
  rm(list = ls(taxodist:::.curl_pool), envir = taxodist:::.curl_pool)
  expect_identical(taxodist:::.curl_host("https://a.org/x/y?z=1"), "https://a.org")
  first <- taxodist:::.curl_handle("https://a.org/x")
  expect_identical(taxodist:::.curl_handle("https://a.org/other"), first)
  expect_false(identical(taxodist:::.curl_handle("https://b.org/x"), first))
  expect_setequal(ls(taxodist:::.curl_pool), c("https://a.org", "https://b.org"))

  expect_error(taxodist:::.curl_once("GET", "http://127.0.0.1:9/", timeout = 2))
  expect_false("http://127.0.0.1:9" %in% ls(taxodist:::.curl_pool))
})

# -- Offline NCBI Taxonomy (taxdump) -------------------------------------------

taxdump_fixture <- function(...) test_path("fixtures", "taxdump", ...)

# Runs `code` with the taxdump `path` configured (the index is reloaded), and
# restores the configuration afterwards.
with_taxdump <- function(path, code) {
  old_option <- options(taxodist.ncbi_taxdump = path)
  old_env <- Sys.getenv("TAXODIST_NCBI_TAXDUMP", NA)
  Sys.unsetenv("TAXODIST_NCBI_TAXDUMP")
  index <- taxodist:::.taxdump_cache
  rm(list = ls(index), envir = index)
  on.exit({
    options(old_option)
    if (!is.na(old_env)) Sys.setenv(TAXODIST_NCBI_TAXDUMP = old_env)
    rm(list = ls(index), envir = index)
  })
  suppressMessages(force(code))
}

# A taxdump written from data frames: nodes (id, parent, rank), names (id,
# name, class) and, optionally, merged (old, new).
write_taxdump <- function(nodes, names, merged = NULL) {
  dir <- tempfile("dump")
  dir.create(dir)
  tail <- paste(rep("0", 8), collapse = "\t|\t")
  writeLines(sprintf("%d\t|\t%d\t|\t%s\t|\t\t|\t%s\t|\t", nodes$id, nodes$parent, nodes$rank, tail),
             file.path(dir, "nodes.dmp"))
  writeLines(sprintf("%d\t|\t%s\t|\t\t|\t%s\t|", names$id, names$name, names$class),
             file.path(dir, "names.dmp"))
  if (!is.null(merged)) {
    writeLines(sprintf("%d\t|\t%d\t|", merged$old, merged$new), file.path(dir, "merged.dmp"))
  }
  dir
}

# root > cellular organisms > Gen > Gen alpha / Gen beta, with synonyms.
small_taxdump <- function(merged = NULL) {
  write_taxdump(
    nodes = data.frame(
      id = c(1L, 10L, 20L, 30L, 31L), parent = c(1L, 1L, 10L, 20L, 20L),
      rank = c("no rank", "no rank", "genus", "species", "species")
    ),
    names = data.frame(
      id = c(1L, 10L, 20L, 30L, 31L, 30L, 31L, 20L),
      name = c("root", "cellular organisms", "Gen", "Gen alpha", "Gen beta",
               "alpha", "alpha", "Gen"),
      class = c(rep("scientific name", 5), "common name", "synonym", "authority")
    ),
    merged = merged
  )
}

test_that("the offline NCBI Taxonomy reproduces the recorded online resolutions", {
  expected <- expected_resolutions()
  for (key in c("ncbi", "ncbi_within_metazoa")) {
    within <- if (grepl("within", key)) "Metazoa" else NULL
    res <- with_taxdump(taxdump_fixture(), suppressWarnings(taxo_resolve(
      c(NAMES, IDS$ncbi), source = "ncbi", progress = FALSE, ambiguity = "first",
      within = within
    )))
    for (i in seq_along(expected[[key]]$records)) {
      rec <- expected[[key]]$records[[i]]
      info <- paste(key, rec$input)
      expect_identical(res$status[[i]], rec$status, info = info)
      expect_identical(res$id[[i]], if (is.null(rec$id)) NA_character_ else rec$id, info = info)
      expect_identical(res$n_candidates[[i]], as.integer(rec$n_candidates), info = info)
      expect_identical(res$lineage[[i]], if (is.null(rec$lineage)) NULL else unlist(rec$lineage),
                       info = info)
      expect_identical(
        res$ranks[[i]],
        if (is.null(rec$ranks)) NULL else vapply(rec$ranks, function(r) if (is.null(r)) NA_character_ else r, ""),
        info = info
      )
      expect_identical(res$candidates[[i]]$id, vapply(rec$candidates, `[[`, "", "id"), info = info)
    }
    expect_match(attr(res, "source"), "^NCBI Taxonomy \\(taxdump [0-9]{4}-[0-9]{2}-[0-9]{2}\\)$")
    expect_identical(attr(res, "source_url"), "https://www.ncbi.nlm.nih.gov/taxonomy")
  }
})

test_that("the taxdump is set by the environment variable first, then by the option", {
  expect_identical(with_taxdump("", taxodist:::.taxdump_path()), "")
  expect_false(with_taxdump("", taxodist:::.taxdump_active()))
  expect_identical(with_taxdump("opt", taxodist:::.taxdump_path()), "opt")
  with_taxdump("opt", {
    Sys.setenv(TAXODIST_NCBI_TAXDUMP = "from-env")
    on.exit(Sys.unsetenv("TAXODIST_NCBI_TAXDUMP"), add = TRUE)
    expect_identical(taxodist:::.taxdump_path(), "from-env")
  })
  for (bad in list(c("a", "b"), NA_character_, 3)) {
    expect_error(with_taxdump(bad, taxodist:::.taxdump_path()), "must be one path")
  }
})

test_that("a missing or incomplete taxdump is an error", {
  expect_error(with_taxdump(file.path(tempdir(), "nowhere"), taxodist:::.taxdump_index()),
               "not a directory or an archive")
  empty <- tempfile("empty"); dir.create(empty)
  expect_error(with_taxdump(empty, taxodist:::.taxdump_index()), "has no")
  blank <- tempfile("blank"); dir.create(blank)
  for (f in c("nodes.dmp", "names.dmp")) writeLines(character(0), file.path(blank, f))
  expect_error(with_taxdump(blank, taxodist:::.taxdump_index()), "empty or not in the dump format")
  expect_error(with_taxdump(
    file.path(tempdir(), "x.tar.gz"), taxodist:::.taxdump_index()
  ), "not a directory or an archive")
})

test_that("the index is read once, and again when the taxdump changes", {
  first <- small_taxdump()
  with_taxdump(first, {
    expect_message(taxodist:::.taxdump_index(), "Reading the NCBI taxdump")
    expect_message(taxodist:::.taxdump_index(), NA)
    options(taxodist.ncbi_taxdump = taxdump_fixture())
    expect_message(taxodist:::.taxdump_index(), "Reading the NCBI taxdump")
  })
})

test_that("archives of the taxdump are read", {
  dir <- taxdump_fixture()
  files <- c("nodes.dmp", "names.dmp", "merged.dmp")
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  tarfile <- tempfile(fileext = ".tar.gz")
  utils::tar(tarfile, files = files, compression = "gzip", tar = "internal")
  zipfile <- NULL
  if (nzchar(Sys.which("zip"))) {
    zipfile <- tempfile(fileext = ".zip")
    suppressWarnings(utils::zip(zipfile, files = files, flags = "-q"))
  }
  setwd(old)
  direct <- with_taxdump(dir, taxodist:::.taxdump_lineage("ncbi:9606"))
  expect_identical(with_taxdump(tarfile, taxodist:::.taxdump_lineage("ncbi:9606")), direct)
  skip_if(is.null(zipfile), "no zip program")
  expect_identical(with_taxdump(zipfile, taxodist:::.taxdump_lineage("ncbi:9606")), direct)
})

test_that("lineages follow NCBI: no root, merged identifiers, unknown identifiers", {
  with_taxdump(taxdump_fixture(), {
    human <- taxodist:::.taxdump_lineage("ncbi:9606")
    expect_identical(human[[1]], "cellular organisms")
    expect_identical(utils::tail(human, 1L), "Homo sapiens")
    expect_identical(utils::tail(attr(human, "ranks"), 1L), "Species")
    expect_true(is.na(attr(human, "ranks")[[1]]))
    # A merged identifier answers with the taxon it was merged into.
    merged <- utils::read.table(taxdump_fixture("merged.dmp"), sep = "|", strip.white = TRUE,
                                colClasses = c("integer", "integer", "NULL"))
    expect_identical(taxodist:::.taxdump_lineage(paste0("ncbi:", merged[[1]][[1]])),
                     taxodist:::.taxdump_lineage(paste0("ncbi:", merged[[2]][[1]])))
    # The root has a lineage of its own.
    expect_identical(as.character(taxodist:::.taxdump_lineage("ncbi:1")), "root")
    for (unknown in c("ncbi:99999999", "ncbi:2", "ncbi:abc", "ncbi:0")) {
      expect_null(taxodist:::.taxdump_lineage(unknown))
    }
    expect_identical(taxo_resolve("ncbi:99999999", source = "ncbi", progress = FALSE)$status,
                     "retrieval_error")
  })
})

test_that("broken parent chains are not lineages", {
  cyclic <- write_taxdump(
    nodes = data.frame(id = c(1L, 2L, 3L, 4L, 5L, 7L), parent = c(1L, 3L, 2L, 99L, 0L, 6L),
                       rank = "no rank"),
    names = data.frame(id = c(1:5, 7L), name = paste0("n", c(1:5, 7L)), class = "scientific name")
  )
  with_taxdump(cyclic, {
    # A cycle, a parent beyond the dump, no parent, and a parent that is missing.
    for (id in c("ncbi:2", "ncbi:4", "ncbi:5", "ncbi:7")) {
      expect_null(taxodist:::.taxdump_lineage(id))
    }
  })
})

test_that("names match the scientific name first, then the other names", {
  with_taxdump(small_taxdump(), {
    # "Gen" has an authority row too; authorities are not names of taxa.
    gen <- taxodist:::.taxdump_candidates("gen")[[1]]
    expect_identical(gen$id, "ncbi:20")
    expect_identical(gen$name, "Gen")
    # "alpha" is no scientific name: the common name and the synonym match.
    alpha <- taxodist:::.taxdump_candidates(c("ALPHA", "nothing"))
    expect_identical(alpha[[1]]$id, c("ncbi:30", "ncbi:31"))
    expect_identical(alpha[[1]]$name, c("Gen alpha", "Gen beta"))
    expect_identical(nrow(alpha[[2]]), 0L)
    expect_identical(names(alpha[[1]]), c("id", "name", "synonym"))
    res <- suppressWarnings(
      taxo_resolve(c("Gen beta", "alpha", "9"), source = "ncbi", progress = FALSE)
    )
    expect_identical(res$status, c("resolved", "ambiguous", "retrieval_error"))
    expect_identical(res$lineage[[1]], c("cellular organisms", "Gen", "Gen beta"))
    expect_identical(attr(res, "source"), paste0(
      "NCBI Taxonomy (taxdump ", format(file.mtime(file.path(small_taxdump(), "nodes.dmp")), "%Y-%m-%d"), ")"
    ))
  })
})

test_that("at most fifty candidates are kept, the lowest identifiers", {
  n <- 60L
  many <- write_taxdump(
    nodes = data.frame(id = c(1L, 100L + seq_len(n)), parent = 1L, rank = "genus"),
    names = data.frame(id = c(1L, 100L + seq_len(n)), name = c("root", rep("Same", n)),
                       class = "scientific name")
  )
  with_taxdump(many, {
    same <- taxodist:::.taxdump_candidates("same")[[1]]
    expect_identical(nrow(same), 50L)
    expect_identical(same$id, paste0("ncbi:", 100L + 1:50))
  })
})

test_that("the C reader splits the fields of a .dmp file", {
  file <- tempfile(fileext = ".dmp")
  sep <- "\t|\t"
  # CRLF ends, blank lines, a line with missing fields, text where a number is
  # expected, extra blanks, and no newline at the end.
  writeBin(charToRaw(paste0(
    "1", sep, "10", sep, "genus", sep, "x\t|\r\n",
    "\r\n",
    "\n",
    "2", sep, "  20 ", sep, "species\t|\n",
    "3\t|\n",
    "abc", sep, "", sep, "no rank", sep, "z\t|\n",
    "4", sep, "40x", sep, "family"
  )), file)
  read <- function(spec) .Call(taxodist:::taxodist_dmp_read, file, as.integer(spec))
  all <- read(c(1, 1, 2))
  expect_identical(all[[1]], c(1L, 2L, 3L, NA, 4L))
  expect_identical(all[[2]], c(10L, 20L, NA, NA, NA))
  expect_identical(all[[3]], c("genus", "species", "", "no rank", "family"))
  expect_identical(read(c(0, 2)), list(c("10", "20", "", "", "40x")))
  expect_identical(read(0), list())
  # A line longer than the read buffer (1 MB) is read whole.
  long <- strrep("a", 3e6)
  writeLines(paste0("5", sep, long, "\t|"), file)
  expect_identical(read(c(1, 2)), list(5L, long))
  # Without any line.
  writeLines(character(0), file)
  expect_identical(read(c(1, 2)), list(integer(), character()))
  expect_error(.Call(taxodist:::taxodist_dmp_read, file.path(tempdir(), "nowhere.dmp"), 1L),
               "cannot open")
  expect_error(.Call(taxodist:::taxodist_dmp_names, file.path(tempdir(), "nowhere.dmp"), "x"),
               "cannot open")
})

test_that("the C index of names is sorted without regard to case and puts non-ASCII names aside", {
  file <- tempfile(fileext = ".dmp")
  sep <- "\t|\t"
  line <- function(id, name, class) paste0(id, sep, name, sep, sep, class, "\t|")
  writeLines(c(
    line(1, "Zebra", "scientific name"),
    line(2, "apple", "scientific name"),
    line(3, "APPLE", "synonym"),
    line(4, "caf\u00e9", "scientific name"),
    line(5, "Mango", "authority"),
    line(6, "Mango", "type material"),
    line(7, "pear", "common name"),
    line(8, "\u00fcber", "synonym"),
    "9\t|\tbroken\t|",
    line(10, "", "scientific name")
  ), file, useBytes = TRUE)
  out <- .Call(taxodist:::taxodist_dmp_names, file, c("authority", "type material"))
  strings <- function(off) .Call(taxodist:::taxodist_block_strings, out[[4]], off)
  expect_identical(strings(out[[3]]), c("", "apple", "APPLE", "pear", "Zebra"))
  expect_identical(out[[1]], c(10L, 2L, 3L, 7L, 1L))
  expect_identical(out[[2]], c(1L, 1L, 0L, 0L, 1L))
  expect_identical(strings(out[[7]]), c("caf\u00e9", "\u00fcber"))
  expect_identical(out[[5]], c(4L, 8L))
  expect_identical(out[[6]], c(1L, 0L))
  expect_identical(strings(c(NA, out[[3]][[2]])), c(NA, "apple"))
  expect_identical(strings(integer()), character())

  find <- function(keys) .Call(taxodist:::taxodist_find_names, out[[4]], out[[3]], keys)
  expect_identical(find(c("apple", "zebra", "pear", "", "nothing", "app", "zzz", "a")),
                   list(c(2L, 5L, 4L, 1L, NA, NA, NA, NA), c(3L, 5L, 4L, 1L, NA, NA, NA, NA)))
  expect_identical(find(character()), list(integer(), integer()))
  empty <- .Call(taxodist:::taxodist_find_names, raw(), integer(), c("a", ""))
  expect_identical(empty, list(c(NA_integer_, NA), c(NA_integer_, NA)))
})

test_that("the C index grows past its first sizes, and agrees with R", {
  n <- 3000L
  set.seed(1)
  words <- vapply(seq_len(n), function(i) paste(sample(c(letters, LETTERS), 12, TRUE), collapse = ""), "")
  wide <- paste0("\u00e9", words[1:1500])
  file <- tempfile(fileext = ".dmp")
  sep <- "\t|\t"
  all <- c(words, wide)
  writeLines(paste0(seq_along(all), sep, all, sep, sep, "scientific name\t|"), file, useBytes = TRUE)
  out <- .Call(taxodist:::taxodist_dmp_names, file, character())
  expect_length(out[[1]], n)
  expect_length(out[[5]], 1500L)
  names_in_order <- .Call(taxodist:::taxodist_block_strings, out[[4]], out[[3]])
  expect_identical(tolower(names_in_order), sort(tolower(words), method = "radix"))
  expect_identical(.Call(taxodist:::taxodist_block_strings, out[[4]], out[[7]]), wide)
  hit <- .Call(taxodist:::taxodist_find_names, out[[4]], out[[3]], tolower(words))
  expect_identical(hit[[1]], hit[[2]])
  expect_identical(tolower(names_in_order[hit[[1]]]), tolower(words))
  # More than a megabyte of names.
  huge <- strrep("x", 2000)
  writeLines(paste0(seq_len(2000), sep, huge, seq_len(2000), sep, sep, "scientific name\t|"), file)
  out <- .Call(taxodist:::taxodist_dmp_names, file, character())
  expect_length(out[[1]], 2000L)
  expect_gt(length(out[[4]]), 4e6)
})

test_that("names with non-ASCII characters are matched and returned", {
  dump <- write_taxdump(
    nodes = data.frame(id = c(1L, 10L, 20L, 30L), parent = c(1L, 1L, 10L, 20L),
                       rank = c("no rank", "no rank", "genus", "species")),
    names = data.frame(
      id = c(1L, 10L, 20L, 30L, 30L, 99L),
      name = c("root", "cellular organisms", "Caf\u00e9", "Caf\u00e9 \u00c9t\u00e9", "\u00dcBER", "Caf\u00e9"),
      class = c(rep("scientific name", 4), "synonym", "scientific name")
    )
  )
  with_taxdump(dump, {
    found <- taxodist:::.taxdump_candidates(c("CAF\u00c9", "caf\u00e9 \u00e9t\u00e9", "\u00fcber", "caf\u00e8"))
    # 99 is not a taxon of the dump.
    expect_identical(found[[1]]$id, "ncbi:20")
    expect_identical(found[[1]]$name, "Caf\u00e9")
    expect_identical(found[[2]]$id, "ncbi:30")
    expect_identical(found[[3]]$id, "ncbi:30")
    expect_identical(found[[3]]$name, "Caf\u00e9 \u00c9t\u00e9")
    expect_identical(nrow(found[[4]]), 0L)
    expect_identical(as.character(taxodist:::.taxdump_lineage("ncbi:30")),
                     c("cellular organisms", "Caf\u00e9", "Caf\u00e9 \u00c9t\u00e9"))
  })
})

test_that("clean = TRUE searches the cleaned names and keeps the inputs", {
  with_taxdump(taxdump_fixture(), {
    dirty <- c("Homo sapiens (Linnaeus, 1758)", "PAN sp.", "MUS L.", "9606", "ncbi:9598", "Fakeosaurus cf. rex")
    res <- taxo_resolve(dirty, source = "ncbi", progress = FALSE, ambiguity = "first", clean = TRUE)
    expect_identical(res$input, dirty)
    expect_identical(res$status[c(1, 2, 3, 4, 5)], rep("resolved", 5))
    expect_identical(res$id[c(1, 4, 5)], c("ncbi:9606", "ncbi:9606", "ncbi:9598"))
    expect_identical(res$resolved_name[[2]], "Pan")
    expect_identical(res$status[[6]], "unresolved")
    cleaning <- attr(res, "cleaning")
    expect_identical(cleaning$name[c(1, 2, 3)], c("Homo sapiens", "Pan", "Mus"))
    # Without clean, the dirty names are not found and nothing is recorded.
    plain <- taxo_resolve(dirty[1:2], source = "ncbi", progress = FALSE, ambiguity = "first")
    expect_identical(plain$status, c("unresolved", "unresolved"))
    expect_null(attr(plain, "cleaning"))
    # A name that cannot be cleaned is searched as written.
    odd <- taxo_resolve("()", source = "ncbi", progress = FALSE, clean = TRUE)
    expect_identical(odd$status, "unresolved")
  })
  expect_error(taxo_resolve("Homo", clean = NA), "must be TRUE or FALSE")
  expect_error(taxo_resolve("Homo", clean = "yes"), "must be TRUE or FALSE")
})

test_that("taxo_checklists lists ChecklistBank datasets", {
  local_sources()
  found <- taxo_checklists("fungorum")
  expect_s3_class(found, "data.frame")
  expect_named(found, c("key", "title", "alias", "version", "issued", "size",
                        "type", "license", "doi"))
  expect_true("2073" %in% found$key)
  expect_type(found$size, "double")
  largest <- taxo_checklists()
  expect_true(nrow(largest) >= 1L)
  expect_true(all(largest$size[-1L] <= largest$size[-nrow(largest)]))
})

test_that("taxo_checklists validates its arguments and the answer", {
  local_sources()
  expect_error(taxo_checklists(c("a", "b")), "query")
  expect_error(taxo_checklists(NA_character_), "query")
  expect_error(taxo_checklists(" "), "query")
  expect_error(taxo_checklists(1), "query")
  expect_error(taxo_checklists(limit = 0), "limit")
  expect_error(taxo_checklists(limit = "a"), "limit")
  expect_error(taxo_checklists("unknown query without fixture"))
  local_mocked_bindings(.source_get_json = function(...) list(result = "none"))
  expect_error(taxo_checklists(), "did not answer")
  local_mocked_bindings(.source_get_json = function(...) list(result = list()))
  expect_identical(nrow(taxo_checklists()), 0L)
  local_mocked_bindings(.source_get_json = function(...) list(result = list(list(key = 1L, size = 3L))))
  one <- taxo_checklists()
  expect_identical(one$key, "1")
  expect_true(is.na(one$title))
})

test_that("short names stand for ChecklistBank dataset keys", {
  old <- options(taxodist.col_dataset = "unite")
  env <- Sys.getenv("TAXODIST_COL_DATASET", NA)
  Sys.unsetenv("TAXODIST_COL_DATASET")
  on.exit({
    options(old)
    if (!is.na(env)) Sys.setenv(TAXODIST_COL_DATASET = env)
  })
  expect_identical(taxodist:::.col_dataset(), "30477")
  for (alias in names(taxodist:::.col_aliases)) {
    options(taxodist.col_dataset = toupper(alias))
    expect_identical(taxodist:::.col_dataset(), taxodist:::.col_aliases[[alias]])
  }
  options(taxodist.col_dataset = "3LR")
  expect_identical(taxodist:::.col_dataset(), "3LR")
})

test_that("fuzzy = TRUE in sources without approximate matching goes through the GBIF Backbone", {
  for (source in c("col", "itis", "inat", "pbdb", "bold", "wikidata")) {
    local_sources()
    res <- suppressWarnings(taxo_resolve(
      "Homo sapiem", source = source, progress = FALSE, fuzzy = TRUE
    ))
    expect_identical(res$status, "resolved", info = source)
    expect_identical(res$resolved_name[[1]], "Homo sapiens", info = source)
    expect_identical(attr(res, "fuzzy")$matched, "Homo sapiens", info = source)
    expect_identical(attr(res, "fuzzy")$distance, 2, info = source)
    plain <- taxo_resolve("Homo sapiem", source = source, progress = FALSE)
    expect_identical(plain$status, "unresolved", info = source)
  }
})

test_that("name correction through GBIF handles failures and empty proposals", {
  local_sources()
  # GBIF proposes nothing: no candidates, and no error.
  none <- taxodist:::.corrected_candidates("col", "Fakeosaurus inventus", 2)
  expect_identical(nrow(none[[1]]), 0L)
  # GBIF fails: NULL for that name.
  local_mocked_bindings(.fuzzy_candidates = function(source, names, ...) {
    stats::setNames(lapply(names, function(n) NULL), names)
  })
  expect_null(taxodist:::.corrected_candidates("col", "Homo sapiem", 2)[[1]])
  # The source fails for the proposed name.
  local_mocked_bindings(
    .fuzzy_candidates = function(source, names, ...) {
      stats::setNames(lapply(names, function(n) {
        data.frame(id = "gbif:1", name = "Homo sapiens", synonym = FALSE, distance = 1)
      }), names)
    },
    .source_candidates = function(source, names, ...) stats::setNames(list(NULL), names)
  )
  expect_null(taxodist:::.corrected_candidates("col", "Homo sapiem", 2)[[1]])
})

test_that("fuzzy matching works offline in the NCBI taxdump", {
  dump <- small_taxdump()
  with_taxdump(dump, {
    res <- taxo_resolve(c("Gen alpa", "Gen alpha", "Xen alpha", "Gen"), source = "ncbi",
                        progress = FALSE, fuzzy = TRUE)
    expect_identical(res$status, c("resolved", "resolved", "unresolved", "resolved"))
    expect_identical(res$resolved_name[[1]], "Gen alpha")
    fuzzy <- attr(res, "fuzzy")
    expect_identical(fuzzy$input, "Gen alpa")
    expect_identical(fuzzy$matched, "Gen alpha")
    expect_identical(fuzzy$distance, 1)
    # A smaller distance refuses the match; the names are indexed only once.
    strict <- taxo_resolve("Gen alpa", source = "ncbi", progress = FALSE, fuzzy = TRUE, max_distance = 0)
    expect_identical(strict$status, "unresolved")
    # The index of another taxdump is not reused.
    options(taxodist.ncbi_taxdump = taxdump_fixture())
    again <- taxodist:::.taxdump_fuzzy("Homo sapien", 2)[[1]]
    expect_true("Homo sapiens" %in% again$name)
  })
})

test_that("fuzzy matching keeps the closest names, and only for names the source does not know", {
  frame <- function(...) {
    rows <- list(...)
    data.frame(
      id = vapply(rows, `[[`, "", 1L), name = vapply(rows, `[[`, "", 2L),
      synonym = FALSE, distance = vapply(rows, `[[`, 1, 3L), stringsAsFactors = FALSE
    )
  }
  none <- data.frame(id = character(), name = character(), synonym = logical())
  local_mocked_bindings(
    .source_candidates = function(source, names, ...) stats::setNames(rep(list(none), length(names)), names),
    .fuzzy_candidates = function(source, names, ...) {
      stats::setNames(rep(list(frame(
        list("gbif:1", "Mesa", 2), list("gbif:2", "Musa", 1), list("gbif:3", "Mas", 1)
      )), length(names)), names)
    },
    .source_lineage = function(source, id, ...) c("Biota", paste("Taxon", id))
  )
  res <- taxo_resolve("Mus", source = "gbif", progress = FALSE, fuzzy = TRUE, ambiguity = "first")
  expect_identical(res$n_candidates, 2L)
  expect_identical(res$id, "gbif:2")
  expect_identical(attr(res, "fuzzy")$distance, 1)
  # A name that is known but lies outside the clade is not a misspelling.
  local_mocked_bindings(
    .source_candidates = function(source, names, ...) {
      stats::setNames(rep(list(data.frame(id = "gbif:9", name = "Mus", synonym = FALSE)), length(names)), names)
    },
    .fuzzy_candidates = function(...) stop("fuzzy matching must not run")
  )
  outside <- taxo_resolve("Mus", source = "gbif", progress = FALSE, fuzzy = TRUE, within = "Plantae")
  expect_identical(outside$status, "unresolved")
  expect_identical(nrow(attr(outside, "fuzzy")), 0L)
})

test_that("clean = TRUE keeps GTDB placeholders and leaves identifiers alone in any case", {
  local_sources()
  res <- suppressWarnings(taxo_resolve(
    c("Escherichia coli_E", "Homo_sapiens"), source = "gtdb", clean = TRUE, progress = FALSE
  ))
  cleaning <- attr(res, "cleaning")
  expect_identical(cleaning$name, c("Escherichia coli_E", "Homo sapiens"))
  expect_identical(cleaning$note[[1]], "GTDB placeholder kept")
  expect_false(cleaning$changed[[1]])
  expect_identical(res$input[[1]], "Escherichia coli_E")
  res <- taxo_resolve("NCBI:9606", source = "ncbi", clean = TRUE, progress = FALSE)
  expect_identical(res$input, "NCBI:9606")
})

test_that("the taxdump is read again when its files are rewritten in place", {
  dump <- small_taxdump()
  with_taxdump(dump, {
    expect_identical(taxodist:::.taxdump_candidates("Gen alpha")[[1]]$id, "ncbi:30")
    names_file <- file.path(dump, "names.dmp")
    lines <- readLines(names_file)
    writeLines(c(lines, sprintf("%d\t|\t%s\t|\t\t|\t%s\t|", 31L, "Gen gamma", "synonym")), names_file)
    Sys.setFileTime(names_file, Sys.time() + 5)
    expect_identical(taxodist:::.taxdump_candidates("Gen gamma")[[1]]$id, "ncbi:31")
  })
})

test_that("the distance of an approximate match is measured against the synonym written", {
  local_sources(route_request(list(
    "scientificnames%5B%5D=Homo%20sapien" = paste0(
      "[[{\"AphiaID\":5,\"valid_AphiaID\":6,\"scientificname\":\"Homo sapien\",",
      "\"valid_name\":\"Quite another taxon\",\"status\":\"unaccepted\"}]]"
    )
  )))
  found <- taxodist:::.fuzzy_candidates("worms", "Homo sapiens", 2)[[1]]
  expect_identical(found$id, "worms:6")
  expect_identical(found$name, "Quite another taxon")
  expect_identical(found$matched, "Homo sapien")
  expect_identical(found$distance, 1)
})