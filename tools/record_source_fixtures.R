# Records real responses of the Open Tree of Life and NCBI APIs as test
# fixtures shared by the R, Python, and Julia implementations, and writes the
# expected resolutions.
#
# Run from the package root with network access:
#   Rscript tools/record_source_fixtures.R
#
# Files written to tests/testthat/fixtures/sources/:
#   ott_about.json                    POST /v3/taxonomy/about
#   ott_match_names.json              POST /v3/tnrs/match_names (one batch)
#   ott_taxon_info_<ott id>.json      POST /v3/taxonomy/taxon_info
#   ncbi_esearch_<name>_<field>.json  GET esearch.fcgi; field is "scientific"
#                                     ("Scientific Name") or "all" ("All Names")
#   ncbi_taxon_<taxid>.xml            efetch.fcgi, one TaxaSet per taxon
#   gtdb_partial_<taxon>.json         GET /taxonomy/partial/<taxon> (404 bodies kept)
#   expected_resolutions.json         taxo_resolve() output for NAMES below
#
# Test stubs answer a request from these files and treat a missing file as a
# failed request (no response).

pkgload::load_all(".", quiet = TRUE)
options(taxodist.min_interval = 0.5)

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
# Names added to NAMES for one source: a synonym that resolves to its accepted
# taxon (ITIS, PBDB) and an inactive taxon (iNaturalist).
EXTRA <- list(itis = "Felis concolor", inat = "Felis concolor coryi", pbdb = "Anatotitan", irmng = "Anatotitan")
# Names used instead of NAMES and EXTRA: GTDB has only Bacteria and Archaea.
ONLY <- list(gtdb = c("Escherichia", "escherichia coli", "Bacillus", "Methanobrevibacter",
                      "Pseudomonadota", "Fakeosaurus"))
# Clade restricting candidates, per source (animals are Metazoa in OTT/NCBI).
WITHIN <- c(ott = "Metazoa", ncbi = "Metazoa", gbif = "Animalia", col = "Animalia",
            worms = "Animalia", itis = "Animalia", inat = "Animalia", pbdb = "Animalia", gtdb = "Bacteria",
            irmng = "Animalia", bold = "Animalia", wikidata = "Animalia")

# Sources to (re)record: all by default, or a comma-separated list in the
# RECORD_SOURCES environment variable, e.g. RECORD_SOURCES=gbif,col,worms.
# Only the fixtures of those sources are replaced; the others, and their
# entries of expected_resolutions.json, are kept, so recorded data of one
# source is not changed by recording another.
SELECTED <- strsplit(Sys.getenv("RECORD_SOURCES", paste(names(IDS), collapse = ",")), ",")[[1]]
stopifnot(all(SELECTED %in% names(IDS)))

out <- file.path("tests", "testthat", "fixtures", "sources")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
prefixes <- c(ott = "ott_", ncbi = "ncbi_", gbif = "gbif_", col = "col_", worms = "worms_",
              itis = "itis_", inat = "inat_", pbdb = "pbdb_", gtdb = "gtdb_", irmng = "irmng_", bold = "bold_",
              wikidata = "wikidata_")
for (source in SELECTED) {
  unlink(list.files(out, pattern = paste0("^", prefixes[[source]]), full.names = TRUE))
}

ns <- asNamespace("taxodist")
original <- get(".source_request", envir = ns)

esearch_name <- function(url) {
  term <- utils::URLdecode(sub(".*[?&]term=([^&]*).*", "\\1", url))
  name <- tolower(sub("^\"(.*)\"\\[.*$", "\\1", term))
  field <- if (grepl("[Scientific Name]", term, fixed = TRUE)) "scientific" else "all"
  paste0("ncbi_esearch_", gsub("[^a-z0-9]+", "_", name), "_", field, ".json")
}

slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(utils::URLdecode(x)))
query_value <- function(url, key) {
  sub(paste0(".*[?&]", key, "=([^&]*).*"), "\\1", url)
}

recorder <- function(source, method, url, body = NULL) {
  res <- original(source, method, url, body)
  # 204 (no content) is the answer of WoRMS to an unknown name.
  # 404 is the answer of GTDB to an unknown taxon.
  if (!res$status %in% c(200L, 204L, if (source == "gtdb") 404L)) stop("Request failed: ", url)
  write_text <- function(file) writeLines(res$text, file.path(out, file), useBytes = TRUE)
  # Dataset metadata is large; only the fields taxodist reads are kept.
  write_dataset <- function(file, fields) {
    data <- jsonlite::fromJSON(res$text, simplifyVector = FALSE)
    jsonlite::write_json(data[intersect(fields, names(data))], file.path(out, file),
                         auto_unbox = TRUE, pretty = TRUE)
  }
  if (source == "gbif") {
    if (grepl("/dataset/", url, fixed = TRUE)) {
      write_dataset("gbif_dataset.json", c("key", "title", "pubDate", "doi", "license"))
    } else if (grepl("/parents$", url)) {
      write_text(paste0("gbif_parents_", sub(".*/species/([0-9]+)/parents$", "\\1", url), ".json"))
    } else if (grepl("/species\\?", url)) {
      write_text(paste0("gbif_species_", slug(query_value(url, "name")), ".json"))
    } else {
      write_text(paste0("gbif_info_", sub(".*/species/([0-9]+)$", "\\1", url), ".json"))
    }
  } else if (source == "col") {
    if (grepl("/nameusage/search", url, fixed = TRUE)) {
      write_text(paste0("col_search_", slug(query_value(url, "q")), ".json"))
    } else if (grepl("/classification$", url)) {
      write_text(paste0("col_classification_", sub(".*/taxon/([A-Za-z0-9]+)/classification$", "\\1", url), ".json"))
    } else if (grepl("/taxon/", url, fixed = TRUE)) {
      write_text(paste0("col_taxon_", sub(".*/taxon/([A-Za-z0-9]+)$", "\\1", url), ".json"))
    } else {
      write_dataset("col_dataset.json",
                    c("key", "title", "alias", "version", "issued", "doi", "license"))
    }
  } else if (source == "worms") {
    if (grepl("AphiaRecordsByName", url, fixed = TRUE)) {
      name <- sub("^.*/AphiaRecordsByName/([^?]*)\\?.*$", "\\1", url)
      writeLines(if (is.null(res$text)) character(0) else res$text,
                 file.path(out, paste0("worms_records_", slug(name), ".json")), useBytes = TRUE)
    } else {
      write_text(paste0("worms_class_", sub(".*/AphiaClassificationByAphiaID/([0-9]+)$", "\\1", url), ".json"))
    }
  } else if (source == "itis") {
    if (grepl("[?&]q=tsn", url)) {
      write_text(paste0("itis_tsn_", sub("^.*[?&]q=tsn%3A([0-9]+).*$", "\\1", url), ".json"))
    } else {
      query <- utils::URLdecode(query_value(url, "q"))
      write_text(paste0("itis_search_", slug(sub("^nameWOInd:\"(.*)\"$", "\\1", query)), ".json"))
    }  } else if (source == "inat") {
    # Responses carry photos and summaries; only the fields read are kept.
    data <- jsonlite::fromJSON(res$text, simplifyVector = FALSE)
    keep <- function(taxon) {
      taxon <- taxon[intersect(c("id", "name", "rank", "is_active", "current_synonymous_taxon_ids", "ancestors"), names(taxon))]
      taxon$ancestors <- lapply(taxon$ancestors, function(a) a[c("id", "name", "rank")])
      taxon
    }
    data <- list(total_results = data$total_results, results = lapply(data$results, keep))
    file <- if (grepl("/taxa/autocomplete\\?", url)) {
      paste0("inat_search_", slug(query_value(url, "q")), ".json")
    } else {
      paste0("inat_taxon_", sub(".*/taxa/([0-9]+)$", "\\1", url), ".json")
    }
    jsonlite::write_json(data, file.path(out, file), auto_unbox = TRUE, null = "null", pretty = TRUE)
  } else if (source == "irmng") {
    if (grepl("AphiaRecordsByName", url, fixed = TRUE)) {
      name <- sub("^.*/AphiaRecordsByName/([^?]*)\\?.*$", "\\1", url)
      writeLines(if (is.null(res$text)) character(0) else res$text,
                 file.path(out, paste0("irmng_records_", slug(name), ".json")), useBytes = TRUE)
    } else {
      write_text(paste0("irmng_class_", sub(".*/AphiaClassificationByIRMNG_ID/([0-9]+)$", "\\1", url), ".json"))
    }
  } else if (source == "bold") {
    if (grepl("/TaxonSearch?", url, fixed = TRUE)) {
      write_text(paste0("bold_search_", slug(query_value(url, "taxName")), ".json"))
    } else {
      write_text(paste0("bold_tree_", query_value(url, "taxId"), ".json"))
    }
  } else if (source == "wikidata") {
    query <- utils::URLdecode(query_value(url, "query"))
    if (grepl("wdt:P171*", query, fixed = TRUE)) {
      write_text(paste0("wikidata_lineage_", sub(".*wd:(Q[0-9]+) .*", "\\1", query), ".json"))
    } else {
      write_text(paste0("wikidata_search_", slug(sub(".*wdt:P225 \"([^\"]*)\".*", "\\1", query)), ".json"))
    }
  } else if (source == "gtdb") {
    write_text(paste0("gtdb_partial_", slug(sub(".*/taxonomy/partial/", "", url)), ".json"))
  } else if (source == "pbdb") {
    if (grepl("[?&]name=", url)) {
      write_text(paste0("pbdb_name_", slug(query_value(url, "name")), ".json"))
    } else {
      write_text(paste0("pbdb_parents_", sub("^txn:", "", utils::URLdecode(query_value(url, "id"))), ".json"))
    }
  } else if (grepl("/taxonomy/about$", url)) {
    writeLines(res$text, file.path(out, "ott_about.json"), useBytes = TRUE)
  } else if (grepl("/tnrs/match_names$", url)) {
    writeLines(res$text, file.path(out, "ott_match_names.json"), useBytes = TRUE)
  } else if (grepl("/taxonomy/taxon_info$", url)) {
    writeLines(res$text, file.path(out, paste0("ott_taxon_info_", body$ott_id, ".json")),
               useBytes = TRUE)
  } else if (grepl("esearch.fcgi", url, fixed = TRUE)) {
    writeLines(res$text, file.path(out, esearch_name(url)), useBytes = TRUE)
  } else if (grepl("efetch.fcgi", url, fixed = TRUE)) {
    doc <- xml2::read_xml(res$text)
    for (taxon in xml2::xml_find_all(doc, "/TaxaSet/Taxon")) {
      id <- xml2::xml_text(xml2::xml_find_first(taxon, "./TaxId"))
      single <- xml2::xml_new_root("TaxaSet")
      xml2::xml_add_child(single, taxon)
      xml2::write_xml(single, file.path(out, paste0("ncbi_taxon_", id, ".xml")))
    }
  }
  res
}

unlockBinding(".source_request", ns)
assign(".source_request", recorder, envir = ns)
on.exit({
  assign(".source_request", original, envir = ns)
  lockBinding(".source_request", ns)
}, add = TRUE)

clear_cache()
expected_file <- file.path(out, "expected_resolutions.json")
expected <- if (file.exists(expected_file)) {
  jsonlite::read_json(expected_file)
} else {
  list()
}
for (source in SELECTED) {
  for (within in list(NULL, WITHIN[[source]])) {
    res <- suppressWarnings(taxo_resolve(
      c(if (is.null(ONLY[[source]])) c(NAMES, EXTRA[[source]]) else ONLY[[source]], IDS[[source]]),
      source = source, progress = FALSE,
      ambiguity = "first", within = within
    ))
    key <- paste0(source, if (is.null(within)) "" else paste0("_within_", tolower(within)))
    expected[[key]] <- list(
      source = attr(res, "source"),
      source_url = attr(res, "source_url"),
      records = lapply(seq_len(nrow(res)), function(i) list(
        input = res$input[[i]],
        resolved_name = res$resolved_name[[i]],
        id = res$id[[i]],
        status = res$status[[i]],
        n_candidates = res$n_candidates[[i]],
        lineage_depth = res$lineage_depth[[i]],
        lineage = if (is.null(res$lineage[[i]])) NULL else I(res$lineage[[i]]),
        ranks = if (is.null(res$ranks[[i]])) NULL else
          I(lapply(res$ranks[[i]], function(r) if (is.na(r)) NULL else r)),
        candidates = lapply(seq_len(nrow(res$candidates[[i]])), function(k) list(
          id = res$candidates[[i]]$id[[k]], name = res$candidates[[i]]$name[[k]]
        ))
      ))
    )
  }
}
jsonlite::write_json(
  expected, file.path(out, "expected_resolutions.json"),
  auto_unbox = TRUE, null = "null", na = "null", pretty = TRUE
)
cat("Recorded", length(list.files(out)), "files in", out, "\n")
