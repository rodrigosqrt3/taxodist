# Taxonomic sources other than The Taxonomicon.
#
# Every source resolves names to records with the same structure as
# taxo_resolve() uses for The Taxonomicon, so the resulting
# `taxodist_resolution` works with every matrix, tree, bundle, and
# distinctness function. Identifiers carry a source prefix ("ott:770309",
# "ncbi:9606") so they are never confused with Taxonomicon IDs.

.source_ids <- c("taxonomicon", "ott", "ncbi", "gbif", "col", "worms", "itis", "inat", "pbdb", "gtdb",
                 "irmng", "bold", "wikidata")

.ott_api <- "https://api.opentreeoflife.org/v3"
.ncbi_eutils <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
.gbif_api <- "https://api.gbif.org/v1"
.gbif_backbone <- "d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"
.col_api <- "https://api.checklistbank.org"
.worms_api <- "https://www.marinespecies.org/rest"
.irmng_api <- "https://www.irmng.org/rest"
.bold_api <- "https://v4.boldsystems.org/index.php/API_Tax"
.wikidata_api <- "https://query.wikidata.org/sparql"
.itis_api <- "https://services.itis.gov"
.inat_api <- "https://api.inaturalist.org/v1"
.pbdb_api <- "https://paleobiodb.org/data1.2"
.gtdb_api <- "https://gtdb-api.ecogenomic.org"

# Root added above the kingdoms of the sources that have none (GBIF and the
# Catalogue of Life), so every lineage of one source is connected.
.synthetic_root <- "Biota"

#' List the taxonomic sources supported by taxodist
#'
#' Describes the classifications from which [taxo_resolve()] can retrieve
#' lineages, with their licence and preferred citation. Distances are only
#' comparable within one source; use [compare_sources()] to compare sources.
#'
#' @return A data frame with one row per source and columns `id` (the value
#'   accepted by the `source` argument of [taxo_resolve()]), `name`, `url`,
#'   `id_prefix` (prefix of the identifiers stored in resolutions), `ranks`
#'   (whether unranked clades are included), `licence`, and `citation`.
#'
#' @details
#' \describe{
#'   \item{`"taxonomicon"`}{The Taxonomicon (Brands 1989--present), a
#'     single curated classification with very deep lineages, many unranked
#'     clades, and extensive fossil coverage. Retrieved from its web pages.}
#'   \item{`"ott"`}{The Open Tree of Life reference taxonomy (Rees and
#'     Cranston 2017), a synthesis of NCBI, GBIF, WoRMS, IRMNG, and other
#'     taxonomies, retrieved from the Open Tree of Life API. Its version is
#'     recorded in the resolution.}
#'   \item{`"ncbi"`}{The NCBI Taxonomy database (Schoch et al. 2020),
#'     covering organisms with sequence data, retrieved from the NCBI
#'     E-utilities. NCBI allows three requests per second, or ten with an
#'     API key set in the `NCBI_API_KEY` environment variable or the
#'     `taxodist.ncbi_api_key` option; requests are spaced by at least 0.4 s
#'     (0.12 s with a key), and refused requests (HTTP 429) are retried.
#'     For large sets of taxa, or without network, point the
#'     `taxodist.ncbi_taxdump` option (or the `TAXODIST_NCBI_TAXDUMP`
#'     environment variable) to an NCBI taxdump: the directory with
#'     `nodes.dmp`, `names.dmp` and `merged.dmp`, or the archive
#'     `taxdump.tar.gz` or `taxdump.zip` from
#'     <https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/>. `source = "ncbi"` is then
#'     answered offline, with the same names, lineages and ranks as the online
#'     service, no rate limit, and the date of the dump in the source name.
#'     The dump is read once per session, which takes about ten seconds for
#'     the complete taxdump.}
#'   \item{`"gbif"`}{The GBIF Backbone Taxonomy (GBIF Secretariat 2023), the
#'     taxonomy behind GBIF occurrence data, retrieved from the GBIF API.
#'     Names are matched exactly (case-insensitively); synonyms resolve to
#'     their accepted taxon. GBIF has no root above the kingdoms, so lineages
#'     start at a synthetic `"Biota"` node.}
#'   \item{`"col"`}{The Catalogue of Life (Banki et al.), the consolidated
#'     global species checklist, retrieved from the ChecklistBank API. The
#'     release is recorded in the resolution; set the `taxodist.col_dataset`
#'     option to a release key (for example `"317052"`) to pin a release
#'     instead of the latest one. Identifiers are alphanumeric and must keep
#'     their `"col:"` prefix. Like GBIF, lineages start at a synthetic
#'     `"Biota"` node.}
#'   \item{`"worms"`}{The World Register of Marine Species (WoRMS Editorial
#'     Board), retrieved from the WoRMS REST API. It covers marine and many
#'     non-marine taxa, with an authoritative classification rooted at
#'     `"Biota"`. Synonyms resolve to their accepted taxon.}
#'   \item{`"itis"`}{The Integrated Taxonomic Information System, the
#'     authoritative classification of the United States government, strong
#'     for North American taxa, retrieved from the ITIS Solr service. Only
#'     exact matches of the scientific name are considered; synonyms resolve
#'     to their accepted taxon. Lineages start at a synthetic `"Biota"` node
#'     above the kingdoms.}
#'   \item{`"inat"`}{The iNaturalist taxonomy, the classification used by
#'     the iNaturalist community, retrieved from the iNaturalist API. The API
#'     is meant for light use: requests are spaced by at least one second, as
#'     iNaturalist asks. Inactive taxa resolve to their replacements. Lineages start
#'     at a synthetic `"Biota"` node.}
#'   \item{`"pbdb"`}{The Paleobiology Database, with extensive coverage of
#'     fossil and extinct taxa, retrieved from the PBDB data service. Its
#'     classification includes unranked clades; synonyms resolve to their
#'     accepted taxon. Lineages start at a synthetic `"Biota"` node (PBDB's
#'     own root, `"Life"`, is replaced by it).}
#'   \item{`"gtdb"`}{The Genome Taxonomy Database (Parks et al. 2022), the
#'     phylogenomic classification of Bacteria and Archaea, retrieved from the
#'     GTDB API. Names are matched exactly, with the first letter in upper
#'     case; GTDB's own suffixes are part of the name (`Escherichia coli_E`).
#'     Its search is by substring and incomplete, so each name is looked up as
#'     a genus, family, order, class, phylum or domain (names with a space, as
#'     a species). Identifiers are the GTDB names with their rank prefix
#'     (`gtdb:g__Escherichia`) and must keep the `gtdb:` prefix. Eukaryotes are
#'     not in GTDB. Lineages start at a synthetic `"Biota"` node.}
#'   \item{`"irmng"`}{The Interim Register of Marine and Nonmarine Genera
#'     (Rees), a catalogue of genera, with many species, of all organisms,
#'     living and extinct, marine and not, retrieved from the IRMNG REST API
#'     (the same platform as WoRMS). It is the broadest source for genera of
#'     fossil and non-marine groups. Synonyms resolve to their accepted taxon.
#'     Lineages start at IRMNG's own root, `"Biota"`.}
#'   \item{`"bold"`}{The taxonomy of the Barcode of Life Data System (Ratnasingham
#'     and Hebert 2007), the taxa with DNA barcodes, retrieved from the BOLD
#'     taxonomy API (version 4). BOLD classifies from the phylum down; the
#'     division of the taxon (`"Animalia"`, `"Plantae"`, `"Fungi"`...) is added
#'     above it, without a rank, below a synthetic `"Biota"` node. The service
#'     is being replaced by a new BOLD portal, and may be withdrawn.}
#'   \item{`"wikidata"`}{Wikidata, the free knowledge base, whose taxon items
#'     (scientific name, parent taxon and rank) form a very deep classification
#'     with many unranked clades, retrieved from the Wikidata Query Service
#'     (requests are spaced by at least one second). Names are matched exactly
#'     (the genus is capitalised); items without a parent taxon, mostly
#'     synonyms, are not candidates, and where a taxon has several parents the
#'     one with the lowest item number is followed. Identifiers are item numbers
#'     (`wikidata:Q35255`) and must keep their prefix. Lineages start at a
#'     synthetic `"Biota"` node.}
#' }
#' Lineages are ordered from the root of each source (`"Biota"`, `"life"`,
#' and `"cellular organisms"` for The Taxonomicon, the Open Tree Taxonomy,
#' and NCBI, and `"Biota"` for the others) to the taxon. Clade names differ
#' between sources: for example, animals are `"Animalia"` in The Taxonomicon,
#' GBIF, the Catalogue of Life, and WoRMS, but `"Metazoa"` in the Open Tree
#' and NCBI taxonomies, which matters for the `within` argument of
#' [taxo_resolve()]. Only scientific names are matched, except in NCBI,
#' which also matches common names.
#'
#' Identifiers of the sources other than The Taxonomicon carry a prefix
#' (`"gbif:5219404"`, `"col:4CGXP"`, `"worms:137094"`, `"itis:180092"`,
#' `"inat:43584"`, `"pbdb:38613"`, `"gtdb:g__Escherichia"`). The prefix is
#' optional for the numeric identifiers when `source` is set.
#'
#' @references
#' Brands, S. J. (ed.) 1989--present. The Taxonomicon. Universal Taxonomic
#' Services, Zwaag, The Netherlands. <http://taxonomicon.taxonomy.nl>
#'
#' Rees, J. A. and Cranston, K. (2017). Automated assembly of a reference
#' taxonomy for phylogenetic data synthesis. *Biodiversity Data Journal*,
#' 5, e12581. \doi{10.3897/BDJ.5.e12581}
#'
#' Schoch, C. L. et al. (2020). NCBI Taxonomy: a comprehensive update on
#' curation, resources and tools. *Database*, 2020, baaa062.
#' \doi{10.1093/database/baaa062}
#'
#' GBIF Secretariat (2023). GBIF Backbone Taxonomy. Checklist dataset.
#' \doi{10.15468/39omei}
#'
#' Banki, O. et al. Catalogue of Life. Catalogue of Life Foundation,
#' Amsterdam, Netherlands. <https://www.catalogueoflife.org>
#'
#' WoRMS Editorial Board. World Register of Marine Species.
#' <https://www.marinespecies.org>, \doi{10.14284/170}
#'
#' Integrated Taxonomic Information System (ITIS). <https://www.itis.gov>,
#' \doi{10.5066/F7KH0KBK}
#'
#' iNaturalist. Taxonomy. <https://www.inaturalist.org/taxa>
#'
#' The Paleobiology Database. <https://paleobiodb.org>
#'
#' Ratnasingham, S. and Hebert, P. D. N. (2007). BOLD: The Barcode of Life Data
#' System. *Molecular Ecology Notes*, 7, 355--364.
#'
#' Rees, T. (ed.) Interim Register of Marine and Nonmarine Genera (IRMNG).
#' <https://www.irmng.org>, \doi{10.14284/350}
#'
#' Parks, D. H. et al. (2022). GTDB: an ongoing census of bacterial and archaeal
#' diversity through a phylogenetically consistent, rank normalized and complete
#' genome-based taxonomy. *Nucleic Acids Research*, 50, D785--D794.
#' \doi{10.1093/nar/gkab776}
#'
#' @seealso [taxo_resolve()], [compare_sources()]
#' @export
#' @examples
#' taxo_sources()
taxo_sources <- function() {
  data.frame(
    id = .source_ids,
    name = c(
      "The Taxonomicon", "Open Tree Taxonomy", "NCBI Taxonomy",
      "GBIF Backbone Taxonomy", "Catalogue of Life",
      "World Register of Marine Species",
      "Integrated Taxonomic Information System (ITIS)", "iNaturalist Taxonomy",
      "The Paleobiology Database", "Genome Taxonomy Database (GTDB)",
      "Interim Register of Marine and Nonmarine Genera (IRMNG)",
      "Barcode of Life Data System (BOLD)", "Wikidata"
    ),
    url = c(
      "http://taxonomicon.taxonomy.nl",
      "https://tree.opentreeoflife.org/about/taxonomy-version",
      "https://www.ncbi.nlm.nih.gov/taxonomy",
      "https://www.gbif.org/dataset/d7dddbf4-2cf0-4f39-9b2a-bb099caae36c",
      "https://www.catalogueoflife.org",
      "https://www.marinespecies.org",
      "https://www.itis.gov",
      "https://www.inaturalist.org/taxa",
      "https://paleobiodb.org",
      "https://gtdb.ecogenomic.org",
      "https://www.irmng.org",
      "https://boldsystems.org",
      "https://www.wikidata.org"
    ),
    id_prefix = c("", "ott:", "ncbi:", "gbif:", "col:", "worms:", "itis:", "inat:", "pbdb:", "gtdb:", "irmng:", "bold:", "wikidata:"),
    ranks = c(
      "ranked and unranked clades",
      "ranked and unranked clades",
      "ranked and unranked clades",
      "ranked taxa only",
      "ranked taxa only",
      "ranked taxa only",
      "ranked taxa only",
      "ranked taxa only",
      "ranked and unranked clades",
      "ranked taxa only",
      "ranked taxa only",
      "ranked taxa only",
      "ranked and unranked clades"
    ),
    licence = c(
      "All rights reserved; cite the source",
      "CC0 (Open Tree of Life); underlying sources keep their terms",
      "Public domain (US government work)",
      "CC BY 4.0",
      "CC BY 4.0",
      "CC BY 4.0",
      "Public domain (US government work)",
      "See the iNaturalist Terms of Use; the API is meant for light use",
      "CC BY 4.0",
      "CC BY-SA 4.0",
      "CC BY 4.0",
      "See the BOLD data use policy; cite the database and the date of retrieval",
      "CC0"
    ),
    citation = c(
      "Brands, S.J. (ed.) 1989-present. The Taxonomicon. Universal Taxonomic Services, Zwaag, The Netherlands.",
      "Rees, J.A. & Cranston, K. (2017). Automated assembly of a reference taxonomy for phylogenetic data synthesis. Biodiversity Data Journal 5: e12581.",
      "Schoch, C.L. et al. (2020). NCBI Taxonomy: a comprehensive update on curation, resources and tools. Database 2020: baaa062.",
      "GBIF Secretariat (2023). GBIF Backbone Taxonomy. Checklist dataset https://doi.org/10.15468/39omei.",
      "Banki, O. et al. Catalogue of Life. Catalogue of Life Foundation, Amsterdam, Netherlands. https://www.catalogueoflife.org (cite the release DOI recorded in the resolution).",
      "WoRMS Editorial Board. World Register of Marine Species. https://www.marinespecies.org, doi:10.14284/170.",
      "Integrated Taxonomic Information System (ITIS). https://www.itis.gov, doi:10.5066/F7KH0KBK.",
      "iNaturalist. Taxonomy. https://www.inaturalist.org/taxa (cite the date of retrieval; the taxonomy changes continually).",
      "The Paleobiology Database. https://paleobiodb.org (cite the date of retrieval and the contributors of the data used).",
      "Parks, D.H. et al. (2022). GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy. Nucleic Acids Research 50: D785-D794.",
      "Rees, T. (ed.) Interim Register of Marine and Nonmarine Genera (IRMNG). https://www.irmng.org, doi:10.14284/350.",
      "Ratnasingham, S. & Hebert, P.D.N. (2007). BOLD: The Barcode of Life Data System. Molecular Ecology Notes 7: 355-364.",
      "Wikidata contributors. Wikidata. https://www.wikidata.org (cite the date of retrieval; the data change continually)."
    ),
    stringsAsFactors = FALSE
  )
}

.match_source <- function(source) {
  if (!is.character(source) || length(source) != 1L || is.na(source)) {
    cli::cli_abort(
      "{.arg source} must be a single string, one of {.or {.val {(.source_ids)}}}."
    )
  }
  if (!source %in% .source_ids) {
    cli::cli_abort(c(
      "x" = "Unknown taxonomic source {.val {source}}.",
      "i" = "Use one of {.or {.val {(.source_ids)}}}; see {.fn taxo_sources}."
    ))
  }
  source
}

# -- HTTP ------------------------------------------------------------------

# Minimum interval between requests to each source. NCBI allows at most
# three requests per second without an API key and ten with one.
.source_interval <- function(source) {
  interval <- getOption("taxodist.min_interval", 0.25)
  if (!is.numeric(interval) || length(interval) != 1L || is.na(interval) ||
      interval < 0) {
    interval <- 0
  }
  if (identical(source, "ncbi")) {
    # A margin over 1/3 s (1/10 s with a key): NCBI counts requests over a
    # sliding window, and bursts at exactly the limit are refused with 429.
    floor <- if (nzchar(.ncbi_api_key())) 0.12 else 0.4
    interval <- max(interval, floor)
  }
  # iNaturalist asks for about one request per second, and so does the
  # Wikidata Query Service.
  if (source %in% c("inat", "wikidata")) interval <- max(interval, 1)
  interval
}

.ncbi_api_key <- function() {
  key <- getOption("taxodist.ncbi_api_key", Sys.getenv("NCBI_API_KEY", ""))
  if (!is.character(key) || length(key) != 1L || is.na(key)) "" else key
}

# Performs one request and returns list(status, text). `status` is the HTTP
# status code, or NA when the request failed without a response.
.source_request <- function(source, method, url, body = NULL) {
  .throttle(source, .source_interval(source))
  # Client errors are final, except 429 (too many requests), which is
  # retried after the backoff pause.
  res <- .http_request(
    method, url,
    body = if (!is.null(body)) as.character(jsonlite::toJSON(body, auto_unbox = TRUE)),
    terminate_on = setdiff(400:499, 429L)
  )
  if (is.null(res)) list(status = NA_integer_, text = NULL) else res
}

.parse_json <- function(text) {
  if (is.null(text)) return(NULL)
  tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE), error = function(e) NULL)
}

# Rank labels as used by The Taxonomicon: capitalised, with unranked nodes
# (other than explicit clades) as NA.
.normalize_source_rank <- function(rank) {
  rank <- trimws(tolower(as.character(rank)))
  unranked <- is.na(rank) | !nzchar(rank) |
    rank %in% c("no rank", "no rank - terminal", "cellular root", "acellular root",
                "unranked")
  out <- paste0(toupper(substr(rank, 1L, 1L)), substring(rank, 2L))
  out[unranked] <- NA_character_
  out
}

.source_cache_get <- function(key) {
  if (exists(key, envir = .taxodist_cache, inherits = FALSE)) {
    get(key, envir = .taxodist_cache, inherits = FALSE)
  } else {
    NULL
  }
}

.source_cache_set <- function(key, value) {
  assign(key, value, envir = .taxodist_cache)
  invisible(value)
}

# -- Open Tree Taxonomy ----------------------------------------------------

# Version label of the Open Tree Taxonomy served by the API, e.g.
# "Open Tree Taxonomy 3.7 (ott3.7draft3)".
.ott_about <- function() {
  cached <- .source_cache_get("src_ott_about")
  if (!is.null(cached)) return(cached)
  res <- .source_request("ott", "POST", paste0(.ott_api, "/taxonomy/about"), body = list())
  data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
  if (is.null(data)) {
    return(list(name = "Open Tree Taxonomy",
                url = "https://tree.opentreeoflife.org/about/taxonomy-version"))
  }
  about <- list(
    name = paste0("Open Tree Taxonomy ", data$version, " (", data$source, ")"),
    url = if (is.null(data$weburl)) {
      "https://tree.opentreeoflife.org/about/taxonomy-version"
    } else {
      data$weburl
    }
  )
  .source_cache_set("src_ott_about", about)
}

# Candidates for each name: a data frame with columns id, name, and synonym,
# an empty data frame when the name is unknown, or NULL when the request
# failed. Names are sent in batches.
.ott_match_names <- function(names, verbose = FALSE, approximate = FALSE) {
  out <- stats::setNames(vector("list", length(names)), names)
  todo <- character(0)
  prefix <- if (approximate) "src_ott_approx_" else "src_ott_match_"
  for (name in names) {
    cached <- .source_cache_get(paste0(prefix, tolower(name)))
    if (is.null(cached)) todo <- c(todo, name) else out[[name]] <- cached
  }
  batches <- split(todo, ceiling(seq_along(todo) / 250))
  for (batch in batches) {
    if (verbose) cli::cli_alert_info("Matching {length(batch)} name{?s} in the Open Tree Taxonomy...")
    res <- .source_request(
      "ott", "POST", paste0(.ott_api, "/tnrs/match_names"),
      body = list(names = I(batch), do_approximate_matching = approximate)
    )
    data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
    if (is.null(data)) next
    by_query <- list()
    for (result in data$results) by_query[[tolower(result$name)]] <- result$matches
    for (name in batch) {
      matches <- by_query[[tolower(name)]]
      candidates <- data.frame(
        id = vapply(matches, function(m) paste0("ott:", m$taxon$ott_id), character(1)),
        name = vapply(matches, function(m) m$taxon$name, character(1)),
        synonym = vapply(matches, function(m) isTRUE(m$is_synonym), logical(1)),
        stringsAsFactors = FALSE
      )
      .source_cache_set(paste0(prefix, tolower(name)), candidates)
      out[[name]] <- candidates
    }
  }
  out
}

# Lineage of an OTT taxon from the root ("life") to the taxon, with ranks
# as attribute; NULL when it cannot be retrieved.
.ott_lineage <- function(id, verbose = FALSE) {
  number <- sub("^ott:", "", id)
  key <- paste0("src_ott_lin_", number)
  cached <- .source_cache_get(key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of ott:{number}...")
  res <- .source_request(
    "ott", "POST", paste0(.ott_api, "/taxonomy/taxon_info"),
    body = list(ott_id = as.numeric(number), include_lineage = TRUE)
  )
  data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
  if (is.null(data) || is.null(data$name)) return(NULL)
  ancestors <- rev(data$lineage)
  lineage <- c(
    vapply(ancestors, function(node) node$name, character(1)),
    data$name
  )
  ranks <- .normalize_source_rank(c(
    vapply(ancestors, function(node) {
      if (is.null(node$rank)) NA_character_ else node$rank
    }, character(1)),
    if (is.null(data$rank)) NA_character_ else data$rank
  ))
  lineage <- structure(lineage, ranks = ranks)
  .source_cache_set(key, lineage)
}

# -- NCBI Taxonomy ---------------------------------------------------------

.ncbi_url <- function(endpoint, query) {
  key <- .ncbi_api_key()
  query <- c(query, tool = "taxodist", if (nzchar(key)) c(api_key = key))
  paste0(
    .ncbi_eutils, "/", endpoint, "?",
    paste(names(query), utils::URLencode(query, reserved = TRUE), sep = "=", collapse = "&")
  )
}

# NCBI identifiers matching a name: by scientific name, then by any name
# (synonyms, common names). character(0) when unknown; NULL on failure.
.ncbi_search <- function(name, verbose = FALSE) {
  key <- paste0("src_ncbi_search_", tolower(name))
  cached <- .source_cache_get(key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching NCBI Taxonomy for {name}...")
  for (field in c("Scientific Name", "All Names")) {
    term <- paste0("\"", gsub("\"", "", name), "\"[", field, "]")
    res <- .source_request(
      "ncbi", "GET",
      .ncbi_url("esearch.fcgi", c(db = "taxonomy", term = term, retmode = "json", retmax = "50"))
    )
    data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
    if (is.null(data) || is.null(data$esearchresult)) return(NULL)
    ids <- unlist(data$esearchresult$idlist, use.names = FALSE)
    if (length(ids) > 0L) {
      ids <- paste0("ncbi:", ids)
      return(.source_cache_set(key, ids))
    }
  }
  .source_cache_set(key, character(0))
}

# Retrieves and caches the lineages of NCBI taxa, in batches.
.ncbi_fetch <- function(ids, verbose = FALSE) {
  numbers <- unique(sub("^ncbi:", "", ids))
  todo <- numbers[!vapply(numbers, function(n) {
    exists(paste0("src_ncbi_lin_", n), envir = .taxodist_cache, inherits = FALSE)
  }, logical(1))]
  for (batch in split(todo, ceiling(seq_along(todo) / 200))) {
    if (verbose) cli::cli_alert_info("Retrieving {length(batch)} lineage{?s} from NCBI Taxonomy...")
    res <- .source_request(
      "ncbi", "GET",
      .ncbi_url("efetch.fcgi", c(db = "taxonomy", id = paste(batch, collapse = ","), retmode = "xml"))
    )
    if (!identical(res$status, 200L)) next
    .ncbi_parse_taxa(res$text)
  }
  invisible(NULL)
}

# Parses an efetch TaxaSet and caches the lineage of every taxon in it.
.ncbi_parse_taxa <- function(text) {
  doc <- tryCatch(xml2::read_xml(text), error = function(e) NULL)
  if (is.null(doc)) return(invisible(NULL))
  for (taxon in xml2::xml_find_all(doc, "/TaxaSet/Taxon")) {
    id <- xml2::xml_text(xml2::xml_find_first(taxon, "./TaxId"))
    name <- xml2::xml_text(xml2::xml_find_first(taxon, "./ScientificName"))
    rank <- xml2::xml_text(xml2::xml_find_first(taxon, "./Rank"))
    ancestors <- xml2::xml_find_all(taxon, "./LineageEx/Taxon")
    lineage <- c(
      xml2::xml_text(xml2::xml_find_first(ancestors, "./ScientificName")),
      name
    )
    ranks <- .normalize_source_rank(c(
      xml2::xml_text(xml2::xml_find_first(ancestors, "./Rank")),
      rank
    ))
    .source_cache_set(paste0("src_ncbi_lin_", id), structure(lineage, ranks = ranks))
    # A merged identifier answers with the taxon it was merged into.
    for (old in xml2::xml_text(xml2::xml_find_all(taxon, "./AkaTaxIds/TaxId"))) {
      .source_cache_set(paste0("src_ncbi_lin_", old), structure(lineage, ranks = ranks))
    }
  }
  invisible(NULL)
}

.ncbi_lineage <- function(id, verbose = FALSE) {
  number <- sub("^ncbi:", "", id)
  key <- paste0("src_ncbi_lin_", number)
  if (!exists(key, envir = .taxodist_cache, inherits = FALSE)) {
    .ncbi_fetch(number, verbose = verbose)
  }
  .source_cache_get(key)
}

# -- Shared helpers of the REST sources --------------------------------------

.or_else <- function(x, y) if (is.null(x)) y else x

# Query string with encoded values.
.query_string <- function(query) {
  paste(names(query), utils::URLencode(query, reserved = TRUE), sep = "=", collapse = "&")
}

# Value of an expression, or NULL when it fails: responses of unexpected
# shape (wrong types, missing fields) count as failed requests.
.guarded <- function(expr) tryCatch(expr, error = function(e) NULL)

# GET request answered with parsed JSON (an object or array); NULL when the
# request failed or the answer is not JSON of that kind.
.source_get_json <- function(source, url) {
  res <- .source_request(source, "GET", url)
  data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
  if (is.list(data)) data else NULL
}

# Candidates of a name as the data frame used by .resolve_external_name().
.candidate_frame <- function(ids, names, synonym) {
  keep <- !duplicated(ids[order(synonym)])
  ord <- order(synonym)[keep]
  data.frame(
    id = ids[ord], name = names[ord], synonym = synonym[ord],
    stringsAsFactors = FALSE
  )
}

# Lineage with ranks as attribute, below the synthetic root when requested.
.lineage_with_ranks <- function(nodes, ranks, root = FALSE) {
  if (root) {
    nodes <- c(.synthetic_root, nodes)
    ranks <- c(NA_character_, ranks)
  }
  structure(nodes, ranks = .normalize_source_rank(ranks))
}

# -- GBIF Backbone Taxonomy ----------------------------------------------------

# Name and rank of a GBIF taxon; a synonym answers with its accepted taxon.
.gbif_info <- function(key) {
  cache_key <- paste0("src_gbif_info_", key)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  data <- .source_get_json("gbif", paste0(.gbif_api, "/species/", key))
  if (is.null(data) || !is.character(data$canonicalName)) return(NULL)
  if (!is.null(data$acceptedKey)) return(.gbif_info(data$acceptedKey))
  .source_cache_set(cache_key, list(
    key = as.character(key), name = data$canonicalName,
    rank = .or_else(data$rank, NA_character_)
  ))
}

.gbif_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_gbif_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching the GBIF Backbone for {name}...")
  data <- .source_get_json("gbif", paste0(
    .gbif_api, "/species?",
    .query_string(c(name = name, datasetKey = .gbif_backbone, limit = "100"))
  ))
  if (!is.list(data$results)) return(NULL)
  candidates <- .guarded({
    rows <- data$results
    ids <- vapply(rows, function(r) as.character(.or_else(r$acceptedKey, r$key)), character(1))
    synonym <- vapply(rows, function(r) !identical(r$taxonomicStatus, "ACCEPTED"), logical(1))
    candidates <- .candidate_frame(ids, ids, synonym)
    info <- lapply(candidates$id, .gbif_info)
    # A candidate whose name cannot be retrieved has an NA name.
    candidates$name <- vapply(info, function(i) .or_else(i$name, NA_character_), character(1))
    candidates$id <- paste0("gbif:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.gbif_lineage <- function(id, verbose = FALSE) {
  key <- sub("^gbif:", "", id)
  cache_key <- paste0("src_gbif_lin_", key)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of gbif:{key}...")
  info <- .gbif_info(key)
  if (is.null(info)) return(NULL)
  parents <- .source_get_json("gbif", paste0(.gbif_api, "/species/", info$key, "/parents"))
  if (is.null(parents)) return(NULL)
  lineage <- .guarded(.lineage_with_ranks(
    c(vapply(parents, function(p) p$canonicalName, character(1)), info$name),
    c(vapply(parents, function(p) .or_else(p$rank, NA_character_), character(1)), info$rank),
    root = TRUE
  ))
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# Version label of the GBIF backbone: its publication date.
.gbif_about <- function() {
  cached <- .source_cache_get("src_gbif_about")
  if (!is.null(cached)) return(cached)
  data <- .source_get_json("gbif", paste0(.gbif_api, "/dataset/", .gbif_backbone))
  about <- list(
    name = "GBIF Backbone Taxonomy",
    url = paste0("https://www.gbif.org/dataset/", .gbif_backbone)
  )
  if (!is.null(data$pubDate)) {
    about$name <- paste0("GBIF Backbone Taxonomy (", substr(data$pubDate, 1L, 10L), ")")
  }
  .source_cache_set("src_gbif_about", about)
}

# -- Catalogue of Life (ChecklistBank) ---------------------------------------

# Short names of well-known ChecklistBank datasets, accepted wherever a dataset
# key is: the World Flora Online Plant List, Species Fungorum Plus, the List of
# Prokaryotic names with Standing in Nomenclature, UNITE (DNA-based fungal
# species), AlgaeBase (2021 release), the IOC World Bird List, the eBird/Clements
# checklist, the Mammal Diversity Database, the Reptile Database, FishBase,
# Eschmeyer's Catalog of Fishes, the ICTV virus master species list, the
# Orthoptera Species File and Nemys (nematodes).
.col_aliases <- c(wfo = "2004", fungorum = "2073", lpsn = "2015", unite = "30477",
                  algaebase = "304756", ioc = "2036", clements = "2013", mdd = "9802",
                  reptiles = "1008", fishbase = "1010", eschmeyer = "316854",
                  ictv = "1014", osf = "1021", nemys = "2302", spiders = "56185",
                  ants = "54937", odonata = "1020", collembola = "316842",
                  forams = "1157", ostracoda = "1175", plecoptera = "1065",
                  mollusca = "1130")

.col_dataset <- function() {
  # The environment variable TAXODIST_COL_DATASET is shared by the R, Python,
  # and Julia implementations; the option applies when it is not set.
  dataset <- Sys.getenv("TAXODIST_COL_DATASET", "")
  if (!nzchar(dataset)) dataset <- getOption("taxodist.col_dataset", "3LR")
  if (!is.character(dataset) || length(dataset) != 1L || is.na(dataset) ||
      !grepl("^[A-Za-z0-9]+$", dataset)) {
    cli::cli_abort(
      "{.code taxodist.col_dataset} (or {.envvar TAXODIST_COL_DATASET}) must be one ChecklistBank dataset key."
    )
  }
  if (tolower(dataset) %in% names(.col_aliases)) dataset <- .col_aliases[[tolower(dataset)]]
  dataset
}

#' Search the checklists of ChecklistBank
#'
#' [taxo_resolve()] with `source = "col"` is not limited to the Catalogue of
#' Life: ChecklistBank, which serves it, holds hundreds of other taxonomic
#' checklists, among them the World Flora Online Plant List, Species Fungorum
#' (fungi) and the List of Prokaryotic names with Standing in Nomenclature.
#' `taxo_checklists()` finds them; pass the `key` of one to the
#' `taxodist.col_dataset` option (or the `TAXODIST_COL_DATASET` environment
#' variable, which takes precedence) to resolve names in it. Some have a short name that works in
#' place of the key: `"wfo"` (World Flora Online Plant List), `"fungorum"`
#' (Species Fungorum Plus), `"lpsn"` (prokaryotes), `"unite"` (DNA-based
#' fungal species hypotheses) and `"algaebase"` (AlgaeBase, 2021 release;
#' CC BY-NC). More: `"ioc"` (IOC World Bird List), `"clements"` (eBird/Clements
#' birds), `"mdd"` (Mammal Diversity Database), `"reptiles"` (The Reptile
#' Database), `"fishbase"`, `"eschmeyer"` (Catalog of Fishes), `"ictv"` (virus
#' species), `"osf"` (Orthoptera Species File), `"nemys"` (nematodes),
#' `"spiders"` (World Spider Catalog), `"ants"` (AntCat), `"odonata"`,
#' `"collembola"`, `"forams"` (foraminifera), `"ostracoda"`, `"plecoptera"` and
#' `"mollusca"` (MolluscaBase).
#'
#' @param query Text to look for in the title and description of the
#'   checklists, or `NULL` for the largest ones.
#' @param limit Maximum number of checklists to return.
#'
#' @return A data frame with one row per checklist and columns `key` (the value
#'   for `taxodist.col_dataset`), `title`, `alias`, `version`, `issued`, `size`
#'   (number of names), `type`, `license`, and `doi`.
#'
#' @seealso [taxo_resolve()], [taxo_sources()]
#' @export
#' @examples
#' \donttest{
#' taxo_checklists("fungorum")
#' # Resolve names in the World Flora Online Plant List
#' options(taxodist.col_dataset = "wfo")
#' taxo_resolve("Quercus robur", source = "col")
#' options(taxodist.col_dataset = NULL)
#' }
taxo_checklists <- function(query = NULL, limit = 20L) {
  if (!is.null(query) && (!is.character(query) || length(query) != 1L || is.na(query) ||
                          !nzchar(trimws(query)))) {
    cli::cli_abort("{.arg query} must be NULL or one non-empty string.")
  }
  if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 1) {
    cli::cli_abort("{.arg limit} must be one positive number.")
  }
  params <- c(limit = as.character(as.integer(limit)))
  params <- if (is.null(query)) {
    c(params, sortBy = "size", reverse = "true")
  } else {
    c(params, q = trimws(query))
  }
  data <- .source_get_json("col", paste0(.col_api, "/dataset?", .query_string(params)))
  rows <- .guarded(data$result)
  if (!is.list(rows)) {
    cli::cli_abort("ChecklistBank did not answer with a list of checklists.")
  }
  field <- function(name, convert = as.character) {
    vapply(rows, function(r) {
      value <- r[[name]]
      if (is.null(value)) convert(NA) else convert(value)
    }, convert(NA))
  }
  data.frame(
    key = field("key"), title = field("title"), alias = field("alias"),
    version = field("version"), issued = field("issued"),
    size = field("size", as.numeric), type = field("type"),
    license = field("license"), doi = field("doi"), stringsAsFactors = FALSE
  )
}
.col_accepted_status <- c("accepted", "provisionally accepted")

# The name of a ChecklistBank usage is an object with `scientificName`.
.col_name <- function(usage) usage$name$scientificName

# Lineage from a ChecklistBank classification (ancestors, the entry of the
# usage itself last, which is dropped) and the usage.
.col_lineage_from <- function(classification, usage) {
  ancestors <- Filter(function(node) !identical(node$id, usage$id), classification)
  nodes <- vapply(ancestors, function(node) node$name, character(1))
  ranks <- vapply(ancestors, function(node) .or_else(node$rank, NA_character_), character(1))
  if (usage$status %in% .col_accepted_status) {
    nodes <- c(nodes, .col_name(usage))
    ranks <- c(ranks, .or_else(usage$name$rank, NA_character_))
  }
  .lineage_with_ranks(nodes, ranks, root = TRUE)
}

.col_candidates <- function(name, verbose = FALSE) {
  dataset <- .col_dataset()
  cache_key <- paste0("src_col_cand_", dataset, "_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching the Catalogue of Life for {name}...")
  data <- .source_get_json("col", paste0(
    .col_api, "/dataset/", dataset, "/nameusage/search?",
    .query_string(c(q = name, content = "SCIENTIFIC_NAME", type = "EXACT", limit = "100"))
  ))
  # The API omits `result` from an empty answer (and flags it `empty`).
  if (!is.list(data$result) && !isTRUE(data$empty)) return(NULL)
  built <- .guarded({
    rows <- data$result
    accepted <- vapply(rows, function(r) r$usage$status %in% .col_accepted_status, logical(1))
    # A synonym is represented by the accepted taxon it points to.
    ids <- vapply(rows, function(r) {
      if (r$usage$status %in% .col_accepted_status) r$usage$id else r$usage$parentId
    }, character(1))
    lineages <- lapply(rows, function(r) .col_lineage_from(r$classification, r$usage))
    names <- vapply(lineages, function(l) utils::tail(l, 1L), character(1))
    list(ids = ids, lineages = lineages, candidates = .candidate_frame(ids, names, !accepted))
  })
  if (is.null(built)) return(NULL)
  for (k in seq_along(built$ids)) {
    .source_cache_set(paste0("src_col_lin_", dataset, "_", built$ids[[k]]), built$lineages[[k]])
  }
  candidates <- built$candidates
  candidates$id <- paste0("col:", candidates$id, recycle0 = TRUE)
  .source_cache_set(cache_key, candidates)
}

.col_lineage <- function(id, verbose = FALSE) {
  dataset <- .col_dataset()
  number <- sub("^col:", "", id)
  cache_key <- paste0("src_col_lin_", dataset, "_", number)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of col:{number}...")
  base <- paste0(.col_api, "/dataset/", dataset, "/taxon/", number)
  usage <- .source_get_json("col", base)
  classification <- .source_get_json("col", paste0(base, "/classification"))
  lineage <- .guarded({
    if (is.null(usage$name) || is.null(classification)) stop("incomplete")
    .col_lineage_from(classification, usage)
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# Title, version, and DOI of the dataset (release) queried.
.col_about <- function() {
  dataset <- .col_dataset()
  cache_key <- paste0("src_col_about_", dataset)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  data <- .source_get_json("col", paste0(.col_api, "/dataset/", dataset))
  about <- list(name = "Catalogue of Life", url = "https://www.catalogueoflife.org")
  if (!is.null(data$title)) {
    about$name <- paste0(data$title, " ", .or_else(data$version, ""))
    about$name <- trimws(about$name)
  }
  if (!is.null(data$doi)) about$url <- paste0("https://doi.org/", data$doi)
  .source_cache_set(cache_key, about)
}

# -- World Register of Marine Species and IRMNG -------------------------------
#
# WoRMS and the Interim Register of Marine and Nonmarine Genera (IRMNG) run on
# the same Aphia platform: the same REST API, with the names of the
# identifier fields and of the classification service changed.

.aphia <- list(
  worms = list(
    api = .worms_api, label = "WoRMS", id = "AphiaID", valid = "valid_AphiaID",
    classification = "AphiaClassificationByAphiaID"
  ),
  irmng = list(
    api = .irmng_api, label = "IRMNG", id = "IRMNG_ID", valid = "valid_IRMNG_ID",
    classification = "AphiaClassificationByIRMNG_ID"
  )
)

.aphia_candidates <- function(source, name, verbose = FALSE) {
  aphia <- .aphia[[source]]
  cache_key <- paste0("src_", source, "_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching {aphia$label} for {name}...")
  res <- .source_request(source, "GET", paste0(
    aphia$api, "/AphiaRecordsByName/", utils::URLencode(name, reserved = TRUE),
    "?like=false&marine_only=false"
  ))
  # Aphia answers an unknown name with 204 (no content).
  rows <- if (identical(res$status, 204L)) {
    list()
  } else if (identical(res$status, 200L)) {
    .parse_json(res$text)
  } else {
    NULL
  }
  if (!is.list(rows)) return(NULL)
  candidates <- .aphia_frame(source, rows)
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

# Candidates of Aphia records (NULL when they have an unexpected shape).
.aphia_frame <- function(source, rows) {
  aphia <- .aphia[[source]]
  .guarded({
    ids <- vapply(rows, function(r) as.character(.or_else(r[[aphia$valid]], r[[aphia$id]])), character(1))
    names <- vapply(rows, function(r) .or_else(r$valid_name, r$scientificname), character(1))
    synonym <- vapply(rows, function(r) !identical(r$status, "accepted"), logical(1))
    candidates <- .candidate_frame(ids, names, synonym)
    candidates$id <- paste0(source, ":", candidates$id, recycle0 = TRUE)
    candidates
  })
}

.aphia_lineage <- function(source, id, verbose = FALSE) {
  aphia <- .aphia[[source]]
  number <- sub(paste0("^", source, ":"), "", id)
  cache_key <- paste0("src_", source, "_lin_", number)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of {source}:{number}...")
  data <- .source_get_json(
    source, paste0(aphia$api, "/", aphia$classification, "/", number)
  )
  lineage <- .guarded({
    nodes <- character(0)
    ranks <- character(0)
    # The classification is nested: every node holds its child.
    node <- data
    while (!is.null(node)) {
      nodes <- c(nodes, node$scientificname)
      ranks <- c(ranks, .or_else(node$rank, NA_character_))
      node <- node$child
    }
    if (length(nodes) == 0L || length(nodes) != length(ranks)) stop("empty")
    .lineage_with_ranks(nodes, ranks)
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

.worms_candidates <- function(name, verbose = FALSE) .aphia_candidates("worms", name, verbose)
.worms_lineage <- function(id, verbose = FALSE) .aphia_lineage("worms", id, verbose)
.irmng_candidates <- function(name, verbose = FALSE) .aphia_candidates("irmng", name, verbose)
.irmng_lineage <- function(id, verbose = FALSE) .aphia_lineage("irmng", id, verbose)
# -- Integrated Taxonomic Information System ----------------------------------

# Query to the Solr service of ITIS, which matches whole names (the web
# service matches by prefix and answers megabytes for a genus such as Mus).
.itis_url <- function(query, fields) {
  paste0(.itis_api, "/?", .query_string(c(wt = "json", rows = "100", fl = fields, q = query)))
}

.itis_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_itis_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching ITIS for {name}...")
  data <- .source_get_json("itis", .itis_url(
    paste0("nameWOInd:\"", gsub("\"", "", name, fixed = TRUE), "\""),
    "tsn,nameWInd,usage,acceptedTSN"
  ))
  if (!is.list(data$response$docs)) return(NULL)
  candidates <- .guarded({
    rows <- data$response$docs
    # A synonym carries the TSN of its accepted taxon.
    ids <- vapply(rows, function(r) {
      if (is.null(r$acceptedTSN)) r$tsn else r$acceptedTSN[[1L]]
    }, character(1))
    names <- vapply(rows, function(r) r$nameWInd, character(1))
    synonym <- vapply(rows, function(r) !is.null(r$acceptedTSN), logical(1))
    candidates <- .candidate_frame(ids, names, synonym)
    candidates$id <- paste0("itis:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.itis_lineage <- function(id, verbose = FALSE) {
  tsn <- sub("^itis:", "", id)
  cache_key <- paste0("src_itis_lin_", tsn)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of itis:{tsn}...")
  data <- .source_get_json(
    "itis", .itis_url(paste0("tsn:", tsn), "tsn,hierarchySoFarWRanks")
  )
  lineage <- .guarded({
    # "180092:$Kingdom:Animalia$...$Species:Homo sapiens$": ranked names from
    # the kingdom to the taxon.
    path <- data$response$docs[[1L]]$hierarchySoFarWRanks[[1L]]
    nodes <- strsplit(sub("^[0-9]+:\\$", "", path), "$", fixed = TRUE)[[1L]]
    if (length(nodes) == 0L || !all(grepl(":", nodes, fixed = TRUE))) stop("unexpected path")
    .lineage_with_ranks(sub("^[^:]*:", "", nodes), sub(":.*$", "", nodes), root = TRUE)
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# -- iNaturalist ---------------------------------------------------------------

.inat_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_inat_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching iNaturalist for {name}...")
  data <- .source_get_json("inat", paste0(
    .inat_api, "/taxa/autocomplete?",
    .query_string(c(q = name, per_page = "30", is_active = "any"))
  ))
  if (!is.list(data$results)) return(NULL)
  candidates <- .guarded({
    # An inactive taxon was replaced by another (split, lump, renaming) and
    # has no classification of its own: it stands for its replacement, or is
    # dropped when there is none.
    if (!all(vapply(data$results, function(r) is.list(r) && is.character(r$name), logical(1)))) {
      stop("unexpected shape")
    }
    rows <- Filter(function(r) isTRUE(r$is_active) || length(r$current_synonymous_taxon_ids) > 0L,
                   data$results)
    ids <- vapply(rows, function(r) {
      id <- if (isTRUE(r$is_active)) r$id else r$current_synonymous_taxon_ids[[1L]]
      if (!is.numeric(id)) stop("no identifier")
      as.character(id)
    }, character(1))
    names <- vapply(rows, function(r) r$name, character(1))
    synonym <- vapply(rows, function(r) !isTRUE(r$is_active), logical(1))
    candidates <- .candidate_frame(ids, names, synonym)
    candidates$id <- paste0("inat:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.inat_lineage <- function(id, verbose = FALSE) {
  number <- sub("^inat:", "", id)
  cache_key <- paste0("src_inat_lin_", number)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of inat:{number}...")
  data <- .source_get_json("inat", paste0(.inat_api, "/taxa/", number))
  lineage <- .guarded({
    taxon <- data$results[[1L]]
    if (!is.character(taxon$name)) stop("unexpected shape")
    ancestors <- .or_else(taxon$ancestors, list())
    .lineage_with_ranks(
      c(vapply(ancestors, function(a) a$name, character(1)), taxon$name),
      c(vapply(ancestors, function(a) .or_else(a$rank, NA_character_), character(1)),
        .or_else(taxon$rank, NA_character_)),
      root = TRUE
    )
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# -- Paleobiology Database ------------------------------------------------------

.pbdb_url <- function(endpoint, query) {
  paste0(.pbdb_api, "/taxa/", endpoint, ".json?", .query_string(c(query, vocab = "pbdb")))
}

.pbdb_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_pbdb_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching the Paleobiology Database for {name}...")
  data <- .source_get_json("pbdb", .pbdb_url("list", c(name = name, rel = "exact")))
  if (!is.list(data$records)) return(NULL)
  candidates <- .guarded({
    rows <- data$records
    ids <- vapply(rows, function(r) as.character(.or_else(r$accepted_no, r$orig_no)), character(1))
    names <- vapply(rows, function(r) r$taxon_name, character(1))
    synonym <- vapply(rows, function(r) !is.null(r$accepted_no), logical(1))
    candidates <- .candidate_frame(ids, names, synonym)
    candidates$id <- paste0("pbdb:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.pbdb_lineage <- function(id, verbose = FALSE) {
  number <- sub("^pbdb:", "", id)
  cache_key <- paste0("src_pbdb_lin_", number)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of pbdb:{number}...")
  data <- .source_get_json(
    "pbdb", .pbdb_url("list", c(id = paste0("txn:", number), rel = "all_parents"))
  )
  lineage <- .guarded({
    # The parents are listed from the root, and end with the taxon itself.
    rows <- data$records
    if (!identical(rows[[length(rows)]]$orig_no, number)) stop("taxon not in its parents")
    # PBDB's own root, "Life", is replaced by the synthetic root.
    if (identical(rows[[1L]]$taxon_name, "Life")) rows <- rows[-1L]
    ranks <- vapply(rows, function(r) .or_else(r$taxon_rank, NA_character_), character(1))
    ranks[ranks %in% c("unranked clade", "informal")] <- NA_character_
    .lineage_with_ranks(
      vapply(rows, function(r) r$taxon_name, character(1)), ranks, root = TRUE
    )
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# -- Genome Taxonomy Database ----------------------------------------------------

# GTDB names its taxa with a rank prefix ("g__Escherichia", "s__Escherichia
# coli"), which is the identifier. Its search finds names by substring and
# cuts the answer at 100 per rank, so it cannot be trusted to list an exact
# name; the taxon is asked for directly, from the genus up (a name with a
# space is a species).
.gtdb_ranks <- c(
  d = "Domain", p = "Phylum", c = "Class", o = "Order", f = "Family",
  g = "Genus", s = "Species"
)

# Partial taxonomy of an identifier: list(status, data), where `status` is
# the HTTP status (NA when the request failed).
.gtdb_partial <- function(taxon) {
  res <- .source_request(
    "gtdb", "GET",
    paste0(.gtdb_api, "/taxonomy/partial/", utils::URLencode(taxon, reserved = TRUE))
  )
  data <- if (identical(res$status, 200L)) .parse_json(res$text) else NULL
  # The answer has an entry per rank, a name or null.
  valid <- is.list(data) && all(names(.gtdb_ranks) %in% names(data)) &&
    all(vapply(data[names(.gtdb_ranks)], function(x) is.null(x) || is.character(x), logical(1)))
  list(status = res$status, data = if (valid) data else NULL)
}

.gtdb_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_gtdb_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching the Genome Taxonomy Database for {name}...")
  name <- paste0(toupper(substr(name, 1L, 1L)), substring(name, 2L))
  prefixes <- if (grepl(" ", name, fixed = TRUE)) "s" else c("g", "f", "o", "c", "p", "d")
  ids <- character()
  for (prefix in prefixes) {
    taxon <- paste0(prefix, "__", name)
    found <- .gtdb_partial(taxon)
    if (identical(found$status, 404L)) next
    if (is.null(found$data)) return(NULL)
    ids <- taxon
    break
  }
  candidates <- data.frame(
    id = paste0("gtdb:", ids, recycle0 = TRUE),
    name = rep(name, length(ids)),
    synonym = rep(FALSE, length(ids)),
    stringsAsFactors = FALSE
  )
  .source_cache_set(cache_key, candidates)
}

.gtdb_lineage <- function(id, verbose = FALSE) {
  taxon <- sub("^gtdb:", "", id)
  cache_key <- paste0("src_gtdb_lin_", taxon)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of gtdb:{taxon}...")
  found <- .gtdb_partial(taxon)
  if (is.null(found$data)) return(NULL)
  parts <- found$data[intersect(names(.gtdb_ranks), names(found$data))]
  parts <- parts[!vapply(parts, is.null, logical(1))]
  nodes <- unname(vapply(parts, as.character, character(1)))
  ranks <- unname(.gtdb_ranks[names(parts)])
  # The partial taxonomy of a domain, or of a taxon whose own rank it leaves
  # out, does not end with the taxon: it is added.
  own <- sub("^[a-z]__", "", taxon)
  if (length(nodes) == 0L || !identical(nodes[[length(nodes)]], own)) {
    nodes <- c(nodes, own)
    ranks <- c(ranks, unname(.gtdb_ranks[substr(taxon, 1L, 1L)]))
  }
  lineage <- .lineage_with_ranks(nodes, ranks, root = TRUE)
  .source_cache_set(cache_key, lineage)
}

# -- Barcode of Life Data System ------------------------------------------------

# The taxonomy of BOLD, retrieved from its v4 taxonomy API. BOLD ranks its taxa
# from phylum down and gives the division (Animalia, Plantae, Fungi...) of
# every taxon, which is added below the synthetic root, without a rank.
.bold_url <- function(endpoint, query) {
  paste0(.bold_api, "/", endpoint, "?", .query_string(query))
}

.bold_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_bold_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching BOLD for {name}...")
  data <- .source_get_json(
    "bold", .bold_url("TaxonSearch", c(taxName = name, fuzzy = "false"))
  )
  if (!is.list(data$top_matched_names)) return(NULL)
  candidates <- .guarded({
    rows <- data$top_matched_names
    ids <- vapply(rows, function(r) as.character(r$taxid), character(1))
    names <- vapply(rows, function(r) r$taxon, character(1))
    candidates <- .candidate_frame(ids, names, rep(FALSE, length(ids)))
    candidates$id <- paste0("bold:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.bold_lineage <- function(id, verbose = FALSE) {
  number <- sub("^bold:", "", id)
  cache_key <- paste0("src_bold_lin_", number)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of bold:{number}...")
  data <- .source_get_json(
    "bold", .bold_url("TaxonData", c(taxId = number, dataTypes = "basic", includeTree = "true"))
  )
  lineage <- .guarded({
    # Every taxon of the tree names its parent; the tree ends at the phylum.
    nodes <- character(0)
    ranks <- character(0)
    node <- data[[number]]
    division <- node$tax_division
    while (!is.null(node)) {
      if (length(nodes) >= 100L) stop("cycle")
      nodes <- c(node$taxon, nodes)
      ranks <- c(.or_else(node$tax_rank, NA_character_), ranks)
      node <- if (is.null(node$parentid)) NULL else data[[as.character(node$parentid)]]
    }
    if (length(nodes) == 0L) stop("empty")
    if (is.character(division) && !identical(division, nodes[[1L]])) {
      nodes <- c(division, nodes)
      ranks <- c(NA_character_, ranks)
    }
    .lineage_with_ranks(nodes, ranks, root = TRUE)
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}

# -- Wikidata ---------------------------------------------------------------------

# Taxa of Wikidata: the scientific name (P225), the parent taxon (P171) and the
# rank (P105), read with the SPARQL service. A name is a candidate when an item
# with that taxon name has a parent taxon (items without one are mostly
# synonyms).
.wikidata_rows <- function(query) {
  data <- .source_get_json(
    "wikidata", paste0(.wikidata_api, "?", .query_string(c(format = "json", query = query)))
  )
  bindings <- .guarded(data$results$bindings)
  if (is.list(bindings)) bindings else NULL
}

.wikidata_item <- function(uri) sub("^.*/", "", uri)

.wikidata_candidates <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_wikidata_cand_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Searching Wikidata for {name}...")
  # Taxon names are case-sensitive: the genus is capitalised.
  clean <- gsub("[\"\\\\]", "", name)
  clean <- paste0(toupper(substr(clean, 1L, 1L)), substring(clean, 2L))
  rows <- .wikidata_rows(paste0(
    "SELECT DISTINCT ?item WHERE { ?item wdt:P225 \"", clean,
    "\" . ?item wdt:P171 [] . } LIMIT 50"
  ))
  if (is.null(rows)) return(NULL)
  candidates <- .guarded({
    ids <- vapply(rows, function(r) .wikidata_item(r$item$value), character(1))
    if (!all(grepl("^Q[0-9]+$", ids))) stop("unexpected item")
    ids <- ids[order(as.numeric(sub("^Q", "", ids)))]
    data.frame(
      id = paste0("wikidata:", ids, recycle0 = TRUE),
      name = rep(clean, length(ids)),
      synonym = rep(FALSE, length(ids)),
      stringsAsFactors = FALSE
    )
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.wikidata_lineage <- function(id, verbose = FALSE) {
  item <- sub("^wikidata:", "", id)
  if (!grepl("^Q[0-9]+$", item)) return(NULL)
  cache_key <- paste0("src_wikidata_lin_", item)
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Retrieving lineage of wikidata:{item}...")
  rows <- .wikidata_rows(paste0(
    "SELECT ?t ?name ?rank ?parent WHERE { wd:", item, " wdt:P171* ?t . ?t wdt:P225 ?name . ",
    "OPTIONAL { ?t wdt:P105 ?r . ?r rdfs:label ?rank . FILTER(LANG(?rank) = \"en\") } ",
    "OPTIONAL { ?t wdt:P171 ?parent } }"
  ))
  lineage <- .guarded({
    value <- function(r, field) if (is.null(r[[field]])) NA_character_ else r[[field]]$value
    taxa <- vapply(rows, function(r) .wikidata_item(value(r, "t")), character(1))
    first <- !duplicated(taxa)
    name <- stats::setNames(vapply(rows, value, character(1), field = "name")[first], taxa[first])
    rank <- stats::setNames(vapply(rows, value, character(1), field = "rank")[first], taxa[first])
    parents <- vapply(rows, function(r) .wikidata_item(value(r, "parent")), character(1))
    if (!item %in% taxa) stop("taxon not in its lineage")
    # A taxon may have several parents: the lowest item number is followed.
    nodes <- character(0)
    current <- item
    while (!is.na(current) && !current %in% nodes) {
      nodes <- c(nodes, current)
      up <- parents[taxa == current & parents %in% taxa]
      current <- if (length(up)) up[order(as.numeric(sub("^Q", "", up)))][[1L]] else NA_character_
    }
    nodes <- rev(nodes)
    ranks <- unname(rank[nodes])
    # "clade" is not a rank.
    ranks[ranks %in% "clade"] <- NA_character_
    .lineage_with_ranks(unname(name[nodes]), ranks, root = !identical(name[[nodes[[1L]]]], "Biota"))
  })
  if (is.null(lineage)) return(NULL)
  .source_cache_set(cache_key, lineage)
}
# -- Fuzzy matching of names ---------------------------------------------------

# Sources with a service that matches misspelled names. In the others the GBIF
# Backbone corrects the name, which the source then looks up exactly. The
# offline NCBI taxdump matches approximately by itself.
.fuzzy_native <- c("ott", "gbif", "worms", "irmng")
.fuzzy_sources <- setdiff(.source_ids, "taxonomicon")

# Edit distance between two names, ignoring case.
.name_distance <- function(a, b) as.numeric(utils::adist(tolower(a), tolower(b)))

.gbif_fuzzy <- function(name, verbose = FALSE) {
  cache_key <- paste0("src_gbif_fuzzy_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Matching {name} approximately in the GBIF Backbone...")
  data <- .source_get_json("gbif", paste0(
    .gbif_api, "/species/match?", .query_string(c(name = name, strict = "false", verbose = "true"))
  ))
  if (is.null(data)) return(NULL)
  candidates <- .guarded({
    rows <- c(list(data), if (is.list(data$alternatives)) data$alternatives)
    rows <- Filter(function(r) {
      !identical(r$matchType, "NONE") && !is.null(r$usageKey) && is.character(r$canonicalName)
    }, rows)
    ids <- vapply(rows, function(r) as.character(.or_else(r$acceptedUsageKey, r$usageKey)), character(1))
    names <- vapply(rows, function(r) r$canonicalName, character(1))
    synonym <- vapply(rows, function(r) !identical(r$status, "ACCEPTED"), logical(1))
    candidates <- .candidate_frame(ids, names, synonym)
    candidates$id <- paste0("gbif:", candidates$id, recycle0 = TRUE)
    candidates
  })
  if (is.null(candidates)) return(NULL)
  .source_cache_set(cache_key, candidates)
}

.aphia_fuzzy <- function(source, name, verbose = FALSE) {
  aphia <- .aphia[[source]]
  cache_key <- paste0("src_", source, "_fuzzy_", tolower(name))
  cached <- .source_cache_get(cache_key)
  if (!is.null(cached)) return(cached)
  if (verbose) cli::cli_alert_info("Matching {name} approximately in {aphia$label}...")
  res <- .source_request(source, "GET", paste0(
    aphia$api, "/AphiaRecordsByMatchNames?scientificnames%5B%5D=",
    utils::URLencode(name, reserved = TRUE), "&marine_only=false"
  ))
  # The answer has a list of records for every name asked; 204 means none.
  rows <- if (identical(res$status, 204L)) {
    list()
  } else if (identical(res$status, 200L)) {
    .guarded(.or_else(.parse_json(res$text)[[1L]], list()))
  } else {
    NULL
  }
  if (!is.list(rows)) return(NULL)
  candidates <- .aphia_frame(source, rows)
  if (is.null(candidates)) return(NULL)
  # The match may be a synonym of the accepted name: keep the name of the
  # record, so that the distance is measured against what was written.
  candidates$matched <- vapply(candidates$id, function(id) {
    own <- vapply(rows, function(r) {
      key <- as.character(.or_else(r[[aphia$valid]], r[[aphia$id]]))
      if (identical(paste0(source, ":", key), id)) .or_else(r$scientificname, NA_character_) else NA_character_
    }, character(1))
    own <- own[!is.na(own)]
    if (length(own)) own[[which.min(.name_distance(name, own))]] else NA_character_
  }, character(1))
  .source_cache_set(cache_key, candidates)
}

# Candidates of misspelled names: those of the source's approximate matching
# whose name is at most `max_distance` edits from the name asked, which keeps
# out the matches of a higher rank or of another name altogether. NULL for a
# name when the request failed.
.fuzzy_candidates <- function(source, names, max_distance, verbose = FALSE) {
  offline <- identical(source, "ncbi") && .taxdump_active()
  if (!offline && !source %in% .fuzzy_native) {
    return(.corrected_candidates(source, names, max_distance, verbose))
  }
  found <- if (offline) {
    stats::setNames(.taxdump_fuzzy(names, max_distance), names)
  } else {
    switch(source,
      ott = .ott_match_names(names, verbose = verbose, approximate = TRUE),
      gbif = stats::setNames(lapply(names, .gbif_fuzzy, verbose = verbose), names),
      worms = , irmng = stats::setNames(
        lapply(names, function(name) .aphia_fuzzy(source, name, verbose = verbose)), names
      )
    )
  }
  stats::setNames(lapply(names, function(name) {
    candidates <- found[[name]]
    if (is.null(candidates) || nrow(candidates) == 0L) return(candidates)
    candidates$distance <- .name_distance(name, candidates$name)
    if ("matched" %in% names(candidates)) {
      own <- .name_distance(name, candidates$matched)
      candidates$distance <- pmin(candidates$distance, own, na.rm = TRUE)
    }
    candidates[candidates$distance <= max_distance, , drop = FALSE]
  }), names)
}
# For a source without approximate matching: the GBIF Backbone proposes names
# within `max_distance` edits, and the source looks them up exactly. NULL for a
# name when a request failed and nothing was found.
.corrected_candidates <- function(source, names, max_distance, verbose = FALSE) {
  proposals <- .fuzzy_candidates("gbif", names, max_distance, verbose = verbose)
  stats::setNames(lapply(names, function(name) {
    proposed <- proposals[[name]]
    if (is.null(proposed)) return(NULL)
    fixed <- unique(proposed$name)
    if (length(fixed) == 0L) return(proposed[, c("id", "name", "synonym")])
    found <- .source_candidates(source, fixed, verbose = verbose)
    failed <- vapply(found, is.null, logical(1))
    candidates <- do.call(rbind, unname(found[!failed]))
    if (is.null(candidates)) return(NULL)
    candidates <- candidates[!duplicated(candidates$id) & !is.na(candidates$name), , drop = FALSE]
    candidates$distance <- .name_distance(name, candidates$name)
    candidates[candidates$distance <= max_distance, , drop = FALSE]
  }), names)
}
# -- Resolution ------------------------------------------------------------

.source_lineage <- function(source, id, verbose = FALSE) {
  switch(source,
    ott = .ott_lineage(id, verbose = verbose),
    ncbi = if (.taxdump_active()) .taxdump_lineage(id) else .ncbi_lineage(id, verbose = verbose),
    gbif = .gbif_lineage(id, verbose = verbose),
    col = .col_lineage(id, verbose = verbose),
    worms = .worms_lineage(id, verbose = verbose),
    itis = .itis_lineage(id, verbose = verbose),
    inat = .inat_lineage(id, verbose = verbose),
    pbdb = .pbdb_lineage(id, verbose = verbose),
    gtdb = .gtdb_lineage(id, verbose = verbose),
    irmng = .irmng_lineage(id, verbose = verbose),
    bold = .bold_lineage(id, verbose = verbose),
    wikidata = .wikidata_lineage(id, verbose = verbose)
  )
}

# Identifiers are numeric, with an optional source prefix, except those of
# the Catalogue of Life, which are alphanumeric and always prefixed.
.source_id_pattern <- function(source) {
  if (identical(source, "col")) return("^col:[A-Za-z0-9]+$")
  if (identical(source, "gtdb")) return("^gtdb:[dpcofgs]__.+$")
  if (identical(source, "wikidata")) return("^wikidata:Q[0-9]+$")
  paste0("^(", source, ":)?[0-9]+$")
}

# Candidates of exact names in an external source: a named list, with a data
# frame (id, name, synonym) per name, or NULL when the request failed.
.source_candidates <- function(source, search_names, verbose = FALSE) {
  switch(source,
    gbif = , col = , worms = , itis = , inat = , pbdb = , gtdb = , irmng = , bold = , wikidata = {
      finder <- switch(source,
        gbif = .gbif_candidates, col = .col_candidates, worms = .worms_candidates,
        itis = .itis_candidates, inat = .inat_candidates, pbdb = .pbdb_candidates,
        gtdb = .gtdb_candidates, irmng = .irmng_candidates, bold = .bold_candidates,
        wikidata = .wikidata_candidates
      )
      stats::setNames(lapply(search_names, finder, verbose = verbose), search_names)
    },
    ott = .ott_match_names(search_names, verbose = verbose),
    ncbi = if (.taxdump_active()) {
      stats::setNames(.taxdump_candidates(search_names), search_names)
    } else {
      found <- lapply(search_names, .ncbi_search, verbose = verbose)
      ids <- unlist(found, use.names = FALSE)
      if (length(ids)) .ncbi_fetch(ids, verbose = verbose)
      stats::setNames(lapply(found, function(ids) {
        if (is.null(ids)) return(NULL)
        lineages <- lapply(ids, function(id) .source_cache_get(paste0("src_ncbi_lin_", sub("^ncbi:", "", id))))
        data.frame(
          id = ids,
          name = vapply(lineages, function(l) if (is.null(l)) NA_character_ else utils::tail(l, 1L), character(1)),
          synonym = rep(FALSE, length(ids)),
          stringsAsFactors = FALSE
        )
      }), search_names)
    }
  )
}

# Resolves unique, normalized names in an external source. Returns one
# record per name, with the fields used by taxo_resolve().
.resolve_external <- function(names, source, within_clade, verbose, progress,
                              failed, fuzzy = FALSE, max_distance = 2) {
  is_id <- grepl(.source_id_pattern(source), names)
  search_names <- names[!is_id]

  candidates_by_name <- .source_candidates(source, search_names, verbose)

  progress_id <- NULL
  if (progress && length(names) > 0L) {
    progress_id <- cli::cli_progress_bar("Resolving taxa", total = length(names))
  }
  records <- lapply(seq_along(names), function(k) {
    name <- names[[k]]
    record <- if (is_id[[k]]) {
      .resolve_external_id(name, source, verbose, failed)
    } else {
      .resolve_external_name(name, candidates_by_name[[name]], source,
                             within_clade, verbose, failed)
    }
    if (progress) cli::cli_progress_update(id = progress_id)
    record
  })
  if (progress && length(names) > 0L) cli::cli_progress_done(id = progress_id)

  # Names the source does not know are matched approximately, and the matches
  # recorded.
  if (fuzzy) {
    # Only names the source does not know at all: a name that was found but
    # lies outside `within` is not a misspelling.
    known <- vapply(names, function(name) {
      found <- candidates_by_name[[name]]
      !is.null(found) && nrow(found) > 0L
    }, logical(1))
    pending <- which(!is_id & !known & vapply(records, function(r) identical(r$status, "unresolved"), logical(1)))
    matches <- data.frame(
      key = character(), matched = character(), distance = numeric(), stringsAsFactors = FALSE
    )
    if (length(pending) > 0L) {
      found <- .fuzzy_candidates(source, names[pending], max_distance, verbose = verbose)
      for (k in pending) {
        candidates <- found[[names[[k]]]]
        if (is.null(candidates) || nrow(candidates) == 0L) next
        # The closest names only; ties stay ambiguous.
        candidates <- candidates[candidates$distance == min(candidates$distance), , drop = FALSE]
        record <- .resolve_external_name(
          names[[k]], candidates[, c("id", "name", "synonym")], source, within_clade, verbose, failed
        )
        if (!record$status %in% c("resolved", "ambiguous")) next
        records[[k]] <- record
        row <- match(record$id, candidates$id)
        matches[nrow(matches) + 1L, ] <- list(names[[k]], candidates$name[[row]], candidates$distance[[row]])
        if (verbose) {
          cli::cli_alert_info(
            "Matched {.val {names[[k]]}} approximately to {.val {candidates$name[[row]]}}."
          )
        }
      }
    }
    attr(records, "fuzzy") <- matches
  }
  records
}

.resolve_external_id <- function(input, source, verbose, failed) {
  id <- if (startsWith(input, paste0(source, ":"))) input else paste0(source, ":", input)
  lineage <- .source_lineage(source, id, verbose = verbose)
  if (is.null(lineage)) return(failed(input, "retrieval_error"))
  name <- utils::tail(lineage, 1L)
  list(
    input = input,
    resolved_name = name,
    id = id,
    status = "resolved",
    n_candidates = 1L,
    lineage_depth = length(lineage),
    lineage = as.character(lineage),
    candidates = data.frame(id = id, name = name, stringsAsFactors = FALSE),
    ranks = attr(lineage, "ranks", exact = TRUE)
  )
}

.resolve_external_name <- function(input, candidates, source, within_clade,
                                   verbose, failed) {
  if (is.null(candidates)) return(failed(input, "retrieval_error"))
  # NCBI candidates have no name when their lineage could not be retrieved.
  named <- !is.na(candidates$name)
  if (nrow(candidates) > 0L && !any(named)) return(failed(input, "retrieval_error"))
  candidates <- candidates[named, , drop = FALSE]
  if (nrow(candidates) == 0L) return(failed(input, "unresolved"))

  # Exact matches of the queried name take precedence over matches through
  # synonyms or other names, as the lineage match does for The Taxonomicon.
  exact <- tolower(candidates$name) == tolower(input)
  if (any(exact)) candidates <- candidates[exact, , drop = FALSE]
  # NCBI returns identifiers in no particular order; lower (older)
  # identifiers come first, which is deterministic and usually puts the
  # best-known taxon first.
  if (identical(source, "ncbi")) {
    candidates <- candidates[order(as.numeric(sub("^ncbi:", "", candidates$id))), , drop = FALSE]
  }
  candidates <- candidates[order(candidates$synonym), , drop = FALSE]

  needs_all <- !is.null(within_clade) || nrow(candidates) > 1L
  lineages <- vector("list", nrow(candidates))
  for (i in seq_len(nrow(candidates))) {
    if (needs_all || i == 1L) {
      # `[<-` with list() keeps NULL (a failed retrieval) as an element.
      lineages[i] <- list(.source_lineage(source, candidates$id[[i]], verbose = verbose))
    }
  }
  if (nrow(candidates) > 1L) {
    keep <- .outermost_candidates(lineages)
    candidates <- candidates[keep, , drop = FALSE]
    lineages <- lineages[keep]
  }
  if (!is.null(within_clade)) {
    retrieved <- !vapply(lineages, is.null, logical(1))
    if (!any(retrieved)) {
      return(failed(input, "retrieval_error", candidates[, c("id", "name")]))
    }
    inside <- retrieved & vapply(lineages, function(lineage) {
      !is.null(lineage) && within_clade %in% tolower(lineage)
    }, logical(1))
    if (!any(inside)) return(failed(input, "unresolved"))
    candidates <- candidates[inside, , drop = FALSE]
    lineages <- lineages[inside]
  }
  lineage <- lineages[[1L]]
  if (is.null(lineage)) {
    return(failed(input, "retrieval_error", candidates[, c("id", "name")]))
  }
  n <- nrow(candidates)
  candidates <- candidates[, c("id", "name"), drop = FALSE]
  rownames(candidates) <- NULL
  list(
    input = input,
    resolved_name = utils::tail(lineage, 1L),
    id = candidates$id[[1L]],
    status = if (n > 1L) "ambiguous" else "resolved",
    n_candidates = n,
    lineage_depth = length(lineage),
    lineage = as.character(lineage),
    candidates = candidates,
    ranks = attr(lineage, "ranks", exact = TRUE)
  )
}

# Candidates nested in another candidate of the same name, such as the
# nominotypical subgenus Mus (Mus) inside the genus Mus, are not homonyms:
# only the outermost is kept. A candidate is dropped when the lineage of
# another candidate is a proper prefix of its own. Candidates without a
# lineage are kept.
.outermost_candidates <- function(lineages) {
  n <- length(lineages)
  vapply(seq_len(n), function(i) {
    li <- lineages[[i]]
    if (is.null(li)) return(TRUE)
    !any(vapply(seq_len(n), function(j) {
      lj <- lineages[[j]]
      j != i && !is.null(lj) && length(lj) < length(li) &&
        identical(as.character(li[seq_along(lj)]), as.character(lj))
    }, logical(1)))
  }, logical(1))
}

.source_metadata <- function(source) {
  switch(source,
    taxonomicon = list(name = "The Taxonomicon", url = "http://taxonomicon.taxonomy.nl"),
    ott = .ott_about(),
    ncbi = if (.taxdump_active()) {
      .taxdump_about()
    } else {
      list(name = "NCBI Taxonomy", url = "https://www.ncbi.nlm.nih.gov/taxonomy")
    },
    gbif = .gbif_about(),
    col = .col_about(),
    worms = list(
      name = "World Register of Marine Species (WoRMS)",
      url = "https://www.marinespecies.org"
    ),
    itis = list(
      name = "Integrated Taxonomic Information System (ITIS)",
      url = "https://www.itis.gov"
    ),
    inat = list(name = "iNaturalist Taxonomy", url = "https://www.inaturalist.org/taxa"),
    pbdb = list(name = "The Paleobiology Database", url = "https://paleobiodb.org"),
    gtdb = list(name = "Genome Taxonomy Database (GTDB)", url = "https://gtdb.ecogenomic.org"),
    irmng = list(
      name = "Interim Register of Marine and Nonmarine Genera (IRMNG)",
      url = "https://www.irmng.org"
    ),
    bold = list(name = "Barcode of Life Data System (BOLD)", url = "https://boldsystems.org"),
    wikidata = list(name = "Wikidata", url = "https://www.wikidata.org")
  )
}

# -- Comparison of sources -------------------------------------------------

#' Compare taxonomic distances across sources
#'
#' Resolves the same taxa in several taxonomic sources and compares the
#' resulting classifications: the depth of every lineage in each source and
#' the agreement between the distance matrices, measured by rank correlation
#' and a Mantel permutation test. This shows how much an analysis depends on
#' the classification it is based on.
#'
#' @param taxa A character vector of taxon names (identifiers are specific to
#'   one source and are not accepted).
#' @param sources Character vector of at least two source identifiers; see
#'   [taxo_sources()].
#' @param metric Distance metric; see [taxo_distance()].
#' @param ambiguity How ambiguous names are handled in each source; see
#'   [taxo_resolve()]. Defaults to `"first"`, so ambiguity is reported in the
#'   result rather than as warnings.
#' @param within Optional clade restricting the candidates, either one name
#'   used for every source or a named character vector with one name per
#'   source (clade names differ between sources, e.g. `"Animalia"` and
#'   `"Metazoa"`).
#' @param permutations Number of permutations of the Mantel test; `0` skips
#'   the test.
#' @param verbose,progress Passed to [taxo_resolve()].
#'
#' @return An object of class `taxodist_source_comparison`, a list with:
#' \describe{
#'   \item{`resolutions`}{Named list of `taxodist_resolution` objects.}
#'   \item{`matrices`}{Named list of distance matrices restricted to the taxa
#'     resolved in every source (`shared`).}
#'   \item{`shared`}{The taxa resolved in every source.}
#'   \item{`taxa`}{Data frame with one row per input and, for every source,
#'     its status, resolved identifier, and lineage depth.}
#'   \item{`agreement`}{Data frame with one row per pair of sources: the
#'     number of taxa, the Spearman correlation between their distances, and
#'     the Mantel permutation p-value (`NA` when not computed).}
#'   \item{`metric`, `permutations`}{The settings used.}
#' }
#'
#' @details
#' The Mantel test permutes the taxa of one matrix and reports the
#' proportion of permutations whose correlation is at least the observed
#' one, counting the observed arrangement, i.e. `(1 + count) / (1 +
#' permutations)`. Lineage depths are not comparable across sources in
#' absolute terms, since each classification resolves different parts of the
#' tree of life to different degrees; correlations of distances are.
#'
#' @seealso [taxo_sources()], [taxo_resolve()]
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' cmp <- compare_sources(
#'   c("Homo", "Pan", "Mus", "Gallus", "Danio", "Drosophila"),
#'   sources = c("taxonomicon", "ott", "ncbi")
#' )
#' cmp
#' }
compare_sources <- function(taxa,
                            sources = c("taxonomicon", "ott", "ncbi"),
                            metric = "reciprocal",
                            ambiguity = "first",
                            within = NULL,
                            permutations = 999L,
                            verbose = FALSE,
                            progress = TRUE) {
  metric <- .match_metric(metric)
  if (!is.character(sources) || length(sources) < 2L || anyNA(sources) ||
      anyDuplicated(sources)) {
    cli::cli_abort("{.arg sources} must name at least two different sources.")
  }
  for (source in sources) .match_source(source)
  if (!is.character(taxa) || length(taxa) < 3L) {
    cli::cli_abort("{.arg taxa} must be a character vector of at least three names.")
  }
  if (!is.numeric(permutations) || length(permutations) != 1L ||
      is.na(permutations) || permutations < 0) {
    cli::cli_abort("{.arg permutations} must be a single non-negative number.")
  }
  permutations <- as.integer(permutations)
  within_for <- function(source) {
    if (is.null(within)) return(NULL)
    if (!is.null(names(within))) {
      if (!source %in% names(within)) return(NULL)
      return(unname(within[[source]]))
    }
    if (length(within) != 1L) {
      cli::cli_abort("{.arg within} must be one clade name or a vector named by source.")
    }
    within
  }

  resolutions <- stats::setNames(lapply(sources, function(source) {
    taxo_resolve(
      taxa, ambiguity = ambiguity, verbose = verbose, progress = progress,
      within = within_for(source), source = source
    )
  }), sources)

  usable <- function(res) res$status %in% c("resolved", "ambiguous")
  shared_rows <- Reduce(`&`, lapply(resolutions, usable))
  # Identical inputs are compared once.
  keep <- shared_rows & !duplicated(taxa)
  shared <- taxa[keep]

  matrices <- lapply(resolutions, function(res) {
    sub <- res[keep, , drop = FALSE]
    distance_matrix(sub, progress = FALSE, metric = metric)
  })

  taxa_table <- data.frame(input = taxa, stringsAsFactors = FALSE)
  for (source in sources) {
    res <- resolutions[[source]]
    taxa_table[[paste0("status_", source)]] <- res$status
    taxa_table[[paste0("id_", source)]] <- res$id
    taxa_table[[paste0("depth_", source)]] <- res$lineage_depth
  }

  pairs <- utils::combn(sources, 2L, simplify = FALSE)
  agreement <- do.call(rbind, lapply(pairs, function(pair) {
    a <- matrices[[pair[[1L]]]]
    b <- matrices[[pair[[2L]]]]
    stats <- .mantel(a, b, permutations)
    data.frame(
      source_a = pair[[1L]],
      source_b = pair[[2L]],
      n_taxa = length(shared),
      spearman = stats$r,
      p_value = stats$p,
      stringsAsFactors = FALSE
    )
  }))

  structure(
    list(
      resolutions = resolutions,
      matrices = matrices,
      shared = shared,
      taxa = taxa_table,
      agreement = agreement,
      metric = metric,
      permutations = permutations
    ),
    class = "taxodist_source_comparison"
  )
}

# Spearman Mantel statistic between two `dist` objects over the same taxa,
# with a one-sided permutation p-value. Pairs with a non-finite distance in
# either matrix are excluded.
.mantel <- function(a, b, permutations) {
  x <- as.vector(a)
  y <- as.vector(b)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) return(list(r = NA_real_, p = NA_real_))
  r <- suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
  if (is.na(r) || permutations == 0L) return(list(r = r, p = NA_real_))
  mb <- as.matrix(b)
  n <- nrow(mb)
  lower <- lower.tri(mb)
  count <- 0L
  for (k in seq_len(permutations)) {
    perm <- sample.int(n)
    yp <- mb[perm, perm][lower]
    okp <- is.finite(x) & is.finite(yp)
    rp <- suppressWarnings(stats::cor(x[okp], yp[okp], method = "spearman"))
    if (!is.na(rp) && rp >= r) count <- count + 1L
  }
  list(r = r, p = (1 + count) / (1 + permutations))
}

#' Print a comparison of taxonomic sources
#'
#' @param x A `taxodist_source_comparison` returned by [compare_sources()].
#' @param ... Additional arguments (currently ignored).
#'
#' @return Invisibly returns `x`.
#' @export
print.taxodist_source_comparison <- function(x, ...) {
  sources <- names(x$resolutions)
  cli::cli_h2("Comparison of taxonomic sources")
  cli::cli_bullets(c(
    "*" = "Sources: {.val {sources}}",
    "*" = "Metric: {.val {x$metric}}",
    "*" = "Taxa resolved in every source: {length(x$shared)} of {nrow(x$taxa)}"
  ))
  depth_cols <- paste0("depth_", sources)
  medians <- vapply(depth_cols, function(col) {
    stats::median(x$taxa[[col]], na.rm = TRUE)
  }, numeric(1))
  cli::cli_text("Median lineage depth: {paste0(sources, ' ', medians, collapse = ', ')}")
  cli::cli_text("")
  out <- x$agreement
  out$spearman <- round(out$spearman, 3)
  print.data.frame(out, row.names = FALSE)
  invisible(x)
}
