# Records real responses of the approximate-matching services as fixtures of
# the tests of `fuzzy = TRUE` (shared by the R, Python, and Julia
# implementations), with the exact searches and lineages that go with them.
# Files that already exist are kept, except the approximate-matching ones.
# Run from the package root with network access:
#   Rscript tools/record_fuzzy_fixtures.R
#
# Files written to tests/testthat/fixtures/sources/:
#   gbif_match_<name>.json          GET /species/match
#   worms_matchnames_<name>.json    GET AphiaRecordsByMatchNames
#   irmng_matchnames_<name>.json    GET AphiaRecordsByMatchNames
#   ott_match_names_approx.json     POST /tnrs/match_names, approximate
# and, if missing, the files of tools/record_source_fixtures.R that the
# resolutions use.

pkgload::load_all(".", quiet = TRUE)
options(taxodist.min_interval = 0.5)
out <- file.path("tests", "testthat", "fixtures", "sources")
slug <- function(x) gsub("[^a-z0-9]+", "_", tolower(utils::URLdecode(x)))
value <- function(url, key) sub(paste0(".*[?&]", key, "=([^&]*).*"), "\\1", url)
ns <- asNamespace("taxodist")
original <- get(".source_request", envir = ns)

recorder <- function(source, method, url, body = NULL) {
  res <- original(source, method, url, body)
  if (!res$status %in% c(200L, 204L)) stop("Request failed: ", url)
  put <- function(file, overwrite = FALSE) {
    path <- file.path(out, file)
    if (overwrite || !file.exists(path)) {
      writeLines(if (is.null(res$text)) character(0) else res$text, path, useBytes = TRUE)
    }
  }
  if (source == "gbif") {
    if (grepl("/species/match?", url, fixed = TRUE)) {
      put(paste0("gbif_match_", slug(value(url, "name")), ".json"), TRUE)
    } else if (grepl("/parents$", url)) {
      put(paste0("gbif_parents_", sub(".*/species/([0-9]+)/parents$", "\\1", url), ".json"))
    } else if (grepl("/species\\?", url)) {
      put(paste0("gbif_species_", slug(value(url, "name")), ".json"))
    } else if (!grepl("/dataset/", url, fixed = TRUE)) {
      put(paste0("gbif_info_", sub(".*/species/([0-9]+)$", "\\1", url), ".json"))
    }
  } else if (source %in% c("worms", "irmng")) {
    if (grepl("AphiaRecordsByMatchNames", url, fixed = TRUE)) {
      put(paste0(source, "_matchnames_", slug(value(url, "scientificnames%5B%5D")), ".json"), TRUE)
    } else if (grepl("AphiaRecordsByName", url, fixed = TRUE)) {
      put(paste0(source, "_records_", slug(sub("^.*/AphiaRecordsByName/([^?]*)\\?.*$", "\\1", url)), ".json"))
    } else {
      put(paste0(source, "_class_", sub(".*/([0-9]+)$", "\\1", url), ".json"))
    }
  } else if (source == "ott") {
    if (grepl("/tnrs/match_names$", url) && isTRUE(body$do_approximate_matching)) {
      put("ott_match_names_approx.json", TRUE)
    } else if (grepl("/taxonomy/taxon_info$", url)) {
      put(paste0("ott_taxon_info_", body$ott_id, ".json"))
    }
  }
  res
}
unlockBinding(".source_request", ns)
assign(".source_request", recorder, envir = ns)
on.exit({ assign(".source_request", original, envir = ns); lockBinding(".source_request", ns) })

clear_cache()
suppressWarnings({
  taxo_resolve(c("Homo sapiem", "Fakeosaurus inventus"), source = "gbif", fuzzy = TRUE, progress = FALSE)
  taxo_resolve(c("Delphinus delfis", "Fakeosaurus inventus"), source = "worms", fuzzy = TRUE, progress = FALSE)
  taxo_resolve(c("Tyrannosaurus rexx", "Fakeosaurus inventus"), source = "irmng", fuzzy = TRUE, progress = FALSE)
  taxo_resolve(c("Homo sapiem", "Quercus roburr", "Fakeosaurus inventus"), source = "ott", fuzzy = TRUE, progress = FALSE)
})
cat("Recorded the fuzzy fixtures in", out, "\n")