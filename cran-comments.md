## Submission

This is an update from taxodist 1.1.0 to 1.2.0. Lineages can now be retrieved
from thirteen classifications instead of three (The Taxonomicon, the Open
Tree of Life taxonomy and the NCBI Taxonomy, plus GBIF, the Catalogue of Life,
WoRMS, ITIS, iNaturalist, the Paleobiology Database, GTDB, IRMNG, BOLD and
Wikidata), and any checklist of ChecklistBank can be used through the
Catalogue of Life source. New functions clean scientific names
(`taxo_clean_names()`) and list the checklists (`taxo_checklists()`);
`taxo_resolve()` gets `clean`, `fuzzy` and `max_distance` arguments. The NCBI
Taxonomy can also be read offline from a taxdump file, and the distance
matrices are computed by a compiled kernel with identical results. The
package no longer imports httr, rvest or stringr (imports are now cli, curl,
jsonlite and xml2). See NEWS.md for details.

## Test environments

* Local: Windows 11, R 4.6.2.
* GitHub Actions: Windows, Ubuntu, and macOS with R release, oldrel, and
  oldrel-1 (to be confirmed before submission).

## R CMD check results

0 errors | 0 warnings | 0 notes expected on a machine with pandoc.

On the development machine, without pandoc, `R CMD check --as-cran` reports
only: the "Maintainer" line of the incoming checks, the missing pandoc (README
and NEWS cannot be checked) and the missing prebuilt vignette index, which are
properties of that machine.

The following NOTEs may appear in the incoming checks:

* The URL <http://taxonomicon.taxonomy.nl> may be reported as invalid. It is
  the data source of the package and is occasionally unreachable for short
  periods; it is the correct, current address.
* "Possibly misspelled words in DESCRIPTION" may list author, index and
  database names (Wu, Palmer, Warwick, Somerfield, Rees, Cranston, Schoch,
  Kulczynski, GTDB, IRMNG, BOLD, Wikidata, ChecklistBank).

## Compiled code

The package has a small C source (`src/`, plain C, no external libraries)
with the kernel that computes pairwise distances and a reader of the NCBI
taxdump files. It uses `R_alloc`/`R_Calloc` and registers its routines.

## Internet resources

This package retrieves lineage data from public web services: The Taxonomicon
(taxonomy.nl), the Open Tree of Life, NCBI E-utilities, GBIF, ChecklistBank
(Catalogue of Life), WoRMS and IRMNG (marinespecies.org, irmng.org), ITIS,
iNaturalist, the Paleobiology Database, GTDB, BOLD and Wikidata. It fails
gracefully when they cannot be reached: retrieval functions return `NULL`,
`NA`, or a `"retrieval_error"` status with an informative message instead of
an error.

* Every example that needs the network is wrapped in `\donttest{}`; those that
  need The Taxonomicon are also guarded by `@examplesIf
  taxonomicon_available()`, which sends one request with a 3 s timeout. No
  example uses `\dontrun{}`.
* Requests to each service are spaced (NCBI: at most three per second, as
  required by its usage policy; iNaturalist and Wikidata: one per second) and
  identify the package in the user agent.
* Live network tests are skipped on CRAN and CI via `skip_on_cran()` and an
  opt-in environment variable (`TAXODIST_LIVE_TESTS`). All other tests use
  saved responses and mocked requests and do not require network access.
* Vignettes use the bundled `taxobase` dataset and offline classifications;
  chunks that would access a server are not evaluated.

## File system

`save_cache()` and `load_cache()` use `tools::R_user_dir("taxodist", "cache")`
only when called without a file argument, i.e. on explicit user request.
Examples, vignettes, and tests never write to the user's home filespace; the
tests that write files use `tempdir()`. The offline taxdump reader extracts
archives to a temporary directory that it removes.

## Data source

The maintainer of The Taxonomicon was contacted to inform them of this
package and request permission. No response has been received at time
of submission.