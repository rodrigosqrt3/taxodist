#' Clean scientific names before resolving them
#'
#' Field data, spreadsheets and old checklists write names with more than
#' the name: authorship (`Quercus robur L.`), years (`Panthera leo (Linnaeus,
#' 1758)`), open nomenclature (`Carex sp.`, `Rana cf. temporaria`), rank
#' markers (`Salix alba var. vitellina`), hybrid signs, underscores
#' (`Homo_sapiens`) and wrong capitalisation. The taxonomic sources match a
#' clean name, so `taxo_clean_names()` reduces each name to the part they can
#' resolve, and says what it changed. It works offline, in plain text, and
#' does not check that the name exists.
#'
#' @param x A character vector of names. `NA` and blank values give `NA`.
#' @param level What to keep: `"species"` (default) is the genus and the
#'   specific epithet (`Panthera leo`); `"genus"` only the genus;
#'   `"infraspecific"` also keeps a subspecies, variety or form
#'   (`Salix alba vitellina`, without the rank marker).
#'
#' @details Names in open nomenclature (`sp.`, `spp.`, `indet.`), and names
#'   that have only a genus, are reduced to the genus. Qualifiers (`cf.`,
#'   `aff.`, `nr.`, `?`) are dropped and the name is kept. A hybrid sign
#'   before the genus or between the epithets is dropped. Anything after the
#'   epithets that is not an epithet, such as an author, a year, or a
#'   parenthesised subgenus or author, is dropped. Markdown emphasis (`*`) is
#'   removed. A name with an abbreviated genus (`H. sapiens`) cannot be
#'   expanded and gives `NA`. A second word with a capital letter is read as
#'   authorship (`Carex Linnaeus` gives `Carex`, and so does `Homo Sapiens`;
#'   the `note` says "authorship removed").
#'
#' @return A data frame with one row per name: `input`, `name` (the clean
#'   name), `rank` (`"genus"`, `"species"`, `"infraspecific"` or `NA`),
#'   `changed` (whether `name` differs from `input`) and `note` (what was
#'   done, separated by `"; "`; empty when nothing was).
#'
#' @examples
#' taxo_clean_names(c(
#'   "Panthera leo (Linnaeus, 1758)", "Quercus robur L.", "Carex sp.",
#'   "Rana cf. temporaria", "homo_sapiens", "Salix alba var. vitellina"
#' ))
#' taxo_clean_names("Salix alba var. vitellina", level = "infraspecific")
#' @export
taxo_clean_names <- function(x, level = c("species", "genus", "infraspecific")) {
  level <- match.arg(level)
  if (!is.character(x)) {
    cli::cli_abort("{.arg x} must be a character vector.")
  }
  cleaned <- lapply(x, .clean_one, level = level)
  data.frame(
    input = x,
    name = vapply(cleaned, `[[`, "", "name"),
    rank = vapply(cleaned, `[[`, "", "rank"),
    changed = vapply(seq_along(x), function(i) {
      !is.na(x[[i]]) && !identical(cleaned[[i]]$name, x[[i]])
    }, logical(1)),
    note = vapply(cleaned, function(item) paste(item$notes, collapse = "; "), ""),
    stringsAsFactors = FALSE
  )
}

# Words that are not epithets: rank markers, and the connectors and particles
# of authorship ("ex", "in", "de", "van"...).
.rank_markers <- c("subsp", "ssp", "var", "subvar", "f", "fo", "forma", "nothosubsp", "morph")
.author_words <- c("et", "ex", "in", "and", "de", "der", "den", "van", "von", "du", "le",
                   "la", "del", "di", "da", "dos", "d'")

# White space: the ASCII set, the no-break space, and the typographic spaces.
.clean_space <- "[\\s\u00a0\u2000-\u200a\u0085]+"

.clean_one <- function(x, level) {
  empty <- list(name = NA_character_, rank = NA_character_, notes = "empty")
  if (is.na(x)) return(empty)
  x <- enc2utf8(x)
  if (!nzchar(gsub(.clean_space, "", x, perl = TRUE))) return(empty)
  notes <- character()
  s <- x
  if (grepl("_", s, fixed = TRUE)) {
    s <- gsub("_", " ", s, fixed = TRUE)
    notes <- c(notes, "underscores replaced")
  }
  if (grepl("*", s, fixed = TRUE)) {
    s <- gsub("*", " ", s, fixed = TRUE)
    notes <- c(notes, "markup removed")
  }
  if (grepl("[A-Z]{2}", s) && identical(s, toupper(s))) {
    s <- tolower(s)
    notes <- c(notes, "case fixed")
  }
  # A name that starts with a bracket has no genus to keep.
  if (grepl(paste0("^(?:", .clean_space, ")?[(\\[]"), s, perl = TRUE)) {
    return(c(empty[1:2], list(notes = c(notes, "no genus"))))
  }
  bracketed <- "[(\\[][^)\\]]*[)\\]]"
  if (grepl(bracketed, s, perl = TRUE)) {
    s <- gsub(bracketed, " ", s, perl = TRUE)
    notes <- c(notes, "parenthesised text removed")
  }
  if (grepl("?", s, fixed = TRUE)) {
    s <- gsub("?", " ", s, fixed = TRUE)
    notes <- c(notes, "qualifier removed")
  }
  tokens <- strsplit(gsub(paste0("^", .clean_space), "", s, perl = TRUE), .clean_space, perl = TRUE)[[1]]
  tokens <- tokens[nzchar(tokens)]
  # Commas and semicolons that separate the name from its authorship.
  tokens <- sub("[,;]+$", "", tokens)
  tokens <- tokens[nzchar(tokens)]
  if (length(tokens) == 0L) return(empty)

  if (startsWith(tokens[[1]], "\u00d7")) {
    tokens[[1]] <- sub("^\u00d7", "", tokens[[1]])
    tokens <- tokens[nzchar(tokens)]
    notes <- c(notes, "hybrid sign removed")
  } else if (length(tokens) > 1L && tokens[[1]] %in% c("x", "X")) {
    tokens <- tokens[-1L]
    notes <- c(notes, "hybrid sign removed")
  }
  qualifier <- tolower(tokens) %in% c("cf", "cf.", "aff", "aff.", "nr", "nr.", "\u00d7") |
    (seq_along(tokens) > 1L & tokens %in% c("x", "X"))
  if (any(qualifier)) {
    hybrid <- tokens[qualifier] %in% c("x", "X", "\u00d7")
    notes <- c(notes, if (any(!hybrid)) "qualifier removed", if (any(hybrid)) "hybrid sign removed")
    tokens <- tokens[!qualifier]
  }
  # An abbreviated genus ("H. sapiens") cannot be expanded.
  if (length(tokens) > 1L && grepl("^\\p{L}\\.?$", tokens[[1]], perl = TRUE)) {
    return(c(empty[1:2], list(notes = c(notes, "abbreviated genus"))))
  }
  genus <- if (length(tokens)) gsub("[^\\p{L}-]", "", tokens[[1]], perl = TRUE) else ""
  if (!nzchar(genus) || tolower(genus) %in% c("x", "sp", "spp", "indet")) {
    return(c(empty[1:2], list(notes = c(notes, "no genus"))))
  }
  clean_genus <- paste0(toupper(substr(genus, 1L, 1L)), tolower(substring(genus, 2L)))
  if (!identical(clean_genus, tokens[[1]])) notes <- c(notes, "case fixed")

  rest <- tokens[-1L]
  open <- length(rest) > 0L && grepl("^(sp|spp|indet|gen)(\\.|[0-9]|$)", rest[[1]])
  is_epithet <- function(token) grepl("^[a-z][a-z-]*$", token) && !(token %in% .author_words)
  epithet <- NULL
  infra <- NULL
  if (open) {
    notes <- c(notes, "open nomenclature: genus only")
    rest <- character()
  } else if (length(rest) > 0L && is_epithet(rest[[1]])) {
    epithet <- rest[[1]]
    rest <- rest[-1L]
    # Infraspecific part: "var. x", "subsp. x", or a trinomial.
    while (length(rest) > 0L) {
      marker <- sub("\\.$", "", rest[[1]]) %in% .rank_markers
      candidate <- if (marker) rest[-1L] else rest
      if (length(candidate) == 0L || !is_epithet(candidate[[1]]) ||
          sub("\\.$", "", candidate[[1]]) %in% .rank_markers) break
      infra <- c(infra, candidate[[1]])
      rest <- candidate[-1L]
    }
    if (length(infra) > 0L && level != "infraspecific") {
      notes <- c(notes, "infraspecific part dropped")
    }
    if (length(rest) > 0L) notes <- c(notes, "authorship removed")
  } else if (length(rest) > 0L) {
    notes <- c(notes, "authorship removed")
  }

  if (level == "genus" || is.null(epithet)) {
    if (level != "genus" && !open && is.null(epithet)) notes <- c(notes, "genus only")
    if (level == "genus" && !is.null(epithet)) notes <- c(notes, "reduced to the genus")
    return(list(name = clean_genus, rank = "genus", notes = unique(notes)))
  }
  parts <- c(clean_genus, epithet)
  rank <- "species"
  if (level == "infraspecific" && length(infra) > 0L) {
    parts <- c(parts, infra)
    rank <- "infraspecific"
  }
  list(name = paste(parts, collapse = " "), rank = rank, notes = unique(notes))
}
