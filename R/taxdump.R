# Offline NCBI Taxonomy from a taxdump (nodes.dmp, names.dmp, merged.dmp).
#
# When the option `taxodist.ncbi_taxdump` or the environment variable
# TAXODIST_NCBI_TAXDUMP names a taxdump, source = "ncbi" is answered from it
# instead of the NCBI E-utilities: no network, no rate limit, and lineages
# identical to the online ones (they start at "cellular organisms").
#
# The complete taxdump has millions of names. They are kept in C, in one
# block of bytes sorted by name (src/dmp.c), and only the names that are
# returned become R strings. Names with non-ASCII characters, which are very
# few, are kept here, so that their case is folded as R does.

.taxdump_cache <- new.env(parent = emptyenv())

# Name classes that are not names of taxa.
.taxdump_ignored_classes <- c("authority", "type material")

# The taxdump set by the environment variable, shared by the three
# implementations, or by the option; "" when none is set.
.taxdump_path <- function() {
  path <- Sys.getenv("TAXODIST_NCBI_TAXDUMP", "")
  if (!nzchar(path)) path <- getOption("taxodist.ncbi_taxdump", "")
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    cli::cli_abort(
      "{.code taxodist.ncbi_taxdump} (or {.envvar TAXODIST_NCBI_TAXDUMP}) must be one path."
    )
  }
  path
}

.taxdump_active <- function() nzchar(.taxdump_path())

# Directory with the .dmp files: the given directory, or the temporary
# directory where an archive (taxdump.tar.gz or taxdump.zip) was extracted.
.taxdump_files <- function(path) {
  needed <- c("nodes.dmp", "names.dmp")
  wanted <- c(needed, "merged.dmp")
  if (dir.exists(path)) {
    dir <- path
  } else if (file.exists(path) && grepl("\\.(tar\\.gz|tgz|zip)$", path, ignore.case = TRUE)) {
    dir <- tempfile("taxdump")
    dir.create(dir)
    if (grepl("\\.zip$", path, ignore.case = TRUE)) {
      suppressWarnings(utils::unzip(path, files = wanted, exdir = dir))
    } else {
      suppressWarnings(utils::untar(path, files = wanted, exdir = dir))
    }
  } else {
    cli::cli_abort("The NCBI taxdump {.path {path}} is not a directory or an archive.")
  }
  if (!all(file.exists(file.path(dir, needed)))) {
    cli::cli_abort("The NCBI taxdump {.path {path}} has no {.file nodes.dmp} and {.file names.dmp}.")
  }
  dir
}

# One .dmp file (fields separated by "\t|\t"), read in C. `spec` has a code per
# field: 0 skips it, 1 reads an integer, 2 a string. The result lists the
# columns in order.
.read_dmp <- function(file, spec) {
  .Call(taxodist_dmp_read, file, as.integer(spec))
}

# Row of every identifier in the index, NA when it is not a taxon of the dump.
.taxdump_rows <- function(index, ids) {
  inside <- ids >= 1L & ids <= length(index$position)
  rows <- rep(NA_integer_, length(ids))
  rows[inside] <- index$position[ids[inside]]
  rows[!is.na(rows) & rows == 0L] <- NA_integer_
  rows
}

# Reads the taxdump into the index used to resolve names and lineages.
.taxdump_load <- function(path) {
  dir <- .taxdump_files(path)
  on.exit(if (!identical(dir, path)) unlink(dir, recursive = TRUE), add = TRUE)

  nodes <- stats::setNames(.read_dmp(file.path(dir, "nodes.dmp"), c(1L, 1L, 2L)),
                           c("id", "parent", "rank"))
  names <- stats::setNames(
    .Call(taxodist_dmp_names, file.path(dir, "names.dmp"), .taxdump_ignored_classes),
    c("id", "scientific", "off", "block", "wide_id", "wide_scientific", "wide_off")
  )
  if (length(nodes$id) == 0L || length(names$id) + length(names$wide_id) == 0L) {
    cli::cli_abort("The NCBI taxdump {.path {path}} is empty or not in the dump format.")
  }

  # Row of every taxon, by identifier (the largest is a few million).
  position <- integer(max(nodes$id))
  position[nodes$id] <- seq_along(nodes$id)
  index <- list(
    id = nodes$id, parent = nodes$parent, rank = nodes$rank, position = position,
    block = names$block, off = names$off, name_id = names$id,
    name_scientific = names$scientific == 1L
  )

  # Scientific name of every taxon: its offset in the block, or its text when
  # it has a non-ASCII character.
  sci_off <- rep(NA_integer_, length(nodes$id))
  rows <- .taxdump_rows(index, names$id)
  take <- index$name_scientific & !is.na(rows)
  sci_off[rows[take]] <- names$off[take]
  wide_name <- .Call(taxodist_block_strings, names$block, names$wide_off)
  sci_wide <- rep(NA_character_, length(nodes$id))
  wide_rows <- .taxdump_rows(index, names$wide_id)
  take <- names$wide_scientific == 1L & !is.na(wide_rows)
  sci_wide[wide_rows[take]] <- wide_name[take]

  merged_file <- file.path(dir, "merged.dmp")
  merged <- if (file.exists(merged_file)) {
    stats::setNames(.read_dmp(merged_file, c(1L, 1L)), c("old", "new"))
  } else {
    list(old = integer(), new = integer())
  }
  c(index, list(
    sci_off = sci_off, sci_wide = sci_wide,
    wide_key = tolower(wide_name), wide_id = names$wide_id,
    wide_scientific = names$wide_scientific == 1L,
    merged_old = merged$old, merged_new = merged$new,
    date = format(file.mtime(file.path(dir, "nodes.dmp")), "%Y-%m-%d")
  ))
}

# The index of the taxdump in use (only called when one is set), loaded once
# per file version.
.taxdump_index <- function() {
  path <- .taxdump_path()
  # The modification time of a directory does not change when a file in it is
  # rewritten, so the files of the dump are the ones looked at.
  watched <- if (dir.exists(path)) file.path(path, c("nodes.dmp", "names.dmp", "merged.dmp")) else path
  info <- file.info(watched)
  key <- paste(normalizePath(path, mustWork = FALSE), paste(info$mtime, info$size, collapse = " "))
  if (!identical(.taxdump_cache$key, key)) {
    cli::cli_alert_info("Reading the NCBI taxdump {.path {path}}...")
    index <- .taxdump_load(path)
    .taxdump_cache$index <- index
    .taxdump_cache$key <- key
  }
  .taxdump_cache$index
}

# Scientific names of the taxa in `rows`.
.taxdump_names <- function(index, rows) {
  out <- .Call(taxodist_block_strings, index$block, index$sci_off[rows])
  missing <- is.na(out)
  out[missing] <- index$sci_wide[rows[missing]]
  out
}

# Candidates of every name: the taxa whose scientific name is the name
# (case-insensitively), or, when there are none, those with any other name
# (synonyms, common names...), as the E-utilities do; at most fifty, the lowest
# identifiers. A data frame per name, in the form of the other sources.
.taxdump_candidates <- function(names) {
  index <- .taxdump_index()
  query <- tolower(enc2utf8(names))
  ascii <- !is.na(iconv(query, "UTF-8", "ASCII"))
  found <- .Call(taxodist_find_names, index$block, index$off, ifelse(ascii, query, ""))
  lapply(seq_along(names), function(i) {
    if (ascii[[i]]) {
      rows <- if (is.na(found[[1L]][[i]])) integer() else found[[1L]][[i]]:found[[2L]][[i]]
      ids <- index$name_id[rows]
      scientific <- index$name_scientific[rows]
    } else {
      rows <- which(index$wide_key == query[[i]])
      ids <- index$wide_id[rows]
      scientific <- index$wide_scientific[rows]
    }
    if (any(scientific)) ids <- ids[scientific]
    ids <- sort(unique(ids))
    ids <- utils::head(ids[!is.na(.taxdump_rows(index, ids))], 50L)
    data.frame(
      id = paste0("ncbi:", ids, recycle0 = TRUE),
      name = .taxdump_names(index, .taxdump_rows(index, ids)),
      synonym = rep(FALSE, length(ids)),
      stringsAsFactors = FALSE
    )
  })
}

# Misspelled names, offline: the taxa whose scientific name is within
# `max_distance` edits of the name (ignoring case), among those that start with
# the same letter and whose length is close. The lowercase names of all taxa
# are kept after the first use (a few hundred MB for the full dump).
.taxdump_fuzzy <- function(names, max_distance) {
  index <- .taxdump_index()
  if (!identical(.taxdump_cache$lower_key, .taxdump_cache$key)) {
    .taxdump_cache$lower <- tolower(.taxdump_names(index, seq_along(index$id)))
    .taxdump_cache$lower_size <- nchar(.taxdump_cache$lower)
    .taxdump_cache$lower_key <- .taxdump_cache$key
  }
  lower <- .taxdump_cache$lower
  first <- substr(lower, 1L, 1L)
  size <- .taxdump_cache$lower_size
  lapply(names, function(name) {
    query <- tolower(name)
    pool <- which(first == substr(query, 1L, 1L) & abs(size - nchar(query)) <= max_distance)
    distance <- as.numeric(utils::adist(query, lower[pool]))
    rows <- pool[distance <= max_distance]
    ids <- paste0("ncbi:", index$id[rows], recycle0 = TRUE)
    data.frame(
      id = ids, name = .taxdump_names(index, rows),
      synonym = rep(FALSE, length(rows)), stringsAsFactors = FALSE
    )
  })
}

# Row of an identifier; merged identifiers answer with the taxon they were
# merged into. NA when unknown.
.taxdump_row <- function(index, number) {
  number <- suppressWarnings(as.integer(number))
  if (is.na(number)) return(NA_integer_)
  merged <- match(number, index$merged_old)
  if (!is.na(merged)) number <- index$merged_new[[merged]]
  .taxdump_rows(index, number)
}

# Lineage of an identifier, from "cellular organisms" (the root is not part
# of the lineages of the E-utilities either) to the taxon; NULL when unknown.
.taxdump_lineage <- function(id) {
  index <- .taxdump_index()
  row <- .taxdump_row(index, sub("^ncbi:", "", id))
  if (is.na(row)) return(NULL)
  rows <- row
  # The walk ends at the root (its own parent). A chain that does not reach it
  # (a cycle, or a parent that is not in the dump) is not a lineage.
  while (index$id[[row]] != 1L) {
    if (length(rows) >= 256L) return(NULL)
    row <- .taxdump_rows(index, index$parent[[row]])
    if (is.na(row)) return(NULL)
    rows <- c(rows, row)
  }
  rows <- rev(rows)
  if (length(rows) > 1L) rows <- rows[-1L]
  .lineage_with_ranks(.taxdump_names(index, rows), index$rank[rows])
}

.taxdump_about <- function() {
  index <- .taxdump_index()
  list(
    name = paste0("NCBI Taxonomy (taxdump ", index$date, ")"),
    url = "https://www.ncbi.nlm.nih.gov/taxonomy"
  )
}
