#' Create a portable taxodist analysis bundle
#'
#' Combines an auditable taxon-resolution table, its distance matrix, the
#' distance definition, and provenance metadata in one self-contained object.
#' The bundle can be written to a language-independent JSON file with
#' [write_taxodist_bundle()].
#'
#' @param taxa A character vector accepted by [taxo_resolve()] or an existing
#'   `taxodist_resolution` object.
#' @param ambiguity,verbose,progress,within,source Passed to [taxo_resolve()]
#'   when `taxa` is a character vector.
#' @param metric Distance metric used for the stored matrix; see
#'   [taxo_distance()]. The bundle records it, so the matrix can be verified
#'   from the stored lineages (and, for `"ranked"`, the stored ranks).
#'
#' @return An object of class `taxodist_bundle` containing `schema_version`,
#'   `created_at`, `source`, `software`, `metric`, `resolution`, and `matrix`.
#'
#' @seealso [write_taxodist_bundle()], [read_taxodist_bundle()],
#'   [compare_bundles()]
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' bundle <- taxo_bundle(c("Tyrannosaurus", "Triceratops", "Homo"))
#' distance_matrix(bundle)
#' }
taxo_bundle <- function(taxa,
                        ambiguity = c("warn", "first", "error"),
                        verbose = FALSE,
                        progress = TRUE,
                        within = NULL,
                        metric = "reciprocal",
                        source = "taxonomicon") {
  ambiguity <- match.arg(ambiguity)
  metric <- .match_metric(metric)
  resolution <- if (inherits(taxa, "taxodist_resolution")) {
    taxa
  } else {
    taxo_resolve(
      taxa,
      ambiguity = ambiguity,
      verbose = verbose,
      progress = progress,
      within = within,
      source = source
    )
  }

  metric_spec <- .metric_spec(metric)
  matrix <- distance_matrix(resolution, progress = progress, metric = metric)
  created_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  package_version <- tryCatch(
    as.character(utils::packageVersion("taxodist")),
    error = function(e) NA_character_
  )
  source_name <- attr(resolution, "source", exact = TRUE)
  if (is.null(source_name) || is.na(source_name) || !nzchar(source_name)) {
    source_name <- "The Taxonomicon"
  }
  source_url <- attr(resolution, "source_url", exact = TRUE)
  if (is.null(source_url)) {
    source_url <- if (identical(source_name, "The Taxonomicon")) {
      "http://taxonomicon.taxonomy.nl"
    } else {
      NA_character_
    }
  }

  structure(
    list(
      schema_version = .bundle_schema_version,
      created_at = created_at,
      source = list(
        name = source_name,
        url = source_url,
        retrieved_at = attr(resolution, "retrieved_at", exact = TRUE)
      ),
      software = list(
        name = "taxodist",
        version = package_version,
        language = "R"
      ),
      metric = metric_spec,
      resolution = resolution,
      matrix = matrix
    ),
    class = "taxodist_bundle"
  )
}

.bundle_schema_version <- "1.1"
.supported_schema_versions <- c("1.0", "1.1")

# Portable description of each metric, as stored in bundles.
.metric_spec <- function(metric, levels = .rank_levels()) {
  spec <- switch(metric,
    reciprocal = list(
      name = "inverse_mrca_depth",
      definition = "0 for identical lineages; otherwise 1 / depth(MRCA)"
    ),
    path = list(
      name = "path_length",
      definition = paste(
        "0 for identical lineages; otherwise depth(A) + depth(B) -",
        "2 depth(MRCA)"
      )
    ),
    wu_palmer = list(
      name = "wu_palmer",
      definition = "1 - 2 depth(MRCA) / (depth(A) + depth(B))"
    ),
    ranked = list(
      name = "ranked_path_length",
      definition = paste(
        "Half the path length between the lineages reduced to the root,",
        "the nodes whose rank is one of rank_levels, and the terminal node"
      )
    )
  )
  spec$root_depth <- 1L
  spec$common_ancestor <- "continuous common lineage prefix"
  if (identical(metric, "ranked")) spec$rank_levels <- levels
  spec
}

# Metric name and rank levels from a stored metric description.
.metric_from_spec <- function(spec) {
  names_map <- c(
    inverse_mrca_depth = "reciprocal",
    path_length = "path",
    wu_palmer = "wu_palmer",
    ranked_path_length = "ranked"
  )
  name <- if (is.list(spec)) spec$name else NULL
  if (!is.character(name) || length(name) != 1L || !name %in% names(names_map)) {
    cli::cli_abort("Invalid bundle: unknown distance metric.")
  }
  metric <- unname(names_map[[name]])
  levels <- if (identical(metric, "ranked")) {
    lv <- unlist(spec$rank_levels)
    if (!is.character(lv) || length(lv) == 0L || anyNA(lv)) {
      cli::cli_abort("Invalid bundle: the ranked metric requires {.field rank_levels}.")
    }
    tolower(lv)
  } else {
    .default_rank_levels
  }
  list(metric = metric, levels = levels)
}

# Structural validation is cheap and runs whenever a bundle is used. The
# distance check recomputes the matrix from the stored lineages; it runs when
# a bundle is written or read, where integrity matters most.
.validate_taxodist_bundle <- function(bundle, check_distances = TRUE) {
  if (!inherits(bundle, "taxodist_bundle") || !is.list(bundle)) {
    cli::cli_abort("{.arg bundle} must be a {.cls taxodist_bundle} object.")
  }
  required <- c(
    "schema_version", "created_at", "source", "software", "metric",
    "resolution", "matrix"
  )
  if (!all(required %in% names(bundle))) {
    cli::cli_abort("Invalid {.cls taxodist_bundle}: required fields are missing.")
  }
  if (!is.character(bundle$schema_version) || length(bundle$schema_version) != 1L ||
      !bundle$schema_version %in% .supported_schema_versions) {
    cli::cli_abort(
      "Unsupported taxodist bundle schema: {.val {bundle$schema_version}}."
    )
  }
  metric_info <- .metric_from_spec(bundle$metric)
  if (identical(bundle$schema_version, "1.0") &&
      !identical(metric_info$metric, "reciprocal")) {
    cli::cli_abort("Invalid bundle: schema 1.0 supports only the reciprocal metric.")
  }
  if (!inherits(bundle$resolution, "taxodist_resolution")) {
    cli::cli_abort("Invalid bundle: {.field resolution} has the wrong class.")
  }
  resolution_fields <- c(
    "input", "resolved_name", "id", "status", "n_candidates",
    "lineage_depth", "lineage", "candidates"
  )
  if (!all(resolution_fields %in% names(bundle$resolution))) {
    cli::cli_abort("Invalid bundle: resolution fields are missing.")
  }
  allowed_status <- c(
    "resolved", "ambiguous", "unresolved", "retrieval_error"
  )
  if (any(!bundle$resolution$status %in% allowed_status)) {
    cli::cli_abort("Invalid bundle: unknown resolution status.")
  }
  if (anyNA(bundle$resolution$n_candidates) ||
      any(bundle$resolution$n_candidates < 0L)) {
    cli::cli_abort("Invalid bundle: candidate counts must be non-negative integers.")
  }
  for (i in seq_len(nrow(bundle$resolution))) {
    lineage <- bundle$resolution$lineage[[i]]
    candidates <- bundle$resolution$candidates[[i]]
    status <- bundle$resolution$status[[i]]
    if (!is.data.frame(candidates) ||
        !all(c("id", "name") %in% names(candidates))) {
      cli::cli_abort("Invalid bundle: malformed candidate table at row {i}.")
    }
    if (nrow(candidates) != bundle$resolution$n_candidates[[i]]) {
      cli::cli_abort("Invalid bundle: candidate count mismatch at row {i}.")
    }
    if (is.null(lineage)) {
      if (!is.na(bundle$resolution$lineage_depth[[i]])) {
        cli::cli_abort("Invalid bundle: lineage depth mismatch at row {i}.")
      }
    } else {
      if (!is.character(lineage) || anyNA(lineage) ||
          any(!nzchar(trimws(lineage)))) {
        cli::cli_abort("Invalid bundle: malformed lineage at row {i}.")
      }
      if (length(lineage) != bundle$resolution$lineage_depth[[i]]) {
        cli::cli_abort("Invalid bundle: lineage depth mismatch at row {i}.")
      }
    }
    if (status %in% c("resolved", "ambiguous")) {
      if (is.na(bundle$resolution$id[[i]]) || is.null(lineage) ||
          nrow(candidates) == 0L) {
        cli::cli_abort("Invalid bundle: incomplete resolved record at row {i}.")
      }
      if (!identical(as.character(candidates$id[[1L]]), bundle$resolution$id[[i]])) {
        cli::cli_abort("Invalid bundle: selected candidate mismatch at row {i}.")
      }
    } else {
      if (!is.na(bundle$resolution$id[[i]]) || !is.null(lineage) ||
          !is.na(bundle$resolution$resolved_name[[i]])) {
        cli::cli_abort("Invalid bundle: incomplete unresolved record at row {i}.")
      }
      if (identical(status, "unresolved") && nrow(candidates) != 0L) {
        cli::cli_abort("Invalid bundle: unresolved record has candidates at row {i}.")
      }
    }
    # Ranks of a missing lineage are ignored (and written as null).
    if ("ranks" %in% names(bundle$resolution) && !is.null(lineage)) {
      ranks <- bundle$resolution$ranks[[i]]
      valid_ranks <- !is.null(ranks) &&
        (is.character(ranks) || all(is.na(ranks))) &&
        length(ranks) == length(lineage)
      if (!valid_ranks) {
        cli::cli_abort("Invalid bundle: lineage ranks do not match the lineage at row {i}.")
      }
    }
  }
  if (!inherits(bundle$matrix, "dist")) {
    cli::cli_abort("Invalid bundle: {.field matrix} must be a {.cls dist} object.")
  }
  labels <- attr(bundle$matrix, "Labels", exact = TRUE)
  if (!identical(labels, bundle$resolution$input)) {
    cli::cli_abort(
      "Invalid bundle: matrix labels do not match the resolution inputs."
    )
  }
  if (!check_distances) {
    return(invisible(bundle))
  }
  expected_matrix <- .distance_matrix_impl(
    bundle$resolution, get_lineage,
    verbose = FALSE, progress = FALSE,
    metric = metric_info$metric, levels = metric_info$levels
  )
  if (!isTRUE(all.equal(
    as.matrix(bundle$matrix),
    as.matrix(expected_matrix),
    tolerance = sqrt(.Machine$double.eps),
    check.attributes = FALSE
  ))) {
    cli::cli_abort(
      "Invalid bundle: stored distances do not match the stored lineages."
    )
  }
  invisible(bundle)
}

.bundle_taxon_records <- function(resolution) {
  has_ranks <- "ranks" %in% names(resolution)
  lapply(seq_len(nrow(resolution)), function(i) {
    candidate_table <- resolution$candidates[[i]]
    candidates <- if (is.null(candidate_table) || nrow(candidate_table) == 0L) {
      list()
    } else {
      lapply(seq_len(nrow(candidate_table)), function(j) {
        list(
          id = candidate_table$id[[j]],
          name = candidate_table$name[[j]]
        )
      })
    }
    record <- list(
      input = resolution$input[[i]],
      resolved_name = resolution$resolved_name[[i]],
      id = resolution$id[[i]],
      status = resolution$status[[i]],
      n_candidates = resolution$n_candidates[[i]],
      lineage_depth = resolution$lineage_depth[[i]],
      lineage = if (is.null(resolution$lineage[[i]])) {
        NULL
      } else {
        I(resolution$lineage[[i]])
      },
      candidates = candidates
    )
    if (has_ranks) {
      ranks <- resolution$ranks[[i]]
      if (is.null(resolution$lineage[[i]])) ranks <- NULL
      # A list keeps NA ranks as JSON null inside the array.
      record["lineage_ranks"] <- list(
        if (is.null(ranks)) NULL else as.list(as.character(ranks))
      )
    }
    record
  })
}

.bundle_matrix_rows <- function(matrix) {
  full <- as.matrix(matrix)
  lapply(seq_len(nrow(full)), function(i) {
    lapply(as.numeric(full[i, , drop = TRUE]), function(value) {
      if (is.na(value)) return(NULL)
      if (is.infinite(value)) {
        return(if (value > 0) "Infinity" else "-Infinity")
      }
      value
    })
  })
}

#' Write a taxodist bundle as portable JSON
#'
#' @param bundle A `taxodist_bundle` created by [taxo_bundle()].
#' @param file Path to the JSON file to create.
#' @param pretty Logical. If `TRUE` (default), indent the JSON for readability.
#'
#' @return Invisibly returns the normalized output path.
#' @export
write_taxodist_bundle <- function(bundle, file, pretty = TRUE) {
  .validate_taxodist_bundle(bundle)
  labels <- attr(bundle$matrix, "Labels", exact = TRUE)
  portable <- list(
    format = "taxodist_bundle",
    schema_version = bundle$schema_version,
    created_at = bundle$created_at,
    source = bundle$source,
    software = bundle$software,
    metric = bundle$metric,
    taxa = .bundle_taxon_records(bundle$resolution),
    matrix = list(
      labels = I(labels),
      values = .bundle_matrix_rows(bundle$matrix)
    )
  )
  jsonlite::write_json(
    portable,
    path = file,
    auto_unbox = TRUE,
    null = "null",
    na = "null",
    # 17 significant digits round-trip every double exactly, so distances
    # read back are bit-identical, as with the Python and Julia writers.
    digits = I(17),
    pretty = pretty
  )
  invisible(normalizePath(file, winslash = "/", mustWork = TRUE))
}

.json_character <- function(value) {
  if (is.null(value) || length(value) == 0L) NA_character_ else as.character(value)
}

.json_integer <- function(value) {
  if (is.null(value) || length(value) == 0L) NA_integer_ else as.integer(value)
}

.resolution_from_json <- function(records, source, source_url, retrieved_at) {
  if (length(records) == 0L) {
    result <- data.frame(
      input = character(),
      resolved_name = character(),
      id = character(),
      status = character(),
      n_candidates = integer(),
      lineage_depth = integer(),
      stringsAsFactors = FALSE
    )
    result$lineage <- I(list())
    result$candidates <- I(list())
  } else {
    result <- data.frame(
      input = vapply(records, function(x) .json_character(x$input), character(1)),
      resolved_name = vapply(
        records,
        function(x) .json_character(x$resolved_name),
        character(1)
      ),
      id = vapply(records, function(x) .json_character(x$id), character(1)),
      status = vapply(records, function(x) .json_character(x$status), character(1)),
      n_candidates = vapply(
        records,
        function(x) .json_integer(x$n_candidates),
        integer(1)
      ),
      lineage_depth = vapply(
        records,
        function(x) .json_integer(x$lineage_depth),
        integer(1)
      ),
      stringsAsFactors = FALSE
    )
    result$lineage <- I(lapply(records, function(x) {
      if (is.null(x$lineage)) NULL else as.character(unlist(x$lineage))
    }))
    result$candidates <- I(lapply(records, function(x) {
      if (is.null(x$candidates) || length(x$candidates) == 0L) {
        return(data.frame(
          id = character(),
          name = character(),
          stringsAsFactors = FALSE
        ))
      }
      data.frame(
        id = vapply(x$candidates, function(y) .json_character(y$id), character(1)),
        name = vapply(x$candidates, function(y) .json_character(y$name), character(1)),
        stringsAsFactors = FALSE
      )
    }))
    if (any(vapply(records, function(x) "lineage_ranks" %in% names(x), logical(1)))) {
      result$ranks <- I(lapply(records, function(x) {
        if (is.null(x$lineage_ranks)) return(NULL)
        vapply(x$lineage_ranks, .json_character, character(1))
      }))
    }
  }
  class(result) <- c("taxodist_resolution", "data.frame")
  attr(result, "source") <- source
  attr(result, "source_url") <- source_url
  attr(result, "retrieved_at") <- retrieved_at
  result
}

.matrix_from_json <- function(matrix_data) {
  labels <- as.character(unlist(matrix_data$labels))
  n <- length(labels)
  if (n == 0L) {
    return(structure(
      numeric(),
      Size = 0L,
      Labels = character(),
      Diag = FALSE,
      Upper = FALSE,
      class = "dist"
    ))
  }
  rows <- matrix_data$values
  if (length(rows) != n) {
    cli::cli_abort("Invalid bundle JSON: matrix row count does not match labels.")
  }
  values <- vapply(rows, function(row) {
    if (length(row) != n) {
      cli::cli_abort("Invalid bundle JSON: matrix must be square.")
    }
    vapply(row, function(value) {
      if (is.null(value)) return(NA_real_)
      if (identical(value, "Infinity")) return(Inf)
      if (identical(value, "-Infinity")) return(-Inf)
      as.numeric(value)
    }, numeric(1))
  }, numeric(n))
  full <- t(values)
  dimnames(full) <- list(labels, labels)
  if (anyNA(diag(full)) || any(diag(full) != 0)) {
    cli::cli_abort("Invalid bundle JSON: matrix diagonal must contain zeros.")
  }
  transpose <- t(full)
  symmetric <- (is.na(full) & is.na(transpose)) |
    (!is.na(full) & !is.na(transpose) & full == transpose)
  if (!all(symmetric)) {
    cli::cli_abort("Invalid bundle JSON: distance matrix must be symmetric.")
  }
  stats::as.dist(full)
}

#' Read a portable taxodist JSON bundle
#'
#' @param file Path to a JSON file created by [write_taxodist_bundle()].
#'
#' @return A reconstructed `taxodist_bundle` object.
#' @export
read_taxodist_bundle <- function(file) {
  if (!file.exists(file)) {
    cli::cli_abort("Bundle file not found: {.file {file}}")
  }
  raw <- tryCatch(
    jsonlite::read_json(file, simplifyVector = FALSE),
    error = function(e) {
      cli::cli_abort("Could not parse bundle JSON: {conditionMessage(e)}")
    }
  )
  if (!identical(raw$format, "taxodist_bundle")) {
    cli::cli_abort("Invalid bundle JSON: unrecognized format.")
  }
  if (!is.character(raw$schema_version) || length(raw$schema_version) != 1L ||
      !raw$schema_version %in% .supported_schema_versions) {
    cli::cli_abort(
      "Unsupported taxodist bundle schema: {.val {raw$schema_version}}."
    )
  }
  required <- c("created_at", "source", "software", "metric", "taxa", "matrix")
  if (!all(required %in% names(raw))) {
    cli::cli_abort("Invalid bundle JSON: required fields are missing.")
  }

  source_name <- .json_character(raw$source$name)
  source_url <- .json_character(raw$source$url)
  retrieved_at <- .json_character(raw$source$retrieved_at)
  resolution <- .resolution_from_json(
    raw$taxa,
    source_name,
    source_url,
    retrieved_at
  )
  matrix <- .matrix_from_json(raw$matrix)
  bundle <- structure(
    list(
      schema_version = raw$schema_version,
      created_at = .json_character(raw$created_at),
      source = list(
        name = source_name,
        url = source_url,
        retrieved_at = retrieved_at
      ),
      software = raw$software,
      metric = raw$metric,
      resolution = resolution,
      matrix = matrix
    ),
    class = "taxodist_bundle"
  )
  .validate_taxodist_bundle(bundle)
  bundle
}

#' Print a taxodist bundle
#'
#' @param x A `taxodist_bundle` object.
#' @param ... Additional arguments (currently ignored).
#'
#' @return Invisibly returns `x`.
#' @export
print.taxodist_bundle <- function(x, ...) {
  .validate_taxodist_bundle(x, check_distances = FALSE)
  counts <- table(factor(
    x$resolution$status,
    levels = c("resolved", "ambiguous", "unresolved", "retrieval_error")
  ))
  cli::cli_h2("taxodist Bundle")
  cli::cli_bullets(c(
    "*" = "Schema: {x$schema_version}",
    "*" = "Created: {x$created_at}",
    "*" = "Taxa: {nrow(x$resolution)}",
    "*" = "Resolved: {counts[['resolved']]}",
    "*" = "Ambiguous: {counts[['ambiguous']]}",
    "*" = "Unresolved: {counts[['unresolved']]}",
    "*" = "Retrieval errors: {counts[['retrieval_error']]}"
  ))
  invisible(x)
}

#' Compare two taxodist bundles
#'
#' Reports how the resolution of each taxon and the pairwise distances changed
#' between two bundles. A typical use is to re-run an analysis months later
#' and check whether updates to The Taxonomicon changed any lineage, selected
#' identifier, or distance.
#'
#' @param old,new `taxodist_bundle` objects, or paths to JSON files written
#'   by [write_taxodist_bundle()].
#' @param tolerance Numeric tolerance below which two distances are considered
#'   equal.
#'
#' @return An object of class `taxodist_bundle_comparison`, a list with:
#' \describe{
#'   \item{`taxa`}{A data frame with one row per input label found in either
#'     bundle and columns `input`, `change`, `status_old`, `status_new`,
#'     `id_old`, `id_new`, `depth_old`, and `depth_new`. `change` is one of
#'     `"unchanged"`, `"added"`, `"removed"`, `"status_changed"`,
#'     `"id_changed"`, or `"lineage_changed"`.}
#'   \item{`distances`}{A data frame of the pairs of inputs present in both
#'     bundles whose distance changed, with columns `taxon_a`, `taxon_b`,
#'     `distance_old`, and `distance_new`.}
#'   \item{`created_old`, `created_new`}{Creation timestamps of the bundles.}
#'   \item{`metric_old`, `metric_new`}{Distance metric of each bundle.}
#'   \item{`metric_changed`}{`TRUE` if the bundles use different metrics, or
#'     the `"ranked"` metric with different rank levels. Their distances are
#'     then not comparable, and every pair is usually reported as changed.}
#' }
#'
#' @seealso [taxo_bundle()], [read_taxodist_bundle()]
#' @export
#' @examples
#' before <- taxo_bundle(taxo_from_lineages(list(
#'   Alpha = c("Biota", "Animalia", "Alpha"),
#'   Beta  = c("Biota", "Animalia", "Beta")
#' )), progress = FALSE)
#' after <- taxo_bundle(taxo_from_lineages(list(
#'   Alpha = c("Biota", "Animalia", "Chordata", "Alpha"),
#'   Beta  = c("Biota", "Animalia", "Beta")
#' )), progress = FALSE)
#' compare_bundles(before, after)
compare_bundles <- function(old, new, tolerance = sqrt(.Machine$double.eps)) {
  as_bundle <- function(x, arg) {
    if (is.character(x) && length(x) == 1L) {
      x <- read_taxodist_bundle(x)
    }
    if (!inherits(x, "taxodist_bundle")) {
      cli::cli_abort(
        "{.arg {arg}} must be a {.cls taxodist_bundle} or the path to a bundle file."
      )
    }
    .validate_taxodist_bundle(x, check_distances = FALSE)
    x
  }
  old <- as_bundle(old, "old")
  new <- as_bundle(new, "new")
  res_old <- old$resolution
  res_new <- new$resolution

  inputs <- unique(c(res_old$input, res_new$input))
  idx_old <- match(inputs, res_old$input)
  idx_new <- match(inputs, res_new$input)
  pick <- function(resolution, idx, column, missing) {
    out <- rep(missing, length(idx))
    found <- !is.na(idx)
    out[found] <- resolution[[column]][idx[found]]
    out
  }
  status_old <- pick(res_old, idx_old, "status", NA_character_)
  status_new <- pick(res_new, idx_new, "status", NA_character_)
  id_old <- pick(res_old, idx_old, "id", NA_character_)
  id_new <- pick(res_new, idx_new, "id", NA_character_)
  same_id <- mapply(identical, id_old, id_new, USE.NAMES = FALSE)
  same_lineage <- vapply(seq_along(inputs), function(k) {
    is.na(idx_old[[k]]) || is.na(idx_new[[k]]) ||
      identical(res_old$lineage[[idx_old[[k]]]], res_new$lineage[[idx_new[[k]]]])
  }, logical(1))

  change <- ifelse(
    is.na(idx_old), "added",
    ifelse(
      is.na(idx_new), "removed",
      ifelse(
        status_old != status_new, "status_changed",
        ifelse(!same_id, "id_changed",
               ifelse(!same_lineage, "lineage_changed", "unchanged"))
      )
    )
  )
  taxa <- data.frame(
    input = inputs,
    change = change,
    status_old = status_old,
    status_new = status_new,
    id_old = id_old,
    id_new = id_new,
    depth_old = pick(res_old, idx_old, "lineage_depth", NA_integer_),
    depth_new = pick(res_new, idx_new, "lineage_depth", NA_integer_),
    stringsAsFactors = FALSE
  )

  distances <- data.frame(
    taxon_a = character(0),
    taxon_b = character(0),
    distance_old = numeric(0),
    distance_new = numeric(0),
    stringsAsFactors = FALSE
  )
  shared <- !is.na(idx_old) & !is.na(idx_new)
  if (sum(shared) > 1L) {
    matrix_old <- as.matrix(old$matrix)[idx_old[shared], idx_old[shared], drop = FALSE]
    matrix_new <- as.matrix(new$matrix)[idx_new[shared], idx_new[shared], drop = FALSE]
    pairs <- which(lower.tri(matrix_old), arr.ind = TRUE)
    value_old <- matrix_old[pairs]
    value_new <- matrix_new[pairs]
    equal <- (is.na(value_old) & is.na(value_new)) |
      (!is.na(value_old) & !is.na(value_new) &
         (value_old == value_new | abs(value_old - value_new) <= tolerance))
    labels <- inputs[shared]
    distances <- data.frame(
      taxon_a = labels[pairs[, "col"]],
      taxon_b = labels[pairs[, "row"]],
      distance_old = value_old,
      distance_new = value_new,
      stringsAsFactors = FALSE
    )[!equal, , drop = FALSE]
    rownames(distances) <- NULL
  }

  metric_old <- .metric_from_spec(old$metric)
  metric_new <- .metric_from_spec(new$metric)

  structure(
    list(
      taxa = taxa,
      distances = distances,
      created_old = old$created_at,
      created_new = new$created_at,
      metric_old = metric_old$metric,
      metric_new = metric_new$metric,
      metric_changed = !identical(metric_old, metric_new)
    ),
    class = "taxodist_bundle_comparison"
  )
}

#' Print a taxodist bundle comparison
#'
#' @param x A `taxodist_bundle_comparison` returned by [compare_bundles()].
#' @param ... Additional arguments (currently ignored).
#'
#' @return Invisibly returns `x`.
#' @export
print.taxodist_bundle_comparison <- function(x, ...) {
  changed <- x$taxa[x$taxa$change != "unchanged", , drop = FALSE]
  cli::cli_h2("taxodist Bundle Comparison")
  cli::cli_bullets(c(
    "*" = "Old bundle: {x$created_old}",
    "*" = "New bundle: {x$created_new}",
    "*" = "Taxa compared: {nrow(x$taxa)} ({nrow(changed)} changed)",
    "*" = "Distances changed: {nrow(x$distances)}"
  ))
  if (isTRUE(x$metric_changed)) {
    if (identical(x$metric_old, x$metric_new)) {
      cli::cli_alert_warning(
        "The bundles use different rank levels for the {.val {x$metric_new}} metric."
      )
    } else {
      cli::cli_alert_warning(
        "The bundles use different metrics: {.val {x$metric_old}} and {.val {x$metric_new}}."
      )
    }
  }
  if (nrow(changed) > 0L) {
    cli::cli_text("")
    cli::cli_bullets(stats::setNames(
      paste0(.cli_escape(changed$input), ": ", changed$change),
      rep(">", nrow(changed))
    ))
  } else {
    cli::cli_text("")
    cli::cli_alert_success("No taxon changed between the two bundles.")
  }
  invisible(x)
}
