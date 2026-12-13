#' Compute the taxonomic hierarchy distance between two taxa
#'
#' Given two taxon names, retrieves their lineages from The Taxonomicon and
#' computes a taxonomic distance based on the depth of their most recent
#' common ancestor (MRCA). With the default metric,
#'
#' \deqn{d(A,A) = 0}{d(A,A) = 0}
#' \deqn{d(A,B) = 1 / h(A,B)}{d(A,B) = 1 / h(A,B)}
#'
#' Here, `h(A,B)` is the depth of the MRCA of `A` and `B`. The deeper the
#' shared ancestor, the smaller (closer to zero) the distance.
#' Distinct nodes always have positive distance, including when one taxon is
#' an ancestor of the other. This makes the measure an ultrametric on each
#' connected taxonomic hierarchy. Use [is_member()] when the question is
#' whether one taxon belongs to a clade rather than how far apart the two
#' hierarchy nodes are.
#'
#' @section Metrics:
#' Let \eqn{h} be the MRCA depth and \eqn{d_A}, \eqn{d_B} the lineage depths
#' (numbers of nodes, root included). Every metric is zero for identical
#' lineages.
#' \describe{
#'   \item{`"reciprocal"` (default)}{\eqn{1/h}. An ultrametric that weights
#'     shallow divergences heavily and compresses deep ones.}
#'   \item{`"path"`}{\eqn{d_A + d_B - 2h}, the number of edges between the
#'     two nodes in the classification tree. A tree metric, not an
#'     ultrametric when depths differ.}
#'   \item{`"wu_palmer"`}{\eqn{1 - 2h/(d_A + d_B)}, the complement of the
#'     Wu-Palmer similarity. It lies in \eqn{[0, 1)} and normalizes for the
#'     different resolution of different parts of the classification. It is
#'     not guaranteed to satisfy the triangle inequality.}
#'   \item{`"ranked"`}{Half the path length after reducing both lineages to
#'     the nodes of the standard Linnaean ranks (kingdom, phylum, class,
#'     order, family, genus, species; see the `taxodist.rank_levels` option),
#'     the root, and the terminal node. For taxa of the same rank this is the number of
#'     rank levels up to their shared rank, i.e. the step weights of Clarke
#'     and Warwick's taxonomic distinctness: 1 for congeneric species, 2 for
#'     confamilial species, and so on. Requires lineage ranks (see
#'     [lineage_ranks()]).}
#' }
#' Lineages without a shared root have infinite distance, except under
#' `"wu_palmer"`, where their distance is 1.
#'
#' @param taxon_a A character string giving the first taxon name.
#' @param taxon_b A character string giving the second taxon name.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#' @param metric Distance metric: one of `"reciprocal"` (default), `"path"`,
#'   `"wu_palmer"`, or `"ranked"`. See the Metrics section.
#'
#' @return A named list of class `"taxodist_result"` with the following elements:
#' \describe{
#'   \item{`distance`}{Numeric. The distance between the two taxa. Returns 0
#'     only when their complete lineages are identical.}
#'   \item{`mrca`}{Character. The name of the most recent common ancestor.}
#'   \item{`mrca_depth`}{Integer. The depth of the MRCA node.}
#'   \item{`depth_a`}{Integer. The lineage depth of taxon A.}
#'   \item{`depth_b`}{Integer. The lineage depth of taxon B.}
#'   \item{`taxon_a`}{Character. Name of the first taxon.}
#'   \item{`taxon_b`}{Character. Name of the second taxon.}
#'   \item{`metric`}{Character. The metric used.}
#' }
#' Returns `NULL` if either taxon cannot be found.
#'
#' @seealso [mrca()], [distance_matrix()], [get_lineage()], [is_member()],
#'   [taxo_path()], [taxo_distinctness()]
#'
#' @references
#' Brands, S.J. (1989 onwards). Systema Naturae 2000. Amsterdam, The
#' Netherlands. Retrieved from The Taxonomicon,
#' \url{http://taxonomicon.taxonomy.nl}.
#'
#' Clarke, K.R. & Warwick, R.M. (1998). A taxonomic distinctness index and its
#' statistical properties. *Journal of Applied Ecology* 35, 523--531.
#'
#' Wu, Z. & Palmer, M. (1994). Verb semantics and lexical selection.
#' *Proceedings of the 32nd Annual Meeting of the Association for
#' Computational Linguistics*, 133--138.
#'
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' # Distance between two theropods
#' taxo_distance("Tyrannosaurus", "Velociraptor")
#'
#' # Distance between very distantly related taxa
#' taxo_distance("Tyrannosaurus", "Quercus")
#'
#' # The same pair under other metrics
#' taxo_distance("Tyrannosaurus", "Velociraptor", metric = "path")
#' taxo_distance("Tyrannosaurus", "Velociraptor", metric = "ranked")
#' }
taxo_distance <- function(taxon_a, taxon_b, verbose = FALSE,
                          metric = "reciprocal") {
  metric <- .match_metric(metric)
  lin_a <- .lineage_for_metric(taxon_a, metric, get_lineage, verbose = verbose)
  lin_b <- .lineage_for_metric(taxon_b, metric, get_lineage, verbose = verbose)

  if (is.null(lin_a)) {
    cli::cli_alert_danger("Could not retrieve lineage for {taxon_a}")
    return(NULL)
  }
  if (is.null(lin_b)) {
    cli::cli_alert_danger("Could not retrieve lineage for {taxon_b}")
    return(NULL)
  }

  .compute_distance(lin_a, lin_b, taxon_a, taxon_b, metric = metric)
}

#' Compute the most recent common ancestor of two taxa
#'
#' Retrieves the lineages of two taxa and returns the name of their most
#' recent common ancestor (MRCA) — the deepest node shared by both lineages.
#'
#' @param taxon_a A character string giving the first taxon name.
#' @param taxon_b A character string giving the second taxon name.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#'
#' @return A character string giving the name of the MRCA, or `NULL` if
#'   either taxon cannot be found or no common ancestor exists.
#'
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' mrca("Tyrannosaurus", "Velociraptor")   # "Tyrannoraptora"
#' mrca("Tyrannosaurus", "Triceratops")    # "Dinosauria"
#' mrca("Tyrannosaurus", "Homo")           # "Amniota"
#' }
mrca <- function(taxon_a, taxon_b, verbose = FALSE) {
  result <- taxo_distance(taxon_a, taxon_b, verbose = verbose)
  if (is.null(result)) return(NULL)
  result$mrca
}

#' Compute pairwise taxonomic distances for a set of taxa
#'
#' Given a vector of taxon names, computes all pairwise taxonomic hierarchy distances
#' and returns a symmetric distance matrix. Lineages are cached after first
#' retrieval to minimise redundant network requests.
#'
#' @param taxa A character vector of taxon names, a `taxodist_resolution`
#'   object returned by [taxo_resolve()], or a `taxodist_bundle`. Resolution
#'   objects reuse their stored lineages and retain the original inputs as
#'   matrix labels; bundles return their stored matrix.
#' @param verbose Logical. If `TRUE`, prints progress for each pair.
#'   Default `FALSE`.
#' @param progress Logical. If `TRUE`, shows a progress bar. Default `TRUE`.
#' @param metric Distance metric; see [taxo_distance()]. Ignored for a
#'   `taxodist_bundle`, whose stored matrix is returned.
#'
#' @return A symmetric numeric matrix of class `"dist"` containing pairwise
#'   distances. Row and column names are set to the input taxon names, and
#'   the `"method"` attribute records the metric. Taxa that could not be
#'   found are included with `NA` distances. An empty input returns an empty
#'   `"dist"` object.
#'
#' @details
#' Distances are computed in vectorized form: every lineage node is first
#' replaced by an integer identifying its complete path from the root, so the
#' MRCA depth of two taxa is simply the number of depths at which these
#' identifiers agree. This gives exactly the same values as
#' [taxo_distance()] while scaling to thousands of taxa.
#'
#' @seealso [taxo_distance()], [cross_distances()], [closest_relative()],
#'   [taxo_resolve()], [taxo_bundle()], [taxo_tree()]
#'
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' theropods <- c("Tyrannosaurus", "Velociraptor", "Spinosaurus",
#'                "Allosaurus", "Carnotaurus")
#' mat <- distance_matrix(theropods)
#' print(mat)
#' }
distance_matrix <- function(taxa, verbose = FALSE, progress = TRUE,
                            metric = "reciprocal") {
  if (inherits(taxa, "taxodist_bundle")) {
    .validate_taxodist_bundle(taxa, check_distances = FALSE)
    return(taxa$matrix)
  }
  metric <- .match_metric(metric)
  .distance_matrix_impl(
    taxa, get_lineage,
    verbose = verbose, progress = progress, metric = metric,
    levels = .rank_levels()
  )
}

.distance_matrix_impl <- function(taxa, fetch, verbose, progress, metric, levels) {
  input <- .matrix_input(
    taxa, fetch, verbose = verbose, progress = progress,
    ranks = identical(metric, "ranked")
  )
  labels <- input$labels
  n <- length(labels)
  lineages <- .metric_lineages(input$lineages, labels, metric, levels)

  values <- if (n > 1L) {
    .pairwise_distances(lineages, progress = progress, metric = metric)
  } else {
    numeric(0)
  }

  structure(
    values,
    Size = n,
    Labels = labels,
    Diag = FALSE,
    Upper = FALSE,
    method = metric,
    class = "dist"
  )
}

#' Compute taxonomic distances between two sets of taxa
#'
#' Computes the rectangular matrix of distances from every taxon in `x` to
#' every taxon in `y`, for example from the species of a community to a set
#' of reference taxa. This avoids computing the full square matrix of the
#' combined set.
#'
#' @param x,y Character vectors of taxon names, or `taxodist_resolution`
#'   objects returned by [taxo_resolve()] or [taxo_from_lineages()].
#' @param verbose Logical. If `TRUE`, prints retrieval messages.
#' @param progress Logical. If `TRUE`, shows progress messages.
#' @param metric Distance metric; see [taxo_distance()].
#'
#' @return A numeric matrix with one row per element of `x` and one column
#'   per element of `y`, labeled with the inputs. Taxa that could not be
#'   found have `NA` distances; taxa without a common ancestor have `Inf`.
#'
#' @seealso [distance_matrix()], [focal_distances()]
#' @export
#' @examples
#' community <- taxo_from_lineages(list(
#'   Alpha = c("Biota", "Animalia", "Chordata", "Alpha"),
#'   Beta  = c("Biota", "Animalia", "Arthropoda", "Beta")
#' ))
#' reference <- taxo_from_lineages(list(
#'   Gamma = c("Biota", "Animalia", "Chordata", "Gamma"),
#'   Delta = c("Biota", "Plantae", "Delta")
#' ))
#' cross_distances(community, reference)
cross_distances <- function(x, y, verbose = FALSE, progress = TRUE,
                            metric = "reciprocal") {
  metric <- .match_metric(metric)
  need_ranks <- identical(metric, "ranked")
  input_x <- .matrix_input(
    x, get_lineage, verbose = verbose, progress = progress, arg = "x",
    ranks = need_ranks
  )
  input_y <- .matrix_input(
    y, get_lineage, verbose = verbose, progress = progress, arg = "y",
    ranks = need_ranks
  )
  input_x$lineages <- .metric_lineages(input_x$lineages, input_x$labels, metric)
  input_y$lineages <- .metric_lineages(input_y$lineages, input_y$labels, metric)
  nx <- length(input_x$labels)
  ny <- length(input_y$labels)

  out <- matrix(
    NA_real_, nrow = nx, ncol = ny,
    dimnames = list(input_x$labels, input_y$labels)
  )
  if (nx == 0L || ny == 0L) return(out)

  lineages <- c(input_x$lineages, input_y$lineages)
  index <- .mrca_index(.prefix_node_ids(lineages))
  missing <- vapply(lineages, is.null, logical(1))
  x_idx <- seq_len(nx)

  for (j in seq_len(ny)) {
    col <- nx + j
    if (missing[[col]]) next
    out[, j] <- .distances_to(index, x_idx, col, metric)
  }
  out[missing[x_idx], ] <- NA_real_
  out
}

#' Find the closest relative of a taxon among a set of candidates
#'
#' Given a query taxon and a vector of candidate taxa, returns the candidate
#' with the smallest taxonomic hierarchy distance to the query.
#'
#' @param taxon A character string giving the query taxon name.
#' @param candidates A character vector of candidate taxon names to compare
#'   against.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#' @param metric Distance metric; see [taxo_distance()].
#'
#' @return A data frame with columns `taxon` (candidate name) and `distance`,
#'   sorted by distance ascending. Returns `NULL` if
#'   the query taxon cannot be found. An empty candidate vector returns an
#'   empty data frame with the same columns.
#'
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' closest_relative("Tyrannosaurus", c("Velociraptor", "Triceratops"))
#' }
closest_relative <- function(taxon, candidates, verbose = FALSE,
                             metric = "reciprocal") {
  metric <- .match_metric(metric)
  query_lin <- .lineage_for_metric(taxon, metric, get_lineage, verbose = verbose)
  if (is.null(query_lin)) {
    cli::cli_alert_danger("Could not retrieve lineage for {taxon}")
    return(NULL)
  }

  distances <- vapply(candidates, function(cand) {
    cand_lin <- .lineage_for_metric(cand, metric, get_lineage, verbose = verbose)
    if (is.null(cand_lin)) return(NA_real_)
    .compute_distance(query_lin, cand_lin, taxon, cand, metric = metric)$distance
  }, numeric(1), USE.NAMES = FALSE)

  results <- data.frame(
    taxon = as.character(candidates),
    distance = distances,
    stringsAsFactors = FALSE
  )
  results <- results[order(results$distance, na.last = TRUE), , drop = FALSE]
  rownames(results) <- NULL
  results
}

#' Compute distances from a focal taxon to a community of taxa
#'
#' Given a focal taxon and a vector of community taxa, retrieves all lineages
#' and computes the taxonomic distance from the focal taxon to each member of
#' the community. Returns a sorted data frame that also reports the most recent
#' common ancestor (MRCA) for each pair, making it easy to interpret *why* a
#' taxon is close or distant.
#'
#' @param focal A character string giving the focal taxon name.
#' @param community A character vector of community taxon names to compare
#'   against. The focal taxon may be included — it will receive a distance
#'   of `0`.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#' @param progress Logical. If `TRUE`, shows a progress bar. Default `TRUE`.
#' @param metric Distance metric; see [taxo_distance()].
#'
#' @return A data frame of class `"taxodist_focal"` with columns:
#' \describe{
#'   \item{`taxon`}{Character. Community taxon name.}
#'   \item{`distance`}{Numeric. Taxonomic distance to the focal taxon.}
#'   \item{`mrca`}{Character. Name of the most recent common ancestor.}
#'   \item{`mrca_depth`}{Integer. Depth of the MRCA node.}
#' }
#' Rows are sorted by `distance` ascending (closest relatives first).
#' Returns `NULL` if the focal taxon cannot be found. An empty community
#' returns an empty object with the same columns and class.
#'
#' @seealso [closest_relative()], [cross_distances()], [distance_matrix()],
#'   [taxo_distance()]
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' community <- c("Velociraptor", "Triceratops", "Brachiosaurus",
#'                "Allosaurus", "Homo", "Quercus")
#' focal_distances("Tyrannosaurus", community)
#' }
focal_distances <- function(focal, community, verbose = FALSE, progress = TRUE,
                            metric = "reciprocal") {
  metric <- .match_metric(metric)
  focal_lin <- .lineage_for_metric(focal, metric, get_lineage, verbose = verbose)
  if (is.null(focal_lin)) {
    cli::cli_alert_danger("Could not retrieve lineage for {focal}")
    return(NULL)
  }

  if (length(community) == 0L) {
    out <- data.frame(
      taxon = character(0),
      distance = numeric(0),
      mrca = character(0),
      mrca_depth = integer(0),
      stringsAsFactors = FALSE
    )
    return(structure(
      out,
      class = c("taxodist_focal", "data.frame"),
      focal = focal
    ))
  }

  if (progress) cli::cli_progress_bar("Computing focal distances", total = length(community))

  results <- vector("list", length(community))
  for (i in seq_along(community)) {
    taxon <- community[[i]]
    cand_lin <- .lineage_for_metric(taxon, metric, get_lineage, verbose = verbose)
    if (is.null(cand_lin)) {
      results[[i]] <- data.frame(
        taxon      = taxon,
        distance   = NA_real_,
        mrca       = NA_character_,
        mrca_depth = NA_integer_,
        stringsAsFactors = FALSE
      )
    } else {
      res <- .compute_distance(focal_lin, cand_lin, focal, taxon, metric = metric)
      results[[i]] <- data.frame(
        taxon      = taxon,
        distance   = res$distance,
        mrca       = res$mrca,
        mrca_depth = res$mrca_depth,
        stringsAsFactors = FALSE
      )
    }

    if (progress) cli::cli_progress_update()
  }

  if (progress) cli::cli_progress_done()

  out <- do.call(rbind, results)
  out <- out[order(out$distance, na.last = TRUE), ]
  rownames(out) <- NULL

  structure(out, class = c("taxodist_focal", "data.frame"), focal = focal)
}

#' Get the lineage depth of a taxon
#'
#' Returns the number of nodes in the lineage of a taxon, from root to tip.
#' This reflects how deeply nested the taxon is within the taxonomic hierarchy.
#'
#' @param taxon A character string giving the taxon name.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#'
#' @return An integer giving the lineage depth, or `NULL` if the taxon cannot
#'   be found.
#'
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' lineage_depth("Tyrannosaurus")   # deep — many intermediate clades
#' lineage_depth("Biota")           # shallow — near root
#' }
lineage_depth <- function(taxon, verbose = FALSE) {
  lin <- get_lineage(taxon, verbose = verbose)
  if (is.null(lin)) return(NULL)
  length(lin)
}

#' Check whether a taxon is covered by The Taxonomicon
#'
#' Queries The Taxonomicon for a taxon name and returns a logical indicating
#' whether the taxon was found. Useful for pre-screening a list of names
#' before running distance computations.
#'
#' @param taxa A character vector of one or more taxon names.
#' @param verbose Logical. If `TRUE`, prints progress messages. Default `FALSE`.
#'
#' @return A named logical vector. `TRUE` indicates the taxon was found,
#'   `FALSE` that it is absent from The Taxonomicon, and `NA` that the
#'   answer is unknown because the server could not be reached.
#'
#' @seealso [taxo_resolve()] for a complete audit of each name.
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' check_coverage(c("Tyrannosaurus", "Velociraptor", "Fakeosaurus"))
#' }
check_coverage <- function(taxa, verbose = FALSE) {
  result <- vapply(taxa, function(t) {
    lookup <- .lookup_taxonomicon_id(t, verbose = verbose)
    switch(lookup$status,
      found = TRUE,
      not_found = FALSE,
      NA
    )
  }, logical(1), USE.NAMES = FALSE)
  names(result) <- taxa
  result
}

#' Cluster taxa by taxonomic distance
#'
#' Computes pairwise taxonomic distances and performs hierarchical clustering.
#'
#' @param taxa A character vector of taxon names, or a `dist` object from
#'   [distance_matrix()].
#' @param method Clustering method passed to [stats::hclust()]. Default
#'   `"average"` (UPGMA), which works well with taxonomic distances.
#' @param ... Additional arguments passed to [distance_matrix()] (e.g.
#'   `verbose`, `progress`, or `metric`).
#'
#' @return An object of class `"taxodist_cluster"` — a list with:
#' \describe{
#'   \item{`hclust`}{The [stats::hclust()] result.}
#'   \item{`dist`}{The underlying distance matrix.}
#' }
#' If fewer than two taxa are supplied, `hclust` is `NULL` and the distance
#' object is preserved.
#'
#' @seealso [taxo_tree()] for a tree whose internal nodes are the named clades
#'   of the classification, [taxo_ordinate()], [distance_matrix()]
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' taxa <- c("Tyrannosaurus", "Velociraptor", "Triceratops", "Brachiosaurus")
#' cl <- taxo_cluster(taxa)
#' if (!is.null(cl$hclust)) {
#'   plot(cl)
#' }
#' }
taxo_cluster <- function(taxa, method = "average", ...) {
  d <- if (inherits(taxa, "dist")) taxa else distance_matrix(taxa, ...)
  if (any(is.na(d))) {
    cli::cli_warn("Distance matrix contains NA values (taxa not found or server offline). Clustering skipped.")
    return(structure(list(hclust = NULL, dist = d), class = "taxodist_cluster"))
  }
  if (any(!is.finite(d))) {
    cli::cli_warn("Distance matrix contains infinite values (no shared ancestor). Clustering skipped.")
    return(structure(list(hclust = NULL, dist = d), class = "taxodist_cluster"))
  }
  if (attr(d, "Size") < 2L) {
    cli::cli_warn("At least two taxa are required for clustering. Clustering skipped.")
    return(structure(list(hclust = NULL, dist = d), class = "taxodist_cluster"))
  }
  hc <- stats::hclust(d, method = method)
  structure(list(hclust = hc, dist = d), class = "taxodist_cluster")
}

#' Ordinate taxa in taxonomic distance space
#'
#' Computes pairwise taxonomic distances and applies classical multidimensional
#' scaling (PCoA) to project taxa into a low-dimensional space.
#'
#' @param taxa A character vector of taxon names, or a `dist` object from
#'   [distance_matrix()].
#' @param k Number of dimensions. Default `2`.
#' @param ... Additional arguments passed to [distance_matrix()] (e.g.
#'   `metric`).
#'
#' @return An object of class `"taxodist_ord"` — a list with:
#' \describe{
#'   \item{`points`}{A matrix of coordinates (taxa x k dimensions).}
#'   \item{`dist`}{The underlying distance matrix.}
#'   \item{`GOF`}{Goodness-of-fit from [stats::cmdscale()].}
#'   \item{`eig`}{The eigenvalues computed during PCoA.}
#' }
#' At least two taxa are required. When `k` is greater than the maximum
#' possible dimension (`n - 1`), it is reduced automatically.
#'
#' @seealso [taxo_cluster()], [distance_matrix()]
#' @export
#' @examplesIf taxonomicon_available()
#' \donttest{
#' taxa <- c("Tyrannosaurus", "Velociraptor", "Triceratops", "Brachiosaurus")
#' ord <- taxo_ordinate(taxa)
#' if (!is.null(ord$points)) {
#'   plot(ord$points, type = "n")
#'   text(ord$points, labels = rownames(ord$points))
#' }
#' }
taxo_ordinate <- function(taxa, k = 2, ...) {
  d <- if (inherits(taxa, "dist")) taxa else distance_matrix(taxa, ...)
  if (any(is.na(d))) {
    cli::cli_warn("Distance matrix contains NA values. Ordination skipped.")
    return(structure(list(points = NULL, dist = d, GOF = NULL, eig = NULL), class = "taxodist_ord"))
  }
  if (any(!is.finite(d))) {
    cli::cli_warn("Distance matrix contains infinite values (no shared ancestor). Ordination skipped.")
    return(structure(list(points = NULL, dist = d, GOF = NULL, eig = NULL), class = "taxodist_ord"))
  }
  n_taxa <- attr(d, "Size")
  if (n_taxa < 2L) {
    cli::cli_warn("At least two taxa are required for ordination. Ordination skipped.")
    return(structure(list(points = NULL, dist = d, GOF = NULL, eig = NULL), class = "taxodist_ord"))
  }
  valid_k <- length(k) == 1L &&
    (is.integer(k) || is.double(k)) &&
    is.finite(k) && k >= 1 && k == floor(k)
  if (!valid_k) {
    stop("`k` must be a single positive integer.", call. = FALSE)
  }
  max_k <- n_taxa - 1L
  if (k > max_k) {
    cli::cli_warn("`k` reduced from {k} to {max_k}, the maximum for {n_taxa} taxa.")
    k <- max_k
  }
  cmd <- stats::cmdscale(d, k = k, eig = TRUE)
  structure(list(
    points = cmd$points,
    dist   = d,
    GOF    = cmd$GOF,
    eig    = cmd$eig
  ), class = "taxodist_ord")
}

# ── Internal helpers ──────────────────────────────────────────────────────────

# Turn the supported inputs (character vector, taxodist_resolution, or
# taxodist_bundle) into parallel vectors of labels and lineages. Lineages of
# character inputs are retrieved with `fetch` (get_lineage()) and cached under
# their normalized name. Callers pass `fetch` explicitly so that it is
# resolved in their own environment.
#' @keywords internal
.matrix_input <- function(taxa, fetch, verbose = FALSE, progress = TRUE,
                          arg = "taxa", ranks = FALSE) {
  if (inherits(taxa, "taxodist_bundle")) {
    taxa <- taxa$resolution
  }
  if (inherits(taxa, "taxodist_resolution")) {
    required <- c("input", "status", "lineage")
    if (!all(required %in% names(taxa))) {
      cli::cli_abort("Invalid {.cls taxodist_resolution} object.")
    }
    lineages <- unclass(taxa$lineage)
    attributes(lineages) <- NULL
    if ("ranks" %in% names(taxa)) {
      rank_list <- unclass(taxa$ranks)
      lineages <- lapply(seq_along(lineages), function(i) {
        lineage <- lineages[[i]]
        r <- rank_list[[i]]
        if (!is.null(lineage) && !is.null(r) && length(r) == length(lineage)) {
          attr(lineage, "ranks") <- as.character(r)
        }
        lineage
      })
    }
    return(list(labels = taxa$input, lineages = lineages))
  }
  if (is.list(taxa)) {
    cli::cli_abort(
      "{.arg {arg}} must be a character vector or a {.cls taxodist_resolution}."
    )
  }
  taxa <- as.character(taxa)
  if (length(taxa) == 0L) {
    return(list(labels = taxa, lineages = list()))
  }

  # Fetch lineages sequentially in the main process (cache is shared).
  if (progress) cli::cli_alert_info("Fetching {length(taxa)} lineages...")
  lineages <- lapply(taxa, function(taxon) {
    if (is.na(taxon)) return(NULL)
    if (ranks) return(.ranked_lineage(taxon, verbose = verbose))
    cache_key <- paste0("matrix_lineage_", .normalize_taxon(taxon))
    if (exists(cache_key, envir = .taxodist_cache, inherits = FALSE)) {
      return(get(cache_key, envir = .taxodist_cache, inherits = FALSE))
    }

    lineage <- fetch(taxon, verbose = verbose)
    if (!is.null(lineage)) {
      assign(cache_key, lineage, envir = .taxodist_cache)
    }
    lineage
  })
  if (progress) cli::cli_alert_success("Lineages fetched.")
  list(labels = taxa, lineages = lineages)
}

# Lineage of a taxon carrying its node ranks in the "ranks" attribute.
.ranked_lineage <- function(taxon, verbose = FALSE) {
  ranked <- lineage_ranks(taxon, verbose = verbose)
  if (is.null(ranked)) return(NULL)
  structure(ranked$node, ranks = ranked$rank)
}

# Lineage retrieval used by the pairwise functions: plain lineages from
# `fetch` (get_lineage) for depth-based metrics, ranked lineages otherwise.
.lineage_for_metric <- function(taxon, metric, fetch, verbose = FALSE) {
  if (identical(metric, "ranked")) {
    .ranked_lineage(taxon, verbose = verbose)
  } else {
    fetch(taxon, verbose = verbose)
  }
}

# Replace each lineage node by an integer that identifies its complete path
# from the root. Two lineages share the node at depth d if and only if their
# identifiers at depth d are equal, and equality at depth d implies equality
# at every shallower depth, so the MRCA depth of two taxa equals the number
# of depths at which their identifiers agree. Missing depths are NA.
#' @keywords internal
.prefix_node_ids <- function(lineages) {
  n <- length(lineages)
  lens <- lengths(lineages)
  max_depth <- if (n > 0L) max(lens) else 0L
  ids <- matrix(NA_integer_, nrow = n, ncol = max_depth)
  if (max_depth == 0L) return(ids)

  flat <- unlist(lineages, use.names = FALSE)
  # Node names become integer codes once; the key of a node is then the
  # numeric combination of its parent's identifier and its own code, which is
  # exact (both are below 2^26 for any realistic input) and far cheaper to
  # match than pasted strings.
  distinct <- unique(flat)
  codes <- match(flat, distinct)
  base <- length(distinct) + 1
  owner <- rep.int(seq_len(n), lens)
  depth <- sequence(lens)
  parent <- integer(n)
  for (d in seq_len(max_depth)) {
    at_depth <- depth == d
    rows <- owner[at_depth]
    key <- parent[rows] * base + codes[at_depth]
    node <- match(key, unique(key))
    ids[rows, d] <- node
    parent[rows] <- node
  }
  ids
}

# Index for MRCA-depth queries. Lineages are sorted lexicographically by
# their node identifiers; in that order the common prefix of two lineages
# is the minimum of the common prefixes of all adjacent pairs between them
# (as in a suffix array's LCP table). The depths from one lineage to all
# others therefore follow from two cumulative minima, in O(n) per lineage
# instead of comparing every pair node by node.
#   ids:  matrix from .prefix_node_ids()
#   pos:  position of each lineage in the sorted order
#   ord:  lineage at each sorted position
#   adj:  common prefix of sorted neighbours (length n - 1)
#   lens: number of nodes of each lineage
#' @keywords internal
.mrca_index <- function(ids) {
  n <- nrow(ids)
  depth <- ncol(ids)
  lens <- if (depth > 0L) rowSums(!is.na(ids)) else integer(n)
  if (n < 2L || depth == 0L) {
    ord <- seq_len(n)
    adj <- integer(max(n - 1L, 0L))
  } else {
    keys <- ids
    keys[is.na(keys)] <- 0L
    ord <- do.call(order, unname(as.data.frame(keys)))
    sorted <- ids[ord, , drop = FALSE]
    equal <- sorted[-1L, , drop = FALSE] == sorted[-n, , drop = FALSE]
    adj <- as.integer(rowSums(equal, na.rm = TRUE))
  }
  pos <- integer(n)
  pos[ord] <- seq_len(n)
  list(ord = ord, pos = pos, adj = adj, lens = as.integer(lens), n = n)
}

# MRCA depths from lineage `j` to every lineage, in input order. The depth
# of a lineage with itself is its length.
#' @keywords internal
.mrca_depths_from <- function(index, j) {
  n <- index$n
  p <- index$pos[[j]]
  sorted <- integer(n)
  sorted[p] <- index$lens[[j]]
  if (p < n) sorted[(p + 1L):n] <- cummin(index$adj[p:(n - 1L)])
  if (p > 1L) sorted[(p - 1L):1L] <- cummin(index$adj[(p - 1L):1L])
  sorted[index$pos]
}

# Distances from lineage `j` to the lineages `i` (positions in `index`).
#' @keywords internal
.distances_to <- function(index, i, j, metric = "reciprocal") {
  mrca_depth <- .mrca_depths_from(index, j)[i]
  .metric_values(mrca_depth, index$lens[i], index$lens[[j]], metric)
}

# Lower-triangle distances in base `dist` storage order (column by column).
# NULL lineages (taxa that could not be resolved) yield NA. For the "ranked"
# metric, `lineages` must already be reduced with .metric_lineages().
#' @keywords internal
.pairwise_distances <- function(lineages, progress = FALSE, metric = "reciprocal") {
  index <- .mrca_index(.prefix_node_ids(lineages))
  missing <- vapply(lineages, is.null, logical(1))
  # The compiled kernel (src/pairwise.c) applies .metric_values() to every
  # pair; it takes milliseconds for thousands of taxa, so `progress` has
  # nothing to report.
  .Call(
    taxodist_pairwise, as.integer(index$adj), as.integer(index$pos),
    as.integer(index$lens), missing, match(metric, .distance_metrics) - 1L
  )
}

# -- Distance metrics --------------------------------------------------------

.distance_metrics <- c("reciprocal", "path", "wu_palmer", "ranked")

.default_rank_levels <- c(
  "kingdom", "phylum", "class", "order", "family", "genus", "species"
)

.match_metric <- function(metric) {
  if (!is.character(metric) || length(metric) != 1L || is.na(metric)) {
    cli::cli_abort(
      "{.arg metric} must be a single string, one of {.or {.val {(.distance_metrics)}}}."
    )
  }
  if (!metric %in% .distance_metrics) {
    cli::cli_abort(c(
      "x" = "Unknown distance metric {.val {metric}}.",
      "i" = "Use one of {.or {.val {(.distance_metrics)}}}."
    ))
  }
  metric
}

# Rank levels used by the "ranked" metric, from the `taxodist.rank_levels`
# option (lower case, matched against the last word of each node's rank).
.rank_levels <- function() {
  levels <- getOption("taxodist.rank_levels", .default_rank_levels)
  if (!is.character(levels) || length(levels) == 0L || anyNA(levels)) {
    cli::cli_abort(
      "Option {.code taxodist.rank_levels} must be a non-empty character vector."
    )
  }
  tolower(trimws(levels))
}

# Reduce a lineage to its nodes whose rank is one of `levels` (compared on
# the last word of the rank, so "Anamorph genus" counts as a genus), always
# keeping the root node, so that taxa of different kingdoms remain connected,
# and the terminal node. The result carries no ranks.
.project_lineage <- function(lineage, ranks, levels) {
  n <- length(lineage)
  if (n == 0L) return(lineage)
  last_word <- tolower(sub("^.*\\s", "", ranks))
  keep <- !is.na(ranks) & last_word %in% levels
  keep[[1L]] <- TRUE
  keep[[n]] <- TRUE
  as.character(lineage[keep])
}

.has_ranks <- function(lineage) {
  ranks <- attr(lineage, "ranks", exact = TRUE)
  !is.null(ranks) && length(ranks) == length(lineage) && !all(is.na(ranks))
}

# Lineages on which the metric is computed: unchanged for depth-based
# metrics; reduced to the standard rank levels for "ranked". Lineages
# without rank information cause an error for "ranked".
.metric_lineages <- function(lineages, labels, metric, levels = .rank_levels()) {
  if (!identical(metric, "ranked")) return(lineages)
  present <- !vapply(lineages, is.null, logical(1))
  unranked <- present & !vapply(lineages, .has_ranks, logical(1))
  if (any(unranked)) {
    cli::cli_abort(c(
      "x" = "The {.val ranked} metric requires the rank of every lineage node.",
      "i" = "No ranks are available for {.val {labels[unranked]}}.",
      "i" = "Supply {.arg ranks} to {.fn taxo_from_lineages} or use another metric."
    ))
  }
  lapply(lineages, function(lineage) {
    if (is.null(lineage)) return(NULL)
    .project_lineage(lineage, attr(lineage, "ranks", exact = TRUE), levels)
  })
}

# Distance from MRCA depth `h` and lineage depths `da`, `db` (vectorized).
# For "ranked", depths refer to lineages already reduced to rank levels.
.metric_values <- function(h, da, db, metric) {
  identical_lineage <- h > 0 & h == da & h == db
  values <- switch(metric,
    reciprocal = 1 / h,
    path = ifelse(h == 0, Inf, da + db - 2 * h),
    wu_palmer = 1 - 2 * h / (da + db),
    ranked = ifelse(h == 0, Inf, (da + db - 2 * h) / 2)
  )
  values[identical_lineage] <- 0
  values
}

#' @keywords internal
.common_prefix_depth <- function(lin_a, lin_b) {
  common_length <- min(length(lin_a), length(lin_b))
  if (common_length == 0L) return(0L)

  common_idx <- seq_len(common_length)
  matches <- lin_a[common_idx] == lin_b[common_idx]
  first_mismatch <- which(is.na(matches) | !matches)

  if (length(first_mismatch) > 0L) {
    first_mismatch[[1L]] - 1L
  } else {
    common_length
  }
}

#' @keywords internal
.compute_distance <- function(lin_a, lin_b, name_a = "A", name_b = "B",
                              metric = "reciprocal") {
  depth_a <- length(lin_a)
  depth_b <- length(lin_b)

  # The shared ancestry must be a continuous prefix from the root. A taxon
  # name repeated after the lineages diverge is a homonym, not a shared node.
  mrca_depth <- .common_prefix_depth(lin_a, lin_b)

  distance <- if (identical(metric, "ranked")) {
    reduced <- .metric_lineages(list(lin_a, lin_b), c(name_a, name_b), metric)
    .metric_values(
      .common_prefix_depth(reduced[[1L]], reduced[[2L]]),
      length(reduced[[1L]]), length(reduced[[2L]]), metric
    )
  } else {
    .metric_values(mrca_depth, depth_a, depth_b, metric)
  }

  structure(list(
    distance   = distance,
    mrca       = if (mrca_depth == 0L) NA_character_ else lin_a[[mrca_depth]],
    mrca_depth = mrca_depth,
    depth_a    = depth_a,
    depth_b    = depth_b,
    taxon_a    = name_a,
    taxon_b    = name_b,
    metric     = metric
  ), class = "taxodist_result")
}
