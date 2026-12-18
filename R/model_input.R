# Turn the user's formula, data and location arguments into the pieces the
# estimators need: follow-up time, event indicator, covariate matrix, locations.
prepare_model_input <- function(formula, data, coords, location, dmat,
                                longlat, kernel, adaptive, center) {
  if (inherits(data, "sf")) {
    if (is.null(coords)) {
      coords <- sf_centroid_coordinates(data)
    }
    data <- as.data.frame(data)
    data <- data[, !vapply(data, inherits, logical(1), what = "sfc"), drop = FALSE]
  }
  data <- as.data.frame(data)

  frame <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  response <- stats::model.response(frame)
  if (!inherits(response, "Surv") || attr(response, "type") != "right") {
    stop("The left-hand side of `formula` must be Surv(time, status) ",
         "with right-censored data.")
  }
  x <- stats::model.matrix(attr(frame, "terms"), frame)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  if (ncol(x) == 0) {
    stop("`formula` has no covariates.")
  }

  coords_matrix <- resolve_coords(coords, data)
  location_id <- resolve_location(location, data)
  if (is.null(coords_matrix) && (is.null(location_id) || is.null(dmat))) {
    stop("Give `coords`, or both `location` and `dmat`.")
  }

  complete <- stats::complete.cases(x, unclass(response))
  if (!is.null(coords_matrix)) {
    complete <- complete & stats::complete.cases(coords_matrix)
  }
  if (!is.null(location_id)) {
    complete <- complete & !is.na(location_id)
  }

  x <- x[complete, , drop = FALSE]
  if (center) {
    x <- sweep(x, 2, colMeans(x))
  }
  if (!is.null(coords_matrix)) {
    coords_matrix <- coords_matrix[complete, , drop = FALSE]
  }
  if (!is.null(location_id)) {
    location_id <- location_id[complete]
  }
  locations <- build_locations(coords_matrix, location_id, dmat,
                               longlat, kernel, adaptive)

  list(
    x = x,
    time = as.numeric(response[complete, "time"]),
    status = as.integer(response[complete, "status"]),
    locations = locations,
    n_dropped = sum(!complete)
  )
}

# `coords` may be two column names, a one-sided formula (~ lon + lat) or a
# two-column matrix / data frame with one row per observation.
resolve_coords <- function(coords, data) {
  if (is.null(coords)) {
    return(NULL)
  }
  if (inherits(coords, "formula")) {
    coords <- all.vars(coords)
  }
  if (is.character(coords)) {
    if (length(coords) != 2 || !all(coords %in% names(data))) {
      stop("`coords` must name two columns of `data`.")
    }
    coords <- data[, coords]
  }
  coords <- as.matrix(coords)
  if (ncol(coords) != 2 || nrow(coords) != nrow(data)) {
    stop("`coords` must have two columns and one row per observation.")
  }
  storage.mode(coords) <- "double"
  unname(coords)
}

# `location` may be a column name or a vector with one value per observation.
resolve_location <- function(location, data) {
  if (is.null(location)) {
    return(NULL)
  }
  if (is.character(location) && length(location) == 1 && location %in% names(data)) {
    return(data[[location]])
  }
  if (length(location) != nrow(data)) {
    stop("`location` must be a column name or have one value per observation.")
  }
  location
}

sf_centroid_coordinates <- function(data) {
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is needed to read coordinates from an sf object.")
  }
  centroids <- suppressWarnings(sf::st_centroid(sf::st_geometry(data)))
  sf::st_coordinates(centroids)[, 1:2, drop = FALSE]
}
