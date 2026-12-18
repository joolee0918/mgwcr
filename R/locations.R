# Locations and kernel weights.
#
# Several observations may share one location (all residents of a county, for
# example).  A "locations" object stores each distinct location once:
#
#   index         location number (1..G) of every observation
#   id            label of every location
#   coords        G x 2 matrix of coordinates, or NULL if only distances are known
#   distance      G x G matrix of distances between locations
#   size          number of observations at every location
#   kernel        kernel name;  adaptive: TRUE for nearest-neighbour bandwidths

kernel_codes <- c(gaussian = 0L, exponential = 1L, bisquare = 2L)

# Build the locations object from what the user supplied.
build_locations <- function(coords, location_id, dmat, longlat, kernel, adaptive) {
  if (is.null(location_id)) {
    location_id <- paste(coords[, 1], coords[, 2], sep = "_")
    labels_are_generated <- TRUE
  } else {
    labels_are_generated <- FALSE
  }
  id <- unique(location_id)
  index <- match(location_id, id)
  first_row <- match(id, location_id)

  location_coords <- NULL
  if (!is.null(coords)) {
    location_coords <- coords[first_row, , drop = FALSE]
    colnames(location_coords) <- c("x", "y")
  }

  if (is.null(dmat)) {
    distance <- gw_distance(location_coords, longlat = longlat)
  } else {
    distance <- distance_from_user_matrix(dmat, id)
  }

  locations <- list(
    index = index,
    id = if (labels_are_generated) seq_along(id) else id,
    coords = location_coords,
    distance = distance,
    size = tabulate(index, nbins = length(id)),
    n_locations = length(id),
    max_distance = max(distance),
    kernel = kernel,
    adaptive = adaptive
  )
  if (adaptive) {
    locations <- add_neighbour_table(locations)
  }
  locations
}

# Pick the rows and columns of a user-supplied distance matrix by location id.
distance_from_user_matrix <- function(dmat, id) {
  dmat <- as.matrix(dmat)
  if (is.null(rownames(dmat)) || is.null(colnames(dmat))) {
    stop("`dmat` needs row and column names that match the values of `location`.")
  }
  missing_id <- setdiff(as.character(id), rownames(dmat))
  if (length(missing_id) > 0) {
    stop("Locations missing from `dmat`: ",
         paste(utils::head(missing_id, 5), collapse = ", "))
  }
  distance <- dmat[as.character(id), as.character(id), drop = FALSE]
  diag(distance) <- 0
  unname(distance)
}

# For adaptive bandwidths: for every location, the other locations sorted by
# distance together with the running number of observations they hold.
add_neighbour_table <- function(locations) {
  n_locations <- locations$n_locations
  sorted_distance <- matrix(0, n_locations, n_locations)
  cumulative_size <- matrix(0, n_locations, n_locations)
  for (g in seq_len(n_locations)) {
    nearest_first <- order(locations$distance[g, ])
    sorted_distance[g, ] <- locations$distance[g, nearest_first]
    cumulative_size[g, ] <- cumsum(locations$size[nearest_first])
  }
  locations$sorted_distance <- sorted_distance
  locations$cumulative_size <- cumulative_size
  locations
}

# Adaptive bandwidth of every location: the distance within which it finds
# its `n_neighbours` nearest observations (never zero).
adaptive_bandwidths <- function(locations, n_neighbours) {
  n_neighbours <- min(n_neighbours, sum(locations$size))
  reached <- locations$cumulative_size >= n_neighbours
  column <- max.col(reached, ties.method = "first")
  rows <- seq_len(locations$n_locations)
  bandwidth <- locations$sorted_distance[cbind(rows, column)]

  smallest_positive <- apply(locations$sorted_distance, 1, function(d) min(d[d > 0]))
  pmax(bandwidth, smallest_positive)
}

# Bandwidth of every location for one value of the bandwidth parameter:
# a distance shared by all locations (fixed), or the distance within which
# each location finds that many nearest observations (adaptive).
location_bandwidths <- function(locations, bandwidth) {
  if (locations$adaptive) {
    adaptive_bandwidths(locations, round(bandwidth))
  } else {
    rep(bandwidth, locations$n_locations)
  }
}

# G x G matrix of kernel weights (needed only for the hat matrix of MGWCR).
location_weights <- function(locations, bandwidth) {
  kernel_weight_matrix_cpp(locations$distance,
                           location_bandwidths(locations, bandwidth),
                           kernel_codes[[locations$kernel]])
}

# Default interval in which bandwidths are searched.
bandwidth_range <- function(locations) {
  if (locations$adaptive) {
    n <- sum(locations$size)
    c(lower = min(20, n), upper = n)
  } else {
    c(lower = locations$max_distance / 5000, upper = locations$max_distance)
  }
}
