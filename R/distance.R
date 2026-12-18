#' Distances between locations
#'
#' Computes the matrix of distances between all pairs of points.
#'
#' @param coords A two-column matrix or data frame of coordinates. With
#'   `longlat = TRUE` the first column is longitude and the second latitude,
#'   both in decimal degrees.
#' @param longlat If `FALSE` (default) Euclidean distances in the units of
#'   `coords`; if `TRUE` great-circle distances in kilometres on the WGS-84
#'   ellipsoid.
#'
#' @return A symmetric matrix with one row and column per point.
#'
#' @examples
#' gw_distance(cbind(c(0, 3), c(0, 4)))
#' # Albany and Buffalo, New York (about 420 km)
#' gw_distance(cbind(c(-73.76, -78.88), c(42.65, 42.89)), longlat = TRUE)
#' @export
gw_distance <- function(coords, longlat = FALSE) {
  coords <- as.matrix(coords)
  if (ncol(coords) != 2) {
    stop("`coords` must have two columns.")
  }
  if (longlat) {
    distance <- great_circle_distance(coords[, 1], coords[, 2])
  } else {
    distance <- as.matrix(stats::dist(coords))
  }
  unname(distance)
}

# Great-circle distance in km on the WGS-84 ellipsoid (Andoyer-Lambert
# formula, the same one used by sp::spDists(longlat = TRUE) and GWmodel).
great_circle_distance <- function(longitude, latitude) {
  equatorial_radius_km <- 6378.137
  flattening <- 1 / 298.257223563
  lat <- latitude * pi / 180
  lon <- longitude * pi / 180

  mean_lat <- outer(lat, lat, "+") / 2
  half_lat_diff <- outer(lat, lat, "-") / 2
  half_lon_diff <- outer(lon, lon, "-") / 2

  sin2_mean_lat <- sin(mean_lat)^2
  cos2_mean_lat <- cos(mean_lat)^2
  sin2_lat_diff <- sin(half_lat_diff)^2
  cos2_lat_diff <- cos(half_lat_diff)^2
  sin2_lon_diff <- sin(half_lon_diff)^2
  cos2_lon_diff <- cos(half_lon_diff)^2

  s <- sin2_lat_diff * cos2_lon_diff + cos2_mean_lat * sin2_lon_diff
  c <- cos2_lat_diff * cos2_lon_diff + sin2_mean_lat * sin2_lon_diff
  angle <- atan(sqrt(s / c))
  r <- sqrt(s * c) / angle
  spherical_distance <- 2 * angle * equatorial_radius_km
  correction_1 <- (3 * r - 1) / (2 * c)
  correction_2 <- (3 * r + 1) / (2 * s)

  distance <- spherical_distance *
    (1 + flattening * correction_1 * sin2_mean_lat * cos2_lat_diff -
       flattening * correction_2 * cos2_mean_lat * sin2_lat_diff)
  distance[s == 0] <- 0   # identical points
  distance
}
