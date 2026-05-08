#' Coordinate conversion: Spherical to Cartesian
#'
#' Convert spherical coordinates (theta, phi) to Cartesian coordinates (x, y, z).
#'
#' @param spherical_coord A matrix with 2 columns or a vector of length 2: theta (polar angle) and phi (azimuthal angle).
#' @param r A single numeric value for radius (default is 1).
#'
#' @return A matrix with three columns: x, y, z.
#'
#' @export
spherical_to_cartesian = function(spherical_coord, r = 1) {
    if (is.vector(spherical_coord)) {
        spherical_coord = matrix(spherical_coord, nrow = 1)
    }

    theta = spherical_coord[, 1]
    phi = spherical_coord[, 2]

    if (length(r) != 1) {
        stop("Radius r must be a single numeric value.")
    }

    x = r * sin(theta) * cos(phi)
    y = r * sin(theta) * sin(phi)
    z = r * cos(theta)

    return(cbind(x, y, z))
}

#' Coordinate conversion: Cartesian to spherical
#'
#' Convert Cartesian coordinates (x, y, z) to spherical coordinates (theta, phi).
#'
#' @param cartesian_coord A matrix with 3 columns or a vector of length 3: x, y, z.
#'
#' @return A matrix with two columns: theta and phi.
#'
#' @export
cartesian_to_spherical = function(cartesian_coord) {
    if (is.vector(cartesian_coord)) {
        cartesian_coord = matrix(cartesian_coord, nrow = 1)
    }

    x = cartesian_coord[, 1]
    y = cartesian_coord[, 2]
    z = cartesian_coord[, 3]

    r = sqrt(x^2 + y^2 + z^2)
    theta = acos(z / r)
    phi = atan2(y, x)
    phi[phi < 0] = phi[phi < 0] + 2 * pi

    return(cbind(theta, phi))
}
