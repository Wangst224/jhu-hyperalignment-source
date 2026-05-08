#' Haversine great-circle distance matrix on a unit sphere
#'
#' Calculate the great-circle distance between two sets of points on a unit sphere using the Haversine formula (for numerical stability).
#'
#' @param p1,p2 Matrices or vectors of spherical coordinates (theta, phi).
#'
#' @return A matrix of pair-wise great circle distances.
#'
#' @export
great_circle_distance = function(p1, p2) {
    # Check dimensions and convert vectors to matrices if necessary
    if (is.vector(p1)) p1 = matrix(p1, nrow = 1)
    if (is.vector(p2)) p2 = matrix(p2, nrow = 1)

    if (ncol(p1) != 2 || ncol(p2) != 2) {
        stop("Both p1 and p2 must be matrices with two columns.")
    }

    # Extract coordinates
    theta_1 = p1[, 1]; phi_1 = p1[, 2]
    theta_2 = p2[, 1]; phi_2 = p2[, 2]

    # First term
    d_theta = -outer(theta_1, theta_2, "-")
    term_1 = sin(d_theta/2)^2

    # Second term: part 1
    # Note that sin is used here instead of cos because theta is the polar angle from north pole, not the latitude.
    term_2_pt_1 = outer(sin(theta_1), sin(theta_2))

    # Second term: part 2
    d_phi = -outer(phi_1, phi_2, "-")
    term_2_pt_2 = sin(d_phi/2)^2

    term_2 = term_2_pt_1 * term_2_pt_2
    a = term_1 + term_2
    a[a < 0] = 0; a[a > 1] = 1

    return(2*asin(sqrt(a)))
}
