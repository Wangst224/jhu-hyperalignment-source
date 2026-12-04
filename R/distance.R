#' Great-circle distance matrix on a unit sphere
#'
#' Calculate the great-circle distance between two sets of points on a unit
#' sphere. The distance is accurate for all pairs, from coincident to opposite
#' points.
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

    angle_matrix(spherical_to_cartesian(p1), spherical_to_cartesian(p2))
}

# Angles between the rows of X and the rows of Y (both with 3 columns).
angle_matrix = function(X, Y) {
    dots = X %*% t(Y)
    # Components of the cross products, computed directly so small angles stay accurate
    c1 = outer(X[, 2], Y[, 3]) - outer(X[, 3], Y[, 2])
    c2 = outer(X[, 3], Y[, 1]) - outer(X[, 1], Y[, 3])
    c3 = outer(X[, 1], Y[, 2]) - outer(X[, 2], Y[, 1])
    unname(atan2(sqrt(c1^2 + c2^2 + c3^2), dots))
}
