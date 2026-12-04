#' Great-circle distance matrix on a sphere
#'
#' Calculate the great-circle distance (the angle in radians) between two sets
#' of points on a sphere centred at the origin. The distance is accurate for
#' all pairs, from coincident to opposite points.
#'
#' @param x1,x2 Matrices with three columns (x, y, z), or vectors of length 3
#'   for a single point. The points can have any nonzero radius.
#'
#' @return A matrix of pair-wise great circle distances.
#'
#' @export
great_circle_distance = function(x1, x2) {
    if (is.vector(x1)) x1 = matrix(x1, nrow = 1)
    if (is.vector(x2)) x2 = matrix(x2, nrow = 1)

    if (ncol(x1) != 3 || ncol(x2) != 3) {
        stop("Both x1 and x2 must be matrices with three columns (x, y, z).")
    }

    angle_matrix(x1, x2)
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
