#' Great-circle distance between two sets of points
#'
#' Returns the angle in radians between every row of `X` and every row of `Y`.
#'
#' @param X,Y Matrices with columns x, y, z.
#'
#' @return A matrix with one row per row of `X` and one column per row of `Y`.
#'
#' @export
great_circle_distance = function(X, Y) {
    dots = X %*% t(Y)
    # Components of the cross products, computed directly so small angles stay accurate
    c1 = outer(X[, 2], Y[, 3]) - outer(X[, 3], Y[, 2])
    c2 = outer(X[, 3], Y[, 1]) - outer(X[, 1], Y[, 3])
    c3 = outer(X[, 1], Y[, 2]) - outer(X[, 2], Y[, 1])
    unname(atan2(sqrt(c1^2 + c2^2 + c3^2), dots))
}
