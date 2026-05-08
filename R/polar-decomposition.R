#' Polar decomposition of a matrix
#'
#' Compute the polar component of a matrix using Singular Value Decomposition (SVD).
#'
#' @param X A square matrix.
#'
#' @return The polar component of the matrix X.
#'
#' @export
polar = function(X) {
    if (!is.matrix(X) || nrow(X) != ncol(X)) {
        stop("Input X must be a square matrix.")
    }

    SVD = svd(X, nu = nrow(X), nv = ncol(X))
    return(SVD$u %*% t(SVD$v))
}
