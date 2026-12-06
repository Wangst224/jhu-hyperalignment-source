#' Orthogonal factor of the polar decomposition
#'
#' @param X A square matrix.
#'
#' @return The orthogonal matrix closest to `X`.
#'
#' @export
polar = function(X) {
    s = La.svd(X)
    s$u %*% s$vt
}
