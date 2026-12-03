#' Contiguous cross-validation splits
#'
#' Splits the row indices `1:n` (time points) into `K` folds of consecutive
#' rows, with fold sizes differing by at most one. Consecutive folds keep
#' neighbouring, correlated time points together. The default `K = n` gives
#' leave-one-out cross-validation.
#'
#' @param n Number of rows (time points) of the data matrix.
#' @param K Number of folds, a whole number between 2 and `n`. Defaults to `n`.
#'
#' @return A list of `K` integer vectors that partition `1:n`, suitable as the `splits` argument of [CV_MSE()].
#'
#' @export
make_splits = function(n, K = n) {
    if (length(n) != 1 || n != round(n) || n < 2) {
        stop("n must be a whole number of at least 2.")
    }
    if (length(K) != 1 || K != round(K) || K < 2 || K > n) {
        stop("K must be a whole number between 2 and n.")
    }

    sizes = diff(round(seq(0, n, length.out = K + 1)))
    unname(split(seq_len(n), rep(seq_len(K), times = sizes)))
}
