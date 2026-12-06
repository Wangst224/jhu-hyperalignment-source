# Validate the inputs fixed when building the CV_MSE() objective.
# Stops with a message naming the problem; returns invisible(TRUE) otherwise.
check_inputs = function(X, M, splits, coords, gamma, delta, n_steps) {
    is_scalar = function(x) is.numeric(x) && length(x) == 1 && is.finite(x)

    # Data matrices
    if (!is.matrix(X) || !is.numeric(X)) stop("X must be a numeric matrix.")
    if (!is.matrix(M) || !is.numeric(M)) stop("M must be a numeric matrix.")
    if (!identical(dim(X), dim(M))) {
        stop(sprintf("X and M must have the same dimensions (X is %d x %d, M is %d x %d).",
                     nrow(X), ncol(X), nrow(M), ncol(M)))
    }
    if (any(!is.finite(X))) stop("X contains NA, NaN or infinite values.")
    if (any(!is.finite(M))) stop("M contains NA, NaN or infinite values.")

    # Coordinates
    if (!is.matrix(coords) || !is.numeric(coords) || ncol(coords) != 3) {
        stop("coords must be a numeric matrix with three columns (x, y, z).")
    }
    if (any(!is.finite(coords))) stop("coords contains NA, NaN or infinite values.")
    if (any(rowSums(coords^2) == 0)) stop("coords contains a point at the origin.")
    if (nrow(coords) != ncol(X)) {
        stop(sprintf("coords must have one row per column of X (%d rows, X has %d columns).",
                     nrow(coords), ncol(X)))
    }

    # Splits
    n = nrow(X)
    if (!is.list(splits) || length(splits) < 2) {
        stop("splits must be a list of at least 2 folds.")
    }
    for (s in splits) {
        if (!is.numeric(s) || length(s) == 0 || anyNA(s) || any(s != round(s))) {
            stop("Each fold in splits must be a non-empty vector of whole numbers.")
        }
    }
    idx = unlist(splits)
    if (any(idx < 1 | idx > n)) stop(sprintf("splits contains row indices outside 1:%d.", n))
    if (anyDuplicated(idx)) stop("splits contains a row index in more than one fold.")
    if (length(idx) != n) stop(sprintf("splits does not cover every row of X (%d of %d rows).", length(idx), n))

    # Tuning parameters
    if (!is_scalar(gamma) || gamma <= 0) stop("gamma must be a single finite number > 0.")
    if (!is_scalar(delta) || delta <= 0) stop("delta must be a single finite number > 0.")
    if (!is_scalar(n_steps) || n_steps < 1 || n_steps != round(n_steps)) {
        stop("n_steps must be a single positive whole number.")
    }

    invisible(TRUE)
}
