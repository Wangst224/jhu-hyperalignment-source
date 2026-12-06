#' Cross-validated objective for smooth Procrustes alignment
#'
#' Builds the function to minimize over the warp parameters: it returns the
#' cross-validated mean squared error of aligning `X` to `M`.
#'
#' @param X Data matrix (time points x locations).
#' @param M Template matrix with the same dimensions as `X`.
#' @param splits Cross-validation folds: a list of row indices that together
#'   cover every row once. See [make_splits()].
#' @param coords Locations on a sphere: a matrix with columns x, y, z and one
#'   row per column of `X`.
#' @param gamma Regularization weight, a number > 0.
#' @param delta Similarity decay rate, a number > 0.
#' @param n_steps Number of integration steps for flows.
#'
#' @return A function of the warp parameters (length 3 for a rotation, 8, 15,
#'   24, ... for a flow) that returns the cross-validated error.
#'
#' @examples
#' \dontrun{
#' objective = CV_MSE(X, M, make_splits(nrow(X)), coords, gamma = 1, delta = 1)
#' optim(c(0.1, 0.1, 0.1), objective)
#' }
#'
#' @export
CV_MSE = function(X, M, splits, coords, gamma, delta, n_steps = 100) {
    check_inputs(X, M, splits, coords, gamma, delta, n_steps)
    coords = coords / sqrt(rowSums(coords^2))
    XtM = crossprod(X, M)

    function(params) {
        if (!is.numeric(params) || any(!is.finite(params))) {
            stop("params must be a vector of finite numbers.")
        }
        L = sqrt(length(params) + 1) - 1
        if (length(params) < 3 || L != round(L)) {
            stop("length(params) must be (L+1)^2 - 1 for a positive integer L: 3, 8, 15, 24, ...")
        }
        warped = warp(coords, params, n_steps)
        S = exp(-delta * great_circle_distance(warped, coords))
        cv_error(S, X, M, XtM, splits, gamma)
    }
}

# Average test MSE over folds for a given similarity matrix S. The training
# cross-product of each fold is t(X) %*% M minus the test rows' contribution,
# so only one V x V cross-product (XtM) is stored.
cv_error = function(S, X, M, XtM, splits, gamma) {
    mse = vapply(splits, function(test_index) {
        X_test = X[test_index, , drop = FALSE]
        M_test = M[test_index, , drop = FALSE]
        R = polar(XtM - crossprod(X_test, M_test) + gamma * S)
        mean((X_test %*% R - M_test)^2)
    }, numeric(1))
    mean(mse)
}
