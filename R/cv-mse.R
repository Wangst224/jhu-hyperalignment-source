#' Cross-validated mean squared error objective for a warp-regularized Procrustes alignment
#'
#' Builds the objective function to minimize over the warp parameters. The
#' returned function takes `params`, warps the locations with [warp()],
#' builds the similarity matrix \eqn{S_{ij} = \exp(-\delta \, d(T(v_i), v_j))}
#' from great-circle distances, and for each fold fits
#' \eqn{R = \mathrm{polar}(X_{train}^\top M_{train} + \gamma S)} on the training
#' rows and computes the mean squared error of \eqn{X_{test} R} against
#' \eqn{M_{test}}. It returns the average over folds, with every fold weighted
#' equally whatever its size. [make_splits()] makes folds whose sizes differ
#' by at most one, so every row counts about equally.
#'
#' With `gamma = 0` the warp has no effect, and if a fold has fewer training
#' rows than columns of `X` the fitted \eqn{R} is not unique, so the result
#' depends on rounding.
#'
#' The inputs are checked, and everything that does not depend on `params`
#' (including \eqn{X^\top M}) is computed, once when the objective is built, so
#' repeated evaluations (for example by [stats::optim()]) do not redo this work.
#'
#' @param X Data matrix: Stacking of frames (t x V).
#' @param M Target matrix with the same dimensions as X.
#' @param splits A list of indices for cross-validation splits. The elements should be numeric vectors and form a partition of the row indices of X and M. See [make_splits()].
#' @param coords A matrix with three columns (x, y, z), one row per column of X:
#'   the locations as points on a sphere centred at the origin. All points must
#'   come from the same sphere; its radius does not matter, as each row is
#'   scaled to unit length.
#' @param gamma Regularization parameter.
#' @param delta Scaling parameter for similarity computation.
#' @param n_steps Number of RK4 steps used by [warp()] for flows with \eqn{L \ge 2}. Kept fixed so the objective is smooth in `params`.
#'
#' @return A function of `params` (stream-function coefficients passed to
#'   [warp()]: length 3 for a rotation, \eqn{(L+1)^2 - 1} for a flow of degree
#'   \eqn{L}) that returns the cross-validated mean squared error.
#'
#' @examples
#' \dontrun{
#' objective = CV_MSE(X, M, make_splits(nrow(X)), coords, gamma = 1, delta = 1)
#' objective(c(0.1, 0.2, 0.3))
#' optim(rep(0, 3), objective)
#' }
#'
#' @export
CV_MSE = function(X, M, splits, coords, gamma, delta, n_steps = 100) {
    check_inputs(X, M, splits, coords, gamma, delta, n_steps)
    coords = unit_coords(coords)
    XtM = crossprod(X, M)

    function(params) {
        warped = warp(coords, params, n_steps)
        S = exp(-delta * angle_matrix(warped, coords))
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
