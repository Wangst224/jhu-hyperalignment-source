# 3 x 3 rotation matrix of the flow with L = 1 coefficients `a`, so that
# warp(p, a) rotates the points p by it. Zero coefficients give the identity.
rotation_matrix = function(a) {
    if (length(a) != 3) {
        stop("Rotation parameters must be the 3 coefficients of a degree-1 stream function.")
    }

    omega = sqrt(3/(4*pi)) * c(a[3], a[1], a[2])
    s = sqrt(sum(omega^2))
    if (s == 0) {
        return(diag(3))
    }

    # [omega]_x, the matrix with [omega]_x v = omega x v
    K = matrix(c(       0,  omega[3], -omega[2],
                -omega[3],         0,  omega[1],
                 omega[2], -omega[1],         0), nrow = 3)

    diag(3) + (sin(s) / s) * K + (2 * sin(s / 2)^2 / s^2) * (K %*% K)
}

#' Warp points on a sphere by a stream-function flow
#'
#' Transforms points on the unit sphere by flowing along the stream function with
#' coefficients `params` for integration time 1. The degree \eqn{L} is
#' determined by `length(params)`, which must be \eqn{(L+1)^2 - 1}:
#'
#' * Length 3 (\eqn{L = 1}): the flow is a rigid rotation, computed exactly as
#'   a rotation matrix.
#' * Length 8, 15, 24, ... (\eqn{L \ge 2}): all points are moved together with
#'   `n_steps` fixed Runge-Kutta (RK4) steps. With `n_steps` fixed, the result
#'   changes smoothly with `params`. Larger coefficients or a higher \eqn{L}
#'   need more steps for the same accuracy.
#'
#' The inputs are not checked here: [CV_MSE()] checks them before calling this
#' function.
#'
#' @param coords A matrix of unit vectors with three columns (x, y, z), one row per point.
#' @param params A numeric vector of stream-function coefficients of length \eqn{(L+1)^2 - 1} for some positive integer \eqn{L}.
#' @param n_steps Number of RK4 steps for \eqn{L \ge 2}. Ignored for length-3 `params`.
#'
#' @return A matrix with three columns (x, y, z): the warped points on the unit sphere.
#'
#' @export
warp = function(coords, params, n_steps = 100) {
    L = sqrt(length(params) + 1) - 1

    if (L == 1) {
        # Points are rows, so x' = R x becomes X' = X R^T
        out = coords %*% t(rotation_matrix(params))
    } else {
        out = flow_rk4(coords, params, n_steps)
        if (any(!is.finite(out))) {
            stop("The flow diverged: increase n_steps or use smaller coefficients.")
        }
    }
    colnames(out) = c("x", "y", "z")
    out
}
