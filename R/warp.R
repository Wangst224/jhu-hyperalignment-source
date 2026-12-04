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

#' Warp spherical coordinates by a stream-function flow
#'
#' Transforms points on the sphere by flowing along the stream function with
#' coefficients `params` for integration time 1 (see [flow()]). The degree
#' \eqn{L} is determined by `length(params)`, which must be \eqn{(L+1)^2 - 1}:
#'
#' * Length 3 (\eqn{L = 1}): the flow is a rigid rotation. It is computed
#'   exactly as a rotation matrix (Rodrigues' formula) instead of by numerical
#'   integration, so it is faster and agrees with `flow(spherical_coord, params)`.
#' * Length 8, 15, 24, ... (\eqn{L \ge 2}): all points are moved together in
#'   Cartesian coordinates with `n_steps` fixed Runge-Kutta (RK4) steps. With
#'   `n_steps` fixed, the result changes smoothly with `params`. Larger
#'   coefficients or a higher \eqn{L} need more steps for the same accuracy.
#'
#' @param spherical_coord A matrix with two columns: theta and phi, or a numeric vector of length 2 representing a single point.
#' @param params A numeric vector of stream-function coefficients of length \eqn{(L+1)^2 - 1} for some positive integer \eqn{L}.
#' @param n_steps Number of RK4 steps for \eqn{L \ge 2}. Ignored for length-3 `params`.
#'
#' @return A matrix with two columns: transformed theta and transformed phi.
#'
#' @export
warp = function(spherical_coord, params, n_steps = 100) {
    n = length(params)
    L = sqrt(n + 1) - 1
    if (n < 3 || L != round(L)) {
        stop("length(params) must be (L+1)^2 - 1 for a positive integer L: 3, 8, 15, 24, ...")
    }

    if (L == 1) {
        # Points are rows, so x' = R x becomes P' = P R^T
        return(cartesian_to_spherical(spherical_to_cartesian(spherical_coord) %*% t(rotation_matrix(params))))
    }

    check_n_steps(n_steps)
    moved = flow_rk4(spherical_to_cartesian(spherical_coord), params, n_steps)
    if (any(!is.finite(moved))) {
        stop("The flow diverged: increase n_steps or use smaller coefficients.")
    }
    cartesian_to_spherical(moved)
}

check_n_steps = function(n_steps) {
    if (!is.numeric(n_steps) || length(n_steps) != 1 || !is.finite(n_steps) ||
        n_steps < 1 || n_steps != round(n_steps)) {
        stop("n_steps must be a single positive whole number.")
    }
}
