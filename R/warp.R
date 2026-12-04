# Rotation matrix of the L = 1 stream-function flow.
#
# With the coefficient layout of flow() (sin m = 1, m = 0, cos m = 1) and
# N = sqrt(3 / (4 pi)), the degree-1 stream function is
#   psi(x) = omega . x,  omega = N (a[3], a[1], a[2]),
# whose velocity grad(psi) x x = omega x x is constant in omega. Flowing for
# time 1 gives x(1) = exp([omega]_x) x(0), which by Rodrigues' formula is
#   R = I + sin(s)/s [omega]_x + (1 - cos(s))/s^2 [omega]_x^2,  s = |omega|.
# 1 - cos(s) is written as 2 sin(s/2)^2 to avoid cancellation for small s.
# See dev/notes/A1-rotation-matrix.pdf for the derivation.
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
#' * Length 8, 15, 24, ... (\eqn{L \ge 2}): the flow is integrated numerically
#'   with [flow()].
#'
#' @param spherical_coord A matrix with two columns: theta and phi, or a numeric vector of length 2 representing a single point.
#' @param params A numeric vector of stream-function coefficients of length \eqn{(L+1)^2 - 1} for some positive integer \eqn{L}.
#'
#' @return A matrix with two columns: transformed theta and transformed phi.
#'
#' @export
warp = function(spherical_coord, params) {
    n = length(params)
    L = sqrt(n + 1) - 1
    if (n < 3 || L != round(L)) {
        stop("length(params) must be (L+1)^2 - 1 for a positive integer L: 3, 8, 15, 24, ...")
    }

    if (L == 1) {
        # Points are rows, so x' = R x becomes P' = P R^T
        cartesian_to_spherical(spherical_to_cartesian(spherical_coord) %*% t(rotation_matrix(params)))
    } else {
        flow(spherical_coord, params, alpha = 1)
    }
}
