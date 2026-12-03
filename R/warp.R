# Convert L = 1 stream-function coefficients into the (theta, phi, alpha)
# axis-angle parameters used by rigid_body_rotation().
#
# With the coefficient layout of flow() (sin m = 1, m = 0, cos m = 1) and
# N = sqrt(3 / (4 pi)), the degree-1 stream function is
#   psi = N (a[3] x + a[1] y + a[2] z) = N (omega0 . x),  omega0 = (a[3], a[1], a[2]),
# whose flow dx/dt = grad(psi) x x = N omega0 x x is a rotation about omega0
# with angular speed N |omega0|. At integration time 1 this is a rotation by
# angle |omega| about axis omega / |omega|, with omega = N omega0.
rotation_from_coefficients = function(a) {
    if (length(a) != 3) {
        stop("Rotation parameters must be the 3 coefficients of a degree-1 stream function.")
    }

    omega = sqrt(3/(4*pi)) * c(a[3], a[1], a[2])
    angle = sqrt(sum(omega^2))
    if (angle == 0) {
        return(c(theta = 0, phi = 0, alpha = 0))
    }

    axis = cartesian_to_spherical(omega / angle)
    c(theta = axis[1, 1], phi = axis[1, 2], alpha = angle)
}

#' Warp spherical coordinates by a stream-function flow
#'
#' Transforms points on the sphere by flowing along the stream function with
#' coefficients `params` for integration time 1 (see [flow()]). The degree
#' \eqn{L} is determined by `length(params)`, which must be \eqn{(L+1)^2 - 1}:
#'
#' * Length 3 (\eqn{L = 1}): the flow is a rigid rotation. It is computed
#'   exactly with [rigid_body_rotation()] instead of by numerical integration,
#'   so it is faster and agrees with `flow(spherical_coord, params)`.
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
        rigid_body_rotation(spherical_coord, rotation_from_coefficients(params))
    } else {
        flow(spherical_coord, params, alpha = 1)
    }
}
