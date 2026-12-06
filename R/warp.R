# 3 x 3 rotation matrix of the flow with L = 1 coefficients `a`, so that
# warp(p, a) rotates the points p by it. Zero coefficients give the identity.
rotation_matrix = function(a) {
    omega = sqrt(3/(4*pi)) * c(a[3], a[1], a[2])
    s = sqrt(sum(omega^2))
    if (s == 0) {
        return(diag(3))
    }

    # [omega]_x, the matrix with [omega]_x v = omega x v
    K = matrix(c(        0, -omega[3],  omega[2],
                  omega[3],         0, -omega[1],
                 -omega[2],  omega[1],         0), nrow = 3, byrow = TRUE)

    diag(3) + (sin(s) / s) * K + (2 * sin(s / 2)^2 / s^2) * (K %*% K)
}

#' Warp points on the unit sphere
#'
#' Moves the points by a rotation (3 parameters) or by a smooth flow (8, 15,
#' 24, ... parameters).
#'
#' @param coords Unit vectors: a matrix with columns x, y, z.
#' @param params Warp parameters.
#' @param n_steps Number of integration steps for flows.
#'
#' @return The warped points, as a matrix with columns x, y, z.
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
