rodrigues = function(u, alpha) {
    # Calculate the Rodrigues' rotation matrix given a rotation axis u and rotation angle alpha.
    # u: A numeric vector of length 3 representing the rotation axis.
    # alpha: A numeric value representing the rotation angle in radians.

    if (length(u) != 3) {
        stop("Rotation axis u must be a numeric vector of length 3.")
    }

    u = u / sqrt(sum(u^2))  # Normalize the rotation axis
    K = matrix(
        c(0, -u[3], u[2],
          u[3], 0, -u[1],
          -u[2], u[1], 0),
        nrow = 3, byrow = TRUE
    )

    rod = diag(3) + sin(alpha) * K + (1 - cos(alpha)) * (K %*% K)

    return(rod)
}

#' Rigid body rotation on spherical coordinates
#'
#' Perform a rigid body rotation on spherical coordinates using Rodrigues' rotation formula.
#'
#' @param spherical_coord A matrix with two columns: theta (polar angle) and phi (azimuthal angle).
#' @param rotation A numeric vector of length 3 representing the rotation parameters (theta, phi, alpha): (theta, phi) for the rotation axis in spherical coordinates, and alpha for the rotation angle in radians.
#'
#' @return A matrix with two columns: rotated theta and rotated phi.
#'
#' @export
rigid_body_rotation = function(spherical_coord, rotation) {
    if (is.vector(spherical_coord)) {
        spherical_coord = matrix(spherical_coord, nrow = 1)
    }

    cartesian_coord = spherical_to_cartesian(spherical_coord)
    u = spherical_to_cartesian(rotation[1:2])
    alpha = rotation[3]
    rod = rodrigues(u, alpha)

    return((cartesian_coord %*% t(rod)) |> cartesian_to_spherical())
}
