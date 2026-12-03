# Shared helpers for the tests. testthat loads helper-*.R files before the tests.

# Random points on the sphere as (theta, phi), kept away from the poles and
# from the phi = 0 / 2*pi seam unless asked otherwise.
random_sphere_points = function(n, theta_margin = 0.05, phi_margin = 0.01) {
    cbind(
        theta = runif(n, theta_margin, pi - theta_margin),
        phi = runif(n, phi_margin, 2*pi - phi_margin)
    )
}
