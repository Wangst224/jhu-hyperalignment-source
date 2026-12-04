# Compare points on the sphere in Cartesian form, so that phi wrap-around and
# the undefined phi at the poles do not cause false failures.
expect_same_points = function(p, q, tolerance = 1e-8) {
    expect_equal(
        unname(spherical_to_cartesian(p)),
        unname(spherical_to_cartesian(q)),
        tolerance = tolerance
    )
}

test_that("length-3 params (exact rotation) agree with the numerical L = 1 flow", {
    set.seed(1)
    p = random_sphere_points(40)
    for (i in 1:5) {
        a = rnorm(3)
        expect_same_points(warp(p, a), flow(p, a), tolerance = 1e-5)
    }
})

test_that("longer params agree with the numerical flow(), also near the poles", {
    set.seed(5)
    near_poles = cbind(theta = c(1e-3, 0.05, pi - 1e-3, pi - 0.05), phi = c(0.3, 2, 4, 5.5))
    p = rbind(random_sphere_points(30), near_poles)
    for (a in list(0.5 * rnorm(8), 0.3 * rnorm(15))) {
        expect_same_points(warp(p, a), flow(p, a), tolerance = 1e-5)
    }
})

test_that("invalid n_steps is rejected for flows but ignored for rotations", {
    p = random_sphere_points(5)
    expect_error(warp(p, rep(0.1, 8), n_steps = 0), "n_steps must be")
    expect_error(warp(p, rep(0.1, 8), n_steps = 2.5), "n_steps must be")
    expect_silent(warp(p, rep(0.1, 3), n_steps = 0))
})

test_that("a = (0, c, 0) is a rotation about z by c * sqrt(3 / (4 pi))", {
    set.seed(2)
    p = random_sphere_points(30)
    c0 = 1.7
    expected = cbind(p[, 1], p[, 2] + c0 * sqrt(3/(4*pi)))
    expect_same_points(warp(p, c(0, c0, 0)), expected)
})

test_that("each coefficient rotates about the expected axis", {
    # a[3] -> x axis, a[1] -> y axis, a[2] -> z axis: the axis is left fixed
    expect_equal(drop(rotation_matrix(c(0, 0, 1)) %*% c(1, 0, 0)), c(1, 0, 0))
    expect_equal(drop(rotation_matrix(c(1, 0, 0)) %*% c(0, 1, 0)), c(0, 1, 0))
    expect_equal(drop(rotation_matrix(c(0, 1, 0)) %*% c(0, 0, 1)), c(0, 0, 1))
    # The angle is sqrt(3 / (4 pi)) |a|, read off from trace(R) = 1 + 2 cos(angle)
    expect_equal(sum(diag(rotation_matrix(c(0, 0, 2)))), 1 + 2 * cos(2 * sqrt(3/(4*pi))))
})

test_that("rotation_matrix() is a proper rotation, continuous at zero", {
    set.seed(4)
    for (a in list(rnorm(3), 5 * rnorm(3), 1e-9 * rnorm(3))) {
        R = rotation_matrix(a)
        expect_equal(crossprod(R), diag(3), tolerance = 1e-12)
        expect_equal(det(R), 1, tolerance = 1e-12)
    }
    expect_identical(rotation_matrix(rep(0, 3)), diag(3))
    # For small a, R is I + [omega]_x to first order
    a = 1e-7 * c(1, 2, 3)
    w = sqrt(3/(4*pi)) * c(a[3], a[1], a[2])
    K = matrix(c(0, w[3], -w[2], -w[3], 0, w[1], w[2], -w[1], 0), 3)
    expect_equal(rotation_matrix(a), diag(3) + K, tolerance = 1e-13)
})

test_that("length-3 params match rigid_body_rotation() with the same axis and angle", {
    set.seed(6)
    p = random_sphere_points(50)
    # (theta, phi, alpha) axis-angle, including axes at and near the poles
    rotations = list(c(1.0, 2.0, 0.7), c(0, 0, 1.3), c(1e-6, 0.5, 2.0), c(pi - 1e-6, 4.0, 0.4), c(2.5, 5.5, 3.0))
    for (r in rotations) {
        a = c(sin(r[1])*sin(r[2]), cos(r[1]), sin(r[1])*cos(r[2])) * r[3] / sqrt(3/(4*pi))
        expect_same_points(warp(p, a), rigid_body_rotation(p, r), tolerance = 1e-12)
    }
})

test_that("zero coefficients give the identity", {
    set.seed(3)
    p = random_sphere_points(20)
    expect_same_points(warp(p, rep(0, 3)), p)
    expect_same_points(warp(p, rep(0, 8)), p)
})

test_that("invalid parameter lengths are rejected", {
    for (n in c(0, 1, 2, 4, 5, 9)) {
        expect_error(warp(c(1, 1), rep(0, n)), "length\\(params\\)")
    }
})
