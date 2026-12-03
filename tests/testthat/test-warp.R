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

test_that("longer params are passed to flow()", {
    set.seed(5)
    p = random_sphere_points(15, theta_margin = 0.5)
    a = 0.2 * rnorm(8)
    expect_equal(warp(p, a), flow(p, a, alpha = 1))
})

test_that("a = (0, c, 0) is a rotation about z by c * sqrt(3 / (4 pi))", {
    set.seed(2)
    p = random_sphere_points(30)
    c0 = 1.7
    expected = cbind(p[, 1], p[, 2] + c0 * sqrt(3/(4*pi)))
    expect_same_points(warp(p, c(0, c0, 0)), expected)
})

test_that("each coefficient rotates about the expected axis", {
    # a[3] -> x axis, a[1] -> y axis, a[2] -> z axis
    expect_equal(unname(rotation_from_coefficients(c(0, 0, 1))[1:2]), c(pi/2, 0))
    expect_equal(unname(rotation_from_coefficients(c(1, 0, 0))[1:2]), c(pi/2, pi/2))
    expect_equal(unname(rotation_from_coefficients(c(0, 1, 0))[1]), 0)
    expect_equal(unname(rotation_from_coefficients(c(0, 0, 2))[3]), 2 * sqrt(3/(4*pi)))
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
