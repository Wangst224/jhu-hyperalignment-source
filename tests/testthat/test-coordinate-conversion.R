test_that("spherical_to_cartesian maps known points correctly", {
    expect_equal(unname(spherical_to_cartesian(c(0, 0))), matrix(c(0, 0, 1), 1))
    expect_equal(unname(spherical_to_cartesian(c(pi, 0))), matrix(c(0, 0, -1), 1))
    expect_equal(unname(spherical_to_cartesian(c(pi/2, 0))), matrix(c(1, 0, 0), 1))
    expect_equal(unname(spherical_to_cartesian(c(pi/2, pi/2))), matrix(c(0, 1, 0), 1))
    expect_equal(unname(spherical_to_cartesian(c(pi/2, pi))), matrix(c(-1, 0, 0), 1))
})

test_that("cartesian_to_spherical maps known points correctly and ignores the radius", {
    expect_equal(unname(cartesian_to_spherical(c(0, 0, 5))), matrix(c(0, 0), 1))
    expect_equal(unname(cartesian_to_spherical(c(0, 0, -1))), matrix(c(pi, 0), 1))
    expect_equal(unname(cartesian_to_spherical(c(2, 0, 0))), matrix(c(pi/2, 0), 1))
    expect_equal(unname(cartesian_to_spherical(c(0, -1, 0))), matrix(c(pi/2, 3*pi/2), 1))
})

test_that("cartesian_to_spherical returns phi in [0, 2*pi)", {
    set.seed(1)
    out = cartesian_to_spherical(matrix(rnorm(300), ncol = 3))
    expect_true(all(out[, "phi"] >= 0 & out[, "phi"] < 2*pi))
    expect_true(all(out[, "theta"] >= 0 & out[, "theta"] <= pi))
})

test_that("spherical -> Cartesian -> spherical returns the same points", {
    set.seed(2)
    p = random_sphere_points(100)
    expect_equal(unname(cartesian_to_spherical(spherical_to_cartesian(p))), unname(p))
})

test_that("theta is accurate next to the poles", {
    for (theta in c(1e-10, 1e-6, pi - 1e-6, pi - 1e-10)) {
        p = spherical_to_cartesian(c(theta, 0.7))
        expect_lt(abs(cartesian_to_spherical(p)[, "theta"] - theta), 1e-14)
    }
})

test_that("a single point given as a vector returns a one-row matrix", {
    expect_equal(dim(spherical_to_cartesian(c(1, 2))), c(1L, 3L))
    expect_equal(dim(cartesian_to_spherical(c(1, 2, 3))), c(1L, 2L))
})
