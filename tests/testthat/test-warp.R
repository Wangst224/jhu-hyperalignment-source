warp_fixture = function() readRDS(test_path("fixtures", "warp.rds"))

# Largest distance between corresponding rows of two point sets
max_gap = function(P, Q) max(sqrt(rowSums((unname(P) - unname(Q))^2)))

test_that("length-3 params match the original rigid_body_rotation()", {
    fx = warp_fixture()
    for (case in fx$rotation_cases) {
        expect_lt(max_gap(warp(fx$points$cartesian, case$a), case$warped), 1e-12)
    }
})

test_that("warp() matches the original numerical flow(), also near the poles", {
    # The original lsoda flow is accurate to about 1e-5; the new results are
    # more accurate than that, so the gap is the old solver's error.
    fx = warp_fixture()
    for (case in fx$flow_cases) {
        expect_lt(max_gap(warp(fx$points$cartesian, case$a), case$warped), 1e-4)
    }
})

test_that("invalid n_steps is rejected for flows but ignored for rotations", {
    set.seed(1)
    X = random_unit_vectors(5)
    expect_error(warp(X, rep(0.1, 8), n_steps = 0), "n_steps must be")
    expect_error(warp(X, rep(0.1, 8), n_steps = 2.5), "n_steps must be")
    expect_silent(warp(X, rep(0.1, 3), n_steps = 0))
})

test_that("a = (0, c, 0) is a rotation about z by c * sqrt(3 / (4 pi))", {
    set.seed(2)
    X = random_unit_vectors(30)
    angle = 1.7 * sqrt(3/(4*pi))
    expected = cbind(X[, 1] * cos(angle) - X[, 2] * sin(angle),
                     X[, 1] * sin(angle) + X[, 2] * cos(angle),
                     X[, 3])
    expect_lt(max_gap(warp(X, c(0, 1.7, 0)), expected), 1e-14)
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

test_that("zero coefficients give the identity", {
    set.seed(3)
    X = random_unit_vectors(20)
    expect_lt(max_gap(warp(X, rep(0, 3)), X), 1e-15)
    expect_lt(max_gap(warp(X, rep(0, 8)), X), 1e-15)
})

test_that("points of any radius give the same unit-sphere result", {
    set.seed(5)
    X = random_unit_vectors(20)
    for (a in list(rnorm(3), 0.3 * rnorm(8))) {
        expect_equal(warp(100 * X, a), warp(X, a))
    }
    expect_equal(dim(warp(c(0, 0, 2), rnorm(3))), c(1L, 3L))
})

test_that("the output has columns x, y, z for rotations and flows", {
    set.seed(6)
    X = random_unit_vectors(4)
    expect_equal(colnames(warp(X, rnorm(3))), c("x", "y", "z"))
    expect_equal(colnames(warp(X, 0.2 * rnorm(8))), c("x", "y", "z"))
})

test_that("invalid coords and parameter lengths are rejected", {
    X = rbind(c(1, 0, 0), c(0, 1, 0))
    for (n in c(0, 1, 2, 4, 5, 9)) {
        expect_error(warp(X, rep(0, n)), "length\\(params\\)")
    }
    expect_error(warp(X[, 1:2], rep(0, 3)), "three columns")
    expect_error(warp(rbind(X, 0), rep(0, 3)), "origin")
    expect_error(warp(rbind(X, NA), rep(0, 3)), "contains NA")
})
