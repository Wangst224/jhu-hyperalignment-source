test_that("the velocity matches the (theta, phi) equations of the original generate_stream()", {
    fx = readRDS(test_path("fixtures", "warp.rds"))
    for (case in fx$velocity_cases) {
        v = stream_velocity(fx$velocity_points, stream_coefficients(case$a))
        expect_equal(unname(v), case$velocity, tolerance = 1e-12)
    }
})

test_that("the velocity is tangent to the sphere and finite at the poles", {
    set.seed(2)
    a = rnorm(15)
    X = rbind(random_unit_vectors(20), c(0, 0, 1), c(0, 0, -1))
    v = stream_velocity(X, stream_coefficients(a))
    expect_true(all(is.finite(v)))
    expect_equal(rowSums(v * X), rep(0, nrow(X)), tolerance = 1e-12)
})

test_that("with L = 1 coefficients RK4 converges to the exact rotation at order 4", {
    set.seed(3)
    X = random_unit_vectors(40)
    a = rnorm(3)
    exact = X %*% t(rotation_matrix(a))
    err = sapply(c(10, 20, 40), function(n) max(abs(flow_rk4(X, a, n) - exact)))
    expect_lt(err[3], 1e-6)
    # Doubling the steps cuts the error by about 2^4 = 16
    expect_true(all(err[1:2] / err[2:3] > 12 & err[1:2] / err[2:3] < 20))
})

test_that("zero coefficients give the identity and points stay on the sphere", {
    set.seed(4)
    X = random_unit_vectors(30)
    expect_equal(flow_rk4(X, rep(0, 8), 10), X)
    moved = flow_rk4(X, rnorm(8), 20)
    expect_equal(rowSums(moved^2), rep(1, nrow(X)))
})

test_that("flowing with -a undoes the flow with a", {
    set.seed(5)
    X = random_unit_vectors(30)
    a = 0.5 * rnorm(8)
    expect_equal(flow_rk4(flow_rk4(X, a, 100), -a, 100), X, tolerance = 1e-8)
})

test_that("a diverging flow gives an error instead of NaN coordinates", {
    set.seed(6)
    X = random_unit_vectors(50)
    expect_error(warp(X, 5 * rnorm(15), n_steps = 2), "diverged")
})
