# (theta, phi, alpha) axis-angle -> degree-1 stream-function coefficients,
# the inverse of rotation_from_coefficients().
axis_angle_to_coefficients = function(r) {
    c(sin(r[1])*sin(r[2]), cos(r[1]), sin(r[1])*cos(r[2])) * r[3] / sqrt(3/(4*pi))
}

cv_inputs = function() {
    set.seed(10)
    V = 12; n_frames = 20
    list(
        X = matrix(rnorm(n_frames * V), n_frames),
        M = matrix(rnorm(n_frames * V), n_frames),
        splits = split(1:n_frames, rep(1:4, each = 5)),
        coords = random_sphere_points(V, theta_margin = 0.3)
    )
}

test_that("CV_MSE matches CV_MSE_flow for flow coefficients", {
    d = cv_inputs()
    set.seed(11)
    a = 0.2 * rnorm(8)
    expect_equal(
        CV_MSE(a, d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
        CV_MSE_flow(a, d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
        tolerance = 1e-10
    )
})

test_that("CV_MSE matches CV_MSE_rotation after converting axis-angle to coefficients", {
    d = cv_inputs()
    for (r in list(c(0.4, 1.0, 0.3), c(1.1, 2.5, 0.7), c(2.0, 5.0, 1.9))) {
        expect_equal(
            CV_MSE(axis_angle_to_coefficients(r), d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
            CV_MSE_rotation(r, d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
            tolerance = 1e-10
        )
    }
})

test_that("zero rotation and zero flow give the same value", {
    d = cv_inputs()
    expect_equal(
        CV_MSE(rep(0, 3), d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
        CV_MSE(rep(0, 8), d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5)
    )
})

test_that("with gamma = 0 the warp does not matter", {
    d = cv_inputs()
    base = CV_MSE(rep(0, 3), d$X, d$M, d$splits, d$coords, gamma = 0, delta = 1)
    set.seed(12)
    expect_equal(CV_MSE(rnorm(3), d$X, d$M, d$splits, d$coords, gamma = 0, delta = 1), base)
    expect_equal(CV_MSE(0.3 * rnorm(8), d$X, d$M, d$splits, d$coords, gamma = 0, delta = 1), base)
})

test_that("CV_MSE returns a single non-negative number", {
    d = cv_inputs()
    out = CV_MSE(c(0.1, 0.2, 0.3), d$X, d$M, d$splits, d$coords, gamma = 1, delta = 1)
    expect_length(out, 1)
    expect_gte(out, 0)
})

# Values computed by the original CV_MSE_rotation() / CV_MSE_flow() at commit
# 0bebfe2 (see fixtures/make-fixtures.R). Inputs are stored in the fixture, so
# this does not depend on the RNG.
test_that("CV_MSE reproduces the saved values from the original code", {
    fx = readRDS(test_path("fixtures", "cv-mse.rds"))
    i = fx$inputs
    for (case in fx$rotation_cases) {
        expect_equal(
            CV_MSE(axis_angle_to_coefficients(case$rotation), i$X, i$M, i$splits, i$coords, case$gamma, case$delta),
            case$value, tolerance = 1e-10
        )
    }
    for (case in fx$flow_cases) {
        a = case$a
        # A length-3 flow case is now computed as an exact rotation, so it only
        # matches the original numerical flow to the solver's accuracy.
        tol = if (length(a) == 3) 1e-6 else 1e-10
        expect_equal(
            CV_MSE(a, i$X, i$M, i$splits, i$coords, case$gamma, case$delta),
            case$value, tolerance = tol
        )
    }
})
