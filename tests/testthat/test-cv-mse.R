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

# Build the objective from cv_inputs() with the given tuning parameters.
cv_objective = function(d, gamma = 2, delta = 1.5) {
    CV_MSE(d$X, d$M, d$splits, d$coords, gamma = gamma, delta = delta)
}

test_that("CV_MSE returns a function of params", {
    d = cv_inputs()
    objective = cv_objective(d)
    expect_type(objective, "closure")
    expect_named(formals(objective), "params")
    # Repeated evaluations give the same value
    expect_identical(objective(c(0.1, 0.2, 0.3)), objective(c(0.1, 0.2, 0.3)))
})

test_that("CV_MSE matches CV_MSE_flow for flow coefficients", {
    d = cv_inputs()
    set.seed(11)
    a = 0.2 * rnorm(8)
    expect_equal(
        cv_objective(d)(a),
        CV_MSE_flow(a, d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
        tolerance = 1e-10
    )
})

test_that("CV_MSE matches CV_MSE_rotation after converting axis-angle to coefficients", {
    d = cv_inputs()
    objective = cv_objective(d)
    for (r in list(c(0.4, 1.0, 0.3), c(1.1, 2.5, 0.7), c(2.0, 5.0, 1.9))) {
        expect_equal(
            objective(axis_angle_to_coefficients(r)),
            CV_MSE_rotation(r, d$X, d$M, d$splits, d$coords, gamma = 2, delta = 1.5),
            tolerance = 1e-10
        )
    }
})

test_that("zero rotation and zero flow give the same value", {
    objective = cv_objective(cv_inputs())
    expect_equal(objective(rep(0, 3)), objective(rep(0, 8)))
})

test_that("with gamma = 0 the warp does not matter", {
    objective = cv_objective(cv_inputs(), gamma = 0, delta = 1)
    base = objective(rep(0, 3))
    set.seed(12)
    expect_equal(objective(rnorm(3)), base)
    expect_equal(objective(0.3 * rnorm(8)), base)
})

test_that("the objective returns a single non-negative number", {
    out = cv_objective(cv_inputs(), gamma = 1, delta = 1)(c(0.1, 0.2, 0.3))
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
        objective = CV_MSE(i$X, i$M, i$splits, i$coords, case$gamma, case$delta)
        expect_equal(objective(axis_angle_to_coefficients(case$rotation)), case$value, tolerance = 1e-10)
    }
    for (case in fx$flow_cases) {
        objective = CV_MSE(i$X, i$M, i$splits, i$coords, case$gamma, case$delta)
        # A length-3 flow case is now computed as an exact rotation, so it only
        # matches the original numerical flow to the solver's accuracy.
        tol = if (length(case$a) == 3) 1e-6 else 1e-10
        expect_equal(objective(case$a), case$value, tolerance = tol)
    }
})
