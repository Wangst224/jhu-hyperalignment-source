# (theta, phi, alpha) axis-angle -> degree-1 stream-function coefficients,
# so rotations in the original parameterization can be passed to warp().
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
        coords = random_unit_vectors(V)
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

test_that("the objective rejects params of a bad length or with bad values", {
    objective = cv_objective(cv_inputs())
    for (n in c(0, 1, 2, 4, 5, 9)) {
        expect_error(objective(rep(0, n)), "length\\(params\\)")
    }
    expect_error(objective(c(0.1, NA, 0.3)), "finite numbers")
    expect_error(objective(c(0.1, Inf, 0.3)), "finite numbers")
    expect_error(objective(c("a", "b", "c")), "finite numbers")
})

test_that("coords of any radius give the same objective", {
    d = cv_inputs()
    a = c(0.1, 0.2, 0.3)
    b = 0.2 * c(1, -1, 0.5, 0.3, -0.7, 0.2, 0.4, -0.1)
    d100 = d; d100$coords = 100 * d$coords
    expect_equal(cv_objective(d100)(a), cv_objective(d)(a))
    expect_equal(cv_objective(d100)(b), cv_objective(d)(b))
})

# Values computed by the original CV_MSE_rotation() / CV_MSE_flow() at commit
# 0bebfe2 (see fixtures/make-fixtures.R). Inputs are stored in the fixture, so
# this does not depend on the RNG.
test_that("CV_MSE reproduces the saved values from the original code", {
    fx = readRDS(test_path("fixtures", "cv-mse.rds"))
    i = fx$inputs
    i$coords = spherical_to_cartesian(i$coords)   # the fixture stores (theta, phi)
    for (case in fx$rotation_cases) {
        objective = CV_MSE(i$X, i$M, i$splits, i$coords, case$gamma, case$delta)
        expect_equal(objective(axis_angle_to_coefficients(case$rotation)), case$value, tolerance = 1e-10)
    }
    for (case in fx$flow_cases) {
        objective = CV_MSE(i$X, i$M, i$splits, i$coords, case$gamma, case$delta)
        # The rotation (length 3) and the RK4 flow (longer) differ from the
        # original lsoda flow by about its tolerance.
        expect_equal(objective(case$a), case$value, tolerance = 1e-6)
    }
})
