valid_inputs = function() {
    set.seed(1)
    n = 12; V = 5
    list(
        X = matrix(rnorm(n * V), n),
        M = matrix(rnorm(n * V), n),
        splits = make_splits(n, 4),
        coords = random_sphere_points(V, theta_margin = 0.3),
        gamma = 1, delta = 1, n_steps = 100
    )
}

# Build the CV_MSE objective with one input replaced. The checks run when the
# objective is built, before any params are given.
build_with = function(...) {
    d = valid_inputs()
    replacements = list(...)
    d[names(replacements)] = replacements   # replace whole inputs (modifyList would merge lists like splits)
    CV_MSE(d$X, d$M, d$splits, d$coords, d$gamma, d$delta, d$n_steps)
}

test_that("valid inputs pass and give an objective function", {
    d = valid_inputs()
    expect_silent(check_inputs(d$X, d$M, d$splits, d$coords, d$gamma, d$delta, d$n_steps))
    expect_type(build_with(), "closure")
    expect_type(build_with(gamma = 0), "closure")
})

test_that("bad data matrices are rejected", {
    d = valid_inputs()
    expect_error(build_with(M = d$M[, -1]), "same dimensions")
    expect_error(build_with(X = as.data.frame(d$X)), "X must be a numeric matrix")
    X_na = d$X; X_na[2, 3] = NA
    expect_error(build_with(X = X_na), "X contains NA")
    M_inf = d$M; M_inf[1, 1] = Inf
    expect_error(build_with(M = M_inf), "M contains NA")
})

test_that("bad coordinates are rejected", {
    d = valid_inputs()
    expect_error(build_with(coords = d$coords[-1, ]), "one row per column of X")
    expect_error(build_with(coords = cbind(d$coords, 0)), "two columns")
    coords_na = d$coords; coords_na[2, 1] = NA
    expect_error(build_with(coords = coords_na), "spherical_coord contains NA")
    coords_inf = d$coords; coords_inf[3, 2] = Inf
    expect_error(build_with(coords = coords_inf), "spherical_coord contains NA")
})

test_that("bad splits are rejected", {
    expect_error(build_with(splits = list(1:6, 7:11)), "does not cover every row")
    expect_error(build_with(splits = list(1:6, 6:12)), "more than one fold")
    expect_error(build_with(splits = list(1:6, 7:13)), "outside 1:12")
    expect_error(build_with(splits = list(1:12)), "at least 2 folds")
    expect_error(build_with(splits = list(1:6, c(7:11, 12.5))), "whole numbers")
    expect_error(build_with(splits = list(1:12, integer(0))), "non-empty")
})

test_that("bad gamma or delta is rejected", {
    expect_error(build_with(gamma = -1), "gamma must be")
    expect_error(build_with(gamma = c(1, 2)), "gamma must be")
    expect_error(build_with(gamma = NA_real_), "gamma must be")
    expect_error(build_with(delta = 0), "delta must be")
    expect_error(build_with(delta = -2), "delta must be")
})

test_that("bad n_steps is rejected", {
    expect_error(build_with(n_steps = 0), "n_steps must be")
    expect_error(build_with(n_steps = 10.5), "n_steps must be")
    expect_error(build_with(n_steps = c(10, 20)), "n_steps must be")
    expect_error(build_with(n_steps = NA_real_), "n_steps must be")
})
