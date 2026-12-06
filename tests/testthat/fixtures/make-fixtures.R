# Generates tests/testthat/fixtures/cv-mse.rds: CV errors computed by the
# original CV_MSE_rotation() and CV_MSE_flow() at commit 0bebfe2, before the
# workflow restructure and the Cartesian rewrite. Later code is checked against
# these values (see test-cv-mse.R).
#
# Do not rerun this on newer code: the fixture is meant to record what the
# original code computed. To regenerate it, check out commit 0bebfe2 and run,
# from the package root:
#   Rscript tests/testthat/fixtures/make-fixtures.R
#
# Rotation cases are stored as (theta, phi, alpha); convert them to warp()
# coefficients with
#   c(sin(theta)*sin(phi), cos(theta), sin(theta)*cos(phi)) * alpha / sqrt(3/(4*pi))

devtools::load_all(quiet = TRUE)

set.seed(2026)
V = 15
n_frames = 30

inputs = list(
    X = matrix(rnorm(n_frames * V), n_frames),
    M = matrix(rnorm(n_frames * V), n_frames),
    splits = split(1:n_frames, rep(1:5, each = 6)),
    coords = cbind(theta = runif(V, 0.3, pi - 0.3), phi = runif(V, 0, 2*pi))
)

rotation_cases = list(
    list(rotation = c(0.4, 1.0, 0.0), gamma = 1, delta = 1),
    list(rotation = c(1.1, 2.5, 0.7), gamma = 1, delta = 1),
    list(rotation = c(2.0, 5.0, 1.9), gamma = 5, delta = 3)
)

# Small coefficients keep trajectories away from the poles, where the original
# flow() is known to be inaccurate.
flow_cases = list(
    list(a = c(0, 1, 0), gamma = 1, delta = 1),
    list(a = 0.2 * rnorm(8), gamma = 1, delta = 1),
    list(a = 0.1 * rnorm(15), gamma = 5, delta = 3)
)

with_value = function(cases, f) lapply(cases, function(case) { case$value = f(case); case })

i = inputs
rotation_cases = with_value(rotation_cases, function(case)
    CV_MSE_rotation(case$rotation, i$X, i$M, i$splits, i$coords, case$gamma, case$delta))
flow_cases = with_value(flow_cases, function(case)
    CV_MSE_flow(case$a, i$X, i$M, i$splits, i$coords, case$gamma, case$delta))

saveRDS(
    list(
        created = Sys.Date(),
        git_commit = tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA),
        inputs = inputs,
        rotation_cases = rotation_cases,
        flow_cases = flow_cases
    ),
    "tests/testthat/fixtures/cv-mse.rds"
)

cat("Saved tests/testthat/fixtures/cv-mse.rds\n")
for (case in rotation_cases) cat(sprintf("  rotation (%s): %.10f\n", paste(round(case$rotation, 2), collapse = ", "), case$value))
for (case in flow_cases) cat(sprintf("  flow (L = %d): %.10f\n", sqrt(length(case$a) + 1) - 1, case$value))
