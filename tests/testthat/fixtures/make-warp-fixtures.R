# Generates tests/testthat/fixtures/warp.rds: warped points and velocities
# computed by the original flow(), generate_stream() and rigid_body_rotation(),
# which were unchanged from commit 0bebfe2 until they were removed. Later code
# is checked against these values (see test-warp.R and test-flow-cartesian.R).
#
# Do not rerun this on newer code. To regenerate it, check out a commit that
# still has flow() (for example d1fea1b) and run, from the package root:
#   Rscript tests/testthat/fixtures/make-warp-fixtures.R
#
# Points are stored both as (theta, phi) and as Cartesian unit vectors; outputs
# are stored as Cartesian unit vectors.

devtools::load_all(quiet = TRUE)

set.seed(2027)

# Random points plus points at and near the poles
spherical = rbind(
    cbind(theta = acos(runif(40, -1, 1)), phi = runif(40, 0, 2*pi)),
    cbind(theta = c(1e-3, 0.05, pi - 1e-3, pi - 0.05), phi = c(0.3, 2, 4, 5.5))
)
points = list(spherical = spherical, cartesian = unname(spherical_to_cartesian(spherical)))

# Rotations as (theta, phi, alpha), including axes at and near the poles, with
# the matching degree-1 coefficients
rotation_cases = lapply(
    list(c(1.0, 2.0, 0.7), c(0, 0, 1.3), c(1e-6, 0.5, 2.0), c(pi - 1e-6, 4.0, 0.4), c(2.5, 5.5, 3.0)),
    function(r) list(
        rotation = r,
        a = c(sin(r[1])*sin(r[2]), cos(r[1]), sin(r[1])*cos(r[2])) * r[3] / sqrt(3/(4*pi)),
        warped = unname(spherical_to_cartesian(rigid_body_rotation(spherical, r)))
    )
)

# Flows of degree 1 to 3, integrated by lsoda with tolerance 1e-6
flow_cases = lapply(
    list(rnorm(3), 0.5 * rnorm(8), 0.3 * rnorm(15)),
    function(a) list(a = a, warped = unname(spherical_to_cartesian(flow(spherical, a))))
)

# Velocities of the (theta, phi) equations of generate_stream(), as 3D vectors,
# at points away from the poles
velocity_points = cbind(theta = runif(50, 0.1, pi - 0.1), phi = runif(50, 0, 2*pi))
velocity_cases = lapply(1:4, function(L) {
    a = rnorm((L + 1)^2 - 1)
    stream = generate_stream(a)
    velocity = t(apply(velocity_points, 1, function(q) {
        d = stream(0, q, NULL)[[1]]
        th = q[1]; ph = q[2]
        d[1] * c(cos(th)*cos(ph), cos(th)*sin(ph), -sin(th)) + sin(th) * d[2] * c(-sin(ph), cos(ph), 0)
    }))
    list(a = a, velocity = unname(velocity))
})

saveRDS(
    list(
        created = Sys.Date(),
        git_commit = tryCatch(system("git rev-parse --short HEAD", intern = TRUE), error = function(e) NA),
        points = points,
        rotation_cases = rotation_cases,
        flow_cases = flow_cases,
        velocity_points = unname(spherical_to_cartesian(velocity_points)),
        velocity_cases = velocity_cases
    ),
    "tests/testthat/fixtures/warp.rds"
)

cat("Saved tests/testthat/fixtures/warp.rds:",
    length(rotation_cases), "rotations,", length(flow_cases), "flows,", length(velocity_cases), "velocity fields\n")
