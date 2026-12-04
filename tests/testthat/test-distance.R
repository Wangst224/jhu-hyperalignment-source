test_that("distance matrix has the right shape", {
    set.seed(1)
    expect_equal(dim(great_circle_distance(random_sphere_points(5), random_sphere_points(3))), c(5L, 3L))
    expect_equal(dim(great_circle_distance(c(1, 1), c(2, 2))), c(1L, 1L))
})

test_that("distance matrix is symmetric with a zero diagonal", {
    set.seed(2)
    p = random_sphere_points(20)
    D = great_circle_distance(p, p)
    expect_equal(D, t(D))
    expect_equal(diag(D), rep(0, 20))
    expect_true(all(D >= 0 & D <= pi))
})

test_that("known distances are correct", {
    expect_equal(c(great_circle_distance(c(0, 0), c(pi/2, 1.3))), pi/2)   # pole to equator
    expect_equal(c(great_circle_distance(c(0, 0), c(pi, 0))), pi)         # pole to pole
    expect_equal(c(great_circle_distance(c(pi/2, 0), c(pi/2, pi))), pi)   # antipodal on equator
    expect_equal(c(great_circle_distance(c(pi/2, 0), c(pi/2, 0.7))), 0.7) # along the equator
})

test_that("distance agrees with the angle between unit vectors", {
    set.seed(3)
    p1 = random_sphere_points(10)
    p2 = random_sphere_points(15)
    x1 = spherical_to_cartesian(p1)
    x2 = spherical_to_cartesian(p2)
    dots = x1 %*% t(x2)
    dots[] = pmin(1, pmax(-1, dots))   # clamp rounding past +-1; [] keeps the matrix shape
    expected = acos(dots)
    expect_equal(great_circle_distance(p1, p2), unname(expected), tolerance = 1e-7)
})

test_that("very small and nearly opposite distances are accurate", {
    x = drop(spherical_to_cartesian(c(1.1, 0.4)))
    tangent = c(0, 0, 1) - x[3] * x
    tangent = tangent / sqrt(sum(tangent^2))
    for (t in c(1e-12, 1e-8, 1, pi - 1e-8, pi - 1e-12)) {
        y = cos(t) * x + sin(t) * tangent   # exactly t radians from x
        d = great_circle_distance(cartesian_to_spherical(x), cartesian_to_spherical(y))
        expect_lt(abs(c(d) - t), 1e-15)   # absolute error
        expect_lt(abs(c(angle_matrix(rbind(x), rbind(y))) - t), 1e-15)
    }
})

test_that("inputs without two columns are rejected", {
    expect_error(great_circle_distance(matrix(1, 2, 3), matrix(1, 2, 2)), "two columns")
})
