test_that("distance matrix has the right shape", {
    set.seed(1)
    expect_equal(dim(great_circle_distance(random_unit_vectors(5), random_unit_vectors(3))), c(5L, 3L))
    expect_equal(dim(great_circle_distance(c(1, 0, 0), c(0, 1, 0))), c(1L, 1L))
})

test_that("distance matrix is symmetric with a zero diagonal", {
    set.seed(2)
    X = random_unit_vectors(20)
    D = great_circle_distance(X, X)
    expect_equal(D, t(D))
    expect_equal(diag(D), rep(0, 20))
    expect_true(all(D >= 0 & D <= pi))
})

test_that("known distances are correct", {
    expect_equal(c(great_circle_distance(c(0, 0, 1), c(cos(1.3), sin(1.3), 0))), pi/2)  # pole to equator
    expect_equal(c(great_circle_distance(c(0, 0, 1), c(0, 0, -1))), pi)                 # pole to pole
    expect_equal(c(great_circle_distance(c(1, 0, 0), c(-1, 0, 0))), pi)                 # antipodal on equator
    expect_equal(c(great_circle_distance(c(1, 0, 0), c(cos(0.7), sin(0.7), 0))), 0.7)   # along the equator
})

test_that("distance agrees with the angle between unit vectors", {
    set.seed(3)
    X = random_unit_vectors(10)
    Y = random_unit_vectors(15)
    dots = X %*% t(Y)
    dots[] = pmin(1, pmax(-1, dots))   # clamp rounding past +-1; [] keeps the matrix shape
    expect_equal(great_circle_distance(X, Y), acos(dots), tolerance = 1e-7)
})

test_that("the radius of the points does not matter", {
    set.seed(4)
    X = random_unit_vectors(10)
    Y = random_unit_vectors(8)
    expect_equal(great_circle_distance(100 * X, 100 * Y), great_circle_distance(X, Y))
})

test_that("very small and nearly opposite distances are accurate", {
    x = c(0.6, -0.48, 0.64)
    tangent = c(0, 0, 1) - x[3] * x
    tangent = tangent / sqrt(sum(tangent^2))
    for (t in c(1e-12, 1e-8, 1, pi - 1e-8, pi - 1e-12)) {
        y = cos(t) * x + sin(t) * tangent   # exactly t radians from x
        expect_lt(abs(c(great_circle_distance(x, y)) - t), 1e-15)   # absolute error
    }
})

test_that("inputs without three columns are rejected", {
    expect_error(great_circle_distance(matrix(1, 2, 2), matrix(1, 2, 3)), "three columns")
})
