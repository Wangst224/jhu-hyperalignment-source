test_that("polar returns an orthogonal matrix", {
    set.seed(1)
    A = matrix(rnorm(36), 6)
    R = polar(A)
    expect_equal(crossprod(R), diag(6))
    expect_equal(tcrossprod(R), diag(6))
})

test_that("polar gives A = R P with P symmetric positive semi-definite", {
    set.seed(2)
    A = matrix(rnorm(25), 5)
    R = polar(A)
    P = t(R) %*% A
    expect_equal(P, t(P))
    expect_true(all(eigen((P + t(P))/2, symmetric = TRUE, only.values = TRUE)$values > -1e-10))
})

test_that("an orthogonal input comes back unchanged", {
    set.seed(3)
    Q = qr.Q(qr(matrix(rnorm(16), 4)))
    expect_equal(polar(Q), Q)
})

test_that("non-square or non-matrix input is rejected", {
    expect_error(polar(matrix(1, 2, 3)), "square")
    expect_error(polar(1:4), "square")
})
