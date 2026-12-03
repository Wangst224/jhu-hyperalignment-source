test_that("folds partition 1:n", {
    for (nk in list(c(20, 4), c(23, 5), c(7, 7), c(10, 3))) {
        splits = make_splits(nk[1], nk[2])
        expect_equal(sort(unlist(splits)), seq_len(nk[1]))
    }
})

test_that("each fold is a block of consecutive rows", {
    splits = make_splits(23, 5)
    for (s in splits) expect_true(all(diff(s) == 1))
})

test_that("there are K folds with sizes differing by at most one", {
    for (nk in list(c(20, 4), c(23, 5), c(10, 3), c(9, 2))) {
        sizes = lengths(make_splits(nk[1], nk[2]))
        expect_length(sizes, nk[2])
        expect_lte(max(sizes) - min(sizes), 1)
    }
})

test_that("the default K = n gives leave-one-out", {
    splits = make_splits(6)
    expect_length(splits, 6)
    expect_equal(splits, as.list(1:6))
})

test_that("invalid n or K is rejected", {
    expect_error(make_splits(10, 1), "K must be")
    expect_error(make_splits(10, 11), "K must be")
    expect_error(make_splits(10, 2.5), "K must be")
    expect_error(make_splits(1), "n must be")
    expect_error(make_splits(10.5, 2), "n must be")
})

test_that("splits work as input to CV_MSE", {
    set.seed(1)
    X = matrix(rnorm(60), 12)
    M = matrix(rnorm(60), 12)
    coords = random_sphere_points(5, theta_margin = 0.3)
    out = CV_MSE(X, M, make_splits(12, 4), coords, gamma = 1, delta = 1)(c(0.1, 0.2, 0.3))
    expect_length(out, 1)
    expect_true(is.finite(out))
})
