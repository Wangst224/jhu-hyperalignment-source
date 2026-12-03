#' Cross-Validation Mean Squared Error Calculation for Rigid Body Rotation Hyperalignment
#'
#' Computes the cross-validated mean squared error (MSE) for a given rotation. The optimization happens over the rotation parameters to minimize the MSE. The rest of the parameters should be fixed.
#'
#' @param rotation A numeric vector of length 3 representing the rotation (theta, phi, alpha).
#' @param X Data matrix: Stacking of frames (t x V).
#' @param M Target matrix with the same dimensions as X.
#' @param splits A list of indices for cross-validation splits. The elements should be numeric vectors and form a partition of the row indices of X and M.
#' @param spherical_coord A matrix with two columns: theta and phi.
#' @param gamma Regularization parameter.
#' @param delta Scaling parameter for similarity computation.
#'
#' @return The cross-validated mean squared error.
#'
#' @export
CV_MSE_rotation = function(rotation, X, M, splits, spherical_coord, gamma, delta) {
    K = length(splits)
    mse = numeric(K)

    distance_matrix = great_circle_distance(
        rigid_body_rotation(spherical_coord, rotation),
        spherical_coord
    )
    similarity_matrix = exp(-delta * distance_matrix)

    for (k in 1:K) {
        test_index = splits[[k]]

        X_train = X[-test_index, , drop = FALSE]
        M_train = M[-test_index, , drop = FALSE]
        X_test = X[test_index, , drop = FALSE]
        M_test = M[test_index, , drop = FALSE]

        R_train = polar(t(X_train) %*% M_train + gamma * similarity_matrix)

        mse[k] = mean((X_test %*% R_train - M_test)^2)
    }

    return(mean(mse))
}

#' Cross-Validation Mean Squared Error Calculation for Hyperalignment through stream function flow
#'
#' Computes the cross-validated mean squared error (MSE) for a given stream function flow. The optimization happens over the coefficients to minimize the MSE. The rest of the parameters should be fixed.
#'
#' @param a A numeric vector of length (L+1)^2 - 1 representing the coefficients of spherical harmonics.
#' @param X Data matrix: Stacking of frames (t x V).
#' @param M Target matrix with the same dimensions as X.
#' @param splits A list of indices for cross-validation splits. The elements should be numeric vectors and form a partition of the row indices of X and M.
#' @param spherical_coord A matrix with two columns: theta and phi.
#' @param gamma Regularization parameter.
#' @param delta Scaling parameter for similarity computation.
#'
#' @return The cross-validated mean squared error.
#'
#' @export
CV_MSE_flow = function(a, X, M, splits, spherical_coord, gamma, delta) {
    K = length(splits)
    mse = numeric(K)
    
    distance_matrix = great_circle_distance(
        flow(spherical_coord, a, alpha = 1),
        spherical_coord
    )
    similarity_matrix = exp(-delta * distance_matrix)
    
    for (k in 1:K) {
        test_index = splits[[k]]
        
        X_train = X[-test_index, , drop = FALSE]
        M_train = M[-test_index, , drop = FALSE]
        X_test = X[test_index, , drop = FALSE]
        M_test = M[test_index, , drop = FALSE]
        
        R_train = polar(t(X_train) %*% M_train + gamma * similarity_matrix)
        
        mse[k] = mean((X_test %*% R_train - M_test)^2)
    }
    
    return(mean(mse))
}

#' Cross-validated mean squared error of a warp-regularized Procrustes alignment
#'
#' Warps the coordinates with [warp()], builds the similarity matrix
#' \eqn{S_{ij} = \exp(-\delta \, d(T(v_i), v_j))} from great-circle distances, and
#' for each fold fits \eqn{R = \mathrm{polar}(X_{train}^\top M_{train} + \gamma S)}
#' on the training rows and computes the mean squared error of
#' \eqn{X_{test} R} against \eqn{M_{test}}. Returns the average over folds.
#'
#' This is the objective to minimize over `params`; the other arguments stay fixed.
#'
#' @param params Stream-function coefficients passed to [warp()]: length 3 for a rotation, \eqn{(L+1)^2 - 1} for a flow of degree \eqn{L}.
#' @param X Data matrix: Stacking of frames (t x V).
#' @param M Target matrix with the same dimensions as X.
#' @param splits A list of indices for cross-validation splits. The elements should be numeric vectors and form a partition of the row indices of X and M.
#' @param spherical_coord A matrix with two columns: theta and phi, one row per column of X.
#' @param gamma Regularization parameter.
#' @param delta Scaling parameter for similarity computation.
#'
#' @return The cross-validated mean squared error.
#'
#' @export
CV_MSE = function(params, X, M, splits, spherical_coord, gamma, delta) {
    warped = warp(spherical_coord, params)
    S = exp(-delta * great_circle_distance(warped, spherical_coord))
    cv_error(S, cv_folds(X, M, splits), gamma)
}

# Per-fold quantities that do not depend on the warp: the training
# cross-product t(X_train) %*% M_train and the test rows. Computing these once
# lets an optimizer reuse them across evaluations.
cv_folds = function(X, M, splits) {
    lapply(splits, function(test_index) {
        list(
            XtM_train = crossprod(X[-test_index, , drop = FALSE], M[-test_index, , drop = FALSE]),
            X_test = X[test_index, , drop = FALSE],
            M_test = M[test_index, , drop = FALSE]
        )
    })
}

# Average test MSE over folds for a given similarity matrix S.
cv_error = function(S, folds, gamma) {
    mse = vapply(folds, function(fold) {
        R = polar(fold$XtM_train + gamma * S)
        mean((fold$X_test %*% R - fold$M_test)^2)
    }, numeric(1))
    mean(mse)
}
