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
