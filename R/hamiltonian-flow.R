generate_stream = function(a) {
    dH_dtheta = function(theta, phi) {
        ct = cos(theta); c2t = cos(2*theta); st = sin(theta); s2t = sin(2*theta)
        cp = cos(phi); c2p = cos(2*phi); sp = sin(phi); s2p = sin(2*phi)
        
        dY_dtheta = c(
            ct * sp, -st, ct * cp,
            s2t * s2p, c2t * sp, -3 * s2t, c2t * cp, s2t * c2p
        )
        
        sum(a * dY_dtheta)
    }
    
    dH_dphi = function(theta, phi) {
        ct = cos(theta); c2t = cos(2*theta); st = sin(theta); s2t = sin(2*theta)
        cp = cos(phi); c2p = cos(2*phi); sp = sin(phi); s2p = sin(2*phi)
        
        dY_dphi = c(
            st * cp, 0, -st * sp,
            2 * st^2 * c2p, 1/2 * s2t * cp, 0, -1/2 * s2t * sp, -2 * st^2 *s2p
        )
        
        sum(a * dY_dphi)
    }
    
    function(t, state, parms) {
        theta = state[1]
        phi   = state[2]
        c(
            theta = dH_dphi(theta, phi) / max(sin(theta), 1e-10),
            phi   = -dH_dtheta(theta, phi) / max(sin(theta), 1e-10)
        ) |> list()
    }
}

#' Area-preserving diffeomorphism
#' 
#' Perform an area-preserving diffeomorphism on spherical coordinates by integrating the Hamiltonian flow. Flow defined using spherical harmonics up to degree 2 (L = 2).
#' 
#' @param spherical_coord A matrix with two columns: theta and phi, or a numeric vector of length 2 representing a single point.
#' @param a A numeric vector of length 8 representing the coefficients of the Hamiltonian (L = 2).
#' @param alpha A numeric value representing the integration time (or strength of the transformation). Default is 1 for identifiability.
#' @param inverse A logical value indicating whether to perform the inverse transformation. Default is FALSE.
#' 
#' @return A matrix with two columns: transformed theta and transformed phi.
#' 
#' @export
hamiltonian = function(spherical_coord, a, alpha = 1, inverse = FALSE) {
    stream = generate_stream(a)
    
    if (is.vector(spherical_coord)) {
        spherical_coord = matrix(spherical_coord, nrow = 1)
    }
    
    transformed = apply(spherical_coord, 1, function(coord) {
        out = deSolve::ode(
            y = c(coord[1], coord[2]),
            times = if (inverse) {c(alpha, 0)} else {c(0, alpha)},
            func = stream,
            parms = NULL,
            method = "lsoda",
            atol = 1e-12, rtol = 1e-12
        )
        
        c(out[2, 2], out[2, 3])
    }) |> t()
    
    transformed[,2] = transformed[,2] %% (2 * pi)
    return(transformed)
}
