generate_stream = function(a) {
    N = length(a)
    L = sqrt(N + 1) - 1
    if (L != round(L)) {
        stop("Dimension not match: length(a) should be (L+1)^2 - 1 for some positive integer L.")
    }
    
    norm_const = vector("list", L)
    idx = vector("list", L)
    a_l = vector("list", L)
    a_rem = a
    
    for (l in 1:L) {
        norm_const[[l]] = sqrt((2*l + 1)/(4*pi)) * c(1, sapply(1:l, function(m) sqrt(1/prod((l-m+1):(l+m))))) * c(1, sqrt(2)*(-1)^(1:l))
        idx[[l]] = c((l+1):1, 2:(l+1))
        
        n = 2*l + 1
        a_l[[l]] = a_rem[1:n]
        a_rem = a_rem[-(1:n)]
    }
    
    function(t, state, parm) {
        theta = state[1]; phi = state[2]
        ct = cos(theta); st = max(sin(theta), 1e-6)
        
        # P_l^m = P[l+1, m+1]
        P = matrix(NA, nrow = L + 1, ncol = L + 1)
        P[1,1] = 1
        
        # Recurrence relation for associated Legendre polynomials
        for (l in 1:L) {P[l+1, l+1] = -(2*l - 1) * st * P[l,l]}
        for (l in 0:(L-1)) P[l+2, l+1] = (2*l + 1) * ct * P[l+1, l+1]
        
        if (L >= 2) {
            for (m in 0:(L-2)) {
                for (l in (m+2):L) {
                    P[l+1, m+1] = ((2*l - 1) * ct * P[l, m+1] - (l + m - 1) * P[l-1, m+1]) / (l - m)
                }
            }
        }
        
        dH_dtheta = 0; dH_dphi = 0
        for (l in 1:L) {
            P_l = P[l+1, 1:(l+1)]
            dP_dtheta = (0:l) * ct/st * P_l + c(P_l[-1], 0)
            
            dY_dtheta = (norm_const[[l]] * dP_dtheta)[idx[[l]]] * c(sin((l:1)*phi), 1, cos((1:l)*phi))
            dY_dphi = (norm_const[[l]] * P_l)[idx[[l]]] * c((l:1)*cos((l:1)*phi), 0, -(1:l)*sin((1:l)*phi))
            
            dH_dtheta = dH_dtheta + sum(a_l[[l]] * dY_dtheta)
            dH_dphi = dH_dphi + sum(a_l[[l]] * dY_dphi)
        }
        
        c(dtheta_dt = dH_dphi/st, dphi_dt = -dH_dtheta/st) |> list()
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
