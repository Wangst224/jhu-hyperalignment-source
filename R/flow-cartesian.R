# Stream-function flow in Cartesian coordinates, integrated with fixed-step RK4.
# All points are moved at once and nothing is special at the poles.

# Split the coefficient vector into per-degree cos and sin coefficients, with
# the normalisation of the spherical harmonics folded in. C[l, m + 1] multiplies
# the cos(m phi) term of degree l and S[l, m + 1] the sin(m phi) term. Within
# each degree, `a` holds the sin terms for m = l..1, then m = 0, then the cos
# terms for m = 1..l.
stream_coefficients = function(a) {
    L = sqrt(length(a) + 1) - 1
    C = matrix(0, L, L + 1)
    S = matrix(0, L, L + 1)
    pos = 0
    for (l in 1:L) {
        a_l = a[pos + 1:(2*l + 1)]   # sin terms m = l..1, then m = 0, then cos terms m = 1..l
        pos = pos + 2*l + 1
        N = sqrt((2*l + 1) / (4*pi)) * c(1, sqrt(2 * factorial(l - 1:l) / factorial(l + 1:l)) * (-1)^(1:l))
        C[l, 1:(l + 1)] = N * a_l[(l + 1):(2*l + 1)]
        S[l, 1:(l + 1)] = N * c(0, a_l[l:1])
    }
    list(L = L, C = C, S = S)
}

# Q, the associated Legendre functions divided by sin(theta)^m (so that
# P = Q sin(theta)^m), which are polynomials in z. Returns a list over
# m = 0..L of V x (L + 1) matrices with column l + 1 holding the value for
# degree l (zero for l < m).
legendre_polynomials = function(z, L) {
    out = vector("list", L + 1)
    Q_mm = 1
    for (m in 0:L) {
        if (m > 0) Q_mm = -(2*m - 1) * Q_mm
        Q = matrix(0, length(z), L + 1)
        Q[, m + 1] = Q_mm
        if (m + 1 <= L) Q[, m + 2] = (2*m + 1) * z * Q_mm
        if (m + 2 <= L) for (l in (m + 2):L) {
            Q[, l + 1] = ((2*l - 1) * z * Q[, l] - (l + m - 1) * Q[, l - 1]) / (l - m)
        }
        out[[m + 1]] = Q
    }
    out
}

# Velocity of the flow at the rows of X (V x 3), as a V x 3 matrix.
stream_velocity = function(X, coef) {
    L = coef$L
    x = X[, 1]; y = X[, 2]; z = X[, 3]

    # Column m + 1 of A and B: real and imaginary parts of (x + iy)^m
    A = matrix(0, nrow(X), L + 1)
    B = matrix(0, nrow(X), L + 1)
    A[, 1] = 1
    for (m in 1:L) {
        A[, m + 1] = x * A[, m] - y * B[, m]
        B[, m + 1] = x * B[, m] + y * A[, m]
    }
    Q = legendre_polynomials(z, L)

    # Gradient of the stream function extended as a polynomial in (x, y, z)
    Fx = 0; Fy = 0; Fz = 0
    for (l in 1:L) {
        for (m in 0:l) {
            C = coef$C[l, m + 1]
            S = coef$S[l, m + 1]
            if (m < l) {
                Fz = Fz - Q[[m + 2]][, l + 1] * (C * A[, m + 1] + S * B[, m + 1])
            }
            if (m >= 1) {
                mQ = m * Q[[m + 1]][, l + 1]
                Fx = Fx + mQ * (C * A[, m] + S * B[, m])
                Fy = Fy + mQ * (S * A[, m] - C * B[, m])
            }
        }
    }

    # Velocity = gradient x position
    cbind(Fy * z - Fz * y, Fz * x - Fx * z, Fx * y - Fy * x)
}

# Move the points (rows of X, on the unit sphere) along the flow for time 1
# with n_steps RK4 steps, then put them back on the sphere.
flow_rk4 = function(X, a, n_steps) {
    coef = stream_coefficients(a)
    h = 1 / n_steps
    for (k in seq_len(n_steps)) {
        K1 = stream_velocity(X, coef)
        K2 = stream_velocity(X + h/2 * K1, coef)
        K3 = stream_velocity(X + h/2 * K2, coef)
        K4 = stream_velocity(X + h * K3, coef)
        X = X + h/6 * (K1 + 2*K2 + 2*K3 + K4)
    }
    X / sqrt(rowSums(X^2))
}
