# First-Order Reliability Method (FORM)
#
# `gfun(x)` returns (G, dG/dx); G > 0 is safe, G <= 0 is failure.

struct FormResult
    beta::Float64           # reliability index (RIA) or prescribed radius (PMA)
    G::Float64              # limit state value at the point u
    u::Vector{Float64}      # MPP in standard-normal space
    x::Vector{Float64}      # MPP in physical space
    alpha::Vector{Float64}  # unit vector -grad_u G / |grad_u G|
    grad_norm::Float64      # |grad_u G| at the MPP (needed by d(beta)/d(rho))
    iter::Int
    converged::Bool
end

function limit_state_u(gfun, X::RandomVector, u)
    x, dxdz = u2x_jac(X, u)
    G, gx = gfun(x)
    return G, grad_x2u(X, dxdz, gx), x
end

"""
Reliability index approach (RIA):   beta = min |u|  s.t.  G(u) = 0

Improved HL-RF: HL-RF direction + Armijo line search on m(u) = |u|^2/2 + c|G(u)|.
beta is signed: negative if the median point u = 0 already fails.
"""
function form_ria(gfun, X::RandomVector; u0=zeros(length(X)), tol=1e-8, max_iter=100)
    u = copy(u0)
    G, g, x = limit_state_u(gfun, X, u)
    G0 = max(abs(limit_state_u(gfun, X, zeros(length(X)))[1]), 1e-3)  # scale of G
    c = 0.0
    res_old, damp = Inf, 1.0
    for it in 1:max_iter
        gn = norm(g)
        (isfinite(gn) && gn > 0) || return FormResult(NaN, G, u, x, zero(u), gn, it, false)
        alpha = -g / gn
        beta = dot(alpha, u)
        res = norm(u - beta * alpha)        # optimality: u parallel to -grad G
        if abs(G) <= tol * G0 && res <= tol * max(1, norm(u))
            return FormResult(beta, G, u, x, alpha, gn, it, true)
        end
        d = ((dot(g, u) - G) / gn^2) * g - u
        c = max(c, 2 * norm(u) / gn, 1 / gn)
        m0 = 0.5 * dot(u, u) + c * abs(G)
        slope = dot(u, d) - c * abs(G)      # directional derivative of m (< 0)
        # Next to the MPP the decrease of m drowns in round-off: take plain HL-RF steps there,
        # shortened as long as they oscillate around the solution instead of converging
        roundoff = abs(slope) < 1e-9 * max(1, m0)
        if roundoff && res > 0.8 * res_old
            damp = max(damp / 2, 1 / 16)
        end
        s = roundoff ? damp : 1.0
        res_old = res
        while true
            un = u + s * d
            Gn, gnew, xn = limit_state_u(gfun, X, un)
            m = 0.5 * dot(un, un) + c * abs(Gn)
            if s < 1e-6 || roundoff || (isfinite(m) && m <= m0 + 1e-4 * s * slope + 1e-13 * max(1, m0))
                u, G, g, x = un, Gn, gnew, xn
                break
            end
            s /= 2
        end
    end
    gn = norm(g)
    alpha = -g / gn
    return FormResult(dot(alpha, u), G, u, x, alpha, gn, max_iter, false)
end

"""
Performance measure approach (PMA):   Gp = min G(u)  s.t.  |u| = beta_t

Mean-value iteration u <- -beta_t * grad G/|grad G|, damped when G does not decrease.
The reliability constraint beta >= beta_t is equivalent to Gp >= 0.
"""
function form_pma(gfun, X::RandomVector, beta_t; u0=zeros(length(X)), tol=1e-8, max_iter=200)
    G, g, _ = limit_state_u(gfun, X, u0)
    u = norm(u0) > 0 ? beta_t * u0 / norm(u0) : -beta_t * g / norm(g)
    G, g, x = limit_state_u(gfun, X, u)
    for it in 1:max_iter
        gn = norm(g)
        (isfinite(gn) && gn > 0) || return FormResult(beta_t, G, u, x, zero(u), gn, it, false)
        alpha = -g / gn
        if norm(u - beta_t * alpha) <= tol * max(1, beta_t)
            return FormResult(beta_t, G, u, x, alpha, gn, it, true)
        end
        s = 1.0
        while true
            un = (1 - s) * u + s * beta_t * alpha
            un *= beta_t / norm(un)
            Gn, gnew, xn = limit_state_u(gfun, X, un)
            if s < 1e-6 || Gn <= G + 1e-13 * max(1, abs(G))
                u, G, g, x = un, Gn, gnew, xn
                break
            end
            s /= 2
        end
    end
    gn = norm(g)
    return FormResult(beta_t, G, u, x, -g / gn, gn, max_iter, false)
end

failure_probability(beta) = norm_cdf(-beta)

"""
Crude Monte Carlo estimate of P(G <= 0). Returns (Pf, coefficient of variation).
`Gbatch` maps a matrix of samples (one sample per column) to the vector of G values.
"""
function monte_carlo_pf(Gbatch, X::RandomVector; n=10^6, rng=Random.MersenneTwister(1), batch=10^4)
    nf, done = 0, 0
    while done < n
        Z = X.L * randn(rng, length(X), min(batch, n - done))
        for (i, d) in enumerate(X.rv), k in axes(Z, 2)
            Z[i, k] = z2x(d, Z[i, k])[1]
        end
        nf += count(<=(0), Gbatch(Z))
        done += size(Z, 2)
    end
    pf = nf / n
    return pf, nf == 0 ? Inf : sqrt((1 - pf) / nf)
end
