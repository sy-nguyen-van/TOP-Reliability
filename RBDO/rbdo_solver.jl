# General solver for small RBDO problems (a few design variables, explicit limit states):
#
#   min f(d)   s.t.   beta_j(d) >= beta_t ,   lb <= d <= ub
#
# FORM and the random variables are the ones of the RBTO folder; the optimizer is the MMA
# of the repository. Limit states: G > 0 safe, G <= 0 failure.
using LinearAlgebra, SparseArrays, Random, Statistics, Printf

include("../RBTO/random_variables.jl")
include("../RBTO/form.jl")
include("../optimization/mma1999.jl")
include("../optimization/subsolv1999.jl")

struct RBDOProblem
    name::String
    dnames::Vector{String}
    d0::Vector{Float64}
    lb::Vector{Float64}
    ub::Vector{Float64}
    cost::Function              # d -> (f, df/dd)
    random::Function            # d -> RandomVector
    mean_of::Vector{Int}        # mean_of[i] = j if d_i is the mean of X_j (normal), 0 otherwise
    limits::Vector{Function}    # (d, x) -> (G, dG/dx, dG/dd at fixed x)
    limit_names::Vector{String}
end

struct RBDOSolution
    mode::Symbol
    d::Vector{Float64}
    f::Float64
    iterations::Int
    calls::Int                  # evaluations of (G, gradient of G)
    converged::Bool
    fallbacks::Int              # times RIA failed and PMA was used instead
end

# dG/dd at a fixed u: explicit dependence + dependence through the mean of X_j (dx_j/dmean = 1)
function total_dGdd(p::RBDOProblem, X, gx, gd)
    g = copy(gd)
    for (i, j) in enumerate(p.mean_of)
        j == 0 && continue
        X.rv[j] isa NormalRV || error("a design variable can only be the mean of a NormalRV")
        g[i] += gx[j]
    end
    return g
end

"""
Constraint c <= 0 and dc/dd of limit state j.
 :DTO  c = -G(d, mean of X)          (deterministic design)
 :RIA  c = 1 - beta/beta_t           dbeta/dd = (dG/dd)/|grad_u G| at the MPP
 :PMA  c = -min{G : |u| = beta_t}    dGp/dd   = dG/dd at the MPP
`calls` counts the evaluations of the limit state function.

RIA may fail when a design is far from the target (seen only for |beta| > 3). PMA is then used for
that constraint: beta >= beta_t and Gp >= 0 are equivalent. `fallbacks` counts these cases.
"""
function constraint(p::RBDOProblem, j, d, mode, beta_t, calls; u0=zeros(length(p.random(d))), fallbacks=Ref(0))
    X = p.random(d)
    G(x) = (calls[] += 1; p.limits[j](d, x))
    if mode == :DTO
        g, gx, gd = G(mean_vector(X))
        return -g, -total_dGdd(p, X, gx, gd), u0
    end
    gd_last = Ref(zeros(length(d)))         # gradients at the last evaluated point
    gx_last = Ref(zeros(length(X)))
    x_last = Ref(zeros(length(X)))
    function gfun(x)
        g, gx, gd = G(x)
        gx_last[], gd_last[], x_last[] = gx, gd, x
        return g, gx
    end
    r = mode == :RIA ? form_ria(gfun, X; u0=u0) : form_pma(gfun, X, beta_t; u0=u0)
    if !r.converged && norm(u0) > 0         # bad starting point: restart from the origin
        r = mode == :RIA ? form_ria(gfun, X) : form_pma(gfun, X, beta_t)
    end
    if !r.converged && mode == :RIA
        fallbacks[] += 1
        return constraint(p, j, d, :PMA, beta_t, calls)
    end
    r.converged || error("FORM ($mode) did not converge: $(p.name), $(p.limit_names[j]), d = $d")
    x_last[] == r.x || gfun(r.x)
    dG = total_dGdd(p, X, gx_last[], gd_last[])
    mode == :RIA && return 1 - r.beta / beta_t, -dG / (r.grad_norm * beta_t), r.u
    return -r.G, -dG, r.u
end

function solve_rbdo(p::RBDOProblem; mode=:RIA, beta_t=3.0, move=0.2, tol=1e-6, max_iter=200, d0=p.d0)
    mode in (:DTO, :RIA, :PMA) || error("Unknown mode $mode")
    n, m = length(d0), length(p.limits)
    range_d = p.ub - p.lb
    y = (d0 - p.lb) ./ range_d              # design variables scaled to [0, 1]
    y1, y2 = copy(y), copy(y)
    low, upp = zeros(n), ones(n)
    calls, fallbacks = Ref(0), Ref(0)
    warm = [zeros(length(p.random(d0))) for _ in 1:m]
    f0 = abs(p.cost(d0)[1])
    for it in 1:max_iter
        d = p.lb + range_d .* y
        f, df = p.cost(d)
        c, dc = zeros(m), zeros(m, n)
        for j in 1:m
            c[j], g, warm[j] = constraint(p, j, d, mode, beta_t, calls; u0=warm[j], fallbacks=fallbacks)
            dc[j, :] = g .* range_d
        end
        if it > 1 && maximum(abs.(y - y1)) < tol && maximum(c) < 10 * tol
            return RBDOSolution(mode, d, f, it, calls[], true, fallbacks[])
        end
        out = mma1999(m, n, it, y, max.(0.0, y .- move), min.(1.0, y .+ move), y1, y2,
            10 * f / f0, 10 * df .* range_d / f0, zeros(n), c, dc, zeros(m, n), low, upp,
            1.0, zeros(m), 1000 * ones(m), ones(m))
        low, upp = out[10], out[11]
        y2, y1 = y1, y
        y = clamp.(vec(out[1]), 0.0, 1.0)
    end
    d = p.lb + range_d .* y
    return RBDOSolution(mode, d, p.cost(d)[1], max_iter, calls[], false, fallbacks[])
end

"beta (FORM, best of several starting points) and Pf (FORM, Monte Carlo) of every limit state."
function assess(p::RBDOProblem, d; n=10^6, seed=1)
    X = p.random(d)
    rng = MersenneTwister(seed)
    map(eachindex(p.limits)) do j
        g(x) = p.limits[j](d, x)[1:2]
        runs = [form_ria(g, X; u0=k == 0 ? zeros(length(X)) : 2 * randn(rng, length(X))) for k in 0:10]
        ok = filter(r -> r.converged, runs)
        beta = isempty(ok) ? NaN : ok[argmin([abs(r.beta) for r in ok])].beta
        pf, cov = monte_carlo_pf(Xs -> [g(x)[1] for x in eachcol(Xs)], X; n=n, rng=rng)
        (name=p.limit_names[j], beta=beta, pf_form=failure_probability(beta), pf_mc=pf, cov=cov)
    end
end
