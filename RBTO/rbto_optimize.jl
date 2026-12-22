# Gradient-based optimization (MMA):
#
#   min  volume fraction(dv)
#   s.t. mode = :RIA   beta_j(dv) >= beta_t
#        mode = :PMA   Gp_j(dv; beta_t) >= 0          (equivalent to RIA)
#        mode = :DTO   G_j(dv, x_det) >= 0            (deterministic, x_det = design values)

struct RBTOResult
    label::String
    dv::Vector{Float64}
    state::RBTOState
    volume::Float64
    history::Matrix{Float64}    # iter, volume, max constraint, projection beta, FORM iterations
    converged::Bool
    all_form_converged::Bool
end

function optimize_topology(M::RBTOModel, X::RandomVector, limits::Vector{<:LimitState};
    mode=:RIA, beta_t=3.0, x_det=mean_vector(X), dv0=0.5, move=0.1,
    beta_H_steps=[1.0, 2.0, 4.0, 8.0, 16.0, 32.0], max_inner=50, tol=1e-3, feas_tol=1e-3,
    label=string(mode), verbose=true)

    mode in (:RIA, :PMA, :DTO) || error("Unknown mode $mode")
    n, m = M.FE.n_elem, length(limits)
    x = fill(Float64(dv0), n)
    xold1, xold2 = copy(x), copy(x)
    low, upp = zeros(n), ones(n)
    warm = [zeros(length(X)) for _ in 1:m]
    hist = Vector{Float64}[]
    form_ok = true
    iter = 0

    function constraints(S)
        c, dc, nit = zeros(m), zeros(m, n), 0
        for (j, ls) in enumerate(limits)
            if mode == :DTO
                c[j] = -eval_G(ls, S, x_det)[1]
                dc[j, :] = -dG_ddv(ls, M, S, x_det)
                continue
            elseif mode == :RIA
                r, dg = beta_and_grad(ls, M, S, X; u0=warm[j])
                c[j] = 1 - r.beta / beta_t
                dc[j, :] = -dg ./ beta_t
            else
                r, dg = perf_and_grad(ls, M, S, X, beta_t; u0=warm[j])
                c[j] = -r.G
                dc[j, :] = -dg
            end
            isfinite(c[j]) || error("FORM failed for limit state $j at iteration $iter")
            form_ok &= r.converged
            warm[j] = r.converged ? r.u : zeros(length(X))
            nit += r.iter
        end
        return c, dc, nit
    end

    converged = false
    S = analyze(M, x, beta_H_steps[1])
    for (stage, bH) in enumerate(beta_H_steps)
        k = 0                       # restart the MMA asymptotes for every projection stage
        converged = false
        S = analyze(M, x, bH)
        vol, dvol = volume_and_grad(M, S)
        c, dc, nit = constraints(S)
        small = 0
        while k < max_inner
            k += 1
            iter += 1
            push!(hist, [iter, vol, maximum(c), bH, nit])
            xmin, xmax = max.(0.0, x .- move), min.(1.0, x .+ move)
            # objective scaled to O(100), as recommended for MMA
            out = mma1999(m, n, k, x, xmin, xmax, xold1, xold2, 100 * vol, 100 * dvol, zeros(n),
                c, dc, zeros(m, n), low, upp, 1.0, zeros(m), 1000 * ones(m), ones(m))
            low, upp = out[10], out[11]
            xold2, xold1 = xold1, x
            x = clamp.(vec(out[1]), 0.0, 1.0)
            vol_old = vol
            S = analyze(M, x, bH)
            vol, dvol = volume_and_grad(M, S)
            c, dc, nit = constraints(S)
            # stop when the volume is stationary at a feasible point, 3 times in a row
            small = abs(vol - vol_old) < tol * vol && maximum(c) < feas_tol ? small + 1 : 0
            if small >= 3
                converged = true
                break
            end
        end
        push!(hist, [iter + 0.5, vol, maximum(c), bH, nit])
        verbose && @printf("%-22s stage %d (projection %4.0f): it %3d  V = %.4f  max c = %+.2e  %s\n",
            label, stage, bH, iter, vol, maximum(c), converged ? "converged" : "max_inner")
    end
    vol = volume_and_grad(M, S)[1]
    return RBTOResult(label, x, S, vol, permutedims(reduce(hcat, hist)), converged, form_ok)
end
