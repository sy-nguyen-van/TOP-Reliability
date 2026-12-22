# Reliability-based topology optimization of a 2D cantilever, compared with deterministic designs.
# Run:  julia --startup-file=no -t 5 --gcthreads=5 run_RBTO_cantilever2d.jl
include("RBTO/RBTO.jl")
using CairoMakie, DelimitedFiles

BLAS.set_num_threads(1)         # the cases below run in parallel threads
path_output = joinpath(@__DIR__, "outputs", "RBTO_cantilever2d")
mkpath(path_output)

## ============== Problem data (N, mm, MPa) =======================
M = cantilever_model(box=[100, 50], nel=[80, 40])
X = RandomVector(["P1", "P2", "E"],
    [GumbelRV(1000, 150),       # vertical load
        NormalRV(200, 80),      # axial load
        LogNormalRV(119e3, 11.9e3)];    # Young's modulus
    R0=[1 0.3 0; 0.3 1 0; 0 0 1])       # correlation in standard-normal space
xm = mean_vector(X)

# limits given as multiples of the mean response of the fully solid domain
S_solid = analyze(M, ones(M.FE.n_elem), 1.0)
C_solid = dot(xm[1:2], S_solid.A * xm[1:2]) / xm[3]
d_solid = dot(S_solid.D[:, 1], xm[1:2]) / xm[3]
compl = ComplianceLS(6 * C_solid)
disp = DisplacementLS(3.8 * d_solid, 1)
@printf("Solid domain: C = %.3f N.mm, d = %.5f mm.  Limits: C <= %.3f N.mm, d <= %.5f mm\n",
    C_solid, d_solid, compl.limit, disp.limit)

## ============== Optimization ====================================
C1 = LimitState[compl]
C2 = LimitState[compl, disp]
cases = [
    ("DTO (mean values)", C1, (mode=:DTO,)),
    ("RBTO-RIA β=2", C1, (mode=:RIA, beta_t=2.0)),
    ("RBTO-RIA β=3", C1, (mode=:RIA, beta_t=3.0)),
    ("RBTO-PMA β=3", C1, (mode=:PMA, beta_t=3.0)),
    ("RBTO-RIA β=3, C+d", C2, (mode=:RIA, beta_t=3.0)),
]
results = Vector{RBTOResult}(undef, length(cases))
t = @elapsed Threads.@threads :dynamic for i in eachindex(cases)
    label, limits, kw = cases[i]
    results[i] = optimize_topology(M, X, limits; label=label, kw...)
end
@printf("Optimization of all cases: %.1f s\n", t)

## ============== Reliability of the final designs ================
# beta recomputed from the origin and from random starting points; Pf by Monte Carlo
function assess(r, limits, seed)
    rng = MersenneTwister(seed)
    map(limits) do ls
        g = x -> eval_G(ls, r.state, x)
        sols = [form_ria(g, X; u0=k == 0 ? zeros(3) : 2 * randn(rng, 3)) for k in 0:10]
        ok = filter(s -> s.converged, sols)
        beta = isempty(ok) ? NaN : ok[argmin([abs(s.beta) for s in ok])].beta
        pf, cov = monte_carlo_pf(Xs -> eval_G_batch(ls, r.state, Xs), X; n=5 * 10^6, rng=rng)
        (ls=ls isa ComplianceLS ? "C" : "d", beta=beta, pf=pf, cov=cov)
    end
end
checks = Vector{Any}(undef, length(cases))
Threads.@threads :dynamic for i in eachindex(cases)
    checks[i] = assess(results[i], cases[i][2], 100 + i)
end

rows = Any[["case" "limit_state" "volume" "beta_FORM" "Pf_FORM" "Pf_MC" "cov_MC" "grayness" "iterations" "converged" "FORM_converged"]]
@printf("\n%-20s %-2s %8s %8s %10s %10s %7s %6s %5s %s\n", "case", "LS", "volume", "beta",
    "Pf(FORM)", "Pf(MC)", "cov", "gray", "iter", "converged")
for (r, ch) in zip(results, checks), c in ch
    gray = mean(4 .* r.state.phys .* (1 .- r.state.phys))
    it = Int(floor(r.history[end, 1]))
    pf = failure_probability(c.beta)
    @printf("%-20s %-2s %8.4f %8.4f %10.3e %10.3e %6.1f%% %6.3f %5d %s\n", r.label, c.ls, r.volume,
        c.beta, pf, c.pf, 100c.cov, gray, it, r.converged && r.all_form_converged)
    push!(rows, [r.label c.ls r.volume c.beta pf c.pf c.cov gray it r.converged r.all_form_converged])
end
writedlm(joinpath(path_output, "summary.csv"), reduce(vcat, rows), ',')
for (i, r) in enumerate(results)
    writedlm(joinpath(path_output, "history_$i.csv"),
        vcat(["iter" "volume" "max_constraint" "projection_beta" "FORM_iterations"], r.history), ',')
end

## ============== Figures =========================================
xs, ys = range(0, 100, length=M.nel[1] + 1), range(0, 50, length=M.nel[2] + 1)
fig = Figure(size=(1100, 480))
for (i, r) in enumerate(results)
    b = checks[i][1].beta
    ax = Axis(fig[(i-1)÷3+1, (i-1)%3+1], aspect=DataAspect(), titlesize=13,
        title=@sprintf("%s\nV = %.3f, β(C) = %.2f", r.label, r.volume, b))
    hidedecorations!(ax)
    heatmap!(ax, xs, ys, permutedims(reshape(r.state.phys, M.nel[2], M.nel[1])),
        colormap=Reverse(:grays), colorrange=(0, 1))
end
save(joinpath(path_output, "designs.png"), fig)

fig = Figure(size=(1000, 400))
ax1 = Axis(fig[1, 1], xlabel="Iteration", ylabel="Volume fraction")
ax2 = Axis(fig[1, 2], xlabel="Iteration", ylabel="Largest constraint value (feasible ≤ 0)",
    limits=(nothing, (-0.3, 0.5)))
colors = [:black, "#2a78d6", "#d1495b", "#e8a33d", "#3a9d6e"]
for (i, r) in enumerate(results)
    lines!(ax1, r.history[:, 1], r.history[:, 2], color=colors[i], label=r.label)
    lines!(ax2, r.history[:, 1], r.history[:, 3], color=colors[i])
end
axislegend(ax1, position=:rt, labelsize=11)
save(joinpath(path_output, "convergence.png"), fig)
println("Results saved in ", path_output)
