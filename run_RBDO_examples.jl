# Three RBDO examples: mathematical benchmark, cantilever beam, ten-bar truss.
# Compares the deterministic design (DTO) with RBDO by RIA and by PMA.
# Run:  julia --startup-file=no run_RBDO_examples.jl
include("RBDO/rbdo_solver.jl")
include("RBDO/problems.jl")
using CairoMakie, DelimitedFiles

path_output = joinpath(@__DIR__, "outputs", "RBDO_examples")
mkpath(path_output)
beta_t = 3.0
problems = [math_problem(), beam_problem(), truss_problem()]
modes = (:DTO, :RIA, :PMA)

rows = Any[["problem" "method" "objective" "iterations" "G_calls" "converged" "limit_state" "beta_FORM" "Pf_FORM" "Pf_MC" "cov_MC" "design"]]
solutions = Dict{Tuple{Int,Symbol},RBDOSolution}()
for (k, p) in enumerate(problems)
    println("\n=== ", p.name, "  (target beta = ", beta_t, ", Pf = ", @sprintf("%.2e", failure_probability(beta_t)), ")")
    for mode in modes
        s = solve_rbdo(p; mode=mode, beta_t=beta_t)
        solutions[(k, mode)] = s
        @printf("%s: f = %.6g, %d iterations, %d calls of G, converged = %s, PMA fallbacks = %d\n", mode, s.f, s.iterations, s.calls, s.converged, s.fallbacks)
        println("     d = ", join([@sprintf("%s = %.5g", n, v) for (n, v) in zip(p.dnames, s.d)], ", "))
        for a in assess(p, s.d)
            @printf("     %-20s beta = %7.4f  Pf(FORM) = %.3e  Pf(MC) = %.3e (cov %.1f%%)\n",
                a.name, a.beta, a.pf_form, a.pf_mc, 100 * a.cov)
            push!(rows, [p.name string(mode) s.f s.iterations s.calls s.converged a.name a.beta a.pf_form a.pf_mc a.cov join(round.(s.d, sigdigits=6), " ")])
        end
    end
end
writedlm(joinpath(path_output, "summary.csv"), reduce(vcat, rows), ',')

## ============== Figure 1: feasible region of the mathematical problem ============
p = problems[1]
xs = ys = range(0, 7, length=400)
fig = Figure(size=(620, 600))
ax = Axis(fig[1, 1], xlabel="X1", ylabel="X2", aspect=DataAspect(), limits=(1, 6, 0.5, 6),
    title="Mathematical benchmark: deterministic and reliability-based optimum")
for (g, name, c) in zip(p.limits, p.limit_names, ("#2a78d6", "#3a9d6e", "#e8a33d"))
    contour!(ax, xs, ys, [g(nothing, [x, y])[1] for x in xs, y in ys], levels=[0.0], color=c, linewidth=2)
    lines!(ax, [NaN], [NaN], color=c, linewidth=2, label="$name = 0")
end
for (mode, name, c, mk) in ((:DTO, "Deterministic", :black, :rect), (:RIA, "RBDO, β = 3", "#d1495b", :circle))
    d = solutions[(1, mode)].d
    t = range(0, 2pi, length=100)
    lines!(ax, d[1] .+ 0.3 * beta_t * cos.(t), d[2] .+ 0.3 * beta_t * sin.(t), color=c, linestyle=:dash)
    scatter!(ax, [d[1]], [d[2]], color=c, marker=mk, markersize=13, label=name)
end
axislegend(ax, position=:rt)
save(joinpath(path_output, "math_benchmark.png"), fig)

## ============== Figure 2: truss designs ==========================================
xy = [2 1; 2 0; 1 1; 1 0; 0 1; 0 0]
Amax = maximum(maximum(solutions[(3, m)].d) for m in modes)
fig = Figure(size=(900, 270))
for (i, (mode, name)) in enumerate(((:DTO, "Deterministic"), (:RIA, "RBDO, β = 3")))
    s = solutions[(3, mode)]
    local ax = Axis(fig[1, i], aspect=DataAspect(), title=@sprintf("%s: V = %.3g mm³", name, s.f))
    hidedecorations!(ax)
    hidespines!(ax)
    for (e, (a, b)) in enumerate(TRUSS_BARS)
        small = s.d[e] < 1.01 * problems[3].lb[e]       # bar at its lower bound
        lines!(ax, xy[[a, b], 1], xy[[a, b], 2], linewidth=max(1, 14 * s.d[e] / Amax),
            color=small ? :gray70 : "#2a78d6")
    end
    scatter!(ax, xy[:, 1], xy[:, 2], color=:black, markersize=9)
end
save(joinpath(path_output, "truss.png"), fig)
println("\nResults saved in ", path_output)
