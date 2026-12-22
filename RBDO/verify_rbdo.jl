# Verification of the three RBDO examples.
# Run:  julia --startup-file=no RBDO/verify_rbdo.jl
include("rbdo_solver.jl")
include("problems.jl")
using Test

@testset "RBDO verification" begin
    @testset "$(p.name): gradients vs central differences" for (p, d) in
            ((math_problem(), [3.6, 3.4]), (beam_problem(), [42.0, 55.0]),
             (truss_problem(), 1500 .+ 100 .* collect(1.0:10.0)))
        for mode in (:DTO, :RIA, :PMA), j in eachindex(p.limits)
            val(d) = constraint(p, j, d, mode, 3.0, Ref(0))[1]
            g = constraint(p, j, d, mode, 3.0, Ref(0))[2]
            fd = map(eachindex(d)) do i
                h = 1e-5 * d[i]
                e = [k == i ? h : 0.0 for k in eachindex(d)]
                (val(d + e) - val(d - e)) / 2h
            end
            @test isapprox(g, fd; rtol=1e-5)
        end
    end

    @testset "Math benchmark vs published optimum" begin
        p = math_problem()
        s = solve_rbdo(p; mode=:DTO)
        @test s.converged && isapprox(s.f, 5.1765; atol=1e-3)
        for mode in (:RIA, :PMA)
            s = solve_rbdo(p; mode=mode)
            @test s.converged
            @test isapprox(s.d, [3.4391, 3.2866]; atol=1e-3)
            @test isapprox(s.f, 6.7257; atol=1e-3)
        end
    end

    @testset "FORM robustness: $(p.name)" for (p, lo, hi) in
            ((math_problem(), [2.5, 1.5], [6.0, 6.0]), (beam_problem(), [25.0, 25.0], [80.0, 80.0]),
             (truss_problem(), fill(300.0, 10), fill(3000.0, 10)))
        rng = MersenneTwister(11)
        ria_near_target, pma = true, true
        for _ in 1:1000, j in eachindex(p.limits)
            d = lo + (hi - lo) .* rand(rng, length(lo))
            X = p.random(d)
            g(x) = p.limits[j](d, x)[1:2]
            r = form_ria(g, X)
            # RIA may fail for |beta| > 3 (the solver then uses PMA), never below
            ria_near_target &= r.converged || abs(r.beta) > 3
            pma &= form_pma(g, X, 3.0).converged
        end
        @test ria_near_target
        @test pma
    end

    @testset "Same optimum from random starting designs: $(p.name)" for p in
            (math_problem(), beam_problem(), truss_problem())
        rng = MersenneTwister(21)
        ref = solve_rbdo(p; mode=:PMA)
        lo, hi = p.d0 / 2, 1.5 * p.d0
        nfall = 0
        for mode in (:RIA, :PMA), _ in 1:5
            s = solve_rbdo(p; mode=mode, d0=lo + (hi - lo) .* rand(rng, length(lo)))
            nfall += s.fallbacks
            @test s.converged && isapprox(s.f, ref.f; rtol=1e-3)
        end
        println(p.name, ": PMA fallbacks in 5 RIA runs = ", nfall)
    end

    @testset "Beam vs direct search" begin
        # for each b, find h with beta = 3 by bisection; keep the smallest area
        p = beam_problem()
        violated(b, h) = constraint(p, 1, [b, h], :RIA, 3.0, Ref(0))[1] > 0     # beta < 3
        function area(b)
            lo, hi = 10.0, 1000.0
            for _ in 1:50
                mid = (lo + hi) / 2
                violated(b, mid) ? (lo = mid) : (hi = mid)
            end
            return b * hi
        end
        best = minimum(area, 30:0.05:60)
        for mode in (:RIA, :PMA)
            s = solve_rbdo(p; mode=mode)
            @test s.converged && isapprox(s.f, best; rtol=1e-4)
        end
    end

    @testset "Truss" begin
        T = truss_model()
        A = 800 .+ 50 .* collect(1.0:10.0)
        U, W = truss_solve(T, A)
        P = [50e3, 30e3]
        u = U * P / 210e3
        N = 210e3 .* A ./ T.len .* (T.B * u)                    # bar forces
        @test isapprox(T.B' * N, T.F * P; rtol=1e-10)           # equilibrium of the free nodes
        # Castigliano / unit load method, independent of the adjoint solution
        n = A ./ T.len .* (T.B * W)
        @test isapprox(vec(sum(n .* N .* T.len ./ (210e3 .* A), dims=1)), T.out' * u; rtol=1e-10)
        # different starting points give the same volume, RIA and PMA agree
        p = truss_problem()
        ref = solve_rbdo(p; mode=:RIA)
        @test ref.converged
        rng = MersenneTwister(5)
        for (mode, d0) in ((:PMA, p.d0), (:RIA, 1000 .+ 2000 .* rand(rng, 10)), (:PMA, fill(4000.0, 10)))
            s = solve_rbdo(p; mode=mode, d0=d0)
            @test s.converged && isapprox(s.f, ref.f; rtol=1e-3)
        end
    end
end
