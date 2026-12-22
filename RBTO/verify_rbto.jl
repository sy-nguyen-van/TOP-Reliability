# Verification of FORM and of the analytical sensitivities.
# Run:  julia --startup-file=no RBTO/verify_rbto.jl
include("RBTO.jl")
using Test

const M = cantilever_model(nel=[24, 12])
const RNG = MersenneTwister(7)
const DV = 0.3 .+ 0.6 .* rand(RNG, M.FE.n_elem)
const BH = 4.0
const S0 = analyze(M, DV, BH)

const X = RandomVector(["P1", "P2", "E"],
    [GumbelRV(1000, 150), NormalRV(200, 80), LogNormalRV(119e3, 11.9e3)];
    R0=[1 0.3 0; 0.3 1 0; 0 0 1])
const XM = mean_vector(X)
const C_MEAN = dot(XM[1:2], S0.A * XM[1:2]) / XM[3]
const D_MEAN = dot(S0.D[:, 1], XM[1:2]) / XM[3]
const LIMITS = [ComplianceLS(2.2 * C_MEAN), DisplacementLS(1.6 * D_MEAN, 1)]

@testset "RBTO verification" begin
    @testset "Transformation u -> x" begin
        for d in X.rv
            # sample moments and dx/dz against central differences
            xs = [z2x(d, z)[1] for z in randn(RNG, 10^6)]
            @test isapprox(mean(xs), d.mean; rtol=3e-3)
            @test isapprox(std(xs), d.std; rtol=1e-2)
            for z in (-3.0, -0.4, 0.0, 1.3, 4.0)
                fd = (z2x(d, z + 1e-5)[1] - z2x(d, z - 1e-5)[1]) / 2e-5
                @test isapprox(z2x(d, z)[2], fd; rtol=1e-6)
            end
        end
    end

    @testset "FORM against exact solutions" begin
        # linear limit state R - S, normal variables: exact
        XN = RandomVector(["R", "S"], [NormalRV(10, 1), NormalRV(5, 1.5)])
        r = form_ria(x -> (x[1] - x[2], [1.0, -1.0]), XN)
        @test r.converged
        @test isapprox(r.beta, 5 / hypot(1, 1.5); rtol=1e-8)
        # compliance limit state with a single lognormal load and lognormal E:
        # ln C = 2 ln P + ln a - ln E is normal, so beta is known in closed form
        P, E = LogNormalRV(1000, 200), LogNormalRV(119e3, 11.9e3)
        S1 = RBTOState(S0.phys, S0.dstiff, S0.dphys, S0.U[:, 1:1], S0.W, S0.A[1:1, 1:1], S0.D[1:1, :])
        for fac in (0.8, 3.0)          # median point failing (beta < 0) and safe
            lim = fac * 1000^2 * S0.A[1, 1] / 119e3
            r = form_ria(x -> eval_G(ComplianceLS(lim), S1, x), RandomVector(["P", "E"], [P, E]))
            exact = (log(lim) - (2P.lambda + log(S0.A[1, 1]) - E.lambda)) / hypot(2P.zeta, E.zeta)
            @test r.converged
            @test isapprox(r.beta, exact; rtol=1e-8)
        end
    end

    for ls in LIMITS
        name = string(typeof(ls))
        gfun = x -> eval_G(ls, S0, x)
        r, dbeta = beta_and_grad(ls, M, S0, X)
        @printf("%-15s beta = %.4f  Pf(FORM) = %.3e  FORM iterations = %d\n",
            name, r.beta, failure_probability(r.beta), r.iter)

        @testset "$name: grad_u G" begin
            u = [0.7, -0.5, 0.9]
            g = limit_state_u(gfun, X, u)[2]
            for i in 1:3
                e = zeros(3); e[i] = 1e-5
                fd = (limit_state_u(gfun, X, u + e)[1] - limit_state_u(gfun, X, u - e)[1]) / 2e-5
                @test isapprox(g[i], fd; rtol=1e-6, atol=1e-9)
            end
        end

        @testset "$name: RIA/PMA consistency" begin
            @test r.converged
            p = form_pma(gfun, X, r.beta)
            @test p.converged
            @test abs(p.G) < 1e-7
            @test isapprox(p.u, r.u; atol=1e-5)
            # no closer failure point when FORM starts elsewhere
            for _ in 1:10
                r2 = form_ria(gfun, X; u0=2 * randn(RNG, 3))
                @test r2.converged && isapprox(r2.beta, r.beta; rtol=1e-6)
            end
        end

        @testset "$name: d(beta)/d(rho), dGp/d(rho), dV/d(rho) vs central differences" begin
            bt = 2.5
            _, dGp = perf_and_grad(ls, M, S0, X, bt)
            _, dV = volume_and_grad(M, S0)
            h = 1e-5
            err = zeros(3)
            elems = randperm(RNG, M.FE.n_elem)[1:15]
            fd = zeros(length(elems), 3)
            for (k, e) in enumerate(elems)
                vals = map((h, -h)) do s
                    dv = copy(DV); dv[e] += s
                    S = analyze(M, dv, BH)          # new FE solution and FORM from scratch
                    [beta_and_grad(ls, M, S, X)[1].beta, perf_and_grad(ls, M, S, X, bt)[1].G,
                        volume_and_grad(M, S)[1]]
                end
                fd[k, :] = (vals[1] - vals[2]) / 2h
            end
            for (k, an) in enumerate((dbeta, dGp, dV))
                err[k] = maximum(abs.(an[elems] - fd[:, k])) / maximum(abs.(fd[:, k]))
                @test err[k] < 1e-5
            end
            @printf("%-15s max relative error vs FD: dbeta %.1e, dGp %.1e, dV %.1e\n", name, err...)
        end

        @testset "$name: FORM vs Monte Carlo" begin
            xs = [u2x(X, randn(RNG, 3)) for _ in 1:5]
            @test eval_G_batch(ls, S0, reduce(hcat, xs)) ≈ [gfun(x)[1] for x in xs]
            pf, cov = monte_carlo_pf(Xs -> eval_G_batch(ls, S0, Xs), X; n=2 * 10^6)
            @printf("%-15s Pf(MC) = %.3e (cov %.1f%%), Pf(FORM) = %.3e\n", name, pf, 100cov,
                failure_probability(r.beta))
            # FORM linearizes the failure surface; 15% is an engineering tolerance on Pf
            @test isapprox(failure_probability(r.beta), pf; rtol=0.15)
        end
    end
end
