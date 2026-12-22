# Verification of the FEM code: mesh reader, patch tests, beam theory, analytical gradients, MMA.
# Run from the repository folder:  julia --startup-file=no verify_FEM.jl
using LinearAlgebra, SharedArrays, SparseArrays, Statistics, Random, Printf, Dates, Test
using DelimitedFiles, StaticArrays, Kronecker, NearestNeighbors, LazyGrids
using CairoMakie            # used by run_finite_difference_check
cd(@__DIR__)
include("Additional_Functions.jl")
Additional_Functions()
Random.seed!(3)

function load_model(name; prepare=(O, F) -> nothing)
    O, F = Generate_Struct()
    O.examples = name
    O, F = get_inputs(O, F)
    prepare(O, F)
    return init_FE(O, F)
end

# Impose the linear field u = G*x on the boundary; the interior solution and the element
# strain must reproduce it exactly.
function patch_error(F, on_boundary)
    G = 1e-3 * [1.0 0.4 -0.2; 0.3 -0.7 0.5; 0.1 0.6 0.8][1:F.dim, 1:F.dim]
    Uex = vec(G * F.coords)
    K = sparse(F.iK, F.jK, vec(F.Ke), F.n_global_dof, F.n_global_dof)
    bnodes = findall(on_boundary, eachcol(F.coords))
    p = vec([F.dim * (n - 1) + d for d in 1:F.dim, n in bnodes])
    f = setdiff(1:F.n_global_dof, p)
    U = copy(Uex)
    U[f] = K[f, f] \ -(K[f, p] * Uex[p])
    E = (G + G') / 2
    eps = F.dim == 2 ? [E[1, 1], E[2, 2], 2E[1, 2]] :
          [E[1, 1], E[2, 2], E[3, 3], 2E[1, 2], 2E[2, 3], 2E[1, 3]]
    es = maximum(norm(F.B0e[:, :, e] * U[Int.(F.edofMat[e, :])] - eps) for e in 1:F.n_elem)
    return length(f), norm(U - Uex) / norm(Uex), es / norm(eps)
end

function check_gradient(fun, O, F; n=12, h=1e-6)
    dv = copy(O.dv)
    value(d) = (O.dv = d; perform_analysis(O, F); fun(O, F)[1])
    O.dv = copy(dv)
    perform_analysis(O, F)
    g = copy(fun(O, F)[2])
    ids = randperm(O.n_dv)[1:min(n, O.n_dv)]
    fd = map(ids) do i
        dp, dm = copy(dv), copy(dv)
        dp[i] += h
        dm[i] -= h
        (value(dp) - value(dm)) / 2h
    end
    O.dv = dv
    return maximum(abs.(g[ids] - fd)) / maximum(abs.(fd))
end

@testset "FEM verification" begin
    @testset "Cantilever2d (Tri3, Abaqus mesh)" begin
        O, F = load_model("cantilever2d")
        xD, xN = F.coords[1, F.DirichletBC], F.coords[1, F.NeumannBC]
        @test length(F.DirichletBC) == length(F.NeumannBC) == 21
        @test all(xD .== xD[1]) && all(xN .== xN[1])
        @test Set((xD[1], xN[1])) == Set(extrema(F.coords[1, :]))
        @test F.max_elem_side ≈ 0.5 * sqrt(2)
        O.pen_rho_e = ones(F.n_elem)                    # fully solid
        FE_analysis(O, F)
        tip = -mean(F.U[2 .* F.NeumannBC, 1])
        L, H = (F.coord_max - F.coord_min)[1:2]
        P, E, nu = 21.0, F.material.E, F.material.nu
        beam = P * L^3 / (3E * H^3 / 12) + P * L / (5 / 6 * E / (2 * (1 + nu)) * H)
        @printf("tip deflection: FEM %.5e, Timoshenko %.5e, ratio %.3f\n", tip, beam, tip / beam)
        @test isapprox(tip, beam; rtol=0.05)
        R = sum(F.P[2 .* F.DirichletBC, 1])
        @test isapprox(R, P; rtol=1e-6)                 # equilibrium
        F, strain = compute_stress(F)
        @test size(strain) == (3, F.n_elem, 1) && all(isfinite, F.svm)
        nf, eu, es = patch_error(F, x -> any(abs.(x[1:2] - F.coord_min[1:2]) .< 1e-9) ||
                                         any(abs.(x[1:2] - F.coord_max[1:2]) .< 1e-9))
        @test nf > 0 && eu < 1e-9 && es < 1e-9
        mktempdir(d -> (writevtk(O, F, d * "/new/"); @test isfile(d * "/new/cantilever2d.vtk")))
    end

    @testset "Generated Quad4 and Hex8 meshes" begin
        for (box, nel) in (([20, 10], [8, 4]), ([12, 6, 4], [6, 4, 2]))
            _, F = Generate_Struct()
            F.mesh_input.box_dimensions, F.mesh_input.elements_per_side = box, nel
            F = generate_mesh(F)
            F.elem_type = fill(F.dim == 2 ? :CPS4 : :C3D8, F.n_elem)
            F = FE_compute_element_info(F)
            @test sum(F.elem_vol) ≈ prod(box)
            @test F.max_elem_side ≈ maximum(box ./ nel)
            @test F.max_elem_diag ≈ norm(box ./ nel)
            F = FE_init_partitioning(F)
            ns = 3 * (F.dim - 1)
            F.Ke, F.B0e = zeros(F.n_edof, F.n_edof, F.n_elem), zeros(ns, F.n_edof, F.n_elem)
            Ke_Ce_Update!(zeros(ns, ns, F.n_elem), F.Ke, F.B0e, F.n_elem, F.dim, 1.0, 0.3, F.coords, F.elem_node)
            nf, eu, es = patch_error(F, x -> any(x .< 1e-9) || any(x .> box .- 1e-9))
            @test nf > 0 && eu < 1e-9 && es < 1e-9
            sets = F.dim == 2 ? ["C_pt", "MR_pt"] : ["C_pt", "TL_edge", "BL_edge"]
            compute_predefined_node_sets(F, sets)
            @test F.coords[:, Int.(F.node_set.C_pt)] ≈ box ./ 2
            if F.dim == 3
                @test length(F.node_set.TL_edge) == length(F.node_set.BL_edge) == nel[3] + 1
            end
        end
    end

    @testset "Gradients vs central differences (L-bracket)" begin
        O, F = load_model("Lbracket2d"; prepare=(O, F) -> (O.fd_check = 1))
        @test F.max_elem_side ≈ 5
        @test all(O.H.nzval .> 0) && all(sum(O.H, dims=2) .≈ 1)
        @test nnz(O.H) > F.n_elem                       # the filter reaches the neighbours
        O.functions.stress_limit = [10.0]
        O.beta_min = O.beta_max = 4.0
        for fun in (volume_fraction, compliance, maximum_stress)
            err = check_gradient(fun, O, F)
            @printf("%-16s max relative gradient error %.1e\n", fun, err)
            @test err < 1e-5
        end
    end

    @testset "MMA loop: $objective / $constraint" for (objective, constraint, scale) in
                                             (("compliance", "volume_fraction", 100.0), ("volume_fraction", "maximum_stress", 1.0))
        O, F = load_model("Lbracket2d"; prepare=function (O, F)
            O.fd_check = 1
            O.functions.volume_fraction_limit = 0.4
        end)
        O.dv = fill(0.7, F.n_elem)
        O.functions.objective, O.functions.constraints = objective, constraint
        O.functions.objective_scale = scale
        O.beta_min = O.beta_max = 2.0
        O.options.max_iter = 40
        # stress limit: 1.5 x the largest stress of the initial design
        if constraint == "maximum_stress"
            O.functions.stress_limit = [1.0]
            perform_analysis(O, F)
            maximum_stress(O, F)
            O.functions.stress_limit = [1.5 * O.true_stress_fatigue_max]
        end
        hist = mktempdir() do d
            cd(() -> redirect_stdout(() -> runmma(O, F, copy(O.dv), d * "/out/")[3], devnull), d)
        end
        @printf("%s / %s: objective %.4e -> %.4e, final constraint %+.2e\n", objective, constraint,
            hist.f0val[1], hist.f0val[end], hist.fval[end])
        @test all(isfinite, hist.f0val)
        @test hist.fval[end] < 0.02
        # the constrained designs must beat the uniform design of the same volume
        if objective == "compliance"
            O.dv = fill(O.volume_fraction, F.n_elem)
            c_opt = hist.f0val[end]
            perform_analysis(O, F)
            @test c_opt < 0.9 * compliance(O, F)[1]
        else
            @test hist.f0val[end] < 0.8 * hist.f0val[1]
        end
    end
end
