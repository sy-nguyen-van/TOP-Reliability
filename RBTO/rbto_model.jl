# Finite element model, limit states and analytical sensitivities for RBTO.
#
# Random vector:   x = [P_1, ..., P_nl, E]
# Equilibrium:     E * K0(rho) * U = sum_i P_i * f_i      (K0 assembled with E = 1)
#
# K0 does not depend on x. One factorization and one solve per load pattern f_i (plus one
# per displacement output l_j) therefore give G and dG/dx for EVERY x, so that the FORM
# iterations need no additional finite element solution.

struct RBTOModel
    FE::FE_struct
    nel::Tuple{Int,Int}         # elements along x and y
    H::SparseMatrixCSC{Float64,Int}
    Ke0::Array{Float64,3}       # element stiffness for E = 1
    edof::Matrix{Int}           # n_edof x n_elem
    F::Matrix{Float64}          # unit load patterns (n_dof x nl)
    Lout::Matrix{Float64}       # output vectors for displacement limit states (n_dof x no)
    penal::Float64
    xmin::Float64               # ersatz stiffness ratio
    eta::Float64                # projection threshold
end

# State for a given design
struct RBTOState
    phys::Vector{Float64}       # projected (physical) density
    dstiff::Vector{Float64}     # d(stiffness factor)/d(filtered density)
    dphys::Vector{Float64}      # d(physical density)/d(filtered density)
    U::Matrix{Float64}          # displacements for F,    E = 1
    W::Matrix{Float64}          # adjoint solutions for Lout, E = 1
    A::Matrix{Float64}          # A_ij = f_i' K0^-1 f_j  (compliance matrix)
    D::Matrix{Float64}          # D_ij = f_i' K0^-1 l_j  (displacement influence matrix)
end

abstract type LimitState end
# G = ln(C_lim / C),  C = P'AP/E.  (Same failure surface, hence same beta, as C_lim - C.)
struct ComplianceLS <: LimitState
    limit::Float64
end
# G = 1 - d/d_lim,  d = l'U
struct DisplacementLS <: LimitState
    limit::Float64
    out::Int                    # column of Lout
end

function linear_filter(FE::FE_struct, radius)
    tree = BallTree(FE.centroids)
    Is, Js, Vs = Int[], Int[], Float64[]
    for e in 1:FE.n_elem
        near = inrange(tree, FE.centroids[:, e], radius)
        w = [max(0.0, 1 - norm(FE.centroids[:, j] - FE.centroids[:, e]) / radius) for j in near]
        append!(Is, fill(e, length(near)))
        append!(Js, near)
        append!(Vs, w / sum(w))
    end
    return sparse(Is, Js, Vs, FE.n_elem, FE.n_elem)
end

"""
2D cantilever (plane stress, unit thickness), left edge clamped. Two load patterns act on a
short segment centred on the right edge: 1 = downward (-y), 2 = axial (+x).
Displacement output 1 = mean downward displacement of the loaded segment.
"""
function cantilever_model(; box=[100, 50], nel=[80, 40], nu=0.34, penal=3.0, xmin=1e-6,
    filter_factor=2.5, eta=0.5)

    _, FE = Generate_Struct()
    FE.mesh_input.box_dimensions = box
    FE.mesh_input.elements_per_side = nel
    FE = generate_mesh(FE)
    FE.elem_type = fill(:CPS4, FE.n_elem)
    FE = FE_compute_element_info(FE)
    FE.material.nu = nu

    tol = 1e-6 * box[1]
    left = findall(FE.coords[1, :] .< tol)
    FE.BC.disp_node = [left; left]
    FE.BC.disp_dof = [fill(1, length(left)); fill(2, length(left))]
    FE.BC.n_pre_disp_dofs = 2 * length(left)
    FE = FE_init_partitioning(FE)

    # element stiffness for E = 1 (existing routine of the repository)
    Ce = zeros(3, 3, FE.n_elem)
    Ke0 = zeros(FE.n_edof, FE.n_edof, FE.n_elem)
    B0 = zeros(3, FE.n_edof, FE.n_elem)
    Ke_Ce_Update!(Ce, Ke0, B0, FE.n_elem, 2, 1.0, nu, FE.coords, FE.elem_node)

    h = maximum(box ./ nel)
    seg = findall((FE.coords[1, :] .> box[1] - tol) .&
                  (abs.(FE.coords[2, :] .- box[2] / 2) .<= 2 * box[2] / nel[2] + tol))
    F = zeros(FE.n_global_dof, 2)
    F[2 .* seg, 1] .= -1 / length(seg)
    F[2 .* seg .- 1, 2] .= 1 / length(seg)

    return RBTOModel(FE, (nel[1], nel[2]), linear_filter(FE, filter_factor * h), Ke0,
        permutedims(Int.(FE.edofMat)), F, F[:, 1:1], penal, xmin, eta)
end

"Filter + projection + SIMP + one factorization with all (load and adjoint) solves."
function analyze(M::RBTOModel, dv, beta_H)
    FE = M.FE
    filt = M.H * dv
    phys, dphys = Heaviside(filt, beta_H, M.eta)
    stiff = M.xmin .+ (1 - M.xmin) .* phys .^ M.penal
    dstiff = (1 - M.xmin) * M.penal .* phys .^ (M.penal - 1) .* dphys

    V = vec(M.Ke0 .* reshape(stiff, 1, 1, :))
    K = sparse(FE.iK, FE.jK, V, FE.n_global_dof, FE.n_global_dof)
    f = FE.freedofs_ind
    R = cholesky(Symmetric(K[f, f]))
    U = zeros(size(M.F))
    W = zeros(size(M.Lout))
    U[f, :] = R \ M.F[f, :]
    W[f, :] = R \ M.Lout[f, :]
    A = M.F' * U
    return RBTOState(phys, dstiff, dphys, U, W, (A + A') / 2, U' * M.Lout)
end

# ---- limit states: value and gradient with respect to the random vector x -----------------
function eval_G(ls::ComplianceLS, S::RBTOState, x)
    P, E = x[1:end-1], x[end]
    AP = S.A * P
    q = dot(P, AP)
    return log(ls.limit * E / q), [-2 * AP / q; 1 / E]
end
function eval_G(ls::DisplacementLS, S::RBTOState, x)
    P, E = x[1:end-1], x[end]
    a = S.D[:, ls.out]
    d = dot(a, P) / E
    return 1 - d / ls.limit, [-a / (E * ls.limit); d / (E * ls.limit)]
end

# G for a batch of samples (columns of Xs), used by Monte Carlo
function eval_G_batch(ls::ComplianceLS, S::RBTOState, Xs)
    P = Xs[1:end-1, :]
    q = vec(sum(P .* (S.A * P), dims=1))
    return log.(ls.limit .* Xs[end, :] ./ q)
end
eval_G_batch(ls::DisplacementLS, S::RBTOState, Xs) =
    1 .- (Xs[1:end-1, :]' * S.D[:, ls.out]) ./ (Xs[end, :] .* ls.limit)

# ---- partial derivative dG/d(dv) at fixed x (adjoint method, no extra solve) ----------------
# dK/d(stiff_e) = Ke0, hence  d(w'K0 v)/d(stiff_e) contributes  -w_e' Ke0 v_e.
function element_bilinear(M::RBTOModel, w, v)
    ne = size(M.edof, 2)
    out = zeros(ne)
    n = size(M.edof, 1)
    @inbounds for e in 1:ne
        s = 0.0
        for j in 1:n
            vj = v[M.edof[j, e]]
            for i in 1:n
                s += w[M.edof[i, e]] * M.Ke0[i, j, e] * vj
            end
        end
        out[e] = s
    end
    return out
end
to_design(M::RBTOModel, S::RBTOState, dstiff_grad) = M.H' * (S.dstiff .* dstiff_grad)

function dG_ddv(ls::ComplianceLS, M::RBTOModel, S::RBTOState, x)
    P = x[1:end-1]
    v = S.U * P
    q = dot(P, S.A * P)
    return to_design(M, S, element_bilinear(M, v, v) ./ q)
end
function dG_ddv(ls::DisplacementLS, M::RBTOModel, S::RBTOState, x)
    P, E = x[1:end-1], x[end]
    return to_design(M, S, element_bilinear(M, S.W[:, ls.out], S.U * P) ./ (E * ls.limit))
end

# ---- reliability measures and their TOTAL derivatives ---------------------------------------
"""
beta(dv) and d(beta)/d(dv) = (dG/d(dv) at the MPP) / |grad_u G|.

The MPP u* also moves with the design, but its contribution vanishes because of the
optimality condition u* = -beta*grad G/|grad G|; no second-order derivative is needed.
"""
function beta_and_grad(ls::LimitState, M::RBTOModel, S::RBTOState, X::RandomVector; u0=zeros(length(X)))
    r = form_ria(x -> eval_G(ls, S, x), X; u0=u0)
    if !r.converged && norm(u0) > 0         # bad warm start: restart from the origin
        r = form_ria(x -> eval_G(ls, S, x), X)
    end
    return r, dG_ddv(ls, M, S, r.x) ./ r.grad_norm
end

"Performance measure Gp(dv) and dGp/d(dv) = dG/d(dv) at the MPP with |u| = beta_t."
function perf_and_grad(ls::LimitState, M::RBTOModel, S::RBTOState, X::RandomVector, beta_t; u0=zeros(length(X)))
    r = form_pma(x -> eval_G(ls, S, x), X, beta_t; u0=u0)
    return r, dG_ddv(ls, M, S, r.x)
end

function volume_and_grad(M::RBTOModel, S::RBTOState)
    v = M.FE.elem_vol ./ sum(M.FE.elem_vol)
    return dot(v, S.phys), M.H' * (v .* S.dphys)
end
