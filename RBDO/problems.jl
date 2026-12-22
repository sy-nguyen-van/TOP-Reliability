# The three example problems. Units: N, mm, MPa.

## ============== 1. Standard mathematical benchmark ===============================
# X_i ~ N(d_i, 0.3^2): the design variables are the MEANS of the random variables.
#   min d1 + d2   s.t.  beta_j >= beta_t ,  0 <= d <= 10
function math_problem()
    g1(d, x) = (x[1]^2 * x[2] / 20 - 1, [x[1] * x[2] / 10, x[1]^2 / 20], zeros(2))
    function g2(d, x)
        a, b = x[1] + x[2] - 5, x[1] - x[2] - 12
        return a^2 / 30 + b^2 / 120 - 1, [a / 15 + b / 60, a / 15 - b / 60], zeros(2)
    end
    function g3(d, x)
        q = x[1]^2 + 8 * x[2] + 5
        return 80 / q - 1, [-160 * x[1] / q^2, -640 / q^2], zeros(2)
    end
    return RBDOProblem("Math benchmark", ["d1", "d2"], [5.0, 5.0], [0.0, 0.0], [10.0, 10.0],
        d -> (d[1] + d[2], [1.0, 1.0]),
        d -> RandomVector(["X1", "X2"], [NormalRV(d[1], 0.3), NormalRV(d[2], 0.3)]),
        [1, 2], [g1, g2, g3], ["G1", "G2", "G3"])
end

## ============== 2. Cantilever beam in biaxial bending ============================
# Rectangular section b x h, tip loads Fy (along h) and Fx (along b).
#   min A = b*h   s.t. tip displacement <= limit, with
#   delta = 4 L^3 / E * sqrt( (Fy/(b h^3))^2 + (Fx/(b^3 h))^2 )
function beam_problem(; L=1000.0, limit=5.0)
    function g(d, x)
        (b, h), (Fx, Fy, E) = d, x
        p, q = Fy / (b * h^3), Fx / (b^3 * h)
        s = hypot(p, q)
        delta = 4 * L^3 / E * s
        r = -delta / limit                       # dG = r * d(ln delta)
        gx = r * [q^2 / (Fx * s^2), p^2 / (Fy * s^2), -1 / E]
        gd = r * [-(p^2 + 3 * q^2) / (b * s^2), -(3 * p^2 + q^2) / (h * s^2)]
        return 1 - delta / limit, gx, gd
    end
    X = RandomVector(["Fx", "Fy", "E"],
        [NormalRV(500, 100), GumbelRV(1000, 150), LogNormalRV(210e3, 10.5e3)])
    return RBDOProblem("Cantilever beam", ["b", "h"], [60.0, 60.0], [10.0, 10.0], [100.0, 100.0],
        d -> (d[1] * d[2], [d[2], d[1]]), d -> X, [0, 0], [g], ["tip displacement"])
end

## ============== 3. Ten-bar planar truss ==========================================
#   5 ---1--- 3 ---2--- 1        nodes 5 and 6 are fixed; loads P1 at node 2 and
#   |  \   /  |  \   /  |        P2 at node 4, both downwards
#   6 ---3--- 4 ---4--- 2        min volume  s.t. displacement of nodes 1 and 2 <= limit
const TRUSS_BARS = [(3, 5), (1, 3), (4, 6), (2, 4), (3, 4), (1, 2), (4, 5), (3, 6), (2, 3), (1, 4)]

struct TrussModel
    len::Vector{Float64}
    B::Matrix{Float64}          # elongation = B * u  (bars x free dofs)
    F::Matrix{Float64}          # unit load patterns
    out::Matrix{Float64}        # output vectors (downward displacement of nodes 1 and 2)
end
function truss_model(L=1000.0)
    xy = L * [2 1; 2 0; 1 1; 1 0; 0 1; 0 0]
    B = zeros(10, 12)
    len = zeros(10)
    for (e, (i, j)) in enumerate(TRUSS_BARS)
        v = xy[j, :] - xy[i, :]
        len[e] = norm(v)
        B[e, 2i-1:2i] = -v / len[e]
        B[e, 2j-1:2j] = v / len[e]
    end
    down(node) = [k == 2 * node ? -1.0 : 0.0 for k in 1:8]
    return TrussModel(len, B[:, 1:8], [down(2) down(4)], [down(1) down(2)])
end

# displacements for unit loads and unit outputs with E = 1 (stiffness K = B' diag(A/len) B)
function truss_solve(T::TrussModel, A)
    K = cholesky(Symmetric(T.B' * Diagonal(A ./ T.len) * T.B))
    return K \ T.F, K \ T.out
end

function truss_problem(; L=1000.0, limit=5.0)
    T = truss_model(L)
    # one factorization per design: the result is reused by all FORM iterations
    last_A, U, W = Ref(Float64[]), Ref(zeros(8, 2)), Ref(zeros(8, 2))
    function solve(A)
        if A != last_A[]
            U[], W[] = truss_solve(T, A)
            last_A[] = copy(A)
        end
        return U[], W[]
    end
    function g(k, d, x)
        P, E = x[1:2], x[3]
        Ud, Wd = solve(d)
        a = Ud' * T.out[:, k]
        delta = dot(a, P) / E
        # adjoint: d(delta)/dA_e = -(B_e w)(B_e u) / (len_e E)
        dd = -(T.B * Wd[:, k]) .* (T.B * (Ud * P)) ./ (T.len * E)
        return 1 - delta / limit, [-a / (E * limit); delta / (E * limit)], -dd / limit
    end
    X = RandomVector(["P1", "P2", "E"],
        [GumbelRV(50e3, 7.5e3), GumbelRV(50e3, 7.5e3), LogNormalRV(210e3, 10.5e3)];
        R0=[1 0.3 0; 0.3 1 0; 0 0 1])
    return RBDOProblem("Ten-bar truss", ["A$i" for i in 1:10], fill(1500.0, 10), fill(50.0, 10),
        fill(5000.0, 10), d -> (dot(T.len, d), copy(T.len)), d -> X, zeros(Int, 10),
        [(d, x) -> g(1, d, x), (d, x) -> g(2, d, x)], ["displacement node 1", "displacement node 2"])
end
