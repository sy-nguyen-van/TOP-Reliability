# Random variables and the transformation  u (independent standard normal) -> x (physical)
#
#   z = L*u ,  L*L' = R0          (R0: correlation matrix in standard-normal space)
#   x_i = F_i^{-1}(Phi(z_i))      (Gaussian-copula / Nataf transformation)
#
# NOTE: R0 is the correlation of z, not of x. For normal variables they coincide; for
# lognormal/Gumbel variables they differ slightly.

norm_pdf(z) = exp(-0.5 * z^2) / sqrt(2pi)
norm_cdf(z) = 0.5 * ccall((:erfc, Base.Math.libm), Float64, (Float64,), -z / sqrt(2))

abstract type RandomVar end

struct NormalRV <: RandomVar
    mean::Float64
    std::Float64
end

struct LogNormalRV <: RandomVar
    mean::Float64
    std::Float64
    lambda::Float64     # mean of ln(x)
    zeta::Float64       # std  of ln(x)
end
function LogNormalRV(mean, std)
    mean > 0 || error("LogNormalRV: mean must be > 0")
    zeta2 = log1p((std / mean)^2)
    return LogNormalRV(mean, std, log(mean) - zeta2 / 2, sqrt(zeta2))
end

# Gumbel distribution of maxima (Extreme type I), usual for variable loads
struct GumbelRV <: RandomVar
    mean::Float64
    std::Float64
    a::Float64          # inverse scale
    mode::Float64
end
function GumbelRV(mean, std)
    a = pi / (sqrt(6) * std)
    return GumbelRV(mean, std, a, mean - Base.MathConstants.eulergamma / a)
end

# Each method returns (x, dx/dz)
z2x(d::NormalRV, z) = (d.mean + d.std * z, d.std)
function z2x(d::LogNormalRV, z)
    x = exp(d.lambda + d.zeta * z)
    return x, d.zeta * x
end
function z2x(d::GumbelRV, z)
    cdf = norm_cdf(z)
    # -log(Phi(z)), without cancellation in the upper tail
    t = z > 0 ? -log1p(-norm_cdf(-z)) : -log(cdf)
    return d.mode - log(t) / d.a, norm_pdf(z) / (cdf * t * d.a)
end

struct RandomVector
    names::Vector{String}
    rv::Vector{RandomVar}
    L::Matrix{Float64}
end
function RandomVector(names, rv; R0=Matrix{Float64}(I, length(rv), length(rv)))
    length(names) == length(rv) == size(R0, 1) || error("RandomVector: inconsistent sizes")
    return RandomVector(names, rv, Matrix(cholesky(Symmetric(Matrix{Float64}(R0))).L))
end
Base.length(X::RandomVector) = length(X.rv)
mean_vector(X::RandomVector) = [d.mean for d in X.rv]

u2x(X::RandomVector, u) = [z2x(d, zi)[1] for (d, zi) in zip(X.rv, X.L * u)]

# x and the pull-back of a gradient:  grad_u = L' * (dx/dz .* grad_x)
function u2x_jac(X::RandomVector, u)
    p = [z2x(d, zi) for (d, zi) in zip(X.rv, X.L * u)]
    return first.(p), last.(p)
end
grad_x2u(X::RandomVector, dxdz, gx) = X.L' * (dxdz .* gx)
