# Reliability-Based Topology Optimization (RBTO) with FORM.
# Usage: include("RBTO/RBTO.jl"). See RBTO/README.md for the formulation.
using LinearAlgebra, SparseArrays, SharedArrays, Statistics, Random, Printf
using NearestNeighbors, Kronecker, LazyGrids

let root = normpath(joinpath(@__DIR__, ".."))
    # existing routines of the repository that are reused unchanged
    for f in ("input_files/Generate_Struct.jl",
        "FE_routines/Call_Ce.jl", "FE_routines/Jacobian.jl", "FE_routines/G0_N.jl",
        "FE_routines/Be_Area.jl", "FE_routines/generate_mesh.jl",
        "FE_routines/FE_compute_element_info.jl", "FE_routines/FE_init_partitioning.jl",
        "FE_routines/Ke_Ce_Update.jl", "FE_routines/Heaviside.jl",
        "optimization/mma1999.jl", "optimization/subsolv1999.jl")
        include(joinpath(root, f))
    end
end

include("random_variables.jl")
include("form.jl")
include("rbto_model.jl")
include("rbto_optimize.jl")
