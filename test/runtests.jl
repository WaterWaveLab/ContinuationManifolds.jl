# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using LinearAlgebra
using ContinuationManifolds

const groups = [
    "atlas",
    "invariant_manifolds",
    "tori_mesh",
    "precision",
    "readers",
]

const chosen = isempty(ARGS) ? groups : ARGS
issubset(chosen, groups) || error("Choose among " * join(groups, ", "))

@testset "ContinuationManifolds" begin
    for group in chosen
        @testset "$group" begin
            include("test_" * group * ".jl")
        end
    end
end
