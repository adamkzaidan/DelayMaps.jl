using Test
using LinearAlgebra
using DelayMaps

@testset "DelayMaps" begin
    include("history.jl")
    include("map.jl")
end
