using Test
using LinearAlgebra
using DelayMaps

@testset "DelayMaps" begin
    include("history.jl")
    include("map.jl")
    include("diagnostics.jl")
    include("periodic.jl")
    @testset "Linear delay at its first neutral pair" begin
        g = ChebyshevGrid(16)
        F = DelayMap(g, x -> -x, _ -> -1, π/2)
        x = history(g, s -> cospi((s-1)/4))
        @test F(x) ≈ history(g, s -> cospi((s+1)/4))
        @test rotation_number(F, x, 40; observe=y -> (y[end], y[1])) ≈ 0.25
        @test abs(lyapunov_exponent(F, zero(x), 40; direction=x)) < 1e-12
        @test orbit(F, x, 3; stride=2, observe=last) ≈ [1,-1,1]
        @test maximum(abs, birkhoff_average(F, x, 16; observe=y -> coefficients(g,y))) < 1e-12
    end
end
