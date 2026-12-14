@testset "Nodal coordinates and interpolation" begin
    @test_throws ArgumentError ChebyshevGrid(0)
    @test_throws ArgumentError ChebyshevGrid(8; oversample=5)
    @test_throws ArgumentError ChebyshevGrid(155; T=Float16)
    @test_throws ArgumentError ChebyshevGrid(4; oversample=155, T=Float16)
    @test evaluate(ChebyshevGrid(1), [-1, 1], (2^60-1)//2^60) == 1
    for T in (Float32, Float64, BigFloat)
        g = ChebyshevGrid(12; T)
        s = nodes(g)
        @test issorted(s) && s[1] == -1 && s[end] == 1
        x = history(g, t -> 4t^3 - 3t + 2)
        c = zeros(T, length(g))
        c[1], c[4] = 2, 1
        @test coefficients(g, x) ≈ c
        @test evaluate.(Ref(g), Ref(x), s) == x
        @test evaluate(g, x, T(0.25)) ≈ T(1.3125)
        @test evaluate(g, x, nextfloat(zero(T))) ≈ T(2)
        @test_throws DomainError evaluate(g, x, 1.01)
        @test_throws DimensionMismatch coefficients(g, x[1:end-1])
    end
    e(n) = let g = ChebyshevGrid(n), x = history(g, exp)
        maximum(t -> abs(evaluate(g, x, t) - exp(t)), -1:0.01:1)
    end
    @test e(10) < 1e-8 < e(5)
end
