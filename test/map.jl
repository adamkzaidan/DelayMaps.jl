@testset "Method of steps and field resolution" begin
    for n in (1, 4, 11), m in (n, 2n)
        g = ChebyshevGrid(n; oversample=m)
        F = DelayMap(g, identity, _ -> 1, 1.7)
        s = nodes(g)
        for k in 0:n
            x = s .^ k
            @test F(x) ≈ 1 .+ (1.7/2) .* (s.^(k+1) .- (-1)^(k+1)) ./ (k+1)
            @test F(x)[1] == x[end]
        end
    end
    g = ChebyshevGrid(6)
    F = DelayMap(g, x -> -x, _ -> -1, 2)
    t = nodes(g) .+ 1
    @test F(F(ones(7))) ≈ @. -1 - t + t^2/2
    @test_throws ArgumentError DelayMap(g, sin, cos, 0)
    @test_throws ArgumentError DelayMap(g, sin, cos, Inf)
    @test_throws DomainError F(fill(NaN, 7))
    huge = DelayMap(g, x -> 2x, _ -> 2, floatmax(Float64))
    @test_throws DomainError jvp(huge, zeros(7), ones(7))
    @test_throws DimensionMismatch F(zeros(4))
    # The squared mode T₄² aliases to 1 on the base grid. Its exact integral is 62/63.
    a = ChebyshevGrid(4)
    b = ChebyshevGrid(4; oversample=8)
    x = history(a, s -> 8s^4 - 8s^2 + 1)
    H(g) = DelayMap(g, t -> t^2, t -> 2t, 2)
    @test H(a)(x)[end] ≈ 3
    @test H(b)(x)[end] ≈ 1 + 62/63
end

@testset "In-place trajectories" begin
    for m in (14, 24), T in (Float64, Float32)
        g = ChebyshevGrid(14; oversample=m, T)
        F = DelayMap(g, x -> -sin(x), x -> -cos(x), 2)
        buf = workspace(F)
        a = history(g, cos)
        b = copy(a)
        for _ in 1:100
            a = F(a)
            advance!(F, b, buf)
        end
        @test a ≈ b
        @test_throws DimensionMismatch advance!(F, b, T[])
        if m == 14
            @test_throws ArgumentError advance!(F, b, b)
        end
    end
end

@testset "Derivatives, chain rule and tensor columns" begin
    for M in (10, 17)
        g = ChebyshevGrid(10; oversample=M)
        family(τ) = DelayMap(g, sin, cos, τ)
        F = family(1.3)
        x, v = history(g, exp), history(g, cos)
        h = 1e-5
        J = jacobian(F, x)
        @test J * v ≈ jvp(F, x, v)
        @test J * (im*v) ≈ jvp(F, x, im*v)
        @test jvp(F, x, v) ≈ (F(x+h*v)-F(x-h*v))/(2h) rtol=1e-9
        @test delay_derivative(F, x) ≈ (family(1.3+h)(x)-family(1.3-h)(x))/(2h)
        H = F ∘ F ∘ F
        @test monodromy(F, x, 3)*v ≈ (H(x+h*v)-H(x-h*v))/(2h) rtol=1e-8
        X = [x v x+v]
        V = [v x v-x]
        @test F(X) ≈ hcat((F(y) for y in eachcol(X))...)
        @test jvp(F, X, V) ≈ (F(X+h*V) - F(X-h*V))/(2h)
        @test_throws DimensionMismatch jvp(F, x, V)
        @test_throws ArgumentError monodromy(F, x, 0)
        @test (@inferred F(x)) isa Vector{Float64}
        @test (@inferred jvp(F, x, v)) isa Vector{Float64}
    end
end
