@testset "Equilibrium, stability and parameter steps" begin
    g = ChebyshevGrid(14)
    family(t) = DelayMap(g, x -> -sin(x), x -> -cos(x), t)
    x = fill(0.3, length(g))
    b = continue_branch(family, [1.4, π/2, 1.7], x)
    @test length(b) == 3
    @test all(r -> r.solution.converged && norm(r.solution.state, Inf) < 1e-9, b)
    @test maximum(abs, b[1].multipliers) < 1
    @test minimum(abs, b[2].multipliers .- im) < 1e-11
    @test maximum(abs, b[3].multipliers) > 1
    @test x == fill(0.3, length(g))
    F = family(2)
    @test solve_periodic(F, zero(x), 4; primitive=true).reason == :lower_period
    stalled = continue_branch(family, [2, 3], x; maxiter=0)
    @test length(stalled) == 1 && isnothing(stalled[1].multipliers)
    @test stalled[1].solution.reason == :maxiter
    @test_throws ArgumentError solve_periodic(F, x, 0)
    @test_throws ArgumentError solve_periodic(F, x; tol=0)
    @test_throws ArgumentError solve_periodic(F, x; phase=(zero(x), 1))
    @test_throws DimensionMismatch solve_periodic(F, x; phase=([1], 1))
    @test_throws ArgumentError continue_branch(family, [1, 1], x)
    @test_throws ArgumentError continue_branch(family, UInt[3, 2, 4], x)
    @test solve_periodic(F, zero(x); maxiter=UInt(1)).converged
    @test_throws ArgumentError continue_branch(family, Float64[], x)
    drift = DelayMap(g, _ -> 1, _ -> 0, 1)
    @test solve_periodic(drift, x).reason == :singular
end

@testset "Nonconstant periodic branch and independent quarter-period quadrature" begin
    n = 20
    g = ChebyshevGrid(n; oversample=2n)
    family(t) = DelayMap(g, x -> -sin(x), x -> -cos(x), t)
    seed = history(g, s -> 1.4sinpi((s+1)/4))
    phase = ([1; zeros(n)], 0)
    b = continue_branch(family, [2.0, 1.95, 1.88], seed; period=4, phase, primitive=true)
    @test length(b) == 3
    for r in b
        sol = r.solution
        @test sol.converged && sol.residual <= 1e-10
        @test abs(sol.state[1]) < 1e-10
        @test 1 < sol.state[end] < 1.5
        F = family(r.parameter)
        @test norm(F(F(sol.state)) + sol.state, Inf) < 1e-9
        @test minimum(abs, r.multipliers .- 1) < 1e-8
        k = sin(sol.state[end]/2)
        h = π/2048
        period4 = h * sum(0:1023) do j
            θ = (j+0.5)*h
            inv(sqrt((1 - (k*sin(θ))^2) * (1 - (k*cos(θ))^2)))
        end
        @test period4 ≈ r.parameter atol=1e-9
    end
end
