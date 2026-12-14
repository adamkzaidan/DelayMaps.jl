@testset "Orbit sampling and streaming means" begin
    shift(x) = x .+ 1
    seed = [0.0, 2.0]
    samples = orbit(shift, seed, 4; transient=2, stride=3)
    @test samples == [[k, k + 2] for k in 2:3:11]
    @test orbit(shift, seed, 4; transient=2, stride=3, observe=last) == [4, 7, 10, 13]
    @test orbit(shift, seed, 1)[1] !== seed
    @test birkhoff_average(shift, seed, 4; transient=2, stride=3) ≈ sum(samples) / 4
    @test birkhoff_average(shift, seed, 1; weighted=true, observe=last) ≈ 2

    # Independent quadrature of a nonlinear signal with the unscaled bump.
    t = ((1:9) .- 0.5) ./ 9
    w = @. exp(-1 / (t * (1 - t)))
    expected = sum(w .* (0:8).^2) / sum(w)
    @test birkhoff_average(shift, seed, 9; weighted=true, observe=x -> x[1]^2) ≈ expected
    @test birkhoff_average(shift, seed, 9; weighted=true, observe=x -> x.^2) ≈
          [expected, sum(w .* (2:10).^2) / sum(w)]
    @test_throws ArgumentError orbit(shift, seed, 0)
    @test_throws ArgumentError orbit(shift, seed, 2; transient=-1)
    @test_throws ArgumentError birkhoff_average(shift, seed, 2; stride=0)
end

@testset "Signed turns and aliasing" begin
    # Both orientations cross the branch cut, at varying radii and off-center.
    center = (2.0, -0.5)
    function observe(th)
        r = 2 + sinpi(2th)
        return center[1] + r * cospi(2th), center[2] + r * sinpi(2th)
    end
    for rho in (0.17, -0.17), weighted in (false, true)
        step = th -> mod(th + rho, 1)
        @test rotation_number(step, 0.49, 200; transient=3, observe, center, weighted) ≈ rho
    end
    @test rotation_number(th -> th + 0.7, 0.0, 1; observe, center) ≈ -0.3
    @test rotation_number(z -> (-z[2], z[1]), (1, 0), 4) ≈ 0.25
    @test rotation_number(x -> [-x[2], x[1]], [1e280, 0.0], 8) ≈ 0.25
    @test_throws ArgumentError rotation_number(identity, [1, 0], 0)
    @test_throws ArgumentError rotation_number(identity, [1, 0], 1; radius_tol=-1)
    @test_throws DomainError rotation_number(-, [1.0, 0.0], 1)
    @test_throws DomainError rotation_number(identity, [0, 0], 3)
    @test_throws DomainError rotation_number(x -> [1e-10, 0], [1, 0], 3; radius_tol=1e-8)
    @test_throws DomainError rotation_number(identity, [Inf, 0], 1)
    @test_throws DimensionMismatch rotation_number(identity, [1, 2, 3], 1)

    # The smooth lift is degree one. The uniform average telescopes exactly.
    alpha = sqrt(2) - 1
    step_irr(th) = mod(th + alpha, 1)
    correction(th) = 0.2sinpi(2th) / (2π)
    lifted(th) = (cospi(2(th + correction(th))), sinpi(2(th + correction(th))))
    n, th0 = 128, 0.123
    plain = rotation_number(step_irr, th0, n; observe=lifted, weighted=false)
    tapered = rotation_number(step_irr, th0, n; observe=lifted)
    @test plain ≈ alpha + (correction(th0 + n * alpha) - correction(th0)) / n atol=1e-14
    @test abs(tapered - alpha) < 1e-10
    @test abs(tapered - alpha) < abs(plain - alpha)
end

@testset "Directional growth rates" begin
    linear(x) = [2x[1], 0.5x[2]]
    derivative(F, _, v) = F(v)
    seed = [1.0, 1.0]
    @test lyapunov_exponent(linear, seed, 30; transient=20, tangent=derivative) ≈ log(2)
    @test lyapunov_exponent(linear, seed, 30; direction=[0, 1], tangent=derivative) ≈ -log(2)

    # The orbit of zero is 0, 1, 3. The stretches at 1 and 3 are 3 and 7.
    quadratic(x) = [x[1]^2 + x[1] + 1]
    tangent(_, x, v) = (2x[1] + 1) * v
    @test lyapunov_exponent(quadratic, [0.0], 2; transient=1, tangent) ≈ log(21) / 2
    @test_throws DimensionMismatch lyapunov_exponent(linear, seed, 2; direction=[1], tangent)
    @test_throws DomainError lyapunov_exponent(linear, seed, 2; direction=zeros(2), tangent)
    @test_throws DomainError lyapunov_exponent(identity, seed, 2; tangent=(_, _, v) -> zero(v))
end
