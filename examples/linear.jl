# x′(t) = -x(t-τ) has x(t)=cos(t) when τ=π/2.
using DelayMaps, LinearAlgebra, Printf

function main()
    println("degree   step error     distance to i    Jv difference")
    for n in (4, 6, 8, 10, 14, 20)
        g = ChebyshevGrid(n)
        F = DelayMap(g, -, _ -> -1, π/2)
        x = history(g, s -> cospi((s-1)/4))
        exact = history(g, s -> cospi((s+1)/4))
        step_error = norm(F(x)-exact, Inf)
        distance = minimum(abs, multipliers(F, zero(x)) .- im)

        # This perturbation is independent of the exact solution.
        h, v = 1e-5, history(g, exp)
        error = norm(jvp(F, x, v) - (F(x+h*v)-F(x-h*v))/(2h), Inf)
        @printf("%6d   %10.3e    %12.3e     %12.3e\n", n, step_error, distance, error)
        @assert error < 1e-8
        if n >= 14
            @assert max(step_error, distance) < 1e-12
        end
    end
end

main()
