# Run with julia --project=validation validation/check.jl
using IntervalArithmetic
IntervalArithmetic.configure(; rounding=:correct)

"""
Enclose the planar quarter-period at an exact rational amplitude in (0, π).
The change of angle and midpoint remainder are derived in README.md.
"""
function quarter_period(A::Rational; cells::Int=4096)
    1 <= cells <= 2^20 || throw(ArgumentError("require 1 to 2^20 cells"))
    amplitude = interval(Float64, A)
    one_i, two, four = interval(1), interval(2), interval(4)
    pi_i = interval(π)
    0 < inf(amplitude) && sup(amplitude) < inf(pi_i) ||
        throw(DomainError(A, "amplitude must be strictly between zero and π"))

    a = sin(amplitude / two)^2
    d, b = one_i - a, a^2 / four
    inf(d) > 0 || error("cos²(A/2) too close to zero for this precision")
    L = pi_i / two
    h = L / interval(cells)
    total = interval(0)
    for j in 1:cells
        mid = interval(2j - 1) * h / two
        total += inv(sqrt(d + b * sin(mid)^2))
    end

    # |f''| ≤ b / d^(3/2) + 3 b² / (4 d^(5/2)).
    bound = (b + interval(3) * b^2 / (four * d)) / (d * sqrt(d))
    remainder = L * h^2 * bound / interval(24)
    result = h * total + interval(-1, 1) * remainder
    isguaranteed(result) && decoration(result) == IntervalArithmetic.com ||
        error("failed to obtain a guaranteed common interval")
    return result
end

function certify_amplitude()
    lo, hi = 137601126 // 100000000, 137601127 // 100000000
    left, right = quarter_period(lo), quarter_period(hi)
    # Compare outward bounds directly. The printed decimals are for review.
    @assert lo < hi && sup(left) < 2 < inf(right)
    println("τ(", lo, ") in [", inf(left), ", ", sup(left), "]")
    println("τ(", hi, ") in [", inf(right), ", ", sup(right), "]")
    println("Unique symmetric amplitude for τ = 2 lies in (", lo, ", ", hi, ")")
end

certify_amplitude()
