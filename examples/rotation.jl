# Run with julia --project=. examples/rotation.jl
using DelayMaps
using Printf

# A rigid irrational rotation observed through a nonlinear change of angle.
# The lift g(th) = th + 0.2 sin(2π th)/(2π) is increasing. Every increment
# lies in [alpha - 0.2/π, alpha + 0.2/π], strictly inside (0, 1/2).
function rotation_experiment()
    alpha = sqrt(2) - 1
    step(th) = mod(th + alpha, 1)
    function point(th)
        angle = 2π * th + 0.2 * sinpi(2th)
        return cos(angle), sin(angle)
    end
    # This observable has zero integral over one turn.
    signal(th) = cospi(2th) + 0.3sinpi(4th)

    th0 = 0.123
    println("Absolute errors for a smooth observation of an irrational rotation")
    println(" steps    turns/plain  turns/weighted    mean/plain   mean/weighted")
    for n in 2 .^ (3:10)
        r(w) = rotation_number(step, th0, n; observe=point, weighted=w)
        b(w) = birkhoff_average(step, th0, n; observe=signal, weighted=w)
        @printf("%6d  %13.4e  %14.4e  %12.4e  %14.4e\n",
                n, abs(r(false) - alpha), abs(r(true) - alpha), abs(b(false)), abs(b(true)))
    end
end

rotation_experiment()
