# Run from the repository root with julia --project=. examples/sine.jl
using DelayMaps, LinearAlgebra, Printf
include("lib/figures.jl")

sine_map(g, τ) = DelayMap(g, x -> -sin(x), x -> -cos(x), τ)

# Independent check from the angular speed of the planar reduction.
# The midpoint rule is used here for a floating-point cross-check only.
function quarter_period(A)
    k = sin(A/2)
    h = π / 2048
    return h * sum(0:1023) do j
        t = (j + 0.5) * h
        inv(sqrt((1 - (k*sin(t))^2) * (1 - (k*cos(t))^2)))
    end
end

function periodic_branch(n, delays=1.60:0.02:5.60; initial=nothing)
    g = ChebyshevGrid(n; oversample=2n)
    seed = isnothing(initial) ? history(g, s -> 0.4sinpi((s+1)/4)) : initial
    phase = ([1; zeros(n)], 0)  # oldest value zero, newest value positive
    records = continue_branch(t -> sine_map(g, t), delays, seed;
                              period=4, phase, primitive=true, tol=1e-11)
    return map(records) do r
        sol = r.solution
        sol.converged || error("correction failed at $(r.parameter) with $(sol.reason)")
        A = sol.state[end]
        @assert 0 < A < π
        # Only meaningful when the tangent multiplier is isolated. Report
        # its offset from +1 so the identification can be checked.
        μ = r.multipliers
        j = argmin(abs.(μ .- 1))
        gap = minimum(abs(μ[k]-1) for k in eachindex(μ) if k != j)
        @assert abs(μ[j]-1) < 0.01gap
        others = μ[eachindex(μ) .!= j]
        leading = others[argmax(abs.(others))]
        (; τ=r.parameter, amplitude=A, state=sol.state, transverse=abs(leading), leading,
           phase_error=abs(μ[j]-1), residual=sol.residual, defect=abs(quarter_period(A)-r.parameter))
    end
end

function summarize(n, branch)
    i = findfirst(r -> r.transverse > 1, branch)
    lo, hi = branch[i-1], branch[i]
    @assert isreal(lo.leading) && isreal(hi.leading) && 0 < real(lo.leading) < 1 < real(hi.leading)
    crossing = lo.τ + (hi.τ-lo.τ) * (1-lo.transverse) / (hi.transverse-lo.transverse)
    @printf("%3d  %12.3e   %12.3e   %12.3e   [%.4f, %.4f]   %.7f\n", n,
            maximum(r -> r.residual, branch), maximum(r -> r.defect, branch),
            maximum(r -> r.phase_error, branch), lo.τ, hi.τ, crossing)
end

# A turning point at t occurs when sin(x(t-τ)) changes from negative to
# positive. Search brackets on the OLD history and measure the corresponding
# displacement on the NEW one. Subtracting the old value removes 2π drift.
function maxima!(out, g, old, new, scan)
    (; s, lift, dense) = scan
    mul!(dense, lift, old)
    dense[1], dense[end] = old[1], old[end]
    a = sin(dense[1])
    for j in 2:length(s)
        b = sin(dense[j])
        if a < 0 <= b
            lo, hi = s[j-1], s[j]
            for _ in 1:24
                mid = (lo+hi)/2
                if sin(evaluate(g, old, mid)) < 0
                    lo = mid
                else
                    hi = mid
                end
            end
            t = (lo+hi)/2
            push!(out, evaluate(g, new, t) - evaluate(g, old, t))
        end
        a = b
    end
end

function sweep(g, delays; transient=600, steps=320, factor=8)
    # Near a grazing event a pair of roots can hide between two state
    # nodes. Interpolate each segment onto a finer mesh before bracketing.
    n = length(g)-1
    m = factor*n
    scan = (; s=nodes(ChebyshevGrid(m)), lift=ChebyshevGrid(n; oversample=m).lift,
            dense=zeros(m+1))
    return map(delays) do τ
        F = sine_map(g, τ)
        x = history(g, _ -> 0.3)
        scratch, old = workspace(F), similar(x)
        values = Float64[]
        for _ in 1:transient
            advance!(F, x, scratch)
        end
        for _ in 1:steps
            copyto!(old, x)
            advance!(F, x, scratch)
            maxima!(values, g, old, x, scan)
        end
        @assert all(v -> abs(v) <= τ + 1e-6, values)  # |x′| ≤ 1
        (; τ, values)
    end
end

function main()
    BLAS.set_num_threads(1)
    println("  N    max residual   max |T(A)-τ|    max |μ₀-1|   crossing       estimate")
    branch = periodic_branch(36)
    for n in (16, 24, 36)
        summarize(n, n == 36 ? branch : periodic_branch(n))
    end
    @assert maximum(r -> r.defect, branch) < 1e-7
    println("Zoom on the candidate +1 crossing, same resolution and finer parameter grid")
    initial = only(filter(r -> r.τ == 3.88, branch)).state
    for h in (0.002, 0.0002)
        summarize(36, periodic_branch(36, 3.88:h:3.90; initial))
    end
    for τ in (2.0, 3.8, 4.0, 4.8, 5.2)
        r = only(filter(r -> r.τ == τ, branch))
        @printf("τ=%.1f   A=%.12f  ρ_perp=%.8f\n", τ, r.amplitude, r.transverse)
    end

    g = ChebyshevGrid(36; oversample=72)
    # Four segments form a cycle. Include each joint only once.
    r = only(filter(r -> r.τ == 2.0, branch))
    F = sine_map(g, r.τ)
    states = orbit(F, r.state, 5)
    trace = [(i-1+(s+1)/2, evaluate(g, states[i], s)) for i in 1:4 for s in -1:0.025:0.975]
    push!(trace, (4.0, states[end][1]))

    delays = 4.60:0.002:5.60
    turns = sweep(g, delays)
    println("Turning points detected: ", sum(r -> length(r.values), turns))
    @assert length(turns) == 501 && all(r -> !isempty(r.values), turns)
    if "--refine-events" in ARGS
        finer = sweep(g, delays; factor=16)
        missed = sum(abs(length(a.values)-length(b.values)) for (a,b) in zip(turns, finer))
        println("Sum of per-delay count differences on doubling scan resolution: ", missed)
    end
    println("Finite-time growth per delay after 1000 discarded steps, 4000 and 20000 steps")
    for n in (24, 36, 48)
        grid = ChebyshevGrid(n; oversample=2n)
        seed = history(grid, _ -> 0.3)
        for τ in (4.8, 5.2, 5.4, 5.6)
            rate(k) = lyapunov_exponent(sine_map(grid, τ), seed, k; transient=1000)
            @printf("N=%d  τ=%.1f  λ=% .6f  % .6f\n", n, τ, rate(4000), rate(20000))
        end
    end
    draw_figures(joinpath(@__DIR__, "..", "docs"), branch, trace, turns)
end

main()
