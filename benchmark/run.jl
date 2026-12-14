# julia --project=benchmark benchmark/run.jl
using DelayMaps, LinearAlgebra, BenchmarkTools, Printf, Profile

function endpoints(F, x, n)
    y = copy(x)
    tmp = workspace(F)
    out = Vector{eltype(y)}(undef, n)
    out[1] = y[end]
    for i in 2:n
        advance!(F, y, tmp)
        out[i] = y[end]
    end
    return out
end

function report(n, label, trial)
    e = median(trial)
    @printf("%4d  %-18s  %11.3f  %9d  %6d\n", n, label, e.time/1000, e.memory, e.allocs)
end

function benchmark(n)
    g = ChebyshevGrid(n)
    F = DelayMap(g, x -> -sin(x), x -> -cos(x), 2)
    x, v = history(g, sin), history(g, cos)
    @assert orbit(F, x, 512; observe=last) ≈ endpoints(F, x, 512)
    @assert jacobian(F, x) * v ≈ jvp(F, x, v)
    report(n, "one step", @benchmark $F($x) seconds=1)
    report(n, "512 endpoints", @benchmark orbit($F, $x, 512; observe=last) seconds=1)
    report(n, "512 with scratch", @benchmark endpoints($F, $x, 512) seconds=1)
    report(n, "build J and apply", @benchmark jacobian($F, $x) * $v seconds=1)
    report(n, "direct Jv", @benchmark jvp($F, $x, $v) seconds=1)
    J = jacobian(F, x)
    report(n, "reuse dense J", @benchmark $J * $v seconds=1)
end

BLAS.set_num_threads(1)
println("Julia ", VERSION, " | ", Sys.CPU_NAME, " | ", BLAS.get_config())
println("   N  workload                μs        bytes   allocs")
function profile_orbits()
    F = DelayMap(ChebyshevGrid(64), x -> -sin(x), x -> -cos(x), 2)
    x = history(F.grid, sin)
    orbit(F, x, 512; observe=last)
    Profile.clear()
    @profile for _ in 1:2000
        orbit(F, x, 512; observe=last)
    end
    Profile.print(format=:flat, sortedby=:count, mincount=20)
end

if "--profile" in ARGS
    profile_orbits()
else
    foreach(benchmark, (16, 64, 128))
end
