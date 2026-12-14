# DelayMaps.jl

What happens to an oscillation as the feedback delay increases? For a delay equation the current value alone cannot predict the future. DelayMaps represents the **entire last delay interval** by a polynomial and advances it one interval at a time.

For $x'(t)=-\sin(x(t-\tau))$ a symmetric orbit repeats after four delays. Its largest transverse multiplier passes through **+1 near $\tau=3.89$** in the discretization. At $\tau=2$, a separate [interval calculation](validation/README.md) brackets its amplitude between **1.37601126 and 1.37601127**.

![Delayed sine feedback. Turning points spread into broad bands near delay five. The panels below show a four-step cycle and the crossing of a transverse multiplier.](docs/sine.svg)

The top panel follows 501 initial-value experiments. The lower panels follow one periodic solution, including where it is unstable. The broad bands and the stability crossing answer different questions. See the [experiment and refinement checks](docs/sine.md).

## Try a known solution

Use Julia 1.10 or newer. From the root of this checkout run

```sh
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=.
```

The core uses only `LinearAlgebra`. To use this checkout in another environment, run `develop /path/to/DelayMaps.jl` in Julia's package mode (`]`).

The linear equation $x'(t)=-x(t-\pi/2)$ admits $x(t)=\cos t$. Over one delay the endpoint pair makes a quarter turn.

```julia
using DelayMaps

g = ChebyshevGrid(16)
F = DelayMap(g, x -> -x, x -> -1, π/2)
x = history(g, s -> cospi((s-1)/4))
@assert F(x) ≈ history(g, s -> cospi((s+1)/4))
@assert rotation_number(F, x, 40; observe=y -> (y[end], y[1])) ≈ 0.25
```

## Compute a nonlinear orbit

Solve $F^4(x)=x$ at delay 2 with the oldest value fixed to zero. This section selects a phase. The initial guess favors a positive peak at the newest endpoint.

```julia
using DelayMaps

g = ChebyshevGrid(24; oversample=48)
F = DelayMap(g, x -> -sin(x), x -> -cos(x), 2.0)
seed = history(g, s -> 1.4sinpi((s+1)/4))
section = ([1.0; zeros(24)], 0.0)
sol = solve_periodic(F, seed, 4; phase=section, primitive=true)
@assert sol.converged && sol.residual <= 1e-10
@assert 1.37601126 < sol.state[end] < 1.37601127
μ = multipliers(F, sol.state, 4)
@assert minimum(abs, μ .- 1) < 1e-8
```

The [full script](examples/sine.jl) uses a secant predictor and damped corrections to follow this orbit over 201 delays. It compares three spectral resolutions, checks the amplitude against an independent integral, refines the parameter step, and measures finite-time tangent growth in the initial-value runs.

## Model and implementation

The supported equations are real scalar $x'(t)=f(x(t-\tau))$ with one fixed positive delay. Each state contains values at ascending Chebyshev–Lobatto nodes on $[-1,1]$. Physical history time is $\tau(s-1)/2$. The first node is the oldest, the last is the present.

- [Discretization and solvers](docs/methods.md) derive the integrated interpolant, analytic Jacobian, Jacobian-vector product, delay derivative, phase condition and continuation method.
- [Orbit diagnostics](docs/diagnostics.md) cover streaming averages, angular aliasing and tangent growth.
- [API reference](docs/api.md) lists the public functions. Matrices represent families of nodal histories, one per column.
- [Benchmarks](benchmark/README.md) compare reusable buffers with allocating iteration and direct tangent products with building or reusing a dense Jacobian.

## Reproduce and test

```sh
julia --project=. -e "using Pkg; Pkg.test()"
julia --project=. examples/linear.jl
julia --project=. examples/rotation.jl
julia --project=. examples/sine.jl --refine-events
julia --project=. docs/make.jl
```

The sine script regenerates the SVG. The optional flag doubles the event search resolution for comparison. The documentation build checks the Julia snippets and generates the API page. The [amplitude enclosure](validation/README.md) and [performance measurements](benchmark/README.md) use separate environments.

## Scope

This development version replaces the prototype API. The map uses polynomial interpolation and numerical quadrature on a finite grid. Refine the state and field grids separately. A small discrete residual alone gives no bound for the continuous equation. General instantaneous feedback, multiple delays, invariant-circle solvers, manifold solvers and general validated spectral calculations are outside the current scope. A period of the continuous flow need not be a whole number of delays.

Further reading includes Trefethen on [spectral integration](https://epubs.siam.org/doi/10.1137/1.9780898719598.ch12) and Das and Yorke on [weighted ergodic averages](https://arxiv.org/abs/1506.06810).

## Credits

Adam Zaidan created DelayMaps.jl in 2024–25 and directed its redesign in collaboration with OpenAI Codex. Codex contributed to the numerical algorithms, implementation, tests, computational experiments and documentation.

Released under the [MIT license](LICENSE).
