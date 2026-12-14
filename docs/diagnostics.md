# Sampling and interpreting delay-map trajectories

## Check the units on a known orbit

For the linear equation $x'(t)=-x(t-\pi/2)$, the function $x(t)=\cos t$
solves the equation. The delay map advances time by $\pi/2$. At time $t$
the newest value is $\cos t$ and the oldest is $\sin t$. This particular
ordering of the two samples winds counterclockwise by one quarter-turn.

```julia
using DelayMaps

g = ChebyshevGrid(16)
F = DelayMap(g, x -> -x, x -> -1, π/2)
x = history(g, s -> cospi((s - 1)/4))
samples = orbit(F, x, 3; stride=2, observe=last)
rho = rotation_number(F, x, 40; observe=y -> (y[end], y[1]))
growth = lyapunov_exponent(F, zero(x), 40; direction=x)

@assert samples ≈ [1, -1, 1]
@assert rho ≈ 0.25
@assert abs(growth) < 1e-12
```

This neutral solution is periodic. A rational-looking rotation estimate
by itself cannot establish periodicity. A periodic solution of a continuous
equation also need not be periodic under sampling once per delay.

## What is sampled

For `orbit(F, x, n; transient=b, stride=s, observe=h)`, sample $j$ is
$h(F^{b+js}(x))$ for $j=0,\ldots,n-1$. Choose $n,s>0$ and $b\ge0$.
The result is a vector of observations. Use nonmutating maps and
observables. With a delay map, some useful choices are

| Observable | Recorded quantity |
| --- | --- |
| `identity` | All nodal values |
| `last` | Value at the end of the history |
| `y -> evaluate(g, y, 0.0)` | Interpolated midpoint |
| `y -> coefficients(g, y)` | Chebyshev coefficients |
| `y -> (y[end], y[1])` | A projection for a phase portrait |

`birkhoff_average` accepts the same sampling keywords for scalar or array
observables. It streams the mean with compensated accumulation of both
weights and weighted values. Peak storage for the running sums depends on
the observation dimension and stays constant as $n$ grows. For a
degree-$N$ history, storing every full state instead requires $n(N+1)$
scalars. The map itself may still allocate temporary arrays at each step.

With `weighted=false` each observation contributes $1/n$. Set
`weighted=true` for a smooth taper. At midpoint $t_j=(j+1/2)/n$ use

$$
w_j=\exp\!\left(4-\frac{1}{t_j(1-t_j)}\right),\qquad
B_n(h)=\frac{\sum_j w_j h_j}{\sum_j w_j}.
$$

The factor $e^4$ cancels and keeps the peak near one. Midpoints avoid a
zero denominator for one sample. Weights use Float64 arithmetic. Tapering
reduces the effective sample count and may increase variance for noisy
data. Discard transients before averaging. A stride can lock onto just
one phase of a periodic trajectory.

## A signed lift of planar angles

`rotation_number(F, x, n; observe=h, center=c)` uses $n+1$ observations
after the transient and returns the mean of **$n$ increments**.
Normalize each centered observation to a unit vector $u_j$. Then set

$$
\Delta_j=\frac{1}{2\pi}\operatorname{atan2}
  (\det[u_j,u_{j+1}],\langle u_j,u_{j+1}\rangle).
$$

This avoids subtracting two angles near a branch cut and handles clockwise
motion with a negative sign. Normalizing first also prevents overflow of
products of large coordinates. Use `weighted=false` for the ordinary
mean. The default is weighted.

- An exact or numerically indistinguishable half-turn has ambiguous sign.
  The code rejects it when the dot product is negative and the normalized
  determinant is within eight machine epsilons of zero.
- The calculation assumes the intended signed change lies strictly between
  $-1/2$ and $1/2$ turns at each sample. A $+0.7$ turn is observed as
  $-0.3$. Discrete observations alone cannot recover the missing turns.
- Choose `radius_tol` in the same units as the observation to exclude the
  center and its noise-dominated neighborhood. A projection may reverse
  orientation, self-intersect, or wind more than once. Check a second
  projection before attributing the measured winding to a physical orbit.

## Smooth quasiperiodic test

Run `julia --project=. examples/rotation.jl` from the package root.
The [experiment](../examples/rotation.jl) iterates a rotation through
$\alpha=\sqrt{2}-1$ turns and distorts the observed angle via the lift

$$
g(t)=t+\frac{0.2}{2\pi}\sin(2\pi t).
$$

The derivative of $g$ is positive. Every lifted increment is between
$\alpha-0.2/\pi$ and $\alpha+0.2/\pi$, well within the principal branch.
Writing $g(t)=t+r(t)$, the ordinary mean telescopes to
$\alpha+[r(t_0+n\alpha)-r(t_0)]/n$. This bounded endpoint term explains
why the ordinary error can fluctuate. A second test averages
$\cos(2\pi t)+0.3\sin(4\pi t)$, whose integral over one turn is zero.

Observed absolute errors at $t_0=0.123$ with Julia 1.13.4 are shown below.

| Steps | Turns, ordinary | Turns, weighted | Signal, ordinary | Signal, weighted |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 3.74e-6 | 2.05e-9 | 3.19e-2 | 4.39e-5 |
| 64 | 7.15e-4 | 9.12e-10 | 7.28e-3 | 1.38e-5 |
| 128 | 2.03e-5 | 1.13e-13 | 6.19e-6 | 3.49e-8 |

The improvement depends on smoothness and the frequencies in this test.
A displayed zero at larger sample counts means agreement with the rounded
Float64 reference. It gives no error bound for a general trajectory.

## Tangent growth

`lyapunov_exponent(F, x, n; direction=v)` starts with a normalized copy
of $v$ and computes $w_j=DF(x_j)v_j$ and $v_{j+1}=w_j/\|w_j\|_2$.
State and tangent advance together through the transient. The result is
$n^{-1}\sum_{j=0}^{n-1}\log\|w_j\|_2$ on the subsequent steps. Divide
by the physical delay for a rate per unit time.

This is a finite-time estimate along one tangent. A generic direction
often aligns with the leading subspace. The default all-ones seed can be
exceptional. Repeat with different directions, transients, resolutions
and averaging windows. A vanishing tangent is reported as an error since
renormalization is impossible. For an independently defined map pass
`tangent=(F, x, v) -> ...` implementing its derivative action.
