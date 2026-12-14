# When does a four-delay oscillation lose stability?

Run `julia --project=. examples/sine.jl --refine-events` from the repository root. The [code](../examples/sine.jl) generates [the SVG](sine.svg) and prints refinement tables. Omitting the optional flag skips the second event search. This is a new experiment. It makes no identification with the system behind the author's archived website image.

![Displacements at local maxima, one period of a symmetric cycle, and the transverse multiplier of the continued cycle](sine.svg)

## Start with the equilibrium

Write $x'(t)=-\sin(x(t-\tau))$. Linearizing at zero and substituting $e^{\lambda t}$ gives $\lambda=-e^{-\lambda\tau}$. For a positive imaginary root $\lambda=i\omega$ we need $\cos(\omega\tau)=0$ and $\omega=\sin(\omega\tau)$. The first such pair is at $\omega=1$, $\tau=\pi/2$. The delay-step multipliers there are $\exp(\pm i\pi/2)=\pm i$. This suggests looking for a cycle with four steps.

An independent route constructs the symmetric branch. In the planar system $x'=-\sin y$, $y'=\sin x$, start at $(A,0)$. With $k=\sin(A/2)$, the transformed point $(\sin(x/2),\sin(y/2))$ moves on a circle with radius $k$. Its quarter-turn time is

$$
T(A)=\int_0^{\pi/2}
\frac{d\theta}{\sqrt{(1-k^2\cos^2\theta)(1-k^2\sin^2\theta)}}.
$$

Choose $\tau=T(A)$. Quarter-turn symmetry gives $y(t)=x(t-\tau)$, hence the planar construction solves the delay equation with period $4\tau$. The [full derivation and interval bound](../validation/README.md) establish the amplitude bracket at $\tau=2$ without relying on a spectral computation.

## Follow the periodic orbit even after it becomes unstable

We solve $F^4(X)-X=0$ augmented by $X_0=0$. The initial trial is $0.4\sin(\pi(s+1)/4)$, rising from zero to a positive peak. The phase condition fixes the zero crossing, while the sign of the branch is checked separately. The corrector rejects proper subperiods within tolerance. A secant predictor carries this solution through delays 1.60 to 5.60 at spacing 0.02. The residual tolerance is $10^{-11}$, the field degree is $2N$ and the quadrature for $T$ uses 1,024 midpoint panels.

Remove the multiplier nearest +1 as the time-shift direction, after checking that its distance to +1 is less than a hundredth of the next distance. Report the largest remaining modulus $\rho_\perp$. A phase shift is neutral for a continuous-time periodic orbit. Its observed error tests the discretization independently of the nonlinear residual.

| Delay | Peak $A$ | $\rho_\perp$ at degree 36 |
| ---: | ---: | ---: |
| 2.0 | 1.37601127 | 0.107347 |
| 3.8 | 2.53223189 | 0.956482 |
| 4.0 | 2.59226951 | 1.043192 |
| 4.8 | 2.77650942 | 1.175475 |
| 5.2 | 2.84331782 | 1.153523 |

The maxima below cover all 201 parameter values in one local Julia 1.13.4 run.

| Degree | Return and phase residual | Absolute quarter-period discrepancy | Neutral multiplier distance |
| ---: | ---: | ---: | ---: |
| 16 | 6.91e−12 | 5.85e−7 | 2.29e−6 |
| 24 | 7.73e−12 | 1.44e−9 | 7.63e−9 |
| 36 | 9.61e−12 | 1.04e−9 | 1.70e−11 |

At degree 16 a small residual coexists with a much larger discrepancy from the independent integral. Beyond degree 24 the integral check improves slowly at this solver tolerance. Phase accuracy continues to improve.

| Delay spacing at degree 36 | Sampled bracket of real +1 crossing | Linear interpolation |
| ---: | --- | ---: |
| 0.02 | 3.88 to 3.90 | 3.8935683 |
| 0.002 | 3.892 to 3.894 | 3.8935091 |
| 0.0002 | 3.8934 to 3.8936 | 3.8935086 |

The last two rows use the corrected solution at 3.88 to restart locally. Near a double unit multiplier the separation into tangent and transverse directions becomes ill-conditioned. For example, at spacing 0.002 the largest quarter-period discrepancy over this local interval was $2.16\times10^{-8}$ even with residual below $4\times10^{-12}$. The brackets report a **candidate loss of transverse stability near 3.8935**. A bifurcation classification would need a nondegeneracy analysis and control of spectral errors.

## Compare with initial-value dynamics

Each delay in 4.60 to 5.60, spaced by 0.002, starts independently from the constant 0.3 history. We discard 600 steps and monitor the next 320. The equation is invariant under $x\mapsto x+2\pi m$. Some trajectories drift, so the plotted observable is $x(t)-x(t-\tau)$ at a local maximum of $x$. This displacement is invariant under the same shift. Its absolute value is at most $\tau$ because $|x'|\le1$.

A maximum occurs when $\sin(x(t-\tau))$ crosses from negative to positive. Scan the interpolated old segment at 289 Lobatto points, bisect each sign change 24 times and evaluate both segments at the resulting coordinate. The endpoint convention counts a bracket ending at zero once. The degree-36 run detected 63,029 maxima. Doubling the scan density changed none of the per-delay counts in this run. A scan can still miss close roots or grazing events. Repeated markers in the same pixel are merged. This figure illustrates occupied values, without encoding a probability density.

For a second diagnostic, start afresh at each indicated delay and propagate a unit tangent from the constant direction. Discard 1,000 state and tangent steps. Entries are natural log stretch per delay, averaged over **4,000 / 20,000** further steps.

| Delay | Degree 24 | Degree 36 | Degree 48 |
| ---: | ---: | ---: | ---: |
| 4.8 | 0.000008 / 0.000012 | 0.000008 / 0.000012 | 0.000008 / 0.000012 |
| 5.2 | 0.3907 / 0.3719 | 0.3622 / 0.3464 | 0.3630 / 0.3668 |
| 5.4 | 0.5415 / 0.4945 | 0.4999 / 0.4879 | 0.5249 / 0.5145 |
| 5.6 | −0.000036 / −0.000003 | 0.000039 / 0.000002 | 0.000016 / 0.000020 |

The runs at 5.2 and 5.4 show positive finite-time growth. Those at 4.8 and 5.6 are near neutral. Exact turning points and growth estimates can change with roundoff, library versions and averaging windows. Compare coarse features and repeat from other histories before drawing conclusions about attractors. Positive finite-time growth alone cannot establish chaos. The initial-value runs may never visit the unstable periodic branch in the lower right panel.

For example, a separate Julia 1.10.14 run found 62,890 maxima, versus 63,029 above, but gave the same refined crossing to the seven decimals printed by the script. At degree 36 its 20,000-step growth estimates at delays 5.2 and 5.4 were 0.346479 and 0.499303. This illustrates why a long sensitive trajectory is a poor bitwise regression test.
