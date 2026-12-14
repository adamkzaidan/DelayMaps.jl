# From a history to a stability calculation

## One step in function space

Let $x'(t)=f(x(t-\tau))$, $\tau>0$, with scalar continuous history $u\in C([-1,1])$.
Set $u(s)=x(\tau(s-1)/2)$, so the next segment is $v(s)=x(\tau(s+1)/2)$. During this entire step the delayed argument is known. The fundamental theorem of calculus gives

$$
\mathcal F_\tau(u)(s)=u(1)+\frac{\tau}{2}\int_{-1}^s f(u(r))\,dr .
$$

At the joint $v(-1)=u(1)$. Continuity of $f$ suffices to construct one step. For $f\in C^1$, the Fréchet derivative on continuous histories is

$$
D\mathcal F_\tau(u)h=h(1)+\frac{\tau}{2}\int_{-1}^s f'(u(r))h(r)\,dr .
$$

Uniform continuity of $f'$ on a compact neighborhood of the range of $u$ makes the Taylor remainder $o(\|h\|_\infty)$ uniformly in $r$. On bounded histories the map has bounded, equicontinuous image because $f$ is bounded on bounded scalar intervals. This smoothing motivates spectral discretization. It does not guarantee a rapidly converging polynomial approximation on the first step from a nonsmooth history.

## The finite map

`ChebyshevGrid(N; oversample=M)` uses $s_j=-\cos(\pi j/N)$, $0\le j\le N$. The input is a vector of **nodal values** $X_j=u(s_j)$. The interpolant has the expansion $\sum_{k=0}^N c_k T_k$ with no hidden endpoint weights. For $w_0=w_N=1/2$ and $w_j=1$ otherwise,

$$
c_k=\frac{2w_k}{N}\sum_{j=0}^N w_j X_j T_k(s_j).
$$

The transform is a dense DCT-I in ascending order. `evaluate` uses the barycentric formula with alternating weights $(-1)^jw_j$. Its terms are scaled by the distance to the nearest node and an exact node returns the stored value.

Let $P$ interpolate from the $N+1$ state nodes to the $M+1$ field nodes. When $M=N$ the code skips this identity. Let $Q$ map field samples to integrals at the state nodes. To construct it, transform field values to Chebyshev coefficients and apply primitives

$$
I_0=T_1,\qquad I_1=T_2/4,\qquad
I_k=\frac{T_{k+1}}{2(k+1)}-\frac{T_{k-1}}{2(k-1)},\quad k\ge2.
$$

Subtract $I_k(-1)$ in every column. The mode of degree $M+1$ contributes before the result is sampled back onto the state grid. With $\mathbf 1$ the ones vector and $e_N$ selecting the newest value,

$$
F(X)=\mathbf1 e_N^T X + (\tau/2) Q f(PX).
$$

The first row of $Q$ vanishes. The joint is exact even when the integrated polynomial exceeds degree $N$. Reinterpolation gives a nodal projection, distinct from chopping off high coefficients. State interpolation, nonlinear field aliasing and the final projection are three different sources of error.

For a degree-$d$ polynomial nonlinearity, $M\ge dN$ suffices to represent the field on a degree-$N$ history in exact arithmetic. For a general smooth field, compare increasing $M$ at fixed $N$, then refine both. For example, $T_4^2$ takes only the value 1 on its degree-four grid. Its integral on $[-1,1]$ is $62/63$, recovered by sampling the square at degree eight.

A matrix input applies these operations independently along each column. Columns may be samples in a second parameter such as phase. This is a tensor grid in physical coordinates. No Fourier coefficients, Taylor jets or invariance relations are inferred from those columns. Computing a torus or manifold would need additional equations in the other variables.

## Derivatives, storage and accuracy

Elementwise differentiation yields

$$
J=\mathbf1 e_N^T+\frac{\tau}{2}Q\,\mathrm{diag}(f'(PX))P,\qquad
\partial_\tau F=\frac12 Q f(PX).
$$

The delay derivative holds the **normalized** samples and the field fixed. For a prescribed physical history $\phi$, add $J$ applied to the vector with entries $\phi'(\tau(s_j-1)/2)(s_j-1)/2$. Explicit dependence of the field on $\tau$ also requires its own derivative. `jvp` applies the factors without storing $J$. It permits complex directions for the complex-linear extension of this real derivative.

For comparable $M,N$, dense setup costs $O(N^3)$ operations and $O(N^2)$ storage. One step or tangent product costs $O(N^2)$ and uses $O(N)$ temporary storage. A fresh dense Jacobian costs $O(N^2)$ without lifting and $O(N^3)$ with a dense lift. Repeated solves and eigendecompositions favor moderate degrees. Operators are precomputed once in a plan. Use `advance!(F, x, workspace(F))` with a **reused** workspace for long runs. The [benchmarks](../benchmark/README.md) explain when this matters.

The default is Float64. History tests also exercise Float32 and BigFloat. The plan checks for coincident nodes and rejects invalid sizes. High degree and low precision can lose accuracy first. Standard dense multiplier calculations rely on Julia's eigensolvers for ordinary floating-point matrices. Arbitrary-precision spectra are outside this interface.

## Returning to a section

One step advances exactly $\tau$. Define $R_p(X)=F^p(X)-X$. At a trajectory $X_{j+1}=F(X_j)$ the derivative is

$$
DR_p(X_0)=J(X_{p-1})\cdots J(X_0)-I.
$$

`monodromy` returns the ordered product before subtraction. `solve_periodic` uses pivoted LU for a square correction. At $p=1$ this solves for a fixed point. For the continuous equation a fixed history repeats after $\tau$, so $x'=f(x)$ on that solution and a smooth scalar autonomous field permits only equilibria.

For a periodic solution of an autonomous equation, time shifts generate equivalent histories. To select a representative, append a section $a^TX=b$ transverse to the neutral tangent. The Jacobian then has one extra row $a^T$. A rectangular least-squares solve keeps *every* return equation. Finite projection can break exact time-shift symmetry, so the overdetermined residual may have a nonzero floor. Refine the grid or reconsider the section if the corrector stalls.

A correction is halved up to 16 times until the residual two-norm decreases. Convergence requires the infinity norm of the full residual, including the optional section, to meet an absolute tolerance. The reason codes are `:converged`, `:maxiter`, `:singular`, `:stalled` and `:lower_period`. The last checks proper divisors when `primitive=true`. It cannot rule out a shorter continuous-time period incommensurate with a single step. Numerical closeness uses the requested tolerance.

`continue_branch` takes a monotone sequence of parameter values. It reuses the first solution for the second seed, then extrapolates from the last two corrected states with the ratio of successive parameter steps. It stops on a failed solve and returns that record without multipliers. A secant predictor may jump branches. Check symmetry and independent observables, reduce step sizes, and use a bordered arclength method for folds.

For fixed points, discrete multipliers inside the unit disk indicate linear contraction asymptotically. For a periodic flow, examine transverse multipliers after accounting for the unit tangent. Products can be badly conditioned for long cycles. A near-unit eigenvalue, a small residual or a close return in one projection is insufficient to classify a bifurcation. See the [sine study](sine.md) for independent checks and a deliberately limited conclusion.
