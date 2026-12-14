# An interval check for the symmetric sine orbit

The periodic solution of

$$
x'(t)=-\sin(x(t-\tau))
$$

constructed below has **period 8 at delay 2**. Its maximum lies strictly
between 1.37601126 and 1.37601127. The analytical reduction is special to
this family, so we can check the amplitude independently of any spectral grid.

Run both commands from the repository root in a fresh process.

```shell
julia --startup-file=no --project=validation -e "using Pkg; Pkg.instantiate()"
julia --startup-file=no --project=validation validation/check.jl
```

[The script](check.jl) uses Julia's IntervalArithmetic package in its
own environment. With Julia 1.13.4 and IntervalArithmetic 0.22.36, the
enclosures from 4,096 cells gave the following bounds, widened for display.

| Exact trial amplitude | Enclosure for the quarter-period |
| ---: | ---: |
| 1.37601126 | [1.99999999426, 1.99999999605] |
| 1.37601127 | [2.00000000143, 2.00000000323] |

## Lifting a planar solution to the delay equation

Consider the auxiliary system
$x'=-\sin y$, $y'=\sin x$, $x(0)=A$, $y(0)=0$, with $0<A<\pi$.
We will prove the identity $y(t)=x(t-\tau)$ at the right delay.

Write $q=\sin(x/2)$, $p=\sin(y/2)$ and $k=\sin(A/2)$. Differentiating gives

$$
(q',p')=\cos(x/2)\cos(y/2)(-p,q).
$$

Thus $q^2+p^2=k^2<1$. Neither coordinate $x,y$ can reach $\pm\pi$ from
the given initial point, so both half-angle cosines are positive.
Writing $(q,p)=k(\cos\theta,\sin\theta)$, we obtain

$$
\theta'=\sqrt{(1-k^2\cos^2\theta)(1-k^2\sin^2\theta)}>0.
$$

The angular speed repeats every quarter-turn. The elapsed time per quarter is

$$
\tau(A)=\int_0^{\pi/2}
\frac{d\theta}{\sqrt{(1-k^2\cos^2\theta)(1-k^2\sin^2\theta)}}.
$$

After this much time $(q,p)$ becomes $(-p,q)$. The inverse half-angle
substitution on this domain is odd and single-valued, so
$(x(t+\tau),y(t+\tau))=(-y(t),x(t))$. In particular $y(t)=x(t-\tau)$,
which establishes the delay equation. The next maximum of $x$ occurs
exactly one revolution later, giving fundamental period $4\tau$.

For each angle, increasing $A$ strictly increases the integrand, since
$k$ increases and at least one of the two factors strictly decreases.
On compact amplitude intervals inside $(0,\pi)$ the denominator stays
uniformly positive, hence $\tau(A)$ is continuous and strictly increasing.
The two interval inequalities above then give existence and uniqueness
of the amplitude **in this family**, with phase chosen at the maximum.

## Enclosing the integral

Set $a=k^2$, $d=1-a>0$ and $b=a^2/4$. The expression under the square
root simplifies to $d+b\sin^2(2\theta)$. Changing variables to
$\phi=2\theta$ and reflecting about $\pi/2$ yields

$$
\tau(A)=\int_0^L f(\phi)\,d\phi,\qquad
f=D^{-1/2},\quad D=d+b\sin^2\phi,\quad L=\pi/2.
$$

Here $D\ge d$, $|D'|\le b$ and $|D''|\le 2b$. Thus

$$
|f''|=\left|\frac{3(D')^2}{4D^{5/2}}-\frac{D''}{2D^{3/2}}\right|
\le \frac{3b^2}{4d^{5/2}}+\frac{b}{d^{3/2}}=M.
$$

On an interval of length $h$, Taylor expansion about its midpoint
cancels the odd linear term under integration. The remainder contributes
at most $Mh^3/24$. For $m$ equal cells and $h=L/m$ the overall bound is

$$
\left|\tau(A)-h\sum_{j=1}^m f((j-1/2)h)\right|
\le Lh^2 M/24.
$$

Both the sum and the bound use outward-rounded intervals. The amplitudes
enter as ratios of integers. The constant $\pi$ enters through
`interval(π)`. The code adds a symmetric interval for the quadrature
remainder, checks the guarantee and decoration of the result, and compares
the two **unrounded interval bounds** to the integer 2. If a bound touches
2 the test fails. A finer subdivision can help until accumulated rounding
error dominates.

## Scope and assumptions

This check depends on correct interval operations, the stated calculus
argument and the usual floating-point environment. Run without fast math.
It certifies a scalar bracket for a continuous family constructed by
symmetry. The proof leaves open the stability of the orbit, the possible
existence of other solution families and the error in any discrete orbit.
A general computer-assisted proof from a numerical history would also
need a phase condition, bounds on the unresolved spectral tail and a
validated inverse or contraction estimate in a function space.
