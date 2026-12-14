# Cost of iterating histories and tangents

Run in the checkout with Julia 1.11+ for local `[sources]` support in the separate [benchmark environment](Project.toml).

```sh
julia --project=benchmark -e "using Pkg; Pkg.instantiate()"
julia --project=benchmark --threads=1 benchmark/run.jl
julia --project=benchmark --threads=1 benchmark/run.jl --profile
```

The [script](run.jl) uses a smooth history $u(s)=\sin s$ and $f(x)=-\sin x$ with delay 2. There are $N+1$ nodes and no field oversampling. All matrices are already constructed. The 512-sample runs both include the initial endpoint and advance 511 times. The scratch version pays for one state copy, one work buffer and the returned array. The driver checks agreement between the trajectories and between the derivative products before timing.

## Is storage reuse worthwhile?

The allocating orbit was profiled before introducing `advance!`. A degree-64 trial allocated about 1.18 MB per trajectory. The profile showed both dense matrix-vector multiplication and temporary array creation. A repeat with the profile flag put 246 of 511 sample snapshots in BLAS `gemv!`. Buffer reuse can remove many short-lived arrays but leaves that matrix-vector cost intact.

Medians from one run of BenchmarkTools 1.8.0 on Julia 1.13.4, Windows x64, Intel Core Ultra X7 358H, single-threaded OpenBLAS. Each warmed trial used a one-second time budget. Times are in microseconds, memory in bytes per call as reported by BenchmarkTools. These are measurements on a shared machine.

| Degree | One step μs | 512 samples μs | With scratch μs | Allocated bytes | With scratch bytes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.144 | 84.3 | 62.8 | 396,967 | 4,551 |
| 64 | 0.538 | 298.1 | 261.7 | 1,182,247 | 5,319 |
| 128 | 1.800 | 1,007.8 | 891.1 | 2,294,727 | 6,407 |

At degree 64 the allocation count fell from 4,095 to 7. Time decreased by about 12%. The allocation difference is more reproducible than wall time. In an earlier run under load the degree-64 trajectories took 1,156 and 910 μs.

## Which derivative representation?

| Degree | Build and apply J μs | Direct Jv μs | Apply existing J μs | Build and apply bytes | Direct bytes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.775 | 0.140 | 0.060 | 3,022 | 576 |
| 64 | 3.389 | 0.545 | 0.297 | 35,647 | 1,728 |
| 128 | 11.200 | 1.830 | 1.400 | 136,599 | 3,360 |

The matrix-free product is useful for a single direction at each new state, as in the Lyapunov calculation. It still uses dense integration matrices. At a fixed state, repeatedly applying a previously constructed matrix can be faster. Its setup and resident storage are excluded only in the reuse column.

With no lift both action and Jacobian formation take quadratic time in the degree. At fixed oversampling ratio above one, a dense product of two matrices enters Jacobian construction and can make it cubic. The numbers in this table do not measure that regime.
