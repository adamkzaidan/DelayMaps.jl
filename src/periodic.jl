"""Result of a periodic solve, including the final residual norm even on failure."""
struct PeriodicSolution{V,T}
    state::V
    period::Int
    residual::T
    iterations::Int
    converged::Bool
    reason::Symbol
end

function _residual(F, x, p, phase)
    y = x
    for _ in 1:p
        y = F(y)
    end
    r = y - x
    isnothing(phase) && return r
    a, b = phase
    return [r; dot(a, x) - b]
end

function _lower_period(F, x, p, tol)
    y = x
    for k in 1:div(p, 2)
        y = F(y)
        p % k == 0 && norm(y - x, Inf) <= tol && return true
    end
    return false
end

"""
    solve_periodic(F, x0, period=1; phase=nothing, primitive=false,
                   tol=1e-10, maxiter=20)

Solve `F^period(x) - x = 0` by damped Newton iteration. A linear section
`phase=(a,b)` appends `dot(a,x)=b` and uses a rectangular least-squares
step. Scale the normal to unit length. The infinity norm of the full
residual must be ≤ `tol`. With `primitive=true`, reject returns at a proper
divisor within the same absolute tolerance. Always inspect `converged`.
"""
function solve_periodic(F, x0::AbstractVector{<:Real}, period::Integer=1;
                        phase=nothing, primitive::Bool=false,
                        tol::Real=1e-10, maxiter::Integer=20)
    period >= 1 || throw(ArgumentError("period must be positive"))
    maxiter >= 0 || throw(ArgumentError("maxiter must be nonnegative"))
    isfinite(tol) && tol > 0 || throw(ArgumentError("tol must be finite and positive"))
    !isempty(x0) && all(isfinite, x0) || throw(ArgumentError("invalid initial state"))
    if !isnothing(phase)
        a, b = phase
        a isa AbstractVector{<:Real} && axes(a) == axes(x0) ||
            throw(DimensionMismatch("phase normal must match the state"))
        all(isfinite, a) && !iszero(a) && b isa Real && isfinite(b) ||
            throw(ArgumentError("phase needs a finite, nonzero normal and finite offset"))
    end
    p = Int(period)
    x = float.(x0)
    r = _residual(F, x, p, phase)
    for k in 0:Int(maxiter)
        err = norm(r, Inf)
        result(reason) = PeriodicSolution(x, p, err, k, reason == :converged, reason)
        if err <= tol
            if primitive && _lower_period(F, x, p, tol)
                return result(:lower_period)
            end
            return result(:converged)
        end
        k == maxiter && return result(:maxiter)
        A = monodromy(F, x, p) - I
        δ = if isnothing(phase)
            # Explicit pivot check also handles singular triangular systems
            # consistently across LAPACK/Julia versions.
            factors = lu(A; check=false)
            issuccess(factors) || return result(:singular)
            factors \ r
        else
            [A; transpose(first(phase))] \ r
        end
        all(isfinite, δ) || return result(:singular)

        # Use the 2-norm for globalization, consistent with the least-squares
        # direction. Do not declare convergence on a small step alone.
        accepted = false
        α = one(eltype(δ))
        for _ in 0:16
            trial = x - α * δ
            trial_r = try
                _residual(F, trial, p, phase)
            catch ex
                ex isa DomainError || rethrow()
                nothing
            end
            if !isnothing(trial_r) && norm(trial_r) < norm(r)
                x, r = trial, trial_r
                accepted = true
                break
            end
            α /= 2
        end
        accepted || return result(:stalled)
    end
end

"""
    continue_branch(build, parameters, seed; period=1, kwargs...)

Natural-parameter continuation with a secant predictor and `solve_periodic`
corrector. `build(λ)` must return a map with the same state coordinates.
Each record has `parameter`, `solution`, and `multipliers`. Stop at the first
failed solve, including it with `multipliers=nothing`. Cannot traverse folds.
"""
function continue_branch(build, parameters, seed; period::Integer=1, kwargs...)
    λ = collect(parameters)
    isempty(λ) && throw(ArgumentError("provide at least one parameter"))
    indices = 2:length(λ)
    all(t -> t isa Real && isfinite(t), λ) &&
        (all(i -> λ[i] > λ[i-1], indices) || all(i -> λ[i] < λ[i-1], indices)) ||
        throw(ArgumentError("parameters must be finite and strictly monotone"))
    records = NamedTuple[]
    x = seed
    for i in eachindex(λ)
        if i > 2
            a, b, c = float.(λ[i-2:i])
            ratio = (c - b) / (b - a)
            isfinite(ratio) || throw(ArgumentError("unresolvable parameter spacing"))
            x = x + ratio * (x - records[i-2].solution.state)
        end
        F = build(λ[i])
        sol = solve_periodic(F, x, period; kwargs...)
        spectrum = sol.converged ? multipliers(F, sol.state, period) : nothing
        push!(records, (parameter=λ[i], solution=sol, multipliers=spectrum))
        sol.converged || break
        x = sol.state
    end
    return records
end
