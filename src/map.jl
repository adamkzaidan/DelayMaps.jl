"""
    DelayMap(grid, f, df, τ)

One delay interval of the scalar equation `x′(t) = f(x(t-τ))`, with
`df` the scalar derivative of `f`. Call `F(x)` on nodal values ordered
oldest first. A matrix represents a family of histories, one per column.
"""
struct DelayMap{G<:ChebyshevGrid,F,D,T<:AbstractFloat}
    grid::G
    f::F
    df::D
    τ::T

    function DelayMap(g::ChebyshevGrid{T}, f, df, τ::Real) where T
        delay = T(τ)
        isfinite(delay) && delay > 0 || throw(ArgumentError("delay must be finite and positive"))
        return new{typeof(g),typeof(f),typeof(df),T}(g, f, df, delay)
    end
end

_lift(::Nothing, x) = x
_lift(P, x) = P * x
_anchor(x::AbstractVector) = x[end]
_anchor(x::AbstractMatrix) = @view x[end:end, :]

function _integrate(F, values)
    result = F.grid.quadrature * values
    all(isfinite, result) || throw(DomainError(result, "nonfinite field integral"))
    return result
end

"""Partial derivative with respect to τ, holding f and the normalized history fixed."""
function delay_derivative(F::DelayMap, x::AbstractVecOrMat{<:Real})
    _check(F.grid, x)
    return _integrate(F, F.f.(_lift(F.grid.lift, x))) ./ 2
end

function (F::DelayMap)(x::AbstractVecOrMat{<:Real})
    d = delay_derivative(F, x)
    y = _anchor(x) .+ F.τ .* d
    all(isfinite, y) || throw(DomainError(y, "nonfinite next history"))
    return y
end

"""Allocate scratch space for `advance!`. Use a separate buffer per thread."""
workspace(F::DelayMap) = similar(F.grid.points, size(F.grid.quadrature, 2))

"""
    advance!(F, x, scratch=workspace(F))

Replace a floating-point history vector by its next state. Reuse `scratch`
for long runs. The field must return values representable in the grid's
precision. On failure the contents of both buffers can be overwritten.
"""
function advance!(F::DelayMap{<:ChebyshevGrid{T}}, x::Vector{T},
                  scratch::Vector{T}=workspace(F)) where T
    g = F.grid
    _check(g, x)
    length(scratch) == size(g.quadrature, 2) || throw(DimensionMismatch("wrong workspace size"))
    Base.mightalias(x, scratch) && throw(ArgumentError("workspace aliases state"))
    anchor = x[end]
    if isnothing(g.lift)
        scratch .= F.f.(x)
    else
        mul!(scratch, g.lift, x)
        scratch .= F.f.(scratch)
    end
    mul!(x, g.quadrature, scratch)
    x .= anchor .+ (F.τ/2) .* x
    all(isfinite, x) || throw(DomainError(x, "nonfinite next history"))
    return x
end

"""Apply the derivative without forming its dense matrix. Matrix inputs pair columns."""
function jvp(F::DelayMap, x::AbstractVecOrMat{<:Real}, v::AbstractVecOrMat)
    size(x) == size(v) || throw(DimensionMismatch("state and tangent sizes must agree"))
    _check(F.grid, x)
    _check(F.grid, v)
    P = F.grid.lift
    values = F.df.(_lift(P, x)) .* _lift(P, v)
    y = _anchor(v) .+ (F.τ/2) .* _integrate(F, values)
    all(isfinite, y) || throw(DomainError(y, "nonfinite tangent"))
    return y
end

"""Dense Jacobian of the *discretized* one-delay map, in nodal coordinates."""
function jacobian(F::DelayMap, x::AbstractVector{<:Real})
    g = F.grid
    _check(g, x)
    slopes = F.df.(_lift(g.lift, x))
    J = g.quadrature .* transpose(slopes) .* (F.τ/2)
    if !isnothing(g.lift)
        J = J * g.lift
    end
    J[:, end] .+= 1
    all(isfinite, J) || throw(DomainError(J, "nonfinite Jacobian"))
    return J
end

"""Return the forward product of Jacobians along `period` steps from `x`."""
function monodromy(F, x::AbstractVector, period::Integer)
    period >= 1 || throw(ArgumentError("period must be positive"))
    J = jacobian(F, x)
    for _ in 2:period
        x = F(x)
        J = jacobian(F, x) * J
    end
    return J
end

"""
    multipliers(F, x, period=1)

Eigenvalues of the derivative of `F^period` at `x`. Check orbit closure
before interpreting them as stability multipliers.
"""
multipliers(F, x::AbstractVector, period::Integer=1) = eigvals(monodromy(F, x, period))
