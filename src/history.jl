"""
    ChebyshevGrid(N; oversample=N, T=Float64)

Plan for degree-`N` histories at ascending Chebyshev–Lobatto nodes. Evaluate
the field at degree `oversample ≥ N` before integration. Plans can be reused
for different fields and delays. Treat the internal matrices as read-only.
"""
struct ChebyshevGrid{T<:AbstractFloat,P}
    points::Vector{T}
    transform::Matrix{T}
    lift::P
    quadrature::Matrix{T}

    function ChebyshevGrid(N::Integer; oversample::Integer=N, T::Type{<:AbstractFloat}=Float64)
        1 <= N <= oversample || throw(ArgumentError("require 1 ≤ N ≤ oversample"))
        M = oversample
        x = [-cospi(T(j)/N) for j in 0:N]
        all(>(0), diff(x)) || throw(ArgumentError("history nodes coincide at this precision"))
        if M > N
            all(>(0), diff([-cospi(T(j)/M) for j in 0:M])) ||
                throw(ArgumentError("field nodes coincide at this precision"))
        end
        C = _transform(T, N)
        lift = M == N ? nothing : _basis(T, M, N) * C
        CM = M == N ? C : _transform(T, M)
        Q = _primitives(T, N, M) * CM
        return new{T,typeof(lift)}(x, C, lift, Q)
    end
end

# Row j+1 contains T_k(-cos(jπ/N)), k = 0,...,K.
_basis(T, N, K) = [cospi(T(mod(k * (N-j), 2N))/N) for j in 0:N, k in 0:K]

# DCT-I with the endpoint factors absorbed into the coefficients.
function _transform(T, N)
    C = Matrix(transpose(_basis(T, N, N))) .* (T(2)/N)
    C[[1,end], :] ./= 2
    C[:, [1,end]] ./= 2
    return C
end

# Integrate the polynomial interpolant before sampling it back on the base
# grid. The degree M+1 mode contributes even when M == N.
function _primitives(T, N, M)
    B = _basis(T, N, M+1)
    A = Matrix{T}(undef, N+1, M+1)
    A[:, 1] = B[:, 2]
    A[:, 2] = B[:, 3] / 4
    for k in 2:M
        A[:, k+1] = B[:, k+2] / (2(k+1)) - B[:, k] / (2(k-1))
    end
    A .-= A[1:1, :]
    return A
end

"""Return a copy of the normalized history coordinates, oldest to newest."""
nodes(g::ChebyshevGrid) = copy(g.points)
Base.length(g::ChebyshevGrid) = length(g.points)

"""Sample `h(s)` on the normalized interval `[-1,1]`, with physical time `τ(s-1)/2`."""
function history(g::ChebyshevGrid, h)
    x = h.(g.points)
    _check(g, x)
    return x
end

function _check(g, x)
    Base.require_one_based_indexing(x)
    size(x, 1) == length(g) || throw(DimensionMismatch("expected $(length(g)) history nodes"))
    all(isfinite, x) || throw(DomainError(x, "nonfinite history"))
end

"""Chebyshev coefficients in increasing degree, with no implicit factors of two."""
function coefficients(g::ChebyshevGrid, x::AbstractVector)
    _check(g, x)
    return g.transform * x
end

"""Evaluate a nodal history by the second barycentric formula, including both endpoints."""
function evaluate(g::ChebyshevGrid, x::AbstractVector, s::Real)
    _check(g, x)
    -1 <= s <= 1 || throw(DomainError(s, "history coordinate outside [-1,1]"))
    # Scale by the distance to the nearest node to avoid overflow near zero.
    d, nearest = findmin(t -> abs(s-t), g.points)
    iszero(d) && return x[nearest]
    num = zero(eltype(x)) * d
    den = zero(d)
    for (j, t) in enumerate(g.points)
        w = (isodd(j) ? d : -d) / (s-t)
        if j == 1 || j == length(g)
            w /= 2
        end
        num += w * x[j]
        den += w
    end
    return num / den
end
