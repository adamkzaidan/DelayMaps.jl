function _check_sampling(n, transient, stride=1)
    n > 0 || throw(ArgumentError("sample count must be positive"))
    transient >= 0 || throw(ArgumentError("transient must be nonnegative"))
    stride > 0 || throw(ArgumentError("stride must be positive"))
end

# The first state is F^transient(x). Later states are exactly stride iterates apart.
function _observations(F, x, n, transient, stride, observe)
    _check_sampling(n, transient, stride)
    initial = x isa AbstractArray ? copy(x) : x
    states = Iterators.accumulate(1:n; init=initial) do state, k
        for _ in 1:(k == 1 ? transient : stride)
            state = F(state)
        end
        state
    end
    return Iterators.map(observe, states)
end

"""
    orbit(F, x, n; transient=0, stride=1, observe=identity)

Collect `n > 0` observations starting at `F^transient(x)` and advancing
`stride` steps between samples. The map and observable should be nonmutating.
The default returns a vector of states. Use `observe=last` for the newest
history value or pass a function that extracts spectral coefficients.
"""
function orbit(F, x, n::Integer; transient::Integer=0, stride::Integer=1, observe=identity)
    return collect(_observations(F, x, n, transient, stride, observe))
end

# Evaluate at bin midpoints so even one sample has positive weight. Scaling
# the bump to unit peak leaves the normalized mean unchanged.
function _weight(k, n, weighted)
    weighted || return 1.0
    t = (k - 0.5) / n
    return exp(4 - inv(t * (1 - t)))
end

function _compensated_add(s, c, x)
    y = x - c
    t = s + y
    return t, (t - s) - y
end

_add_sample(s, c, w, x) = _compensated_add(s, c, w * x)

# For dense history averages the accumulator owns its arrays. Update each
# entry in place instead of allocating five history-sized temporaries.
function _add_sample(s::Array{T}, c::Array{T}, w, x::AbstractArray{T}) where T
    axes(s) == axes(x) || throw(DimensionMismatch("observable changed shape"))
    for i in eachindex(s, c, x)
        s[i], c[i] = _compensated_add(s[i], c[i], w * x[i])
    end
    return s, c
end

function _average(values, weighted)
    n = length(values)
    value, state = iterate(values)
    mass = _weight(1, n, weighted)
    total = mass * value
    mass_err, err = zero(mass), zero(total)
    for k in 2:n
        value, state = iterate(values, state)
        w = _weight(k, n, weighted)
        mass, mass_err = _compensated_add(mass, mass_err, w)
        total, err = _add_sample(total, err, w, value)
    end
    return total / mass
end

"""
    birkhoff_average(F, x, n; transient=0, stride=1, observe=identity, weighted=false)

Compute a scalar or array mean with the sampling convention of [`orbit`](@ref)
and storage independent of `n`. With `weighted=true`, taper both ends with
the normalized smooth bump exp(-1/(t(1-t))) at sample midpoints in (0,1).
This can accelerate convergence for smooth quasiperiodic observations.
"""
function birkhoff_average(F, x, n::Integer; transient::Integer=0, stride::Integer=1,
                          observe=identity, weighted::Bool=false)
    values = _observations(F, x, n, transient, stride, observe)
    return _average(values, weighted)
end

function _unit_direction(point, center, radius_tol)
    length(point) == 2 || throw(DimensionMismatch("observe must give two coordinates"))
    a, b = point
    a isa Real && b isa Real || throw(ArgumentError("expected real planar coordinates"))
    x, y = float(a) - center[1], float(b) - center[2]
    r = hypot(x, y)
    isfinite(r) && r > radius_tol ||
        throw(DomainError(r, "nonfinite radius or observation too close to center"))
    return x / r, y / r
end

function _turn((a, b), (c, d))
    cross, dot = a * d - b * c, a * c + b * d
    if dot < 0 && abs(cross) <= 8 * eps(typeof(cross))
        throw(DomainError(cross, "ambiguous half-turn between consecutive observations"))
    end
    return atan(cross, dot) / (2 * oftype(cross, π))
end

"""
    rotation_number(F, x, n; transient=0, observe=identity, center=(0,0),
                    weighted=true, radius_tol=0)

Average `n` signed principal angular increments of the planar observation
about `center`, in turns per iterate. Positive means counterclockwise.
Observations at radius ≤ `radius_tol` and numerically ambiguous half-turns
raise a `DomainError`. Motion of half a turn or more per iterate aliases.
An estimate describes the chosen projection, which may distort winding.
"""
function rotation_number(F, x, n::Integer; transient::Integer=0, observe=identity,
                         center=(0, 0), weighted::Bool=true, radius_tol::Real=0)
    _check_sampling(n, transient)
    length(center) == 2 || throw(DimensionMismatch("expected a planar center"))
    all(c -> c isa Real && isfinite(c), center) ||
        throw(ArgumentError("center must have finite real coordinates"))
    isfinite(radius_tol) && radius_tol >= 0 ||
        throw(ArgumentError("radius_tol must be finite and nonnegative"))

    state = x
    for _ in 1:transient
        state = F(state)
    end
    direction(y) = _unit_direction(observe(y), center, radius_tol)
    initial = (state, direction(state), 0.0)
    steps = Iterators.accumulate(1:n; init=initial) do prev, _
        y = F(prev[1])
        p = direction(y)
        (y, p, _turn(prev[2], p))
    end
    return _average(Iterators.map(last, steps), weighted)
end

function _check_tangent(v, x)
    axes(v) == axes(x) || throw(DimensionMismatch("tangent and state must have equal axes"))
    scale = norm(v)
    isfinite(scale) && scale > 0 ||
        throw(DomainError(scale, "zero or nonfinite tangent norm, check direction and scaling"))
    return scale
end

"""
    lyapunov_exponent(F, x, n; transient=0, direction=ones(...), tangent=jvp)

Estimate the leading Lyapunov exponent in natural logarithms per iterate.
Advance the state and a unit tangent through `transient` steps, then average
`n` log stretch factors, normalizing at every step. Supply
`tangent(F,x,v) = DF(x)v` for a custom map. A zero or nonfinite tangent
norm raises a `DomainError`. Check several initial directions because a
direction in an invariant subspace may miss the leading exponent.
"""
function lyapunov_exponent(F, x::AbstractVector, n::Integer; transient::Integer=0,
                           direction=ones(float(eltype(x)), length(x)), tangent=jvp)
    _check_sampling(n, transient)
    v = direction / _check_tangent(direction, x)
    total, err = 0.0, 0.0
    state = x
    for k in (1 - Int(transient)):Int(n)
        w = tangent(F, state, v)
        scale = _check_tangent(w, state)
        if k > 0
            total, err = _compensated_add(total, err, log(scale))
        end
        if k < n
            v = w / scale
            state = F(state)
        end
    end
    return total / n
end
