module Integrate

using ..TenferroSci: Bindings
import RustCall

export trapezoid, cumulative_trapezoid, simpson, cumulative_simpson, romb,
    quad, fixed_quad, kronrod, newton_cotes, tanhsinh, nsum

function _unwrap_or_argerror(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

"""
    trapezoid(y; x=nothing, dx=1.0)

Integrate 1-D real samples `y` using the composite trapezoidal rule in
`Float64` arithmetic, matching `scipy.integrate.trapezoid`.

When `x` is provided, sample coordinates follow `x` in sequence without
sorting; otherwise uniform spacing `dx` is used.
"""
function trapezoid(
    y::AbstractVector{<:Real};
    x::Union{Nothing,AbstractVector{<:Real}} = nothing,
    dx::Real = 1.0,
)
    yf = collect(Float64, y)
    if x === nothing
        return _unwrap_or_argerror(Bindings.integrate_trapezoid_uniform(yf, Float64(dx)))
    end
    length(x) == length(yf) || throw(DimensionMismatch("x and y must have the same length"))
    return _unwrap_or_argerror(Bindings.integrate_trapezoid_points(yf, collect(Float64, x)))
end

"""
    cumulative_trapezoid(y; x=nothing, dx=1.0, initial=nothing)

Cumulatively integrate 1-D real samples `y` using the composite trapezoidal
rule, matching `scipy.integrate.cumulative_trapezoid`.

When `initial` is `nothing`, the returned vector has length `length(y) - 1`.
When `initial` is `0.0`, `0.0` is prepended and the returned vector has length
`length(y)`.
"""
function cumulative_trapezoid(
    y::AbstractVector{<:Real};
    x::Union{Nothing,AbstractVector{<:Real}} = nothing,
    dx::Real = 1.0,
    initial::Union{Nothing,Real} = nothing,
)
    yf = collect(Float64, y)
    has_initial = initial !== nothing
    init_val = has_initial ? Float64(initial) : 0.0
    out_len = isempty(yf) ? 0 : (has_initial ? length(yf) : length(yf) - 1)
    out = Vector{Float64}(undef, out_len)
    if x === nothing
        _unwrap_or_argerror(
            Bindings.integrate_cumulative_trapezoid_uniform(yf, Float64(dx), has_initial, init_val, out),
        )
        return out
    end
    length(x) == length(yf) || throw(DimensionMismatch("x and y must have the same length"))
    _unwrap_or_argerror(
        Bindings.integrate_cumulative_trapezoid_points(
            yf, collect(Float64, x), has_initial, init_val, out,
        ),
    )
    return out
end

"""
    simpson(y; x=nothing, dx=1.0)

Integrate 1-D real samples `y` using composite Simpson's rule with Cartwright's
even-`N` correction, matching `scipy.integrate.simpson`.
"""
function simpson(
    y::AbstractVector{<:Real};
    x::Union{Nothing,AbstractVector{<:Real}} = nothing,
    dx::Real = 1.0,
)
    yf = collect(Float64, y)
    if x === nothing
        return _unwrap_or_argerror(Bindings.integrate_simpson_uniform(yf, Float64(dx)))
    end
    length(x) == length(yf) || throw(DimensionMismatch("x and y must have the same length"))
    return _unwrap_or_argerror(Bindings.integrate_simpson_points(yf, collect(Float64, x)))
end

"""
    cumulative_simpson(y; x=nothing, dx=1.0, initial=nothing)

Cumulatively integrate 1-D real samples `y` using composite Simpson's 1/3 rule,
matching `scipy.integrate.cumulative_simpson`.
"""
function cumulative_simpson(
    y::AbstractVector{<:Real};
    x::Union{Nothing,AbstractVector{<:Real}} = nothing,
    dx::Real = 1.0,
    initial::Union{Nothing,Real} = nothing,
)
    yf = collect(Float64, y)
    has_initial = initial !== nothing
    init_val = has_initial ? Float64(initial) : 0.0
    out_len = isempty(yf) ? 0 : (has_initial ? length(yf) : length(yf) - 1)
    out = Vector{Float64}(undef, out_len)
    if x === nothing
        _unwrap_or_argerror(
            Bindings.integrate_cumulative_simpson_uniform(yf, Float64(dx), has_initial, init_val, out),
        )
        return out
    end
    length(x) == length(yf) || throw(DimensionMismatch("x and y must have the same length"))
    _unwrap_or_argerror(
        Bindings.integrate_cumulative_simpson_points(
            yf, collect(Float64, x), has_initial, init_val, out,
        ),
    )
    return out
end

"""
    romb(y; dx=1.0)

Integrate `2^k + 1` equally spaced real samples (`k >= 0`) with Romberg
integration, matching `scipy.integrate.romb`.
"""
function romb(y::AbstractVector{<:Real}; dx::Real = 1.0)
    return _unwrap_or_argerror(Bindings.integrate_romb(collect(Float64, y), Float64(dx)))
end

"""
    kronrod(n)

Construct the `(2n + 1)`-point Legendre Gauss-Kronrod quadrature rule on
`[-1, 1]` embedding the `n`-point Gauss-Legendre rule (`1 <= n <= 512`).

Return a named tuple `(; kronrod_nodes, kronrod_weights, gauss_nodes, gauss_weights)`
holding the non-positive half of each rule (ordered from most negative through zero).
"""
function kronrod(n::Integer)
    n >= 0 || throw(ArgumentError("Gauss-Kronrod order must be positive"))
    rule = _unwrap_or_argerror(Bindings.KronrodRule(UInt(n)))
    try
        klen = Int(Bindings.kronrod_len(rule))
        glen = Int(Bindings.gauss_len(rule))
        kronrod_nodes = Vector{Float64}(undef, klen)
        kronrod_weights = Vector{Float64}(undef, klen)
        gauss_nodes = Vector{Float64}(undef, glen)
        gauss_weights = Vector{Float64}(undef, glen)
        Bindings.copy_rule(rule, kronrod_nodes, kronrod_weights, gauss_nodes, gauss_weights)
        return (; kronrod_nodes, kronrod_weights, gauss_nodes, gauss_weights)
    finally
        finalize(rule)
    end
end

"""
    newton_cotes(rn; equal=false)

Return weights and error coefficient `(; weights, error_coefficient)` of a
Newton-Cotes quadrature rule, matching `scipy.integrate.newton_cotes`.

`rn` may be an integer order `N >= 1` (equally spaced samples `0:N`) or a
vector of explicit sample positions starting at `0` and ending at `N`.
"""
function newton_cotes(rn::Integer; equal::Bool = false)
    rn >= 0 || throw(ArgumentError("Newton-Cotes order must be non-negative"))
    rule = _unwrap_or_argerror(Bindings.NewtonCotesRule(UInt(rn), Float64[], false, equal))
    return _unpack_newton_cotes(rule)
end

function newton_cotes(rn::AbstractVector{<:Real}; equal::Bool = false)
    rule = _unwrap_or_argerror(
        Bindings.NewtonCotesRule(UInt(0), collect(Float64, rn), true, equal),
    )
    return _unpack_newton_cotes(rule)
end

function _unpack_newton_cotes(rule)
    try
        wlen = Int(Bindings.weights_len(rule))
        weights = Vector{Float64}(undef, wlen)
        Bindings.copy_weights(rule, weights)
        error_coefficient = Bindings.error_coefficient(rule)
        return (; weights, error_coefficient)
    finally
        finalize(rule)
    end
end

"""
    fixed_quad(f, a, b; n=5)

Integrate a real scalar function `f` over `[a, b]` using `n`-point
Gauss-Legendre quadrature (`1 <= n <= 1000`), matching
`scipy.integrate.fixed_quad`.
"""
function fixed_quad(f, a::Real, b::Real; n::Integer = 5)
    n >= 0 || throw(ArgumentError("Gauss-Legendre order must be positive"))
    return _unwrap_or_argerror(
        Bindings.integrate_fixed_quad(x -> Float64(f(x)), Float64(a), Float64(b), UInt(n)),
    )
end

"""
    quad(f, a, b; epsabs=1.49e-8, epsrel=1.49e-8, limit=50, points=Float64[], full_output=false)

Adaptive QUADPACK quadrature (QAGS, QAGI, or QAGP) of a real scalar function
`f` over `(a, b)`, matching `scipy.integrate.quad`.

Return a named tuple `(; value, abserr, neval, last, ier, ier_code, converged)`.
When `full_output=true`, also include the subinterval arrays `alist`, `blist`,
`rlist`, `elist`, and `iord`.
"""
function quad(
    f, a::Real, b::Real;
    epsabs::Real = 1.49e-8,
    epsrel::Real = 1.49e-8,
    limit::Integer = 50,
    points::AbstractVector{<:Real} = Float64[],
    full_output::Bool = false,
)
    limit >= 0 || throw(ArgumentError("limit must be positive"))
    out = _unwrap_or_argerror(
        Bindings.QuadOutput(
            x -> Float64(f(x)),
            Float64(a),
            Float64(b),
            Float64(epsabs),
            Float64(epsrel),
            UInt(limit),
            collect(Float64, points),
        ),
    )
    try
        value = Bindings.value(out)
        abserr = Bindings.abserr(out)
        neval = Int(Bindings.neval(out))
        last = Int(Bindings.last(out))
        ier_code = Int(Bindings.ier_code(out))
        ier = Symbol(Bindings.ier_name(out))
        converged = ier === :Success
        if !full_output
            return (; value, abserr, neval, last, ier, ier_code, converged)
        end
        alist = Vector{Float64}(undef, last)
        blist = Vector{Float64}(undef, last)
        rlist = Vector{Float64}(undef, last)
        elist = Vector{Float64}(undef, last)
        iord_u = Vector{Csize_t}(undef, last)
        Bindings.copy_subintervals(out, alist, blist, rlist, elist, iord_u)
        return (;
            value, abserr, neval, last, ier, ier_code, converged,
            alist, blist, rlist, elist, iord = Int.(iord_u),
        )
    finally
        finalize(out)
    end
end

"""
    tanhsinh(f, a, b; log=false, maxlevel=10, minlevel=2, atol=nothing, rtol=nothing)

Double-exponential (tanh-sinh) quadrature of a real scalar function `f` over
`[a, b]`, matching `scipy.integrate.tanhsinh`.

Return a named tuple `(; integral, error, status, success, maxlevel, nfev)`.
"""
function tanhsinh(
    f, a::Real, b::Real;
    log::Bool = false,
    maxlevel::Integer = 10,
    minlevel::Integer = 2,
    atol::Union{Nothing,Real} = nothing,
    rtol::Union{Nothing,Real} = nothing,
)
    maxlevel >= 0 || throw(ArgumentError("maxlevel must be non-negative"))
    minlevel >= 0 || throw(ArgumentError("minlevel must be non-negative"))
    state = _unwrap_or_argerror(
        Bindings.TanhSinhSolver(
            Float64(a),
            Float64(b),
            log,
            UInt(maxlevel),
            UInt(minlevel),
            atol !== nothing,
            atol === nothing ? 0.0 : Float64(atol),
            rtol !== nothing,
            rtol === nothing ? 0.0 : Float64(rtol),
        ),
    )
    try
        xs = Float64[]
        vals = Float64[]
        while !Bindings.is_done(state)
            n = Int(Bindings.next_len(state))
            resize!(xs, n)
            resize!(vals, n)
            Bindings.copy_points(state, xs)
            for i in 1:n
                vals[i] = Float64(f(xs[i]))
            end
            _unwrap_or_argerror(Bindings.tell(state, vals))
        end
        return (;
            integral = Bindings.integral(state),
            error = Bindings.error(state),
            status = Symbol(Bindings.status_name(state)),
            success = Bindings.success(state),
            maxlevel = Bindings.has_maxlevel(state) ? Int(Bindings.maxlevel(state)) : nothing,
            nfev = Int(Bindings.nfev(state)),
        )
    finally
        finalize(state)
    end
end

"""
    nsum(f, a, b; step=1.0, log=false, maxterms=2^20, atol=nothing, rtol=nothing)

Numerical series summation with an integral tail bound over `[a, b]` with step
`step`, matching `scipy.integrate.nsum`.

Return a named tuple `(; sum, error, status, success, nfev)`.
"""
function nsum(
    f, a::Real, b::Real;
    step::Real = 1.0,
    log::Bool = false,
    maxterms::Integer = 1 << 20,
    atol::Union{Nothing,Real} = nothing,
    rtol::Union{Nothing,Real} = nothing,
)
    maxterms >= 0 || throw(ArgumentError("maxterms must be non-negative"))
    state = _unwrap_or_argerror(
        Bindings.NSumSolver(
            Float64(a),
            Float64(b),
            Float64(step),
            log,
            UInt(maxterms),
            atol !== nothing,
            atol === nothing ? 0.0 : Float64(atol),
            rtol !== nothing,
            rtol === nothing ? 0.0 : Float64(rtol),
        ),
    )
    try
        xs = Float64[]
        vals = Float64[]
        while !Bindings.is_done(state)
            n = Int(Bindings.next_len(state))
            resize!(xs, n)
            resize!(vals, n)
            Bindings.copy_points(state, xs)
            for i in 1:n
                vals[i] = Float64(f(xs[i]))
            end
            _unwrap_or_argerror(Bindings.tell(state, vals))
        end
        return (;
            sum = Bindings.sum(state),
            error = Bindings.error(state),
            status = Symbol(Bindings.status_name(state)),
            success = Bindings.success(state),
            nfev = Int(Bindings.nfev(state)),
        )
    finally
        finalize(state)
    end
end

end # module Integrate
