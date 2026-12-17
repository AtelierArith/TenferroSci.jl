module Interpolate

using ..TenferroSci: Bindings
import RustCall

export aaa, CubicSpline, PchipInterpolator, Akima1DInterpolator,
    FloaterHormannInterpolator, BarycentricInterpolator, BSpline,
    make_interp_spline, make_lsq_spline, make_smoothing_spline,
    RegularGridInterpolator, interpn,
    derivative, antiderivative, integrate

function _unwrap_or_argerror(res)
    RustCall.is_ok(res) || throw(ArgumentError(String(res.value)))
    return RustCall.unwrap(res)
end

function _extrapolate_code(extrapolate)
    extrapolate === nothing && return Int32(-1)
    extrapolate === false && return Int32(0)
    extrapolate === true && return Int32(1)
    extrapolate === :disabled && return Int32(0)
    extrapolate === :enabled && return Int32(1)
    extrapolate === :periodic && return Int32(2)
    throw(
        ArgumentError(
            "extrapolate must be nothing, true, false, :enabled, :disabled, or :periodic",
        ),
    )
end

function _bc_code(bc_type::Symbol)
    bc_type === :not_a_knot && return Int32(0)
    bc_type === :clamped && return Int32(1)
    bc_type === :natural && return Int32(2)
    bc_type === :periodic && return Int32(3)
    throw(ArgumentError("bc_type must be :not_a_knot, :clamped, :natural, or :periodic"))
end

# ---------------------------------------------------------------------------
# AAA rational approximation
# ---------------------------------------------------------------------------

"""
    aaa(x, y; rtol=eps(Float64)^0.75, max_terms=100, clean_up=true, clean_up_tol=1e-13)

Fit an AAA barycentric rational approximation to real samples in Float64
arithmetic. Call the fit with a scalar or a vector to evaluate it.
The fit exposes `converged` and `max_error`, the maximum absolute residual on
the samples. If the iteration limit is reached, the best fit is returned
with `converged == false`.
"""
function aaa(
    x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
    rtol::Real = eps(Float64)^0.75, max_terms::Integer = 100,
    clean_up::Bool = true, clean_up_tol::Real = 1e-13,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    max_terms > 0 || throw(ArgumentError("max_terms must be positive"))
    result = Bindings.AaaFit(
        collect(Float64, x), collect(Float64, y), Float64(rtol),
        UInt(max_terms), clean_up, Float64(clean_up_tol),
    )
    RustCall.is_ok(result) || throw(ArgumentError(result.value))
    fit = RustCall.unwrap(result)
    return AaaApproximation(fit, Bindings.converged(fit), Bindings.max_error(fit))
end

struct AaaApproximation
    fit::Bindings.AaaFit
    converged::Bool
    max_error::Float64
end

(fit::AaaApproximation)(x::Real) = Bindings.eval_one(fit.fit, Float64(x))

function (fit::AaaApproximation)(x::AbstractVector{<:Real})
    result = zeros(length(x))
    Bindings.evaluate(fit.fit, collect(Float64, x), result)
    return result
end

# ---------------------------------------------------------------------------
# Piecewise polynomials: CubicSpline, PchipInterpolator, Akima1DInterpolator
# ---------------------------------------------------------------------------

struct PiecewisePolynomial
    fit::Bindings.PPolyFit
end

(p::PiecewisePolynomial)(x::Real) = Bindings.eval_one(p.fit, Float64(x))

function (p::PiecewisePolynomial)(x::AbstractVector{<:Real})
    result = Vector{Float64}(undef, length(x))
    Bindings.evaluate(p.fit, collect(Float64, x), result)
    return result
end

"""
    derivative(p, nu=1)

Return the `nu`-th derivative of a piecewise-polynomial interpolant `p`.
"""
function derivative(p::PiecewisePolynomial, nu::Integer = 1)
    nu >= 0 || throw(ArgumentError("derivative order must be non-negative"))
    return PiecewisePolynomial(Bindings.derivative(p.fit, UInt(nu)))
end

"""
    antiderivative(p)

Return the continuous antiderivative of a piecewise-polynomial interpolant `p`
vanishing at its first knot.
"""
function antiderivative(p::PiecewisePolynomial)
    return PiecewisePolynomial(_unwrap_or_argerror(Bindings.antiderivative(p.fit)))
end

"""
    integrate(p, a, b)

Integrate an interpolant `p` over `[a, b]`.
"""
integrate(p::PiecewisePolynomial, a::Real, b::Real) =
    Bindings.integrate(p.fit, Float64(a), Float64(b))

"""
    CubicSpline(x, y; bc_type=:not_a_knot, extrapolate=nothing)

Construct a C2 cubic spline interpolator, matching `scipy.interpolate.CubicSpline`.
Supported `bc_type` values are `:not_a_knot` (default), `:clamped`, `:natural`,
and `:periodic`.
"""
function CubicSpline(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    bc_type::Symbol = :not_a_knot,
    extrapolate = nothing,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    fit = _unwrap_or_argerror(
        Bindings.PPolyFit(
            Int32(0),
            collect(Float64, x),
            collect(Float64, y),
            _bc_code(bc_type),
            _extrapolate_code(extrapolate),
        ),
    )
    return PiecewisePolynomial(fit)
end

"""
    PchipInterpolator(x, y; extrapolate=true)

Construct a shape-preserving piecewise cubic Hermite interpolator (PCHIP),
matching `scipy.interpolate.PchipInterpolator`.
"""
function PchipInterpolator(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    extrapolate::Bool = true,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    fit = _unwrap_or_argerror(
        Bindings.PPolyFit(
            Int32(1),
            collect(Float64, x),
            collect(Float64, y),
            Int32(0),
            _extrapolate_code(extrapolate),
        ),
    )
    return PiecewisePolynomial(fit)
end

"""
    Akima1DInterpolator(x, y; method=:akima, extrapolate=false)

Construct an Akima (`method=:akima`, default) or modified Akima (`method=:makima`)
1-D cubic interpolator, matching `scipy.interpolate.Akima1DInterpolator`.
"""
function Akima1DInterpolator(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    method::Symbol = :akima,
    extrapolate::Bool = false,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    kind = if method === :akima
        Int32(2)
    elseif method === :makima
        Int32(3)
    else
        throw(ArgumentError("method must be :akima or :makima"))
    end
    fit = _unwrap_or_argerror(
        Bindings.PPolyFit(
            kind,
            collect(Float64, x),
            collect(Float64, y),
            Int32(0),
            _extrapolate_code(extrapolate),
        ),
    )
    return PiecewisePolynomial(fit)
end

# ---------------------------------------------------------------------------
# Floater-Hormann rational & Barycentric polynomial interpolation
# ---------------------------------------------------------------------------

struct FloaterHormannApproximation
    fit::Bindings.FloaterHormannFit
end

"""
    FloaterHormannInterpolator(x, y; d=3)

Construct a Floater-Hormann barycentric rational interpolator of degree `d`,
matching `scipy.interpolate.FloaterHormannInterpolator`.
"""
function FloaterHormannInterpolator(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    d::Integer = 3,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    d >= 0 || throw(ArgumentError("d must be non-negative"))
    fit = _unwrap_or_argerror(
        Bindings.FloaterHormannFit(collect(Float64, x), collect(Float64, y), UInt(d)),
    )
    return FloaterHormannApproximation(fit)
end

(f::FloaterHormannApproximation)(x::Real) =
    _unwrap_or_argerror(Bindings.eval_one(f.fit, Float64(x)))

function (f::FloaterHormannApproximation)(x::AbstractVector{<:Real})
    result = Vector{Float64}(undef, length(x))
    _unwrap_or_argerror(Bindings.evaluate(f.fit, collect(Float64, x), result))
    return result
end

struct BarycentricApproximation
    fit::Bindings.BarycentricFit
end

"""
    BarycentricInterpolator(x, y)

Construct a polynomial interpolator in the second barycentric form, matching
`scipy.interpolate.BarycentricInterpolator`.
"""
function BarycentricInterpolator(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    fit = _unwrap_or_argerror(
        Bindings.BarycentricFit(collect(Float64, x), collect(Float64, y)),
    )
    return BarycentricApproximation(fit)
end

(b::BarycentricApproximation)(x::Real) =
    _unwrap_or_argerror(Bindings.eval_one(b.fit, Float64(x)))

function (b::BarycentricApproximation)(x::AbstractVector{<:Real})
    result = Vector{Float64}(undef, length(x))
    _unwrap_or_argerror(Bindings.evaluate(b.fit, collect(Float64, x), result))
    return result
end

"""
    derivative(b::BarycentricInterpolator, x, nu=1)

Evaluate the `nu`-th derivative of a barycentric polynomial interpolant at `x`.
"""
function derivative(b::BarycentricApproximation, x::Real, nu::Integer = 1)
    nu >= 0 || throw(ArgumentError("derivative order must be non-negative"))
    result = Vector{Float64}(undef, 1)
    _unwrap_or_argerror(Bindings.derivative_eval(b.fit, Float64[Float64(x)], UInt(nu), result))
    return result[1]
end

function derivative(b::BarycentricApproximation, x::AbstractVector{<:Real}, nu::Integer = 1)
    nu >= 0 || throw(ArgumentError("derivative order must be non-negative"))
    result = Vector{Float64}(undef, length(x))
    _unwrap_or_argerror(Bindings.derivative_eval(b.fit, collect(Float64, x), UInt(nu), result))
    return result
end

# ---------------------------------------------------------------------------
# B-splines
# ---------------------------------------------------------------------------

struct BSplineApproximation
    fit::Bindings.BSplineFit
    knots::Vector{Float64}
    coefficients::Vector{Float64}
    degree::Int
end

function _wrap_bspline(fit::Bindings.BSplineFit)
    knots = Vector{Float64}(undef, Int(Bindings.knots_len(fit)))
    coeffs = Vector{Float64}(undef, Int(Bindings.coeffs_len(fit)))
    Bindings.copy_parts(fit, knots, coeffs)
    return BSplineApproximation(fit, knots, coeffs, Int(Bindings.degree(fit)))
end

function (s::BSplineApproximation)(x::Real; nu::Integer = 0)
    nu >= 0 || throw(ArgumentError("derivative order must be non-negative"))
    return Bindings.eval_one(s.fit, Float64(x), UInt(nu))
end

function (s::BSplineApproximation)(x::AbstractVector{<:Real}; nu::Integer = 0)
    nu >= 0 || throw(ArgumentError("derivative order must be non-negative"))
    result = Vector{Float64}(undef, length(x))
    Bindings.evaluate(s.fit, collect(Float64, x), UInt(nu), result)
    return result
end

integrate(s::BSplineApproximation, a::Real, b::Real) =
    Bindings.integrate(s.fit, Float64(a), Float64(b))

"""
    BSpline(t, c, k; extrapolate=:enabled)

Construct a univariate B-spline with knot vector `t`, coefficients `c`, and
degree `k`, matching `scipy.interpolate.BSpline`.
"""
function BSpline(
    t::AbstractVector{<:Real},
    c::AbstractVector{<:Real},
    k::Integer;
    extrapolate = :enabled,
)
    k >= 0 || throw(ArgumentError("degree k must be non-negative"))
    fit = _unwrap_or_argerror(
        Bindings.BSplineFit(
            Int32(0),
            Float64[],
            collect(Float64, c),
            collect(Float64, t),
            UInt(k),
            false,
            Float64[],
            false,
            0.0,
            Int32(0),
            _extrapolate_code(extrapolate),
        ),
    )
    return _wrap_bspline(fit)
end

"""
    make_interp_spline(x, y; k=3, t=nothing, bc_type=:not_a_knot)

Compute an interpolating B-spline of degree `k` through `(x, y)`, matching
`scipy.interpolate.make_interp_spline`.
"""
function make_interp_spline(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    k::Integer = 3,
    t::Union{Nothing,AbstractVector{<:Real}} = nothing,
    bc_type::Symbol = :not_a_knot,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    k >= 0 || throw(ArgumentError("degree k must be non-negative"))
    fit = _unwrap_or_argerror(
        Bindings.BSplineFit(
            Int32(1),
            collect(Float64, x),
            collect(Float64, y),
            t === nothing ? Float64[] : collect(Float64, t),
            UInt(k),
            false,
            Float64[],
            false,
            0.0,
            _bc_code(bc_type),
            Int32(-1),
        ),
    )
    return _wrap_bspline(fit)
end

"""
    make_lsq_spline(x, y, t; k=3, w=nothing)

Compute a weighted least-squares B-spline of degree `k` on knot vector `t`
using normal equations, matching `scipy.interpolate.make_lsq_spline(method="norm-eq")`.
"""
function make_lsq_spline(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    t::AbstractVector{<:Real};
    k::Integer = 3,
    w::Union{Nothing,AbstractVector{<:Real}} = nothing,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    k >= 0 || throw(ArgumentError("degree k must be non-negative"))
    fit = _unwrap_or_argerror(
        Bindings.BSplineFit(
            Int32(2),
            collect(Float64, x),
            collect(Float64, y),
            collect(Float64, t),
            UInt(k),
            w !== nothing,
            w === nothing ? Float64[] : collect(Float64, w),
            false,
            0.0,
            Int32(0),
            Int32(-1),
        ),
    )
    return _wrap_bspline(fit)
end

"""
    make_smoothing_spline(x, y; w=nothing, lam=nothing)

Compute a penalized cubic smoothing B-spline (`lam=nothing` selects `lam` by
generalized cross-validation), matching `scipy.interpolate.make_smoothing_spline`.
"""
function make_smoothing_spline(
    x::AbstractVector{<:Real},
    y::AbstractVector{<:Real};
    w::Union{Nothing,AbstractVector{<:Real}} = nothing,
    lam::Union{Nothing,Real} = nothing,
)
    length(x) == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    fit = _unwrap_or_argerror(
        Bindings.BSplineFit(
            Int32(3),
            collect(Float64, x),
            collect(Float64, y),
            Float64[],
            UInt(3),
            w !== nothing,
            w === nothing ? Float64[] : collect(Float64, w),
            lam !== nothing,
            lam === nothing ? 0.0 : Float64(lam),
            Int32(0),
            Int32(-1),
        ),
    )
    return _wrap_bspline(fit)
end

# ---------------------------------------------------------------------------
# RegularGridInterpolator and interpn
# ---------------------------------------------------------------------------

struct RegularGridApproximation
    fit::Bindings.RegularGridFit
    ndim::Int
end

function _grid_method_code(method::Symbol)
    method === :linear && return Int32(0)
    method === :nearest && return Int32(1)
    method === :slinear && return Int32(2)
    throw(ArgumentError("method must be :linear, :nearest, or :slinear"))
end

function _row_major_values(values::AbstractArray{<:Real})
    nd = ndims(values)
    nd <= 1 && return collect(Float64, vec(values))
    perm = ntuple(i -> nd - i + 1, nd)
    return collect(Float64, vec(permutedims(values, perm)))
end

"""
    RegularGridInterpolator(points, values; method=:linear, bounds_error=true, fill_value=NaN)

Construct a rectilinear N-D grid interpolator over real axes `points` (a tuple
or vector of 1-D coordinate vectors) and `values` array whose size matches
`length.(points)`, matching `scipy.interpolate.RegularGridInterpolator`.

Supported `method` values are `:linear` (default), `:nearest`, and `:slinear`.
Pass `fill_value=nothing` with `bounds_error=false` to extrapolate outside the grid.
Call the interpolator with a single point (`AbstractVector` / `Tuple` of length `ndim`)
or a vector of points (or an `n_points × ndim` matrix).
"""
function RegularGridInterpolator(
    points,
    values::AbstractArray{<:Real};
    method::Symbol = :linear,
    bounds_error::Bool = true,
    fill_value::Union{Nothing,Real} = NaN,
)
    axes_list = [collect(Float64, ax) for ax in points]
    nd = length(axes_list)
    ndims(values) == nd ||
        throw(DimensionMismatch("values rank $(ndims(values)) must match number of grid axes $nd"))
    axis_lens = Csize_t[Csize_t(length(ax)) for ax in axes_list]
    expected_shape = Tuple(length(ax) for ax in axes_list)
    size(values) == expected_shape ||
        throw(DimensionMismatch("values size $(size(values)) does not match grid shape $expected_shape"))
    axes_flat = reduce(vcat, axes_list; init = Float64[])
    vals_row_major = _row_major_values(values)
    fit = _unwrap_or_argerror(
        Bindings.RegularGridFit(
            axes_flat,
            axis_lens,
            vals_row_major,
            _grid_method_code(method),
            bounds_error,
            fill_value !== nothing,
            fill_value === nothing ? 0.0 : Float64(fill_value),
        ),
    )
    return RegularGridApproximation(fit, nd)
end

function (r::RegularGridApproximation)(xi::Union{Tuple{Vararg{Real}},AbstractVector{<:Real}})
    length(xi) == r.ndim ||
        throw(DimensionMismatch("query point has $(length(xi)) coordinates, expected $(r.ndim)"))
    coords = collect(Float64, xi)
    out = Vector{Float64}(undef, 1)
    _unwrap_or_argerror(Bindings.evaluate_points(r.fit, coords, UInt(1), out))
    return out[1]
end

function (r::RegularGridApproximation)(xi::AbstractVector{<:Union{Tuple{Vararg{Real}},AbstractVector{<:Real}}})
    n_points = length(xi)
    coords = Vector{Float64}(undef, n_points * r.ndim)
    idx = 1
    for pt in xi
        length(pt) == r.ndim ||
            throw(DimensionMismatch("query point has $(length(pt)) coordinates, expected $(r.ndim)"))
        for c in pt
            coords[idx] = Float64(c)
            idx += 1
        end
    end
    out = Vector{Float64}(undef, n_points)
    _unwrap_or_argerror(Bindings.evaluate_points(r.fit, coords, UInt(n_points), out))
    return out
end

function (r::RegularGridApproximation)(xi::AbstractMatrix{<:Real})
    n_points, d = size(xi)
    d == r.ndim ||
        throw(DimensionMismatch("query matrix has $d columns, expected $(r.ndim)"))
    coords = Vector{Float64}(undef, n_points * d)
    idx = 1
    @inbounds for i in 1:n_points, j in 1:d
        coords[idx] = Float64(xi[i, j])
        idx += 1
    end
    out = Vector{Float64}(undef, n_points)
    _unwrap_or_argerror(Bindings.evaluate_points(r.fit, coords, UInt(n_points), out))
    return out
end

"""
    interpn(points, values, xi; method=:linear, bounds_error=true, fill_value=NaN)

Multidimensional interpolation on a regular grid, matching
`scipy.interpolate.interpn`.
"""
function interpn(
    points,
    values::AbstractArray{<:Real},
    xi;
    method::Symbol = :linear,
    bounds_error::Bool = true,
    fill_value::Union{Nothing,Real} = NaN,
)
    interp = RegularGridInterpolator(points, values; method, bounds_error, fill_value)
    return interp(xi)
end

end # module Interpolate
